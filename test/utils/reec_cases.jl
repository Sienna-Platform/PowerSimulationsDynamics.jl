# Cases with the electrical control REEC_D before the converter REGC_C, and a separate solution of
# its block diagram

include(joinpath(TEST_FILES_DIR, "utils", "regcc_cases.jl"))

# Fields of the plant control in the two outer controls
const NO_PLANT = (active = (; Plant_Flag = false), reactive = (; Plant_Flag = false))
plant_parameters(; active = (;), reactive = (;)) = (
    active = (;
        Plant_Flag = true,
        Freq_Flag = false,
        K_pg = 0.5,
        K_ig = 2.0,
        T_p = 0.05,
        T_freq = 0.02,
        fdbd_pnts = (-0.0005, 0.0005),
        fe_lim = (min = -0.5, max = 0.5),
        P_lim = (min = -1.0, max = 1.0),
        T_g = 0.1,
        D_dn = 10.0,
        D_up = 5.0,
        active...,
    ),
    reactive = (;
        Plant_Flag = true,
        VC_Flag = false,
        Ref_Flag = false,
        T_fltr = 0.03,
        K_p = 0.4,
        K_i = 3.0,
        T_ft = 0.0,
        T_fv = 0.05,
        R_c = 0.0,
        X_c = 0.0,
        K_c = 0.0,
        e_lim = (min = -0.5, max = 0.5),
        dbd_pnts = (-0.001, 0.001),
        Q_lim = (min = -1.3, max = 1.3),
        V_frz = 0.0,
        reactive...,
    ),
)

# A battery without tables. The limits and the dead band are wide enough for the steps of a test.
reec_parameters(; kwargs...) = regc_parameters(;
    PF_Flag = false,
    V_Flag = false,
    Q_Flag = false,
    P_Flag = false,
    VC_Flag = false,
    Vdip_lim = (min = -1.0, max = 2.0),
    T_rv = 0.02,
    dbd_pnts = (-0.05, 0.05),
    K_qv = 2.0,
    Iqinj_lim = (min = -1.0, max = 1.0),
    V_ref0 = 0.0,
    V_ref1 = 0.0,
    T_p = 0.05,
    Q_lim = (min = -1.5, max = 1.5),
    V_lim = (min = 0.8, max = 1.2),
    K_qp = 0.2,
    K_qi = 1.5,
    K_vp = 1.0,
    K_vi = 20.0,
    T_r1 = 0.02,
    T_iq = 0.02,
    T_pord = 0.02,
    dP_lim = (min = -99.0, max = 99.0),
    P_lim = (min = -1.0, max = 1.0),
    I_cmd = 1.2,
    Ke = 1.0,
    R_c = 0.0,
    X_c = 0.0,
    K_c = 0.0,
    VDL_q = IS.XY_COORDS[],
    VDL_p = IS.XY_COORDS[],
    Iq_frz = 0.0,
    T_hld = 0.0,
    T_hld2 = 0.0,
    V_blk_lim = (min = -1.0, max = 2.0),
    T_blk = 0.0,
    plant = NO_PLANT,
    control = reec_control,
    hold! = reec_hold!,
    margins = reec_margins,
    switch! = reec_switch!,
    kwargs...,
)

const REEC_INNER_FIELDS =
    Tuple(setdiff(fieldnames(RECurrentControlD), (:I_max, :ext, :states, :n_states)))

reec_controls(p) = (
    active_power_control = ActiveRenewableControllerAD(;
        p[(:P_Flag, :dP_lim, :T_pord)]...,
        P_lim_inner = p.P_lim,
        p.plant.active...,
    ),
    reactive_power_control = ReactiveRenewableControllerAD(;
        p[(:PF_Flag, :V_Flag, :T_p, :V_lim, :V_ref1, :K_qp, :K_qi)]...,
        Q_lim_inner = p.Q_lim,
        p.plant.reactive...,
    ),
    inner_control = RECurrentControlD(; p[REEC_INNER_FIELDS]..., I_max = p.I_cmd),
)

reec_case(p; kwargs...) = regc_case(p; reec_controls(p)..., kwargs...)

######################## Separate solution of the diagram ##################################

reec_table(points, V) =
    if isempty(points)
        Inf
    elseif V <= first(points).x
        first(points).y
    elseif V >= last(points).x
        last(points).y
    else
        k = findlast(point -> point.x <= V, points)
        a, b = points[k], points[k + 1]
        a.y + (V - a.x) / (b.x - a.x) * (b.y - a.y)
    end

# Lines of the memo for a PI control with the integrator `s`
function reec_pi(error, s, kp, ki, low, high)
    ds = ki * error
    s >= high && ds > 0.0 && (ds = 0.0)
    s <= low && ds < 0.0 && (ds = 0.0)
    return regc_bound(regc_bound(s, low, high) + kp * error, low, high), ds
end

# Limits of the reactive current, for the case of P priority after the active command
function reec_reactive_limits(p, Vf, Ip)
    high = min(reec_table(p.VDL_q, Vf), p.PQ_Flag ? sqrt(p.I_cmd^2 - Ip^2) : p.I_cmd)
    return high < 0.0 ? (high, high) : (-high, high)
end

# States: s0, s5, s6, s3, s4, s2, s1 of the memo and the reference after its rate limit. Then the
# logic: in a dip, outside the range of the converter, the time that is left of the delay and of the
# two holds, and the held values of Iqcmd_bl, Ipcmd and Ipmax. Then the states of the plant control.

# Time of a timer that is off. Only `reec_switch!` turns it off, never a stage of a step.
const TIMER_OFF = -1.0
is_on(timer) = timer > TIMER_OFF / 2
start_timer(time) = time > 0.0 ? time : TIMER_OFF

function plant_dead_band(x, (low, high))
    return x > high ? x - high : (x < low ? x - low : 0.0)
end

# PI control that holds its integrator while its output is at a limit. PSID comes to a limit with a
# time constant of 0.3 ms, so that the rate does not jump.
function plant_pi(error, x, kp, ki, (low, high))
    y = kp * error + x
    return regc_bound(y, low, high),
    regc_bound(ki * error, min(low - y, 0.0) / 3e-4, max(high - y, 0.0) / 3e-4)
end

# Voltage that the plant control holds
plant_voltage(r, V, I) =
    r.VC_Flag ? abs(V - complex(r.R_c, r.X_c) * I) : abs(V) + r.K_c * imag(V * conj(I))

# Plant control REPC_A: the references of the electrical control, and the rates of its states, which
# are the measured power, the integrator, the output, the same three for the reactive power or the
# voltage, and the angle of the frequency measurement
function reec_plant(c, V, I, p, u)
    a, r = p.plant
    P_f, x_P, P_ext, y_f, x_Q, z_Q, θ_f = c
    S = V * conj(I)
    active_rates = reactive_rates = (0.0, 0.0, 0.0)
    dθ_f = 0.0
    P_ref, Q_ref = u.P, p.Q_Flag && !p.V_Flag ? u.V : u.Q
    if a.Plant_Flag && a.Freq_Flag
        dθ_f = angle(V * cis(-θ_f)) / a.T_freq
        Δω = plant_dead_band(-dθ_f / REGC_W0, a.fdbd_pnts)
        error = u.P + (Δω < 0.0 ? a.D_dn : a.D_up) * Δω - P_f
        y, dx = plant_pi(regc_bound(error, a.fe_lim...), x_P, a.K_pg, a.K_ig, a.P_lim)
        active_rates = ((real(S) - P_f) / a.T_p, dx, (y - P_ext) / a.T_g)
        P_ref = P_ext
    end
    if r.Plant_Flag && !p.PF_Flag
        measured, reference =
            r.Ref_Flag ? (plant_voltage(r, V, I), u.V) : (imag(S), u.Q)
        error = regc_bound(plant_dead_band(reference - y_f, r.dbd_pnts), r.e_lim...)
        y, dx = plant_pi(error, x_Q, r.K_p, r.K_i, r.Q_lim)
        abs(V) < r.V_frz && (dx = 0.0)
        dz = (y - z_Q) / r.T_fv
        reactive_rates = ((measured - y_f) / r.T_fltr, dx, dz)
        Q_ref = z_Q + r.T_ft * dz
    end
    return P_ref, Q_ref, (active_rates..., reactive_rates..., dθ_f)
end

reec_control(c, V, I, p, u) = reec_signals(c, V, I, p, u)[1:4]

function reec_signals(c, V, I, p, u)
    Vf, P_ord, V_cmp, s3, s4, s2, P_f, P_rl, dip, out, t_blk, t_q, t_p = c
    is_blocked = out > 0.0 || is_on(t_blk)
    S = V * conj(I)
    Vm = max(Vf, 0.01)
    P_ref, Q_ref, plant_rates = reec_plant(view(c, 17:23), V, I, p, u)
    dP_rl = regc_bound((P_ref - P_rl) / 1e-3, p.dP_lim...)
    P_in = p.dP_lim.max < 99.0 ? P_rl : P_ref
    Ip = P_ord / Vm

    signal = regc_bound(p.PF_Flag ? u.QP * P_f : Q_ref, p.Q_lim...)
    error = u.V_ref0 - Vf
    db_low, db_high = p.dbd_pnts
    outside = error > db_high ? error - db_high : (error < db_low ? error - db_low : 0.0)
    injection = regc_bound(p.K_qv * outside, p.Iqinj_lim...)

    p_high = min(reec_table(p.VDL_p, Vf), p.I_cmd)
    is_on(t_p) && ((Ip, p_high) = c[15:16])
    is_blocked && (p_high = 0.0)
    p.PQ_Flag && (Ip = regc_bound(Ip, -p.Ke * p_high, p_high))
    low, high = is_blocked ? (0.0, 0.0) : reec_reactive_limits(p, Vf, Ip)
    if p.V_Flag
        V_ref, ds2 = reec_pi(signal - imag(S), s2, p.K_qp, p.K_qi, p.V_lim...)
    else
        V_ref, ds2 = regc_bound(signal + p.V_ref1, p.V_lim...), 0.0
    end
    iq, ds3 = reec_pi(V_ref - V_cmp, s3, p.K_vp, p.K_vi, low, high)
    # Link of the two integrators
    s3 >= high && V_ref > V_cmp && ds2 > 0.0 && (ds2 = 0.0)
    s3 <= low && V_ref < V_cmp && ds2 < 0.0 && (ds2 = 0.0)
    Iq_bl = is_on(t_q) ? c[14] : (p.Q_Flag ? iq : s4) + injection
    Iq = regc_bound(Iq_bl, low, high)
    if !p.PQ_Flag
        is_on(t_p) || (p_high = min(p_high, sqrt(p.I_cmd^2 - Iq^2)))
        Ip = regc_bound(Ip, -p.Ke * p_high, p_high)
    end
    V_local =
        p.VC_Flag ? abs(V - complex(p.R_c, p.X_c) * I) : abs(V) + p.K_c * imag(S)
    rates = (
        (abs(V) - Vf) / p.T_rv,
        dip > 0.0 ? 0.0 : (P_in - P_ord) / p.T_pord,
        (V_local - V_cmp) / p.T_r1,
        dip > 0.0 ? 0.0 : ds3,
        dip > 0.0 ? 0.0 : (signal / Vm - s4) / p.T_iq,
        dip > 0.0 ? 0.0 : ds2,
        (real(S) - P_f) / p.T_p,
        dP_rl,
        0.0,
        0.0,
        -1.0 * is_on(t_blk),
        -1.0 * is_on(t_q),
        -1.0 * is_on(t_p),
        0.0,
        0.0,
        0.0,
        plant_rates...,
    )
    return rates, Ip, Iq, is_blocked, Iq_bl, p_high
end

function reec_margins(s, p, u)
    V, Vf = s[1], s[12]
    return (
        V - p.V_frz,
        Vf - p.Vdip_lim.min,
        Vf - p.Vdip_lim.max,
        Vf - p.V_blk_lim.min,
        Vf - p.V_blk_lim.max,
        s[22],
        s[23],
        s[24],
        abs(first(regc_network(s, p, u))) - get(p.plant.reactive, :V_frz, 0.0),
    )
end

# The margin `k` changed its sign.
function reec_switch!(s, p, u, k, is_up)
    c = view(s, 12:length(s))
    if k in (2, 3)
        is_dip = is_up == (k == 3)
        if is_dip
            p.T_hld < 0.0 || (c[12] = TIMER_OFF)
            c[13] = TIMER_OFF
        elseif c[9] > 0.0
            V, I = regc_network(s, p, u)
            _, Ip, _, _, Iq_bl, p_high = reec_signals(c, V, I, p, u)
            c[12:13] .= start_timer(abs(p.T_hld)), start_timer(p.T_hld2)
            c[14:16] .= p.T_hld < 0.0 ? p.Iq_frz : Iq_bl, Ip, p_high
        end
        c[9] = is_dip
    elseif k in (4, 5)
        is_out = is_up == (k == 5)
        c[11] = !is_out && c[10] > 0.0 ? start_timer(p.T_blk) : TIMER_OFF
        c[10] = is_out
    elseif k in 6:8
        c[k + 5] = TIMER_OFF
    end
    return
end

# Limits of the integrators and of the power order
function reec_hold!(s, p)
    c = view(s, 12:length(s))
    c[2] = regc_bound(c[2], p.P_lim...)
    p_high = min(reec_table(p.VDL_p, c[1]), p.I_cmd)
    Ip = regc_bound(c[2] / max(c[1], 0.01), -p.Ke * p_high, p_high)
    is_blocked = c[10] > 0.0 || is_on(c[11])
    limits = is_blocked ? (0.0, 0.0) : reec_reactive_limits(p, c[1], Ip)
    # The voltage dip logic freezes this state.
    c[9] > 0.0 || (c[4] = regc_bound(c[4], limits...))
    c[6] = regc_bound(c[6], p.V_lim...)
    return
end

# Start of the control from its closed form, after the start of the converter
function reec_start(sys, p; P = 0.7, V = 1.02)
    s, u = regc_start(sys, p; P, V)
    V_ref0 = iszero(p.V_ref0) ? V : p.V_ref0
    error = V_ref0 - V
    db_low, db_high = p.dbd_pnts
    outside = error - regc_bound(error, db_low, db_high)
    iq = u.Q / V - regc_bound(p.K_qv * outside, p.Iqinj_lim...)
    I = complex(P, -u.Q) / V
    V_local = p.VC_Flag ? abs(V - complex(p.R_c, p.X_c) * I) : V + p.K_c * u.Q
    Q = p.Q_Flag ? u.Q : V * iq
    signal = p.Q_Flag && !p.V_Flag ? V_local - p.V_ref1 : Q
    r = p.plant.reactive
    V_plant = r.Plant_Flag ? plant_voltage(r, V, I) : signal
    y = r.Plant_Flag && r.Ref_Flag ? V_plant : u.Q
    plant = [P, P, P, y, signal, signal, s[7]]
    u = (; u..., Q = r.Plant_Flag ? u.Q : Q, V = V_plant, V_ref0, QP = Q / P)
    return [
        s[1:11];
        V;
        P;
        V_local;
        iq;
        iq;
        V_local;
        P;
        P;
        0.0;
        0.0;
        fill(TIMER_OFF, 3);
        zeros(3);
        plant
    ],
    u
end
