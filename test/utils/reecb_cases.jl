# Case of an inverter with the outer controls of REEC_B and their `Plant_Flag`, and a separate solution
# of the diagram of REEC_B without the plant control.

include(joinpath(TEST_FILES_DIR, "utils", "regcc_cases.jl"))

copy_with(control; changes...) = typeof(control)(;
    (
        field => getproperty(control, field) for
        field in fieldnames(typeof(control)) if field ∉ (:states, :n_states)
    )...,
    changes...,
)

# Data of the electrical control. The limits are wide enough for the steps of a test.
reecb_parameters(; kwargs...) = regc_parameters(;
    Q_Flag = false,
    V_Flag = false,
    T_pord = 0.02,
    dP_lim = (min = -99.0, max = 99.0),
    P_lim = (min = 0.0, max = 1.0),
    Q_lim = (min = -1.3, max = 1.3),
    V_lim = (min = 0.8, max = 1.2),
    K_qp = 0.2,
    K_qi = 1.5,
    K_vp = 1.0,
    K_vi = 20.0,
    K_qv = 2.0,
    dbd_pnts = (-0.05, 0.05),
    V_ref0 = 0.0,
    Vdip_lim = (min = -1.0, max = 2.0),
    PF_Flag = false,
    T_p = 0.05,
    control = reecb_control,
    margins = reecb_margins,
    kwargs...,
)

function reecb_controls(p; active = (;), reactive = (;))
    plant = outer_control_TypeAB()
    return (
        active_power_control = copy_with(
            plant.active_power_control;
            p[(:T_pord, :dP_lim)]...,
            P_lim_inner = p.P_lim,
            active...,
        ),
        reactive_power_control = copy_with(
            plant.reactive_power_control;
            p[(:PF_Flag, :T_p, :V_Flag, :V_lim, :K_qp, :K_qi)]...,
            Q_lim_inner = p.Q_lim,
            reactive...,
        ),
        inner_control = copy_with(
            regc_inner(p);
            p[(:Q_Flag, :K_vp, :K_vi, :K_qv, :dbd_pnts, :V_ref0, :Vdip_lim)]...,
        ),
    )
end

with_flag(controls, active, reactive = active) = (;
    active_power_control = copy_with(controls.active_power_control; Plant_Flag = active),
    reactive_power_control = copy_with(
        controls.reactive_power_control;
        Plant_Flag = reactive,
    ),
    controls.inner_control,
)

# Without the plant control
reecb_case(p) = regc_case(p; with_flag(reecb_controls(p), false)...)

######################## Separate solution of the diagram ##################################

# States: voltage, power order, integrator of the reactive power control, integrator of the voltage
# control, reactive current, measured active power
function reecb_control(c, V, I, p, u)
    Vf, P_ord, x_Q, x_V, iq, P_f = c
    runs = p.Vdip_lim.min <= abs(V) <= p.Vdip_lim.max
    Q_ref = p.PF_Flag ? u.QP * P_f : u.Q
    Vm = max(Vf, 0.01)
    dP_ord = regc_bound((u.P - P_ord) / p.T_pord, p.dP_lim...)
    P_ord >= p.P_lim.max && (dP_ord = min(dP_ord, 0.0))
    P_ord <= p.P_lim.min && (dP_ord = max(dP_ord, 0.0))
    Q = imag(V * conj(I))
    e_Q = regc_bound(Q_ref, p.Q_lim...) - Q
    V_ref = p.K_qp * e_Q + x_Q
    is_held = (V_ref >= p.V_lim.max && e_Q > 0.0) || (V_ref <= p.V_lim.min && e_Q < 0.0)
    e_V = regc_bound(p.V_Flag ? V_ref : u.V, p.V_lim...) - Vf
    error = u.V_ref0 - Vf
    low, high = p.dbd_pnts
    injection = p.K_qv * (error > high ? error - high : (error < low ? error - low : 0.0))
    Iq = (p.Q_Flag ? p.K_vp * e_V + x_V : iq) + regc_bound(injection, -1.1, 1.1)
    Ip = regc_bound(P_ord / Vm, 0.0, p.I_cmd)
    if p.PQ_Flag
        rest = sqrt(p.I_cmd^2 - Ip^2)
        Iq = regc_bound(Iq, -rest, rest)
    else
        Iq = regc_bound(Iq, -p.I_cmd, p.I_cmd)
        Ip = regc_bound(Ip, 0.0, sqrt(p.I_cmd^2 - Iq^2))
    end
    rates = [
        (abs(V) - Vf) / p.T_rv,
        runs * dP_ord,
        is_held ? 0.0 : runs * p.K_qi * e_Q,
        runs * p.K_vi * e_V,
        runs * (Q_ref / Vm - iq) / p.T_iq,
        (real(V * conj(I)) - P_f) / p.T_p,
    ]
    return rates, Ip, Iq, false
end

# The dip starts and ends at the voltage before its filter.
function reecb_margins(s, p, u)
    V = abs(first(regc_network(s, p, u)))
    return (s[1] - p.V_frz, V - p.Vdip_lim.min, V - p.Vdip_lim.max)
end

function reecb_start(sys, p; P = 0.7, V = 1.02)
    s, u = regc_start(sys, p; P, V)
    V_ref0 = iszero(p.V_ref0) ? V : p.V_ref0
    error = V_ref0 - V
    iq = u.Q / V - p.K_qv * (error - regc_bound(error, p.dbd_pnts...))
    Q = p.Q_Flag ? u.Q : V * iq
    u = (; u..., Q, V, V_ref0, QP = Q / P)
    return [s[1:11]; V; P; V; iq; iq; P], u
end
