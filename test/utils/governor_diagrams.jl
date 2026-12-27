# Governors written from their block diagrams, without the blocks of the package. The inputs are
# the reference `P_ref`, the speed `ω` and the electric power `P_e`, as functions of time.

const IEEEG1_DATA = (
    K = 20.0,
    T1 = 0.2,
    T2 = 0.05,
    T3 = 0.2,
    U0 = 0.3,
    U_c = -0.3,
    valve_position_limits = (min = 0.0, max = 1.0),
    T4 = 0.3,
    K1 = 0.3,
    K2 = 0.0,
    T5 = 5.0,
    K3 = 0.3,
    K4 = 0.0,
    T6 = 0.5,
    K5 = 0.2,
    K6 = 0.0,
    T7 = 0.4,
    K7 = 0.2,
    K8 = 0.0,
)

tg_ieeeg1(; kwargs...) = PSY.IEEETurbineGov1(; IEEEG1_DATA..., kwargs...)

# A lag without a time constant passes its input
lag_output(u, x, T) = iszero(T) ? u : x
lag_rate(u, x, T) = iszero(T) ? zero(x) : (u - x) / T

function ieeeg1_stages(x, tg)
    y4 = lag_output(x[2], x[3], tg.T4)
    y5 = lag_output(y4, x[4], tg.T5)
    y6 = lag_output(y5, x[5], tg.T6)
    return y4, y5, y6, lag_output(y6, x[6], tg.T7)
end

# States: lagged speed deviation, valve position, outputs of the four turbine stages
function ieeeg1_diagram!(du, x, (tg, inputs), t)
    Δω = inputs.ω(t) - 1
    du[1] = lag_rate(Δω, x[1], tg.T1)
    governor = tg.K * (lag_output(Δω, x[1], tg.T1) + tg.T2 * du[1])
    du[2] = clamp((inputs.P_ref(t) - governor - x[2]) / tg.T3, tg.U_c, tg.U0)
    y4, y5, y6, _ = ieeeg1_stages(x, tg)
    du[3] = lag_rate(x[2], x[3], tg.T4)
    du[4] = lag_rate(y4, x[4], tg.T5)
    du[5] = lag_rate(y5, x[5], tg.T6)
    du[6] = lag_rate(y6, x[6], tg.T7)
    return
end

ieeeg1_limits!(x, (tg,), t) = (x[2] = clamp(x[2], tg.valve_position_limits...); return)

ieeeg1_power(x, (tg,), t) =
    sum((tg.K1, tg.K3, tg.K5, tg.K7) .* ieeeg1_stages(x, tg))

function ieeeg1_start(tg, P0)
    valve = P0 / (tg.K1 + tg.K3 + tg.K5 + tg.K7)
    return [0.0; fill(valve, 5)], valve
end

# From the speed to the power, and from the reference to the power
function ieeeg1_transfer(s, tg, P0)
    lag(T) = 1 / (1 + s * T)
    stages = cumprod((lag(tg.T4), lag(tg.T5), lag(tg.T6), lag(tg.T7)))
    G = lag(tg.T3) * sum((tg.K1, tg.K3, tg.K5, tg.K7) .* stages)
    return (ω = -tg.K * (1 + s * tg.T2) * lag(tg.T1) * G, P_ref = G, P_e = 0.0)
end

# `valve` is the valve position in the PSID states and in the diagram. `start` gives the states
# of the diagram and the reference for a mechanical power
const IEEEG1_MODEL = (
    name = "IEEEG1",
    build = tg_ieeeg1,
    diagram! = ieeeg1_diagram!,
    limits! = ieeeg1_limits!,
    power = ieeeg1_power,
    start = ieeeg1_start,
    transfer = ieeeg1_transfer,
    rate = tg -> tg.U0,
    valve_limits = tg -> tg.valve_position_limits,
    valve = (:x_g2, 2),
)

const GGOV1_DATA = (
    Rselect = 1,
    fuel_flag = 1,
    R = 0.04,
    Tpelec = 1.0,
    speed_error_signal = (min = -0.05, max = 0.05),
    Kp_gov = 10.0,
    Ki_gov = 2.0,
    Kd_gov = 0.5,
    Td_gov = 1.0,
    valve_position_limits = (min = 0.15, max = 1.0),
    T_act = 0.5,
    K_turb = 1.5,
    Wf_nl = 0.2,
    Tb = 0.5,
    Tc = 0.2,
    T_eng = 0.0,
    Tf_load = 3.0,
    Kp_load = 2.0,
    Ki_load = 0.67,
    Ld_ref = 1.0,
    Dm = 0.0,
    R_open = 0.1,
    R_close = -0.1,
    Ki_mw = 0.0,
    A_set = 0.01,
    Ka = 0.0,
    Ta = 0.1,
    T_rate = 100.0,
    db = 0.0,
    Tsa = 4.0,
    Tsb = 5.0,
    R_lim = (up = 99.0, down = -99.0),
)

tg_ggov1(; kwargs...) = PSY.GeneralGovModel(; GGOV1_DATA..., kwargs...)

# Base power of the machine of the test system, in MW
const GGOV1_MACHINE_BASE = 100.0
ggov1_base_ratio(tg) = iszero(tg.T_rate) ? 1.0 : GGOV1_MACHINE_BASE / tg.T_rate

# Output of (1 + sT1) / (1 + sT2), with the lagged input as the state
lead_lag_output(u, x, T1, T2) = iszero(T2) ? u : x + T1 / T2 * (u - x)

ggov1_fuel(tg, valve, ω) = tg.fuel_flag == 1 ? valve * ω : valve

# States: measured power, lagged speed error, speed integral, valve, exhaust temperature, load
# integral, lagged fuel, lagged turbine power, fuel signal of the acceleration limiter, lagged
# speed deviation. Returns the fuel signal of the other controls.
function ggov1_diagram!(du, x, (tg, inputs), t)
    ω = inputs.ω(t)
    P_e = ggov1_base_ratio(tg) * inputs.P_e(t)
    du[1] = lag_rate(P_e, x[1], tg.Tpelec)
    droop =
        tg.R * Dict(1 => lag_output(P_e, x[1], tg.Tpelec), -1 => x[4], 0 => 0.0)[tg.Rselect]
    e = inputs.P_ref(t) - (ω - 1) - droop
    e = sign(e) * max(abs(e) - tg.db, 0.0)
    e = clamp(e, tg.speed_error_signal.min, tg.speed_error_signal.max)
    du[2] = lag_rate(e, x[2], tg.Td_gov)
    speed = tg.Kp_gov * e + tg.Kd_gov * du[2] + x[3]

    fuel = ggov1_fuel(tg, x[4], ω)
    heat = tg.Dm < 0 ? fuel * ω^tg.Dm : fuel
    du[7] = lag_rate(heat, x[7], tg.Tsb)
    temperature = lead_lag_output(heat, x[7], tg.Tsa, tg.Tsb)
    du[5] = lag_rate(temperature, x[5], tg.Tf_load)
    margin =
        tg.Ld_ref / tg.K_turb + tg.Wf_nl - lag_output(temperature, x[5], tg.Tf_load)
    load = min(1.0, tg.Kp_load * margin + x[6])

    fuel_signal = min(speed, load)
    acceleration = lag_rate(ω - 1, x[10], tg.Ta)
    du[9] = tg.Ka * (tg.A_set - acceleration)
    du[10] = acceleration
    allowed = has_acceleration_limiter(tg) ? min(fuel_signal, x[9]) : fuel_signal
    selected = clamp(allowed, tg.valve_position_limits...)
    du[3] = iszero(tg.Kp_gov) ? tg.Ki_gov * e : tg.Ki_gov / tg.Kp_gov * (selected - x[3])
    du[6] =
        if iszero(tg.Kp_load)
            tg.Ki_load * margin
        else
            tg.Ki_load / tg.Kp_load * (selected - x[6])
        end
    du[4] = clamp((selected - x[4]) / tg.T_act, tg.R_close, tg.R_open)
    du[8] = lag_rate(tg.K_turb * (fuel - tg.Wf_nl), x[8], tg.Tb)
    return fuel_signal
end

has_acceleration_limiter(tg) = tg.Ka > 0 && tg.A_set > 0

function ggov1_limits!(x, (tg, inputs), t)
    iszero(tg.Kp_gov) && (x[3] = clamp(x[3], tg.valve_position_limits...))
    iszero(tg.Kp_load) && (x[6] = clamp(x[6], tg.valve_position_limits...))
    # The limiter starts from the signal of the last step, before the limits of the valve
    has_acceleration_limiter(tg) &&
        (x[9] = min(x[9], ggov1_diagram!(similar(x), x, (tg, inputs), t)))
    return
end

function ggov1_power(x, (tg, inputs), t)
    ω = inputs.ω(t)
    turbine = tg.K_turb * (ggov1_fuel(tg, x[4], ω) - tg.Wf_nl)
    P_m = lead_lag_output(turbine, x[8], tg.Tc, tg.Tb) - max(tg.Dm, 0.0) * (ω - 1)
    return P_m / ggov1_base_ratio(tg)
end

function ggov1_start(tg, P0)
    P = ggov1_base_ratio(tg) * P0
    fuel = P / tg.K_turb + tg.Wf_nl
    load = iszero(tg.Kp_load) ? tg.valve_position_limits.max : fuel
    P_ref = tg.R * Dict(1 => P, -1 => fuel, 0 => 0.0)[tg.Rselect]
    return [P, 0.0, fuel, fuel, fuel, load, fuel, P, fuel, 0.0], P_ref
end

function ggov1_transfer(s, tg, P0)
    ratio = ggov1_base_ratio(tg)
    derivative = s * tg.Kd_gov / (1 + s * tg.Td_gov)
    control =
        if iszero(tg.Kp_gov)
            derivative + tg.Ki_gov / s
        else
            (tg.Kp_gov + derivative) * (1 + tg.Ki_gov / (s * tg.Kp_gov))
        end
    turbine = tg.K_turb * (1 + s * tg.Tc) / (1 + s * tg.Tb)
    valve = control / (1 + s * tg.T_act)
    tg.Rselect == -1 && (valve /= 1 + tg.R * valve)
    fuel = ratio * P0 / tg.K_turb + tg.Wf_nl
    speed = tg.fuel_flag * fuel * turbine - max(tg.Dm, 0.0) - valve * turbine
    power = tg.Rselect == 1 ? -tg.R * valve * turbine / (1 + s * tg.Tpelec) : 0.0
    return (ω = speed / ratio, P_ref = valve * turbine / ratio, P_e = power)
end

const GGOV1_MODEL = (
    name = "GGOV1",
    build = tg_ggov1,
    diagram! = ggov1_diagram!,
    limits! = ggov1_limits!,
    power = ggov1_power,
    start = ggov1_start,
    transfer = ggov1_transfer,
    rate = tg -> tg.R_open,
    valve_limits = tg -> tg.valve_position_limits,
    valve = (:x_g3, 4),
)

# With `T1 = T2 = 0` the first block has index 2, and the solver stops at tight tolerances
tg_degov(; Td = 0.0) = PSY.DEGOV(;
    T1 = 0.05,
    T2 = 0.5,
    T3 = 0.05,
    K = 1.0,
    T4 = 5.0,
    T5 = 0.2,
    T6 = 0.1,
    Td = Td,
)

# Electric power of a one-d-one-q machine without armature resistance, from the simulated states
function one_d_one_q_power(x, index, bus_ix, machine)
    V_d, V_q = PSID.ri_dq(x[index[:δ]]) * x[bus_ix]
    I_d = (x[index[:eq_p]] - V_q) / machine.Xd_p
    I_q = (V_d - x[index[:ed_p]]) / machine.Xq_p
    return V_d * I_d + V_q * I_q
end
