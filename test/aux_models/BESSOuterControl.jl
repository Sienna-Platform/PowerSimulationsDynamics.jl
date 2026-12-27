# Draft of the PowerSystems structs ActiveOuterBESSController and ReactiveOuterBESSController, and
# their PSID methods. When PowerSystems has the structs, the methods move to src/ and this file is
# deleted.

# It uses the constants IS, PSY and PSID of runtests.jl.

using PowerSimulationsDynamics: DynamicWrapper, OuterControl, ACCEPTED_REAL_TYPES

include(joinpath(@__DIR__, "control_blocks.jl"))

function get_activeBESS_states(FL_P::Int, K_d, dP_lim)
    FL_P in 0:3 || error("Unsupported value of FL_P: $FL_P. Use 0, 1, 2 or 3.")
    states = Symbol[]
    _has_ramp_limit(dP_lim) && push!(states, :P_rl)
    FL_P > 0 && push!(states, :Δf_m)
    FL_P in (1, 3) && append!(states, [:x_w, :x_l, :x_lg])
    FL_P in (2, 3) && iszero(K_d) && push!(states, :x_i)
    return states, length(states)
end

function get_reactiveBESS_states(FL_Q::Int)
    FL_Q in 0:2 || error("Unsupported value of FL_Q: $FL_Q. Use 0, 1 or 2.")
    states = [[:V_m], [:V_m, :P_m], [:V_m, :x_vr]][FL_Q + 1]
    return states, length(states)
end

"""
    mutable struct ActiveOuterBESSController <: PSY.ActivePowerControl

Active power control of a battery plant: constant power, damping of oscillations, frequency
regulation, or the last two together.

Equations: Figure 3 of F. Calero, C. A. Cañizares and K. Bhattacharya, *Dynamic Modeling of Battery
Energy Storage and Applications in Transmission Systems*, IEEE Trans. Smart Grid 12(1), 2021,
<https://doi.org/10.1109/TSG.2020.3016298>. Checked against a separate solution of the figure.

  - The measured frequency is that of the frequency estimator of the inverter, so `FL_P` > 0 needs
    a PLL.
  - The power and the frequency are those behind the grid side of the filter, `rg + j lg`, as in the
    WECC controls of PowerSimulationsDynamics.jl. The paper takes them at the PCC bus. With
    `lg = rg = 0` this point is the bus.
  - It works with a `RECurrentControlB` with `Q_Flag = false`, together with a
    [`ReactiveOuterBESSController`](@ref). With `Q_Flag = true`, the current control has its own
    voltage control, and needs a voltage reference that this plant control does not give.
    **This current control has a lower limit of zero for the active current, so the battery cannot
    charge** and a start with negative power fails. It needs a new field in PowerSystems, `Ke`.
  - There is no DC side and no state of charge.

# Arguments
- `FL_P::Int`: 0: constant power, 1: damping of oscillations, 2: frequency regulation, 3: both, validation range: `(0, 3)`
- `T_rf::Float64`: Time constant of the frequency measurement (s), validation range: `(0, nothing)`
- `K_osc::Float64`: Gain of the damping branch (pu)
- `K_w::Float64`: Gain of the washout, validation range: `(0, nothing)`
- `T_w::Float64`: Time constant of the washout (s), validation range: `(0, nothing)`
- `T_l1::Float64`: Lead time constant of the first lead-lag (s), not used if `T_l2` is zero, validation range: `(0, nothing)`
- `T_l2::Float64`: Lag time constant of the first lead-lag (s), validation range: `(0, nothing)`
- `T_lg1::Float64`: Lead time constant of the second lead-lag (s), not used if `T_lg2` is zero, validation range: `(0, nothing)`
- `T_lg2::Float64`: Lag time constant of the second lead-lag (s), validation range: `(0, nothing)`
- `K_d::Float64`: Droop gain (pu power for each pu of frequency). Zero selects the PI control, validation range: `(0, nothing)`
- `db_p::Float64`: Dead band of the droop, on each side (pu frequency), validation range: `(0, nothing)`. A linear model does not see a droop with a dead band
- `K_pf::Float64`: Proportional gain of the PI control (pu), validation range: `(0, nothing)`
- `K_if::Float64`: Integral gain of the PI control (pu/s), validation range: `(0, nothing)`
- `K_wd::Float64`: Anti-windup gain of the PI control (1/s), validation range: `(0, nothing)`. The paper gives no value
- `P_lim::MinMax`: Limits `(P_min, P_max)` of each branch and of the reference (pu). They must contain zero. The paper gives no values
- `dP_lim::MinMax`: Ramp limits `(dP_min, dP_max)` of the reference (pu/s), without effect on the damping branch. They must contain zero. `(-99, 99)` means no limit
- `P_ref::Float64`: (default: `1.0`) Active power reference (pu), set by the initialization
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    P_rl: reference after the ramp limit, only with a limit in `dP_lim`,
    Δf_m: measured frequency deviation, only with `FL_P` > 0,
    x_w, x_l, x_lg: washout and lead-lags, only with `FL_P` = 1 or 3,
    x_i: integrator of the PI control, only with `FL_P` = 2 or 3 and `K_d` = 0
- `n_states::Int`: 0 to 6 states
"""
mutable struct ActiveOuterBESSController <: PSY.ActivePowerControl
    FL_P::Int
    T_rf::Float64
    K_osc::Float64
    K_w::Float64
    T_w::Float64
    T_l1::Float64
    T_l2::Float64
    T_lg1::Float64
    T_lg2::Float64
    K_d::Float64
    db_p::Float64
    K_pf::Float64
    K_if::Float64
    K_wd::Float64
    P_lim::PSY.MinMax
    dP_lim::PSY.MinMax
    P_ref::Float64
    ext::Dict{String, Any}
    states::Vector{Symbol}
    n_states::Int
end

function ActiveOuterBESSController(;
    FL_P,
    T_rf,
    K_osc,
    K_w,
    T_w,
    T_l1,
    T_l2,
    T_lg1,
    T_lg2,
    K_d,
    db_p,
    K_pf,
    K_if,
    K_wd,
    P_lim,
    dP_lim,
    P_ref = 1.0,
    ext = Dict{String, Any}(),
    states = get_activeBESS_states(FL_P, K_d, dP_lim)[1],
    n_states = get_activeBESS_states(FL_P, K_d, dP_lim)[2],
)
    return ActiveOuterBESSController(
        FL_P,
        T_rf,
        K_osc,
        K_w,
        T_w,
        T_l1,
        T_l2,
        T_lg1,
        T_lg2,
        K_d,
        db_p,
        K_pf,
        K_if,
        K_wd,
        P_lim,
        dP_lim,
        P_ref,
        ext,
        states,
        n_states,
    )
end

"""
    mutable struct ReactiveOuterBESSController <: PSY.ReactivePowerControl

Reactive power control of a battery plant: constant reactive power, constant power factor, or
voltage regulation. Equations: Figure 4 of the paper of [`ActiveOuterBESSController`](@ref).

  - With `FL_Q` = 1 it follows the text of the paper. The figure would give a constant reactive power.
    The ratio `Q/P` is constant, so `Q` changes its sign when the battery goes from discharging to
    charging. A start with less than 0.01 pu of active power, at the bus or behind the filter, fails.
  - The voltage and the power are those behind the grid side of the filter, `rg + j lg`, as in the
    WECC controls of PowerSimulationsDynamics.jl. The paper controls the voltage of the PCC bus. With
    `lg = rg = 0` this point is the bus.
  - The voltage control has no anti-windup, as in the figure.

# Arguments
- `FL_Q::Int`: 0: constant reactive power, 1: constant power factor, 2: voltage regulation, validation range: `(0, 2)`
- `T_p::Float64`: Time constant of the active power measurement (s), validation range: `(0, nothing)`
- `T_rv::Float64`: Time constant of the voltage measurement (s), validation range: `(0, nothing)`
- `db_q::Float64`: Dead band of the voltage error, on each side (pu), validation range: `(0, nothing)`
- `Kp_vr::Float64`: Proportional gain of the voltage control (pu), validation range: `(0, nothing)`
- `Ki_vr::Float64`: Integral gain of the voltage control (pu/s), validation range: `(0, nothing)`
- `Q_lim::MinMax`: Limits `(Q_min, Q_max)` of the reference (pu). The paper gives no values
- `QP_ratio::Float64`: (default: `0.0`) Reactive power for each pu of active power with `FL_Q` = 1, set by the initialization
- `Q_ref::Float64`: (default: `1.0`) Reactive power reference (pu), set by the initialization
- `V_ref::Float64`: (default: `1.0`) Voltage reference (pu), set by the initialization, validation range: `(0, nothing)`
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    V_m: measured voltage,
    P_m: measured active power, only with `FL_Q` = 1,
    x_vr: integrator of the voltage control, only with `FL_Q` = 2
- `n_states::Int`: 1 state with `FL_Q` = 0, 2 states with 1 or 2
"""
mutable struct ReactiveOuterBESSController <: PSY.ReactivePowerControl
    FL_Q::Int
    T_p::Float64
    T_rv::Float64
    db_q::Float64
    Kp_vr::Float64
    Ki_vr::Float64
    Q_lim::PSY.MinMax
    QP_ratio::Float64
    Q_ref::Float64
    V_ref::Float64
    ext::Dict{String, Any}
    states::Vector{Symbol}
    n_states::Int
end

function ReactiveOuterBESSController(;
    FL_Q,
    T_p,
    T_rv,
    db_q,
    Kp_vr,
    Ki_vr,
    Q_lim,
    QP_ratio = 0.0,
    Q_ref = 1.0,
    V_ref = 1.0,
    ext = Dict{String, Any}(),
    states = get_reactiveBESS_states(FL_Q)[1],
    n_states = get_reactiveBESS_states(FL_Q)[2],
)
    return ReactiveOuterBESSController(
        FL_Q,
        T_p,
        T_rv,
        db_q,
        Kp_vr,
        Ki_vr,
        Q_lim,
        QP_ratio,
        Q_ref,
        V_ref,
        ext,
        states,
        n_states,
    )
end

# Getters of names that PowerSystems already has
PSY.get_K_d(value::ActiveOuterBESSController) = value.K_d
PSY.get_P_lim(value::ActiveOuterBESSController) = value.P_lim
PSY.get_dP_lim(value::ActiveOuterBESSController) = value.dP_lim
PSY.get_P_ref(value::ActiveOuterBESSController) = value.P_ref
PSY.get_ext(value::ActiveOuterBESSController) = value.ext
PSY.get_states(value::ActiveOuterBESSController) = value.states
PSY.get_n_states(value::ActiveOuterBESSController) = value.n_states
PSY.set_P_ref!(value::ActiveOuterBESSController, val) = value.P_ref = val
PSY.get_T_p(value::ReactiveOuterBESSController) = value.T_p
PSY.get_T_rv(value::ReactiveOuterBESSController) = value.T_rv
PSY.get_Q_lim(value::ReactiveOuterBESSController) = value.Q_lim
PSY.get_Q_ref(value::ReactiveOuterBESSController) = value.Q_ref
PSY.get_V_ref(value::ReactiveOuterBESSController) = value.V_ref
PSY.get_ext(value::ReactiveOuterBESSController) = value.ext
PSY.get_states(value::ReactiveOuterBESSController) = value.states
PSY.get_n_states(value::ReactiveOuterBESSController) = value.n_states
PSY.set_Q_ref!(value::ReactiveOuterBESSController, val) = value.Q_ref = val
PSY.set_V_ref!(value::ReactiveOuterBESSController, val) = value.V_ref = val

# Getters of new names
get_FL_P(value::ActiveOuterBESSController) = value.FL_P
get_T_rf(value::ActiveOuterBESSController) = value.T_rf
get_K_osc(value::ActiveOuterBESSController) = value.K_osc
get_K_w(value::ActiveOuterBESSController) = value.K_w
get_T_w(value::ActiveOuterBESSController) = value.T_w
get_T_l1(value::ActiveOuterBESSController) = value.T_l1
get_T_l2(value::ActiveOuterBESSController) = value.T_l2
get_T_lg1(value::ActiveOuterBESSController) = value.T_lg1
get_T_lg2(value::ActiveOuterBESSController) = value.T_lg2
get_db_p(value::ActiveOuterBESSController) = value.db_p
get_K_pf(value::ActiveOuterBESSController) = value.K_pf
get_K_if(value::ActiveOuterBESSController) = value.K_if
get_K_wd(value::ActiveOuterBESSController) = value.K_wd
get_FL_Q(value::ReactiveOuterBESSController) = value.FL_Q
get_db_q(value::ReactiveOuterBESSController) = value.db_q
get_Kp_vr(value::ReactiveOuterBESSController) = value.Kp_vr
get_Ki_vr(value::ReactiveOuterBESSController) = value.Ki_vr
PSY.get_QP_ratio(value::ReactiveOuterBESSController) = value.QP_ratio
PSY.set_QP_ratio!(value::ReactiveOuterBESSController, val) = value.QP_ratio = val

const BESSOuterControl =
    OuterControl{ActiveOuterBESSController, ReactiveOuterBESSController}
const BESSInverter = PSY.DynamicInverter{
    <:PSY.Converter,
    ActiveOuterBESSController,
    ReactiveOuterBESSController,
}

######################################### Validity #########################################

function _check_bess_inner_control(inner::PSY.RECurrentControlB, name)
    PSY.get_Q_Flag(inner) || return
    throw(
        IS.ConflictingInputsError(
            "Device $name: the battery plant control needs Q_Flag = false in its RECurrentControlB. With Q_Flag = true, the current control follows a voltage reference that this plant control does not give.",
        ),
    )
end
_check_bess_inner_control(inner::PSY.InnerControl, name) = throw(
    IS.ConflictingInputsError(
        "Device $name: the battery plant control needs a RECurrentControlB. A $(nameof(typeof(inner))) takes other signals.",
    ),
)

_check_bess_frequency(::PSY.ReferenceFrameRotation, FL_P, name) = nothing
function _check_bess_frequency(::PSY.FixedFrequency, FL_P, name)
    iszero(FL_P) && return
    throw(
        IS.ConflictingInputsError(
            "Device $name: the battery plant control with FL_P = $FL_P acts on the frequency that the inverter measures, and a FixedFrequency does not measure it. Use a PLL, such as KauraPLL or ReducedOrderPLL.",
        ),
    )
end

function PSID._check_inverter_data(
    outer_control::BESSOuterControl,
    device::PSY.DynamicInverter,
)
    name = PSY.get_name(device)
    active = PSID.get_active_power_control(outer_control)
    _check_bess_inner_control(PSY.get_inner_control(device), name)
    _check_bess_frequency(PSY.get_reference_frame_rotation(device), get_FL_P(active), name)
    # `P_lim` also limits the changes of the power, and `dP_lim` must let the reference rest.
    for (limits, (low, high)) in
        (("P_lim", PSY.get_P_lim(active)), ("dP_lim", PSY.get_dP_lim(active)))
        low <= 0.0 <= high || throw(
            IS.ConflictingInputsError(
                "Device $name: the limits $limits = ($low, $high) of the battery plant control must contain zero.",
            ),
        )
    end
    return
end

######################################## Equations #########################################

const _Damping = Union{Val{1}, Val{3}}
const _Regulation = Union{Val{2}, Val{3}}

# Damping branch of Figure 3, with the states x_w, x_l and x_lg
_damping_power!(output_ode, states, Δf, active, ::Val) = zero(Δf)
function _damping_power!(output_ode, states, Δf, active, ::_Damping)
    T_w = get_T_w(active)
    K = get_K_osc(active) * get_K_w(active) * T_w
    y_w, output_ode[1] = PSID.high_pass_mass_matrix(Δf, states[1], K, T_w)
    y_l, output_ode[2] = PSID.lead_lag_mass_matrix(
        y_w,
        states[2],
        1.0,
        get_T_l1(active),
        get_T_l2(active),
    )
    y_lg, output_ode[3] = PSID.lead_lag_mass_matrix(
        y_l,
        states[3],
        1.0,
        get_T_lg1(active),
        get_T_lg2(active),
    )
    return PSID._clamp(y_lg, PSY.get_P_lim(active)...)
end

# Frequency regulation of Figure 3. The PI control has the state x_i, the last one.
_regulation_power!(output_ode, states, Δf, active, ::Val) = zero(Δf)
function _regulation_power!(output_ode, states, Δf, active, ::_Regulation)
    P_min, P_max = PSY.get_P_lim(active)
    K_d = PSY.get_K_d(active)
    if !iszero(K_d)
        db = get_db_p(active)
        return PSID._clamp(K_d * PSID.deadband_function(-Δf, -db, db), P_min, P_max)
    end
    y = -get_K_pf(active) * Δf + states[end]
    ΔP = PSID._clamp(y, P_min, P_max)
    output_ode[end] = -get_K_if(active) * Δf + get_K_wd(active) * (ΔP - y)
    return ΔP
end

# Measured frequency deviation. Without a use for it, there is no state.
_frequency_deviation!(output_ode, states, deviation, active, ::Val{0}) = zero(deviation)
function _frequency_deviation!(output_ode, states, deviation, active, ::Val)
    output_ode[1] = deviation - states[1]
    return states[1]
end

# Figure 3: reference of the active power
function _bess_active_power!(output_ode, states, active, deviation, P_ref)
    mode = Val(get_FL_P(active))
    dP_lim = PSY.get_dP_lim(active)
    n = _has_ramp_limit(dP_lim) ? 1 : 0
    frequency_range = (n + 1):length(states)
    dx, x = view(output_ode, frequency_range), view(states, frequency_range)
    Δf = _frequency_deviation!(dx, x, deviation, active, mode)
    damping_range = 2:length(x)
    P_pod =
        _damping_power!(view(dx, damping_range), view(x, damping_range), Δf, active, mode)
    P = P_ref + _regulation_power!(dx, x, Δf, active, mode)
    if n == 1
        output_ode[1] = _rate_limit(P, states[1], dP_lim...)
        P = states[1]
    end
    return PSID._clamp(P - P_pod, PSY.get_P_lim(active)...)
end

# Figure 4 before its limits. The second state depends on the mode.
_bess_reactive_power!(output_ode, states, reactive, P, V_ref, Q_ref, ::Val{0}) = Q_ref

function _bess_reactive_power!(output_ode, states, reactive, P, V_ref, Q_ref, ::Val{1})
    output_ode[2] = P - states[2]
    return get_QP_ratio(reactive) * states[2]
end

function _bess_reactive_power!(output_ode, states, reactive, P, V_ref, Q_ref, ::Val{2})
    db = get_db_q(reactive)
    error = PSID.deadband_function(V_ref - states[1], -db, db)
    Q, output_ode[2] =
        PSID.pi_block(error, states[2], get_Kp_vr(reactive), get_Ki_vr(reactive))
    return Q_ref + Q
end

function PSID.mass_matrix_outer_entries!(
    mass_matrix,
    outer_control::BESSOuterControl,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    active = PSID.get_active_power_control(outer_control)
    reactive = PSID.get_reactive_power_control(outer_control)
    for (state, T) in (
        (:Δf_m, get_T_rf(active)),
        (:x_w, get_T_w(active)),
        (:x_l, get_T_l2(active)),
        (:x_lg, get_T_lg2(active)),
        (:V_m, PSY.get_T_rv(reactive)),
        (:P_m, PSY.get_T_p(reactive)),
    )
        haskey(global_index, state) || continue
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

function PSID.mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:BESSInverter},
    h,
    t,
)
    outer_control = PSID.get_outer_control(dynamic_device)
    active = PSID.get_active_power_control(outer_control)
    reactive = PSID.get_reactive_power_control(outer_control)
    local_ix = PSID.get_local_state_ix(dynamic_device, BESSOuterControl)
    n_active = PSY.get_n_states(active)
    active_ix = view(local_ix, 1:n_active)
    reactive_ix = view(local_ix, (n_active + 1):length(local_ix))

    # The frequency estimator runs before the outer control.
    P_ref = _bess_active_power!(
        view(output_ode, active_ix),
        view(device_states, active_ix),
        active,
        inner_vars[PSID.ω_freq_estimator_var] - PSID.get_ω_ref(dynamic_device),
        PSID.get_P_ref(dynamic_device),
    )

    P, _, V = _converter_power(inner_vars)
    reactive_ode = view(output_ode, reactive_ix)
    reactive_states = view(device_states, reactive_ix)
    reactive_ode[1] = V - reactive_states[1]
    Q_ref = _bess_reactive_power!(
        reactive_ode,
        reactive_states,
        reactive,
        P,
        PSID.get_V_ref(dynamic_device),
        PSID.get_Q_ref(dynamic_device),
        Val(get_FL_Q(reactive)),
    )

    # Equation (15) of the paper, with the sign of the reactive current of RECurrentControlB
    V_m = max(reactive_states[1], PSID.VOLTAGE_DIVISION_LOWER_BOUND)
    inner_vars[PSID.Id_oc_var] = P_ref / V_m
    inner_vars[PSID.Iq_oc_var] = PSID._clamp(Q_ref, PSY.get_Q_lim(reactive)...) / V_m
    return
end

###################################### Initialization ######################################

# Smallest active power (pu) with a power factor to hold, at the bus and behind the filter. An idle
# battery has only the loss of its filter behind it, and that loss has no limit of its own.
const MIN_POWER_FACTOR_POWER = 0.01

function PSID.initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:BESSInverter},
    inner_vars::AbstractVector,
)
    P0, Q0, V0 = _converter_power(inner_vars)
    outer_control = PSID.get_outer_control(dynamic_device)
    active = PSID.get_active_power_control(outer_control)
    reactive = PSID.get_reactive_power_control(outer_control)
    PSID.check_start_limits(dynamic_device, "active power", P0, PSY.get_P_lim(active))
    PSID.check_start_limits(dynamic_device, "reactive power", Q0, PSY.get_Q_lim(reactive))
    if get_FL_Q(reactive) == 1
        P_bus =
            inner_vars[PSID.Vr_inv_var] * inner_vars[PSID.Ir_filter_var] +
            inner_vars[PSID.Vi_inv_var] * inner_vars[PSID.Ii_filter_var]
        min(abs(P_bus), abs(P0)) < MIN_POWER_FACTOR_POWER && error(
            "$(PSY.get_name(dynamic_device)) starts with an active power of $P_bus pu at the bus and $P0 pu behind the filter, below $MIN_POWER_FACTOR_POWER pu, so FL_Q = 1 has no power factor to hold. Use FL_Q = 0 or 2.",
        )
        set_QP_ratio!(reactive, Q0 / P0)
    end

    PSY.set_P_ref!(active, P0)
    PSID.set_P_ref(dynamic_device, P0)
    PSY.set_Q_ref!(reactive, Q0)
    PSID.set_Q_ref(dynamic_device, Q0)
    PSY.set_V_ref!(reactive, V0)
    PSID.set_V_ref(dynamic_device, V0)
    PSY.set_Q_ref!(PSY.get_converter(dynamic_device), Q0)

    start = Dict(:P_rl => P0, :P_m => P0, :V_m => V0)
    names = [PSY.get_states(active); PSY.get_states(reactive)]
    local_ix = PSID.get_local_state_ix(dynamic_device, BESSOuterControl)
    device_states[local_ix] .= get.(Ref(start), names, 0.0)
    inner_vars[PSID.P_ES_var] = P0
    inner_vars[PSID.Id_oc_var] = P0 / V0
    inner_vars[PSID.Iq_oc_var] = Q0 / V0
    return
end

####################################### Linear model #######################################

PSID._dead_bands(reactive::ReactiveOuterBESSController) =
    get_FL_Q(reactive) == 2 ? (V_ref = (-get_db_q(reactive), get_db_q(reactive)),) : (;)

################################## Frequency of the buses ##################################

# The current of the battery follows the voltage.
PSID._internal_impedance(::ActiveOuterBESSController, ::Any, ::Any) = nothing
