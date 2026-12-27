# Draft of the PowerSystems struct REGC_C and its PSID methods.
# When PowerSystems has the struct, the methods move to src/ and this file is deleted.

# It uses the constants IS, PSY and PSID of runtests.jl.

using PowerSimulationsDynamics: DynamicWrapper, SimulationResults, ACCEPTED_REAL_TYPES

include(joinpath(@__DIR__, "control_blocks.jl"))

"""
    mutable struct REGC_C <: PSY.Converter

WECC generic converter of a grid-following inverter in a weak grid: a voltage source behind an
impedance, with a phase-locked loop and inner current loops.

Equations: Figure 2 of P. Pourbeik, *RES Modeling Updates*, WECC memo, Rev27b, February 2023,
<https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf>.

  - Status: "not approved" in that memo of February 2023, and not in the WECC Approved Dynamic Model
    Library of January 2024. The memo says that all the major programs have it.
  - The source impedance `re + j Xe` is the `RLFilter` of the inverter.
  - The model has its own phase-locked loop. The frequency estimator of the inverter is only for a
    plant control that needs a frequency, else use `FixedFrequency`.
  - It is for static lines. With dynamic lines it can be unstable, with a mode at 1.2 to 1.4 kHz in our
    cases: the current that sets the source voltage follows the network with a time constant of 1 ms,
    and this excites the resonance of the lines with their charging.

Choices where the memo is open or other documents differ:

  - Current limit at the network: the memo has no equations. They are from the page *Machine Model
    REGC_C* of PowerWorld, the only public source.
  - The current of the source impedance follows its limited value with a time constant of 1 ms, so
    it never exceeds `I_max`. As an algebraic limit, the equation can have no continuous solution in
    a recovery. With `PQ_Flag = false` and a deep fault it can have three solutions for less than
    1 ms after the clearing, and the time constant decides which one the run takes.
  - An `I_max` below the current limit of the electrical control gives a warning: the current loops
    can stay at their limit, and the active and reactive power can then swing slowly.
  - Below `V_frz` only the integrator `ξ_pll` stops, as at PowerWorld. The memo and EPRI (3002027129,
    2023) say "the PLL state".
  - The rate limits have a time constant of 1 ms. The memo has none, and PowerWorld uses four time steps.
  - The reactive current has the sign -1 in the source voltage, as at PowerWorld. The memo leaves it out.

# Arguments
- `T_fltr::Float64`: Time constant of the voltage measurement (s), validation range: `(0, nothing)`
- `Rrpwr::Float64`: Rate limit of the recovery of the active current or power (pu/s), 99 or more for no limit, validation range: `(0, nothing)`
- `Rate_Flag::Bool`: `true`: `Rrpwr` limits the active power; `false`: the active current
- `Iqr_lims::MinMax`: Rate limits of the reactive current `(Iqr_min, Iqr_max)` (pu/s). The upper one acts if the reactive power at the start is above zero, the lower one if it is below zero, and none at zero. `(-99, 99)` or wider means no limit
- `K_ip::Float64`: Proportional gain of the current loops (pu), validation range: `(0, nothing)`
- `K_ii::Float64`: Integral gain of the current loops (pu/s), validation range: `(0, nothing)`
- `I_max::Float64`: Current limit (pu), validation range: `(0, nothing)`
- `PQ_Flag::Bool`: Priority in the current limit at the network. `true`: active current; `false`: reactive current
- `T_e::Float64`: Time constant of the converter (s), validation range: `(0, nothing)`
- `K_ppll::Float64`: Proportional gain of the phase-locked loop (rad/s/pu), validation range: `(0, nothing)`
- `K_ipll::Float64`: Integral gain of the phase-locked loop (rad/s²/pu), validation range: `(0, nothing)`
- `w_lim::MinMax`: Limits of the speed deviation of the phase-locked loop `(w_min, w_max)` (rad/s)
- `V_frz::Float64`: Voltage below which the integrator of the phase-locked loop stops (pu), validation range: `(0, nothing)`
- `Q_ref::Float64`: (default: `1.0`) Reactive power at the start (pu), set by the initialization
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    Vmeas: measured voltage,
    ξ_Ip, ξ_Iq: integrators of the current loops,
    Ed, Eq: source voltage in the frame of the phase-locked loop,
    ξ_pll, δ_pll: integrator and angle of the phase-locked loop,
    Ip, Iq: active and reactive current after the limit at the network, in the frame of the phase-locked loop,
    Ip_rl: active current or power after its rate limit, only with a limit in `Rrpwr`,
    Iq_rl: reactive current after its rate limit, only with a limit in `Iqr_lims`
- `n_states::Int`: 9 to 11 states
"""
mutable struct REGC_C <: PSY.Converter
    T_fltr::Float64
    Rrpwr::Float64
    Rate_Flag::Bool
    Iqr_lims::PSY.MinMax
    K_ip::Float64
    K_ii::Float64
    I_max::Float64
    PQ_Flag::Bool
    T_e::Float64
    K_ppll::Float64
    K_ipll::Float64
    w_lim::PSY.MinMax
    V_frz::Float64
    Q_ref::Float64
    ext::Dict{String, Any}
    states::Vector{Symbol}
    n_states::Int
end

_has_active_ramp_limit(Rrpwr) = Rrpwr < NO_RAMP_LIMIT

function get_REGC_C_states(Rrpwr, Iqr_lims)
    states = [:Vmeas, :ξ_Ip, :ξ_Iq, :Ed, :Eq, :ξ_pll, :δ_pll, :Ip, :Iq]
    _has_active_ramp_limit(Rrpwr) && push!(states, :Ip_rl)
    _has_ramp_limit(Iqr_lims) && push!(states, :Iq_rl)
    return states, length(states)
end

function REGC_C(;
    T_fltr,
    Rrpwr,
    Rate_Flag,
    Iqr_lims,
    K_ip,
    K_ii,
    I_max,
    PQ_Flag,
    T_e,
    K_ppll,
    K_ipll,
    w_lim,
    V_frz,
    Q_ref = 1.0,
    ext = Dict{String, Any}(),
    states = get_REGC_C_states(Rrpwr, Iqr_lims)[1],
    n_states = get_REGC_C_states(Rrpwr, Iqr_lims)[2],
)
    return REGC_C(
        T_fltr,
        Rrpwr,
        Rate_Flag,
        Iqr_lims,
        K_ip,
        K_ii,
        I_max,
        PQ_Flag,
        T_e,
        K_ppll,
        K_ipll,
        w_lim,
        V_frz,
        Q_ref,
        ext,
        states,
        n_states,
    )
end

# Getters of names that PowerSystems already has
PSY.get_T_fltr(value::REGC_C) = value.T_fltr
PSY.get_Rrpwr(value::REGC_C) = value.Rrpwr
PSY.get_Iqr_lims(value::REGC_C) = value.Iqr_lims
PSY.get_I_max(value::REGC_C) = value.I_max
PSY.get_PQ_Flag(value::REGC_C) = value.PQ_Flag
PSY.get_V_frz(value::REGC_C) = value.V_frz
PSY.get_Q_ref(value::REGC_C) = value.Q_ref
PSY.get_ext(value::REGC_C) = value.ext
PSY.get_states(value::REGC_C) = value.states
PSY.get_n_states(value::REGC_C) = value.n_states
PSY.set_Q_ref!(value::REGC_C, val) = value.Q_ref = val

# Getters of new names
get_Rate_Flag(value::REGC_C) = value.Rate_Flag
get_K_ip(value::REGC_C) = value.K_ip
get_K_ii(value::REGC_C) = value.K_ii
get_T_e(value::REGC_C) = value.T_e
get_K_ppll(value::REGC_C) = value.K_ppll
get_K_ipll(value::REGC_C) = value.K_ipll
get_w_lim(value::REGC_C) = value.w_lim

const REGCInverter = PSY.DynamicInverter{
    REGC_C,
    <:PSY.ActivePowerControl,
    <:PSY.ReactivePowerControl,
    <:PSY.InnerControl,
    <:PSY.DCSource,
    <:PSY.ReferenceFrameRotation,
    PSY.RLFilter,
}

######################################### Validity #########################################

_source_impedance(filter::PSY.RLFilter) = complex(PSY.get_rf(filter), PSY.get_lf(filter))

_check_source_impedance(::PSY.Filter, name) = throw(
    IS.ConflictingInputsError(
        "Device $name: the converter REGC_C needs an RLFilter, which holds its source impedance.",
    ),
)
function _check_source_impedance(filter::PSY.RLFilter, name)
    iszero(_source_impedance(filter)) || return
    throw(
        IS.ConflictingInputsError(
            "Device $name: the converter REGC_C needs a source impedance above zero in its RLFilter.",
        ),
    )
end

# Current limit of an electrical control that has one
_command_limit(::PSY.InnerControl) = 0.0
_command_limit(control::PSY.RECurrentControlB) = PSY.get_I_max(control)

function PSID._check_inverter_data(converter::REGC_C, device::PSY.DynamicInverter)
    name = PSY.get_name(device)
    _check_source_impedance(PSY.get_filter(device), name)
    for (field, limits) in
        (("w_lim", get_w_lim(converter)), ("Iqr_lims", PSY.get_Iqr_lims(converter)))
        limits.min <= 0.0 <= limits.max || throw(
            IS.ConflictingInputsError(
                "Device $name: $field = $limits of its REGC_C must have a minimum of zero or less and a maximum of zero or more.",
            ),
        )
    end
    I_max, limit = PSY.get_I_max(converter), _command_limit(PSY.get_inner_control(device))
    I_max < limit &&
        @warn "Device $name: I_max = $I_max of its REGC_C is below I_max = $limit of its electrical control. The WECC memo asks for consistent values, and the current can swing slowly at the limit."
    return
end

######################################## Equations #########################################

# Limit of the current phasor `I` in the frame of the voltage `V`. The axis with priority is first.
function _limit_phasor(I, V, I_max::Float64, active_priority::Bool)
    abs2(I) <= I_max^2 && return I
    Vm = _magnitude(V)
    axis = iszero(Vm) ? one(V) : V / Vm
    I_dq = I * conj(axis)
    if active_priority
        I_d = clamp(real(I_dq), -I_max, I_max)
        rest = _remaining_current(I_max, I_d)
        return complex(I_d, PSID._clamp(imag(I_dq), -rest, rest)) * axis
    end
    I_q = clamp(imag(I_dq), -I_max, I_max)
    rest = _remaining_current(I_max, I_q)
    return complex(PSID._clamp(real(I_dq), -rest, rest), I_q) * axis
end

# Time constant (s) of the limit of the current at the network
const CURRENT_LIMIT_TIME = 1e-3

# Current out of the converter in the network frame. The phase-locked loop has the angle `δ`.
_network_current(Ip, Iq, δ) = complex(Ip, -Iq) * complex(cos(δ), sin(δ))

# References of the current loops after the rate limits
function _limited_active_reference!(output_ode, states, converter, Ip_cmd, Vmeas)
    Vm = if get_Rate_Flag(converter)
        max(Vmeas, PSID.VOLTAGE_DIVISION_LOWER_BOUND)
    else
        one(Vmeas)
    end
    Rrpwr = PSY.get_Rrpwr(converter)
    _has_active_ramp_limit(Rrpwr) || return Ip_cmd
    limits = PSID._active_rate_limits(states[10], Rrpwr)
    output_ode[10] = _rate_limit(Ip_cmd * Vm, states[10], limits...)
    return states[10] / Vm
end

function _limited_reactive_reference!(output_ode, states, converter, Iq_cmd)
    Iqr_lims = PSY.get_Iqr_lims(converter)
    _has_ramp_limit(Iqr_lims) || return Iq_cmd
    limits = PSID._reactive_rate_limits(PSY.get_Q_ref(converter), Iqr_lims...)
    output_ode[end] = _rate_limit(Iq_cmd, states[end], limits...)
    return states[end]
end

function PSID.mass_matrix_converter_entries!(
    mass_matrix,
    converter::REGC_C,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vmeas], global_index[:Vmeas]] = PSY.get_T_fltr(converter)
    mass_matrix[global_index[:Ed], global_index[:Ed]] = get_T_e(converter)
    mass_matrix[global_index[:Eq], global_index[:Eq]] = get_T_e(converter)
    return
end

function PSID._update_inner_vars!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGCInverter},
)
    Z = _source_impedance(PSY.get_filter(dynamic_device))
    local_ix = PSID.get_local_state_ix(dynamic_device, REGC_C)
    δ_pll, Ip, Iq = @view device_states[local_ix[7:9]]
    V = complex(inner_vars[PSID.Vr_inv_var], inner_vars[PSID.Vi_inv_var])
    I = _network_current(Ip, Iq, δ_pll)

    # Turn of the network frame. The phase-locked loop adds its speed in the converter equations.
    ω0 = 2 * π * PSID.get_system_base_frequency(dynamic_device)
    output_ode[local_ix[7]] = ω0 * (1.0 - ω_sys)

    # The filter gets the source voltage that gives this current.
    V_cnv = V + Z * I
    inner_vars[PSID.Vr_cnv_var], inner_vars[PSID.Vi_cnv_var] = real(V_cnv), imag(V_cnv)
    inner_vars[PSID.Vr_filter_var], inner_vars[PSID.Vi_filter_var] = real(V), imag(V)
    for (r, i) in (
        (PSID.Ir_cnv_var, PSID.Ii_cnv_var),
        (PSID.Ir_filter_var, PSID.Ii_filter_var),
        (PSID.Ir_inv_var, PSID.Ii_inv_var),
    )
        inner_vars[r], inner_vars[i] = real(I), imag(I)
    end
    return
end

function PSID.mdl_converter_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGCInverter},
    h,
    t,
)
    converter = PSY.get_converter(dynamic_device)
    Z = _source_impedance(PSY.get_filter(dynamic_device))
    local_ix = PSID.get_local_state_ix(dynamic_device, REGC_C)
    states = @view device_states[local_ix]
    ode = @view output_ode[local_ix]
    Vmeas, ξ_Ip, ξ_Iq, Ed, Eq, ξ_pll, δ_pll, Ip, Iq = @view states[1:9]

    # Voltage and current in the frame of the phase-locked loop. The current is Ip - j Iq.
    V_network = complex(inner_vars[PSID.Vr_filter_var], inner_vars[PSID.Vi_filter_var])
    V = V_network * complex(cos(δ_pll), -sin(δ_pll))
    ode[1] =
        PSID.low_pass_mass_matrix(_magnitude(V), Vmeas, 1.0, PSY.get_T_fltr(converter))[2]

    # Current loops
    Ip_cmd, Iq_cmd = inner_vars[PSID.Id_ic_var], inner_vars[PSID.Iq_ic_var]
    Ip_ref = _limited_active_reference!(ode, states, converter, Ip_cmd, Vmeas)
    Iq_ref = _limited_reactive_reference!(ode, states, converter, Iq_cmd)
    K_ip, K_ii, I_max = get_K_ip(converter), get_K_ii(converter), PSY.get_I_max(converter)
    Ip_loop, ode[2] = _limited_pi(Ip_ref - Ip, ξ_Ip, K_ip, K_ii, -I_max, I_max)
    Iq_loop, ode[3] = _limited_pi(Iq_ref - Iq, ξ_Iq, K_ip, K_ii, -I_max, I_max)

    # A blocked converter gives no current, and its integrators go to zero.
    is_blocked = _is_blocked(PSY.get_inner_control(dynamic_device), dynamic_device)
    if is_blocked
        ode[2] = -ξ_Ip / CURRENT_LIMIT_TIME
        ode[3] = -ξ_Iq / CURRENT_LIMIT_TIME
    end

    # Source voltage
    E = V + Z * complex(Ip_loop, -Iq_loop)
    ode[4] = real(E) - Ed
    ode[5] = imag(E) - Eq

    # Phase-locked loop
    ω_pll, dξ_pll_dt = _limited_pi(
        imag(V),
        ξ_pll,
        get_K_ppll(converter),
        get_K_ipll(converter),
        get_w_lim(converter)...,
    )
    ode[6] = Vmeas < PSY.get_V_frz(converter) ? zero(dξ_pll_dt) : dξ_pll_dt
    ode[7] += ω_pll

    # Limit of the current at the network
    I_source = (complex(Ed, Eq) - V) / Z
    I_limited = if is_blocked
        zero(I_source)
    else
        _limit_phasor(I_source, V, I_max, PSY.get_PQ_Flag(converter))
    end
    ode[8] = (real(I_limited) - Ip) / CURRENT_LIMIT_TIME
    ode[9] = (-imag(I_limited) - Iq) / CURRENT_LIMIT_TIME
    return
end

# The current is a state, so it does not set the voltage of a bus without other elements.
PSID._hides_voltage(::PSY.RLFilter, ::DynamicWrapper{<:REGCInverter}, mass_matrix) = true

###################################### Initialization ######################################

PSID._source_current(::REGC_C, V_cnv) = zero(V_cnv)

function PSID.initialize_converter!(
    device_states,
    ::PSY.StaticInjection,
    ::PSID.OperatingPoint,
    dynamic_device::DynamicWrapper{<:REGCInverter},
    inner_vars::AbstractVector,
)
    converter = PSY.get_converter(dynamic_device)
    Z = _source_impedance(PSY.get_filter(dynamic_device))
    V0 = complex(inner_vars[PSID.Vr_filter_var], inner_vars[PSID.Vi_filter_var])
    I0 = complex(inner_vars[PSID.Ir_cnv_var], inner_vars[PSID.Ii_cnv_var])
    Vm, δ = abs(V0), angle(V0)
    I = I0 * cis(-δ)
    E = Vm + Z * I
    PSID.check_start_limits(
        dynamic_device,
        "current of its REGC_C",
        abs(I),
        (0.0, PSY.get_I_max(converter)),
    )
    PSID.check_start_limits(
        dynamic_device,
        "terminal voltage of its REGC_C",
        Vm,
        (PSY.get_V_frz(converter), Inf),
    )

    start = Dict(
        :Vmeas => Vm,
        :ξ_Ip => real(I),
        :ξ_Iq => -imag(I),
        :Ed => real(E),
        :Eq => imag(E),
        :ξ_pll => 0.0,
        :δ_pll => δ,
        :Ip => real(I),
        :Iq => -imag(I),
        :Ip_rl => get_Rate_Flag(converter) ? real(I) * Vm : real(I),
        :Iq_rl => -imag(I),
    )
    local_ix = PSID.get_local_state_ix(dynamic_device, REGC_C)
    device_states[local_ix] .= getindex.(Ref(start), PSY.get_states(converter))
    inner_vars[PSID.Id_ic_var] = real(I)
    inner_vars[PSID.Iq_ic_var] = -imag(I)
    return
end

###################################### Output series #######################################

function PSID._output_current(
    filter::PSY.RLFilter,
    ::REGC_C,
    name::String,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    base_power_ratio::Float64,
    res::SimulationResults,
    ::PSY.DynamicInverter,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    series(state) = PSID.post_proc_state_series(res, (name, state), dt, unique_timestamps)
    ts, Ip = series(:Ip)
    I = base_power_ratio .* _network_current.(Ip, last(series(:Iq)), last(series(:δ_pll)))
    return ts, real.(I), imag.(I)
end
