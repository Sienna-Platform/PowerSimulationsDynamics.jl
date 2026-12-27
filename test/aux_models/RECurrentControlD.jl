# Draft of the PowerSystems structs of REEC_D and their PSID methods.
# When PowerSystems has the structs, the methods move to src/ and this file is deleted.

# It uses the constants IS, PSY and PSID of runtests.jl.

using PowerSimulationsDynamics: DynamicWrapper, OuterControl, ACCEPTED_REAL_TYPES

include(joinpath(@__DIR__, "control_blocks.jl"))

const TablePoint = @NamedTuple{x::Float64, y::Float64}

######################################### Struct ###########################################

function get_activeRETypeAD_states(dP_lim, Plant_Flag, Freq_Flag)
    states = Plant_Flag && Freq_Flag ? [:p_flt, :ξ_P, :p_ext] : Symbol[]
    push!(states, :P_ord)
    _has_ramp_limit(dP_lim) && push!(states, :P_rl)
    return states
end

# A power factor replaces the output of the plant control.
function get_reactiveRETypeAD_states(PF_Flag, V_Flag, Plant_Flag, Ref_Flag)
    states = Symbol[]
    Plant_Flag && !PF_Flag && append!(states, [Ref_Flag ? :V_cflt : :q_flt, :ξq_oc, :q_LL])
    V_Flag && push!(states, :ξ_Q)
    PF_Flag && push!(states, :P_filt)
    return states
end

get_RECurrentControlD_states(Q_Flag) =
    Q_Flag ? [:Vt_filt, :V_cmp, :ξ_icv] : [:Vt_filt, :I_icv]

"""
    mutable struct ActiveRenewableControllerAD <: PSY.ActivePowerControl

Active power part of the WECC electrical control REEC_D, the ramp of the reference and the power
order, with the plant control REPC_A before it. It works with a `ReactiveRenewableControllerAD` and a
[`RECurrentControlD`](@ref), which has the sources and the choices of the model.

# Arguments
- `P_Flag::Bool`: `true`: multiply the active power by the turbine speed, not supported
- `dP_lim::MinMax`: Rate limits of the active power reference (pu/s). `(-99, 99)` means no limit
- `P_lim_inner::MinMax`: Limits of the power order (pu). A battery has a negative minimum
- `T_pord::Float64`: Time constant of the power order (s)
- `Plant_Flag::Bool`: (default: `true`) `true`: use the plant control REPC_A; `false`: the reference
    goes straight to the electrical control. Both outer controls need the same value
- `bus_control::Int`, `from_branch_control::Int`, `to_branch_control::Int`, `branch_id_control::String`:
    (default: `0`, `0`, `0`, `"0"`) Bus and branch that the plant control measures. The simulation uses the terminal
- `Freq_Flag::Bool`: (default: `false`) `true`: the plant control sets the active power; `false`: only `P_ref` does
- `K_pg::Float64`, `K_ig::Float64`: (default: `0.0`) Gains of the active power control (pu, pu/s)
- `T_p::Float64`: (default: `0.02`) Time constant of the measured active power (s)
- `fdbd_pnts::Tuple{Float64, Float64}`: (default: `(0.0, 0.0)`) Dead band of the frequency error (pu)
- `fe_lim::MinMax`: (default: `(-99, 99)`) Limits of the power error (pu)
- `P_lim::MinMax`: (default: `(-99, 99)`) Limits of the output of the plant control (pu)
- `T_g::Float64`: (default: `0.1`) Time constant of the output (s)
- `D_dn::Float64`, `D_up::Float64`: (default: `0.0`) Droop above and below the nominal frequency (pu)
- `P_ref::Float64`: (default: `1.0`) Reference of the active power (pu), set by the initialization
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    p_flt, ξ_P, p_ext: measured power, integrator and output of the plant control, only with
    `Plant_Flag = Freq_Flag = true`,
    P_ord: power order,
    P_rl: active power reference after its rate limit, only with a limit in `dP_lim`
- `n_states::Int`: 1 to 5 states
"""
Base.@kwdef mutable struct ActiveRenewableControllerAD <: PSY.ActivePowerControl
    P_Flag::Bool
    dP_lim::PSY.MinMax
    P_lim_inner::PSY.MinMax
    T_pord::Float64
    Plant_Flag::Bool = true
    bus_control::Int = 0
    from_branch_control::Int = 0
    to_branch_control::Int = 0
    branch_id_control::String = "0"
    Freq_Flag::Bool = false
    K_pg::Float64 = 0.0
    K_ig::Float64 = 0.0
    T_p::Float64 = 0.02
    fdbd_pnts::Tuple{Float64, Float64} = (0.0, 0.0)
    fe_lim::PSY.MinMax = (min = -99.0, max = 99.0)
    P_lim::PSY.MinMax = (min = -99.0, max = 99.0)
    T_g::Float64 = 0.1
    D_dn::Float64 = 0.0
    D_up::Float64 = 0.0
    P_ref::Float64 = 1.0
    ext::Dict{String, Any} = Dict{String, Any}()
    states::Vector{Symbol} = get_activeRETypeAD_states(dP_lim, Plant_Flag, Freq_Flag)
    n_states::Int = length(states)
end

"""
    mutable struct ReactiveRenewableControllerAD <: PSY.ReactivePowerControl

Reactive power part of the WECC electrical control REEC_D, the reference of the reactive power or of
the voltage and the control of the reactive power, with the plant control REPC_A before it. The output
of the plant control is a voltage if the reference is one. It works with an `ActiveRenewableControllerAD`
and a [`RECurrentControlD`](@ref), which has the sources and the choices of the model.

# Arguments
- `PF_Flag::Bool`: `true`: constant power factor; `false`: the reference `Q_ref` or `V_ref`
- `V_Flag::Bool`: `true`: PI control of the reactive power; `false`: the reference is a voltage.
    It acts only with `Q_Flag = true` in the current control
- `T_p::Float64`: Time constant of the active power measurement (s)
- `Q_lim_inner::MinMax`: Limits `(qvmin, qvmax)` of the reactive power or voltage reference (pu)
- `V_lim::MinMax`: Limits of the voltage reference (pu)
- `V_ref1::Float64`: Bias of the voltage reference, only with `V_Flag = false` (pu)
- `K_qp::Float64`, `K_qi::Float64`: Gains of the reactive power control (pu, pu/s)
- `Plant_Flag::Bool`: (default: `true`) `true`: use the plant control REPC_A; `false`: the reference
    goes straight to the electrical control. Both outer controls need the same value
- `bus_control::Int`, `from_branch_control::Int`, `to_branch_control::Int`, `branch_id_control::String`:
    (default: `0`, `0`, `0`, `"0"`) Bus and branch that the plant control measures. The simulation uses the terminal
- `VC_Flag::Bool`: (default: `false`) `true`: line drop compensation; `false`: reactive droop
- `Ref_Flag::Bool`: (default: `false`) `true`: the plant control holds the voltage; `false`: the reactive power
- `T_fltr::Float64`: (default: `0.02`) Time constant of the measured voltage or reactive power (s)
- `K_p::Float64`, `K_i::Float64`: (default: `0.0`) Gains of the plant control (pu, pu/s)
- `T_ft::Float64`, `T_fv::Float64`: (default: `0.0`, `0.05`) Lead and lag of the output (s)
- `V_frz::Float64`: (default: `0.0`) Voltage that freezes the integrator (pu). The simulation ignores it, with a warning
- `R_c::Float64`, `X_c::Float64`: (default: `0.0`) Impedance of the line drop compensation (pu)
- `K_c::Float64`: (default: `0.0`) Gain of the reactive droop (pu)
- `e_lim::MinMax`: (default: `(-99, 99)`) Limits of the error (pu)
- `dbd_pnts::Tuple{Float64, Float64}`: (default: `(0.0, 0.0)`) Dead band of the error (pu)
- `Q_lim::MinMax`: (default: `(-99, 99)`) Limits of the output of the plant control (pu)
- `QP_ratio::Float64`: (default: `0.0`) Reactive power for each pu of active power with `PF_Flag = true`, set by the initialization
- `Q_ref::Float64`: (default: `1.0`) Reference of the reactive power (pu), set by the initialization
- `V_ref::Float64`: (default: `1.0`) Reference of the voltage (pu), set by the initialization
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    q_flt (or V_cflt with `Ref_Flag = true`), ξq_oc, q_LL: measured quantity, integrator and lag of
    the plant control, only with `Plant_Flag = true` and `PF_Flag = false`,
    ξ_Q: integrator of the reactive power control, only with `V_Flag = true`,
    P_filt: measured active power, only with `PF_Flag = true`
- `n_states::Int`: 0 to 4 states
"""
Base.@kwdef mutable struct ReactiveRenewableControllerAD <: PSY.ReactivePowerControl
    PF_Flag::Bool
    V_Flag::Bool
    T_p::Float64
    Q_lim_inner::PSY.MinMax
    V_lim::PSY.MinMax
    V_ref1::Float64
    K_qp::Float64
    K_qi::Float64
    Plant_Flag::Bool = true
    bus_control::Int = 0
    from_branch_control::Int = 0
    to_branch_control::Int = 0
    branch_id_control::String = "0"
    VC_Flag::Bool = false
    Ref_Flag::Bool = false
    T_fltr::Float64 = 0.02
    K_p::Float64 = 0.0
    K_i::Float64 = 0.0
    T_ft::Float64 = 0.0
    T_fv::Float64 = 0.05
    V_frz::Float64 = 0.0
    R_c::Float64 = 0.0
    X_c::Float64 = 0.0
    K_c::Float64 = 0.0
    e_lim::PSY.MinMax = (min = -99.0, max = 99.0)
    dbd_pnts::Tuple{Float64, Float64} = (0.0, 0.0)
    Q_lim::PSY.MinMax = (min = -99.0, max = 99.0)
    QP_ratio::Float64 = 0.0
    Q_ref::Float64 = 1.0
    V_ref::Float64 = 1.0
    ext::Dict{String, Any} = Dict{String, Any}()
    states::Vector{Symbol} =
        get_reactiveRETypeAD_states(PF_Flag, V_Flag, Plant_Flag, Ref_Flag)
    n_states::Int = length(states)
end

"""
    mutable struct RECurrentControlD <: PSY.InnerControl

Current control of the WECC electrical control REEC_D for wind, solar and battery units. With an
`ActiveRenewableControllerAD` and a `ReactiveRenewableControllerAD` it has the full record, and turns
a reference of active power and one of reactive power or voltage into the current commands.

Equations: section 3 and Figure 3 of P. Pourbeik, *RES Modeling Updates*, WECC memo, Rev27b,
February 2023, <https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf>.
The parts that it takes from REEC_A are from EPRI 3002027129, 2023, section 4.2.

  - The parts of the outer control read the voltage dip and the state of the voltage control, which
    stop their integrators and their lags.
  - It has no state of charge. EPRI left it out of REEC_D on purpose.
  - `P_Flag = true` needs the speed of a wind turbine, which an inverter does not have: an error.
  - The input `Paux` and the baseload flag are not here. For a baseload unit, set `P_lim`.
  - A run can change `P_ref`, and `Q_ref` or the `V_ref` of a voltage reference. The memo also asks
    for steps of `Vref0`, `Vref1` and `pfaref`: `V_ref0`, `V_ref1` and the power factor stay fixed here.
    With `PF_Flag = true` the control does not use `Q_ref`, so a change of it is an error.

Choices where the memo is open or other documents differ:

  - PI limits: the memo gives one form as an example and leaves it to each program. This is that
    form, with a time constant of 1 ms where an integrator comes to its limit.
    The reactive power integrator also rests while the limit of the current moves.
  - The rate limit of the reference has a time constant of 1 ms. The memo has none.
  - Tables: linear between the points and constant outside. An empty table is no limit.
  - `PF_Flag = true` with `Q_Flag = true` and `V_Flag = false` makes a voltage from a power factor.
    No document has a use for it: an error.
  - Voltage dip: it stops the integrators and the lags of `P_ord` and `I_icv`, also if a limit
    comes below them. The proportional gains still act, as in the text of the memo.
  - A new dip ends the holds of the last commands. The hold of `Iq_frz` goes on until its time ends,
    because its step can start the new dip, and the two could then switch without an end.
    A block wins over all. The memo gives no order for these cases.
  - `T_hld2` holds the active command and its limit, as the memo says. REEC_A holds only the limit.
    If the dip ends in a block, the command that it holds is zero, so the power stays at zero.
    With priority of the reactive current, that current can still grow in the hold, so the two
    commands can pass `I_max`. `REGC_C` limits its own current, and the REGCA converters do not.
  - A block takes the current of a `REGC_C` to zero at once, and its integrators go to zero, so
    the current comes back at the rate `Rrpwr`. Another converter only gets commands of zero.
  - The dip logic and the block need `T_rv > 0`. Without it, the current that they change steps the
    voltage that they measure.
  - A run from saved states can start in a dip. A hold or a delay that ran at that time is lost.

# Arguments
- `Q_Flag::Bool`: `true`: PI control of the voltage; `false`: reactive power divided by voltage
- `PQ_Flag::Bool`: Priority in the current limit. `true`: active current; `false`: reactive current
- `VC_Flag::Bool`: `true`: line drop compensation; `false`: reactive droop
- `Vdip_lim::MinMax`: Voltages `(Vdip, Vup)` that start the voltage dip logic (pu). `(-1, 2)` disables it
- `T_rv::Float64`: Time constant of the voltage measurement (s)
- `dbd_pnts::Tuple{Float64, Float64}`: Dead band `(dbd1, dbd2)` of the reactive injection (pu)
- `K_qv::Float64`: Gain of the reactive injection (pu)
- `Iqinj_lim::MinMax`: Limits `(Iql1, Iqh1)` of the reactive injection (pu)
- `V_ref0::Float64`: Voltage reference of the injection (pu). Zero means the voltage at the start.
    A run from saved states takes the voltage of these states, so give a value there
- `K_vp::Float64`, `K_vi::Float64`: Gains of the voltage control (pu, pu/s)
- `T_r1::Float64`: Time constant of the compensated voltage (s)
- `T_iq::Float64`: Time constant of the reactive current with `Q_Flag = false` (s)
- `I_max::Float64`: Current limit (pu)
- `Ke::Float64`: Lowest active current as a part of the highest one, 0 for a generator and up to 1 for a battery
- `R_c::Float64`, `X_c::Float64`: Impedance of the line drop compensation (pu)
- `K_c::Float64`: Gain of the reactive droop (pu)
- `VDL_q::Vector`, `VDL_p::Vector`: Limits of the reactive and active current by voltage, as points `(x = V, y = I)` (pu)
- `Iq_frz::Float64`: (default: `0.0`) Reactive current of the hold with a negative `T_hld` (pu)
- `T_hld::Float64`: (default: `0.0`) Time of the hold of the reactive current after a voltage dip (s). Positive: its last value; negative: `Iq_frz`; zero: no hold
- `T_hld2::Float64`: (default: `0.0`) Time of the hold of the active current and its limit after a voltage dip (s)
- `V_blk_lim::MinMax`: (default: `(-1, 2)`) Voltages `(vblkl, vblkh)` that block the converter (pu)
- `T_blk::Float64`: (default: `0.0`) Delay from the return of the voltage to the end of the block (s)
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    Vt_filt: measured voltage,
    V_cmp, ξ_icv: compensated voltage and integrator of the voltage control, only with `Q_Flag = true`,
    I_icv: reactive current, only with `Q_Flag = false`
- `n_states::Int`: 2 or 3 states
"""
Base.@kwdef mutable struct RECurrentControlD <: PSY.InnerControl
    Q_Flag::Bool
    PQ_Flag::Bool
    VC_Flag::Bool
    Vdip_lim::PSY.MinMax
    T_rv::Float64
    dbd_pnts::Tuple{Float64, Float64}
    K_qv::Float64
    Iqinj_lim::PSY.MinMax
    V_ref0::Float64
    K_vp::Float64
    K_vi::Float64
    T_r1::Float64
    T_iq::Float64
    I_max::Float64
    Ke::Float64
    R_c::Float64
    X_c::Float64
    K_c::Float64
    VDL_q::Vector{TablePoint}
    VDL_p::Vector{TablePoint}
    Iq_frz::Float64 = 0.0
    T_hld::Float64 = 0.0
    T_hld2::Float64 = 0.0
    V_blk_lim::PSY.MinMax = (min = -1.0, max = 2.0)
    T_blk::Float64 = 0.0
    ext::Dict{String, Any} = Dict{String, Any}()
    states::Vector{Symbol} = get_RECurrentControlD_states(Q_Flag)
    n_states::Int = length(states)
end

# Getters, of PowerSystems for the names that it already has
for type in
    (ActiveRenewableControllerAD, ReactiveRenewableControllerAD, RECurrentControlD),
    field in fieldnames(type)

    getter = Symbol(:get_, field)
    name = isdefined(PSY, getter) ? :(PSY.$getter) : getter
    @eval $name(value::$type) = value.$field
end
PSY.set_P_ref!(value::ActiveRenewableControllerAD, val) = value.P_ref = val
PSY.set_Q_ref!(value::ReactiveRenewableControllerAD, val) = value.Q_ref = val
PSY.set_V_ref!(value::ReactiveRenewableControllerAD, val) = value.V_ref = val

_command_limit(control::RECurrentControlD) = PSY.get_I_max(control)

const RECDOuterControl =
    OuterControl{ActiveRenewableControllerAD, ReactiveRenewableControllerAD}
const RECDInverter = PSY.DynamicInverter{
    <:PSY.Converter,
    ActiveRenewableControllerAD,
    ReactiveRenewableControllerAD,
    RECurrentControlD,
}

# Whether the output of the plant control acts. Its three states are then the first ones.
_uses_plant(control::ActiveRenewableControllerAD) =
    get_Plant_Flag(control) && PSY.get_Freq_Flag(control)
_uses_plant(control::ReactiveRenewableControllerAD) =
    get_Plant_Flag(control) && !PSY.get_PF_Flag(control)
_count_plant_states(control) = _uses_plant(control) ? 3 : 0

# The reference of the electrical control is a voltage.
_has_voltage_reference(control::ReactiveRenewableControllerAD, inner::RECurrentControlD) =
    PSY.get_Q_Flag(inner) && !PSY.get_V_Flag(control)

#################################### Voltage dip logic #####################################

"""
Sides of the voltage dip logic and of the block, with the ends of the timers and the held values.
A time is `Inf` if its timer does not run.
"""
Base.@kwdef struct VoltageLogic
    is_dip::Bool = false
    is_blocked::Bool = false
    holds_Iq::Bool = false
    holds_Ip::Bool = false
    block_end::Float64 = Inf
    Iq_end::Float64 = Inf
    Ip_end::Float64 = Inf
    # Held commands, and the states that a dip holds
    Iq_bl::Float64 = 0.0
    Ip_cmd::Float64 = 0.0
    Ip_max::Float64 = 0.0
    I_icv::Float64 = 0.0
    P_ord::Float64 = 0.0
end

_change(logic::VoltageLogic; changes...) = VoltageLogic(;
    (field => getfield(logic, field) for field in fieldnames(VoltageLogic))...,
    changes...,
)

# Only a run holds the logic. Without it, no part of it acts.
PSID._get_sides(wrapper::DynamicWrapper, ::RECurrentControlD) =
    get(PSID.get_ext(wrapper), "voltage_logic", nothing)::Union{Nothing, VoltageLogic}
PSID._hold_sides!(wrapper::DynamicWrapper, ::RECurrentControlD, logic) =
    PSID.get_ext(wrapper)["voltage_logic"] = logic
PSID._release_sides!(wrapper::DynamicWrapper, control::RECurrentControlD) =
    PSID._hold_sides!(wrapper, control, nothing)
PSID._get_idle_sides(::DynamicWrapper, ::RECurrentControlD) = VoltageLogic()

_voltage_logic(wrapper::DynamicWrapper) =
    something(PSID._get_sides(wrapper, PSY.get_inner_control(wrapper)), VoltageLogic())

_is_blocked(::RECurrentControlD, wrapper::DynamicWrapper) =
    _voltage_logic(wrapper).is_blocked

# The limits -1 and 2 of the memo disable a part.
_is_enabled(limits) = limits.min > 0.0 || limits.max < 2.0
PSID._has_sides(control::RECurrentControlD) =
    _is_enabled(PSY.get_Vdip_lim(control)) || _is_enabled(get_V_blk_lim(control))

function _find_voltage_sides(control::RECurrentControlD, V)
    dip, block = PSY.get_Vdip_lim(control), get_V_blk_lim(control)
    return (
        is_dip = _is_enabled(dip) && (V < dip.min || V > dip.max),
        is_out = _is_enabled(block) && (V <= block.min || V >= block.max),
    )
end

function PSID._get_margins(control::RECurrentControlD, (; V), _)
    dip, block = PSY.get_Vdip_lim(control), get_V_blk_lim(control)
    return (V - dip.min, V - dip.max, V - block.min, V - block.max)
end
# A voltage at a limit of the dip is no dip, and at a limit of the block it is outside.
PSID._get_flags(::RECurrentControlD, ::VoltageLogic) = (true, false, false, true)
PSID._get_end_times(::RECurrentControlD, logic::VoltageLogic) =
    (logic.block_end, logic.Iq_end, logic.Ip_end)

# Only a change of the logic needs the commands.
PSID._measure(wrapper::DynamicWrapper, ::RECurrentControlD, inputs, x) = (
    V = x[PSID.get_global_index(wrapper)[:Vt_filt]],
    get_commands = () -> _get_commands(wrapper, inputs, x),
)

_has_ended(time, t) = t >= time || PSID._is_due(time, t)

PSID._find_sides(control::RECurrentControlD, measured, ::Nothing, t) =
    PSID._find_sides(control, measured, VoltageLogic(), t)

function PSID._find_sides(
    control::RECurrentControlD,
    (; V, get_commands),
    logic::VoltageLogic,
    t,
)
    is_dip, is_out = _find_voltage_sides(control, V)
    if is_dip && !logic.is_dip
        (; I_icv, P_ord) = get_commands()
        # The hold of `Iq_frz` goes on.
        Iq_end = get_T_hld(control) < 0.0 ? logic.Iq_end : t
        logic = _change(logic; is_dip, Iq_end, Ip_end = t, I_icv, P_ord)
    elseif !is_dip && logic.is_dip
        (; Iq_bl, Ip_cmd, Ip_max) = get_commands()
        T_hld, T_hld2 = get_T_hld(control), get_T_hld2(control)
        logic = _change(
            logic;
            is_dip,
            holds_Iq = !iszero(T_hld),
            holds_Ip = !iszero(T_hld2),
            Iq_end = t + abs(T_hld),
            Ip_end = t + T_hld2,
            Iq_bl = T_hld > 0.0 ? Iq_bl : get_Iq_frz(control),
            Ip_cmd,
            Ip_max,
        )
    end
    if is_out
        logic = _change(logic; is_blocked = true, block_end = Inf)
    elseif logic.is_blocked && logic.block_end == Inf
        logic = _change(logic; block_end = t + get_T_blk(control))
    end
    _has_ended(logic.block_end, t) &&
        (logic = _change(logic; is_blocked = false, block_end = Inf))
    _has_ended(logic.Iq_end, t) && (logic = _change(logic; holds_Iq = false, Iq_end = Inf))
    _has_ended(logic.Ip_end, t) && (logic = _change(logic; holds_Ip = false, Ip_end = Inf))
    return logic
end

function _get_commands(wrapper::DynamicWrapper, inputs, x)
    inner_vars = PSID._evaluate_device(wrapper, inputs, x).inner_vars
    local_ix = PSID.get_local_state_ix(wrapper, RECurrentControlD)
    states = x[PSID.get_ix_range(wrapper)[local_ix]]
    commands = _electrical_control!(zero(states), states, inner_vars, wrapper)
    P_ord = x[PSID.get_global_index(wrapper)[:P_ord]]
    return (; commands..., I_icv = states[2], P_ord)
end

######################################### Validity #########################################

# The three parts of REEC_D work only together.
PSID._works_with(::ActiveRenewableControllerAD, ::ReactiveRenewableControllerAD) = true
PSID._works_with(::ActiveRenewableControllerAD, ::PSY.ReactivePowerControl) = false
PSID._works_with(::PSY.ActivePowerControl, ::ReactiveRenewableControllerAD) = false
PSID._gives_references(::ActiveRenewableControllerAD, ::RECurrentControlD) = true
PSID._gives_references(::ActiveRenewableControllerAD, ::PSY.InnerControl) = false
PSID._gives_references(::PSY.ActivePowerControl, ::RECurrentControlD) = false

function PSID._check_inverter_data(outer::RECDOuterControl, device::PSY.DynamicInverter)
    name = PSY.get_name(device)
    inner = PSY.get_inner_control(device)
    control = PSID.get_reactive_power_control(outer)
    _check_plant_control(PSID.get_active_power_control(outer), control, name)
    get_P_Flag(PSID.get_active_power_control(outer)) && throw(
        IS.ConflictingInputsError(
            "Device $name: P_Flag = true of its ActiveRenewableControllerAD needs the speed of a wind turbine, and an inverter does not have it. Use P_Flag = false.",
        ),
    )
    PSY.get_PF_Flag(control) &&
        _has_voltage_reference(control, inner) &&
        throw(
            IS.ConflictingInputsError(
                "Device $name: it has PF_Flag = true and Q_Flag = true with V_Flag = false, so a power factor would give a voltage reference. Use V_Flag = true or Q_Flag = false.",
            ),
        )
    PSY.get_V_Flag(control) &&
        !PSY.get_Q_Flag(inner) &&
        throw(
            IS.ConflictingInputsError(
                "Device $name: V_Flag = true of its ReactiveRenewableControllerAD has no effect with Q_Flag = false of its RECurrentControlD, and its integrator would drift: set V_Flag = false, which is the same model.",
            ),
        )
    return
end

function PSID._check_inverter_data(control::RECurrentControlD, device::PSY.DynamicInverter)
    name = PSY.get_name(device)
    0.0 <= PSY.get_Ke(control) <= 1.0 || throw(
        IS.ConflictingInputsError(
            "Device $name: Ke = $(PSY.get_Ke(control)) of its RECurrentControlD must be between 0 and 1.",
        ),
    )
    min(get_T_hld2(control), get_T_blk(control)) < 0.0 && throw(
        IS.ConflictingInputsError(
            "Device $name: T_hld2 and T_blk of its RECurrentControlD must not be negative.",
        ),
    )
    iszero(PSY.get_T_rv(control)) &&
        PSID._has_sides(control) &&
        throw(
            IS.ConflictingInputsError(
                "Device $name: its RECurrentControlD has T_rv = 0. The current that the voltage dip logic and the block change would then step the voltage that they measure. Use T_rv > 0.",
            ),
        )
    for table in (get_VDL_q(control), get_VDL_p(control))
        issorted(table; by = point -> point.x, lt = <=) || throw(
            IS.ConflictingInputsError(
                "Device $name: the voltages of a VDL table of its RECurrentControlD must increase from each point to the next one.",
            ),
        )
    end
    any(point -> point.y < 0.0, get_VDL_p(control)) && throw(
        IS.ConflictingInputsError(
            "Device $name: the table VDL_p of its RECurrentControlD has a current below zero. The limit of the active current must not be negative.",
        ),
    )
    return
end

######################################## Equations #########################################

# Value of a table of current limits at the voltage `V`
function _table_limit(table::Vector{TablePoint}, V)
    isempty(table) && return oftype(V, Inf)
    V <= first(table).x && return oftype(V, first(table).y)
    for k in 2:length(table)
        a, b = table[k - 1], table[k]
        V <= b.x && return a.y + (b.y - a.y) * (V - a.x) / (b.x - a.x)
    end
    return oftype(V, last(table).y)
end

# Commands of the two currents and their limits. The axis with priority is first, so there is no
# loop. `Iq` gives the reactive current before its limits, and gets these limits.
function _limit_commands(
    control::RECurrentControlD,
    logic::VoltageLogic,
    Vt_filt,
    Ip,
    Iq::F,
) where {F}
    I_max, Ke = PSY.get_I_max(control), PSY.get_Ke(control)
    Iq_max = PSID._clamp(_table_limit(get_VDL_q(control), Vt_filt), -Inf, I_max)
    Ip_max = PSID._clamp(_table_limit(get_VDL_p(control), Vt_filt), -Inf, I_max)
    if logic.holds_Ip
        Ip, Ip_max = oftype(Ip, logic.Ip_cmd), oftype(Ip_max, logic.Ip_max)
    end
    if logic.is_blocked
        Iq_max, Ip_max = zero(Iq_max), zero(Ip_max)
    end
    if PSY.get_PQ_Flag(control)
        Ip_cmd = PSID._clamp(Ip, -Ke * Ip_max, Ip_max)
        Iq_max = PSID._clamp(Iq_max, -Inf, _remaining_current(I_max, Ip_cmd))
        Iq_bl = Iq(-abs(Iq_max), Iq_max)
        Iq_cmd = PSID._clamp(Iq_bl, -abs(Iq_max), Iq_max)
    else
        Iq_bl = Iq(-abs(Iq_max), Iq_max)
        Iq_cmd = PSID._clamp(Iq_bl, -abs(Iq_max), Iq_max)
        logic.holds_Ip ||
            (Ip_max = PSID._clamp(Ip_max, -Inf, _remaining_current(I_max, Iq_cmd)))
        Ip_cmd = PSID._clamp(Ip, -Ke * Ip_max, Ip_max)
    end
    return (;
        Ip_cmd,
        Iq_cmd,
        Iq_bl,
        Ip_max,
        Ip_lim = (-Ke * Ip_max, Ip_max),
        Iq_lim = (-abs(Iq_max), Iq_max),
    )
end

# Voltage that the control holds, from the phasors at the terminal
function _local_voltage(control::RECurrentControlD, V, I)
    PSY.get_VC_Flag(control) &&
        return _magnitude(V - complex(PSY.get_R_c(control), PSY.get_X_c(control)) * I)
    return _magnitude(V) + PSY.get_K_c(control) * imag(V * conj(I))
end

# Bounds of the rate of the reactive power integrator. While the voltage integrator `x` is held at
# a limit, the other one does not push it further.
function _link_bounds(error, x, ki, x_min, x_max)
    iszero(ki) && return (oftype(x, -Inf), oftype(x, Inf))
    T = LIMIT_APPROACH_TIME
    low = ((x_min - x) / (T * ki) - error) / T
    high = ((x_max - x) / (T * ki) - error) / T
    return PSID._clamp(low, -Inf, 0.0), PSID._clamp(high, 0.0, Inf)
end

# Bounds that the voltage integrator gives to the rate of the integrator that makes `V_ref`. They
# need only states and the active current, so the outer control uses them in the same evaluation.
function _reference_rate_bounds(control::RECurrentControlD, logic, states, V_ref, Ip)
    Vt_filt, V_cmp, ξ_icv = states
    (; Iq_lim) = _limit_commands(control, logic, Vt_filt, Ip, (I_min, I_max) -> I_max)
    return _link_bounds(V_ref - V_cmp, ξ_icv, PSY.get_K_vi(control), Iq_lim...)
end

# In a voltage dip. A state without a time constant is an equation, so it needs its held value.
_frozen_rate(T, held, x) = iszero(T) ? held - x : zero(x)

# Voltage reference of the reactive power control, or `u` itself if it is a voltage. `u` is the
# reference after its limits.
function _voltage_reference!(ode, states, control, inner, inner_states, u, Q, Ip, logic)
    V_lim = PSY.get_V_lim(control)
    PSY.get_V_Flag(control) || return clamp(u + get_V_ref1(control), V_lim...)
    n = _count_plant_states(control) + 1
    V_ref, dξ_Q_dt = _limited_pi(
        u - Q,
        states[n],
        PSY.get_K_qp(control),
        PSY.get_K_qi(control),
        V_lim...,
    )
    bounds = _reference_rate_bounds(inner, logic, inner_states, V_ref, Ip)
    ode[n] = logic.is_dip ? zero(dξ_Q_dt) : PSID._clamp(dξ_Q_dt, bounds...)
    return V_ref
end

# Reference of the reactive power or of the voltage, before its limits
function _reactive_reference!(ode, states, control, inner, dynamic_device, inner_vars, S)
    if PSY.get_PF_Flag(control)
        P, P_filt = real(S), states[end]
        ode[end] = PSID.low_pass_mass_matrix(P, P_filt, 1.0, PSY.get_T_p(control))[2]
        return get_QP_ratio(control) * P_filt
    elseif _uses_plant(control)
        return PSID._mdl_ode_plant_reactive_control!(
            ode,
            states,
            imag(S),
            Val(PSY.get_Ref_Flag(control)),
            control,
            dynamic_device,
            inner_vars,
        )
    end
    _has_voltage_reference(control, inner) &&
        return oftype(real(S), PSID.get_V_ref(dynamic_device))
    return oftype(real(S), PSID.get_Q_ref(dynamic_device))
end

function _active_reference!(ode, states, control, P_ref)
    dP_lim = PSY.get_dP_lim(control)
    _has_ramp_limit(dP_lim) || return P_ref
    ode[end] = _rate_limit(P_ref, states[end], dP_lim...)
    return states[end]
end

# Reference of the electrical control
function _plant_active_reference!(ode, states, control, dynamic_device, P, ω_plant)
    _uses_plant(control) || return oftype(P, PSID.get_P_ref(dynamic_device))
    return PSID._mdl_ode_plant_active_control!(
        ode,
        states,
        P,
        ω_plant,
        control,
        dynamic_device,
    )
end

# Power order divided by the voltage
function _active_current!(ode, states, control, P_ref, Vt_filt, logic)
    n = _count_plant_states(control) + 1
    P_ord, T_pord = states[n], PSY.get_T_pord(control)
    P_ord_sat, dP_ord_dt = PSID.low_pass_nonwindup_mass_matrix(
        _active_reference!(ode, states, control, P_ref),
        P_ord,
        1.0,
        T_pord,
        PSY.get_P_lim_inner(control)...,
    )
    ode[n] = logic.is_dip ? _frozen_rate(T_pord, logic.P_ord, P_ord) : dP_ord_dt
    return P_ord_sat / max(Vt_filt, PSID.VOLTAGE_DIVISION_LOWER_BOUND)
end

function PSID.mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:RECDInverter},
    h,
    t,
)
    outer = PSID.get_outer_control(dynamic_device)
    active = PSID.get_active_power_control(outer)
    reactive = PSID.get_reactive_power_control(outer)
    inner = PSY.get_inner_control(dynamic_device)
    local_ix = PSID.get_local_state_ix(dynamic_device, RECDOuterControl)
    states, ode = view(device_states, local_ix), view(output_ode, local_ix)
    n = PSY.get_n_states(active)
    active_ix, reactive_ix = 1:n, (n + 1):length(local_ix)
    inner_states =
        view(device_states, PSID.get_local_state_ix(dynamic_device, RECurrentControlD))
    Vt_filt = inner_states[1]
    logic = _voltage_logic(dynamic_device)
    V, I = _terminal_phasors(inner_vars)
    S = V * conj(I)

    active_ode, active_states = view(ode, active_ix), view(states, active_ix)
    ω_plant = PSID._get_plant_frequency(dynamic_device, device_states, inner_vars, ω_sys)
    P_ref = _plant_active_reference!(
        active_ode,
        active_states,
        active,
        dynamic_device,
        real(S),
        ω_plant,
    )
    Ip = _active_current!(active_ode, active_states, active, P_ref, Vt_filt, logic)
    inner_vars[PSID.Id_oc_var] = Ip

    reactive_ode, reactive_states = view(ode, reactive_ix), view(states, reactive_ix)
    u = clamp(
        _reactive_reference!(
            reactive_ode,
            reactive_states,
            reactive,
            inner,
            dynamic_device,
            inner_vars,
            S,
        ),
        PSY.get_Q_lim_inner(reactive)...,
    )
    if PSY.get_Q_Flag(inner)
        inner_vars[PSID.V_oc_var] = _voltage_reference!(
            reactive_ode,
            reactive_states,
            reactive,
            inner,
            inner_states,
            u,
            imag(S),
            Ip,
            logic,
        )
    else
        inner_vars[PSID.Iq_oc_var] = u / max(Vt_filt, PSID.VOLTAGE_DIVISION_LOWER_BOUND)
    end
    return
end

# Reactive current before the injection
function _reactive_current!(ode, states, control, inner_vars, V_local, limits)
    if !PSY.get_Q_Flag(control)
        I_icv = states[2]
        Iq_oc = inner_vars[PSID.Iq_oc_var]
        ode[2] = PSID.low_pass_mass_matrix(Iq_oc, I_icv, 1.0, PSY.get_T_iq(control))[2]
        return I_icv
    end
    V_cmp, ξ_icv = states[2], states[3]
    ode[2] = PSID.low_pass_mass_matrix(V_local, V_cmp, 1.0, get_T_r1(control))[2]
    I_icv, ode[3] = _limited_pi(
        inner_vars[PSID.V_oc_var] - V_cmp,
        ξ_icv,
        PSY.get_K_vp(control),
        PSY.get_K_vi(control),
        limits...,
    )
    return I_icv
end

function _set_masses!(mass_matrix, global_index, masses...)
    for (state, T) in masses
        haskey(global_index, state) || continue
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

PSID.mass_matrix_outer_entries!(
    mass_matrix,
    outer::RECDOuterControl,
    global_index::Base.ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :P_ord => PSY.get_T_pord(PSID.get_active_power_control(outer)),
    :P_filt => PSY.get_T_p(PSID.get_reactive_power_control(outer)),
)

PSID.mass_matrix_inner_entries!(
    mass_matrix,
    control::RECurrentControlD,
    global_index::Base.ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :Vt_filt => PSY.get_T_rv(control),
    :V_cmp => get_T_r1(control),
    :I_icv => PSY.get_T_iq(control),
)

function _freeze!(ode, states, control::RECurrentControlD, logic::VoltageLogic)
    if PSY.get_Q_Flag(control)
        ode[3] = zero(states[3])
    else
        ode[2] = _frozen_rate(PSY.get_T_iq(control), logic.I_icv, states[2])
    end
    return
end

function PSID.mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:RECDInverter},
    h,
    t,
)
    control = PSY.get_inner_control(dynamic_device)
    local_ix = PSID.get_local_state_ix(dynamic_device, RECurrentControlD)
    commands = _electrical_control!(
        view(output_ode, local_ix),
        view(device_states, local_ix),
        inner_vars,
        dynamic_device,
    )
    inner_vars[PSID.Id_ic_var] = commands.Ip_cmd
    inner_vars[PSID.Iq_ic_var] = commands.Iq_cmd
    return
end

# Rates of the states, and the commands with their limits
function _electrical_control!(ode, states, inner_vars, dynamic_device)
    control = PSY.get_inner_control(dynamic_device)
    logic = _voltage_logic(dynamic_device)
    Vt_filt = states[1]
    V, I = _terminal_phasors(inner_vars)
    ode[1] =
        PSID.low_pass_mass_matrix(_magnitude(V), Vt_filt, 1.0, PSY.get_T_rv(control))[2]
    Iq_inj =
        PSID._get_reactive_injection(
            control,
            PSID._start_voltage(dynamic_device, control),
            Vt_filt,
        )
    V_local = _local_voltage(control, V, I)
    function Iq(limits...)
        iq = _reactive_current!(ode, states, control, inner_vars, V_local, limits) + Iq_inj
        return logic.holds_Iq ? oftype(iq, logic.Iq_bl) : iq
    end
    commands = _limit_commands(control, logic, Vt_filt, inner_vars[PSID.Id_oc_var], Iq)
    logic.is_dip && _freeze!(ode, states, control, logic)
    return commands
end

###################################### Initialization ######################################

function PSID._set_start_values!(
    device::DynamicWrapper,
    control::RECurrentControlD,
    inputs,
    x0,
)
    V = x0[PSID.get_global_index(device)[:Vt_filt]]
    iszero(PSY.get_V_ref0(control)) &&
        _find_voltage_sides(control, V).is_dip &&
        @warn "Device $(PSY.get_name(device)) starts in a voltage dip, at $(round(V; sigdigits = 4)) pu. V_ref0 = 0 of its RECurrentControlD takes this voltage as the reference. Set V_ref0 to the voltage before the dip."
    PSID._set_start_voltage!(device, control, V)
    return
end

# Reactive current before the injection at the start, which also sets the reference of the injection
function _start_reactive_current!(dynamic_device, Q0, V0)
    control = PSY.get_inner_control(dynamic_device)
    PSID._set_start_voltage!(dynamic_device, control, V0)
    V_ref0 = PSID._start_voltage(dynamic_device, control)
    return Q0 / V0 - PSID._get_reactive_injection(control, V_ref0, V0)
end

_check_start(dynamic_device, control, name, value, limits) = PSID.check_start_limits(
    dynamic_device,
    "$name of its $(nameof(typeof(control)))",
    value,
    limits,
)

# Set the states of `control` that `start` has
_set_states!(states, control, start) =
    states .= get.(Ref(start), PSY.get_states(control), 0.0)

# Smallest active power (pu) with a power factor to hold
const MIN_START_POWER = 0.01

function PSID.initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:RECDInverter},
    inner_vars::AbstractVector,
)
    outer = PSID.get_outer_control(dynamic_device)
    active = PSID.get_active_power_control(outer)
    reactive = PSID.get_reactive_power_control(outer)
    inner = PSY.get_inner_control(dynamic_device)
    V, I = _terminal_phasors(inner_vars)
    P0, Q0, V0 = _converter_power(inner_vars)
    PSY.set_Q_ref!(PSY.get_converter(dynamic_device), Q0)
    inner_vars[PSID.P_ES_var] = P0

    _check_start(dynamic_device, active, "power order", P0, PSY.get_P_lim_inner(active))
    I_icv = _start_reactive_current!(dynamic_device, Q0, V0)
    V_local = _local_voltage(inner, V, I)
    is_voltage = _has_voltage_reference(reactive, inner)
    u = if is_voltage
        V_local - get_V_ref1(reactive)
    else
        PSY.get_Q_Flag(inner) ? Q0 : V0 * I_icv
    end
    PSY.get_Q_Flag(inner) && _check_start(
        dynamic_device,
        reactive,
        "voltage control",
        V_local,
        PSY.get_V_lim(reactive),
    )
    _check_start(dynamic_device, reactive, "reference", u, PSY.get_Q_lim_inner(reactive))
    if PSY.get_PF_Flag(reactive)
        abs(P0) < MIN_START_POWER && error(
            "$(PSY.get_name(dynamic_device)) starts with an active power of $P0 pu, below $MIN_START_POWER pu, so PF_Flag = true of its ReactiveRenewableControllerAD has no power factor to hold. Use PF_Flag = false.",
        )
        reactive.QP_ratio = u / P0
    end
    Q_ref, V_ref = is_voltage ? (Q0, u) : (u, V0)
    _uses_plant(reactive) &&
        ((Q_ref, V_ref) = (Q0, PSID._compensated_voltage(reactive, inner_vars)))
    PSY.set_P_ref!(active, P0)
    PSID.set_P_ref(dynamic_device, P0)
    PSY.set_Q_ref!(reactive, Q_ref)
    PSID.set_Q_ref(dynamic_device, Q_ref)
    PSY.set_V_ref!(reactive, V_ref)
    PSID.set_V_ref(dynamic_device, V_ref)

    states = view(device_states, PSID.get_local_state_ix(dynamic_device, RECDOuterControl))
    _set_states!(
        states,
        outer,
        Dict(:P_ord => P0, :P_rl => P0, :ξ_Q => V_local, :P_filt => P0),
    )
    if _uses_plant(active)
        _check_start(dynamic_device, active, "plant control", P0, PSY.get_P_lim(active))
        PSID._set_plant_start!(states, P0, P0, PSY.get_K_ig(active))
    end
    if _uses_plant(reactive)
        _check_start(dynamic_device, reactive, "plant control", u, PSY.get_Q_lim(reactive))
        plant_states = view(states, (PSY.get_n_states(active) + 1):length(states))
        y = PSY.get_Ref_Flag(reactive) ? V_ref : Q0
        lead = PSY.get_T_ft(reactive) / PSY.get_T_fv(reactive)
        PSID._set_plant_start!(plant_states, y, u, PSY.get_K_i(reactive), lead)
    end
    return
end

function PSID.initialize_inner!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:RECDInverter},
    inner_vars::AbstractVector,
)
    control = PSY.get_inner_control(dynamic_device)
    V, I = _terminal_phasors(inner_vars)
    P0, Q0, V0 = _converter_power(inner_vars)
    check(name, value, limits) = _check_start(dynamic_device, control, name, value, limits)
    check("terminal voltage", V0, PSY.get_Vdip_lim(control))
    check("terminal voltage for a block", V0, get_V_blk_lim(control))

    I_icv = _start_reactive_current!(dynamic_device, Q0, V0)
    commands =
        _limit_commands(control, VoltageLogic(), V0, P0 / V0, (I_min, I_max) -> Q0 / V0)
    check("active current", P0 / V0, commands.Ip_lim)
    check("reactive current", Q0 / V0, commands.Iq_lim)
    check("reactive current without the injection", I_icv, commands.Iq_lim)

    _set_states!(
        view(device_states, PSID.get_local_state_ix(dynamic_device, RECurrentControlD)),
        control,
        Dict(
            :Vt_filt => V0,
            :V_cmp => _local_voltage(control, V, I),
            :ξ_icv => I_icv,
            :I_icv => I_icv,
        ),
    )
    inner_vars[PSID.Id_ic_var] = P0 / V0
    inner_vars[PSID.Iq_ic_var] = Q0 / V0
    return
end

######################################### Signals ##########################################

# The set point of the reactive power is the one of the last initialization.
PSID._start_Q_ref(control::ReactiveRenewableControllerAD, _, _, _, _) =
    PSY.get_Q_ref(control)

# Without a droop, the frequency has no effect.
PSID._measures_frequency(control::ActiveRenewableControllerAD) =
    _uses_plant(control) &&
    !(iszero(PSY.get_D_dn(control)) && iszero(PSY.get_D_up(control)))

PSID._dead_bands(control::ActiveRenewableControllerAD) =
    _uses_plant(control) ? (ω_ref = PSY.get_fdbd_pnts(control),) : (;)
function PSID._dead_bands(control::ReactiveRenewableControllerAD)
    _uses_plant(control) || return (;)
    return (V_ref = PSY.get_dbd_pnts(control), Q_ref = PSY.get_dbd_pnts(control))
end

################################## Frequency of the buses ##################################

# The current of the inverter follows the voltage.
PSID._internal_impedance(::ActiveRenewableControllerAD, ::Any, ::Any) = nothing
