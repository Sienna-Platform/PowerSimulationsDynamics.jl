# Outer controls of REPC_A and REEC_B with the flag that bypasses the plant control.
# When PowerSystems has `Plant_Flag` in its two structs, this file is deleted: the last section says
# what moves to src/.

# It uses the constants IS, PSY and PSID of runtests.jl.

using PowerSimulationsDynamics: DynamicWrapper, OuterControl

include(joinpath(@__DIR__, "control_blocks.jl"))

"""
    mutable struct ActivePlantFlagAB <: PSY.ActivePowerControl

`ActiveRenewableControllerAB` with a `Plant_Flag`. With `false`, `P_ref` goes straight to the electrical
control, and the states of the plant control and `Freq_Flag` have no effect.
"""
Base.@kwdef mutable struct ActivePlantFlagAB <: PSY.ActivePowerControl
    control::PSY.ActiveRenewableControllerAB
    Plant_Flag::Bool = true
    states::Vector{Symbol} = Plant_Flag ? PSY.get_states(control) : [:p_ord]
    n_states::Int = length(states)
end

"""
    mutable struct ReactivePlantFlagAB <: PSY.ReactivePowerControl

`ReactiveRenewableControllerAB` with a `Plant_Flag`. With `false`, the reference goes straight to the
electrical control: `V_ref` with `V_Flag = false` and `Q_Flag = true`, and `Q_ref` otherwise.
"""
Base.@kwdef mutable struct ReactivePlantFlagAB <: PSY.ReactivePowerControl
    control::PSY.ReactiveRenewableControllerAB
    Plant_Flag::Bool = true
    states::Vector{Symbol} =
        Plant_Flag ? PSY.get_states(control) : filter(==(:ξ_Q), PSY.get_states(control))
    n_states::Int = length(states)
end

for (type, inner) in (
    ActivePlantFlagAB => PSY.ActiveRenewableControllerAB,
    ReactivePlantFlagAB => PSY.ReactiveRenewableControllerAB,
)
    for field in setdiff(fieldnames(inner), (:Plant_Flag, :states, :n_states))
        getter = Symbol(:get_, field)
        @eval PSY.$getter(value::$type) = PSY.$getter(value.control)
    end
    @eval PSY.get_states(value::$type) = value.states
    @eval PSY.get_n_states(value::$type) = value.n_states
    @eval PSY.get_Plant_Flag(value::$type) = value.Plant_Flag
end
PSY.set_P_ref!(value::ActivePlantFlagAB, val) = PSY.set_P_ref!(value.control, val)
PSY.set_Q_ref!(value::ReactivePlantFlagAB, val) = PSY.set_Q_ref!(value.control, val)
PSY.set_V_ref!(value::ReactivePlantFlagAB, val) = PSY.set_V_ref!(value.control, val)

const PlantFlagAB = OuterControl{ActivePlantFlagAB, ReactivePlantFlagAB}
const PlantFlagInverter =
    PSY.DynamicInverter{<:PSY.Converter, ActivePlantFlagAB, ReactivePlantFlagAB}

##################### Methods that src/ has for the structs of PowerSystems #################

PSID._works_with(::ActivePlantFlagAB, ::ReactivePlantFlagAB) = true
PSID._works_with(::ActivePlantFlagAB, ::PSY.ReactivePowerControl) = false
PSID._works_with(::PSY.ActivePowerControl, ::ReactivePlantFlagAB) = false

PSID._measures_frequency(value::ActivePlantFlagAB) =
    value.Plant_Flag && PSID._measures_frequency(value.control)
PSID._dead_bands(value::Union{ActivePlantFlagAB, ReactivePlantFlagAB}) =
    value.Plant_Flag ? PSID._dead_bands(value.control) : (;)
PSID._start_Q_ref(value::ReactivePlantFlagAB, inverter, device, op, ω_ref) =
    PSID._start_Q_ref(value.control, inverter, device, op, ω_ref)
PSID._internal_impedance(::ActivePlantFlagAB, ::Any, ::Any) = nothing

PSID.mdl_outer_ode!(
    device_states::AbstractArray{<:PSID.ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:PSID.ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:PSID.ACCEPTED_REAL_TYPES},
    ω_sys::PSID.ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:PlantFlagInverter},
    h,
    t,
) = PSID._mdl_outer_ode_AB!(device_states, output_ode, inner_vars, ω_sys, dynamic_device)

PSID.initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:PlantFlagInverter},
    inner_vars::AbstractVector,
) = PSID._initialize_outer_AB!(device_states, dynamic_device, inner_vars)

################################ Methods that are new for src/ ##############################

PSID._has_plant_control(value::Union{ActivePlantFlagAB, ReactivePlantFlagAB}) =
    value.Plant_Flag
PSID._check_inverter_data(outer::PlantFlagAB, device::PSY.DynamicInverter) =
    _check_plant_control(
        PSID.get_active_power_control(outer),
        PSID.get_reactive_power_control(outer),
        PSY.get_name(device),
    )
