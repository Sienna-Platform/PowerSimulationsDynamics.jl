# By default all combinations are valid, if a combination of parameters can't be modeled
# needs to be added here to dispatch on the invalid dynamic component types.

is_valid(::PSY.DynamicInverter) = nothing
is_valid(::PSY.DynamicGenerator) = nothing
is_valid(::PSY.AggregateDistributedGenerationA) = nothing
is_valid(::PSY.SimplifiedSingleCageInductionMachine) = nothing
is_valid(::PSY.PeriodicVariableSource) = nothing
is_valid(::PSY.SingleCageInductionMachine) = nothing
is_valid(::PSY.ActiveConstantPowerLoad) = nothing
is_valid(::PSY.CSVGN1) = nothing

function is_valid(
    ::PSY.DynamicGenerator{
        PSY.BaseMachine,
        <:PSY.Shaft,
        PSY.AVRFixed,
        <:PSY.TurbineGovernorDynamics,
        PSY.PSSFixed,
    },
)
    return nothing
end

function is_valid(
    device::PSY.DynamicGenerator{PSY.BaseMachine, S, A, TG, P},
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    error("Device $(PSY.get_name(device)) uses a BaseMachine model with an AVR $A")
    return
end

function is_valid(
    device::PSY.DynamicInverter{
        PSY.AverageConverter,
        PSY.ActivePowerPI,
        PSY.ReactivePowerPI,
        PSY.VoltageModeControl,
        DC,
        P,
        F,
    },
) where {DC <: PSY.DCSource, P <: PSY.ReferenceFrameRotation, F <: PSY.Filter}
    error(
        "Device $(PSY.get_name(device)) uses a ActivePowerPI and ReactivePowerPI model with a VoltageModeControl",
    )
    return
end

# PowerSystems has these fields, and the models do not use them: without an error the results
# would be wrong.
_check_data_without_model(::PSY.DynamicInjection) = nothing

function _check_data_without_model(device::PSY.DynamicGenerator)
    _refuse_data(device, "R_comp", !iszero(PSY.get_R_comp(device)))
    _refuse_data(device, "X_comp", !iszero(PSY.get_X_comp(device)))
    return
end

function _check_data_without_model(device::PSY.DynamicInverter)
    _check_data_without_model(device, PSY.get_active_power_control(device))
    _check_data_without_model(device, PSY.get_reactive_power_control(device))
    _check_data_without_model(device, PSY.get_inner_control(device))
    return
end

_check_data_without_model(::PSY.DynamicInverter, ::PSY.DynamicInverterComponent) = nothing

_check_data_without_model(
    device::PSY.DynamicInverter,
    control::Union{PSY.ActiveRenewableControllerAB, PSY.ReactiveRenewableControllerAB},
) = _refuse_data(device, "Plant_Flag", !PSY.get_Plant_Flag(control))

_check_data_without_model(device::PSY.DynamicInverter, control::PSY.RECurrentControlB) =
    _refuse_data(device, "Ke", !iszero(PSY.get_Ke(control)))

function _refuse_data(device, field, is_used::Bool)
    is_used || return
    throw(
        IS.ConflictingInputsError(
            "Device $(PSY.get_name(device)) uses the field `$field`, which has no model in this version.",
        ),
    )
end
