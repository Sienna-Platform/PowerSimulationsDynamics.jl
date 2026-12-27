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
