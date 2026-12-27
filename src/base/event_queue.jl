# What a run still has to do, and what it did

"""
A [`StateEvent`](@ref) during a run.
"""
mutable struct ActiveStateEvent
    const event::StateEvent
    # Function of the states and the time, larger than zero while the condition is true.
    const margin::Function
    # Time when the action runs. It is infinite while the condition is not true.
    time::Float64
    has_acted::Bool
end

"""
Events that a run still has to make, and what its state events did.
"""
struct EventQueue
    # Times, functions and perturbations of the changes. Those of the same time act in this order.
    changes::Vector{Tuple{Float64, Function, Perturbation}}
    state_events::Vector{ActiveStateEvent}
    acted::Vector{Pair{StateEvent, Float64}}
    # Times of the changes that the run made, and their perturbations.
    made::Vector{Tuple{Float64, Perturbation}}
    # Names of the devices with a warning about a negative `P_ref`, and `NetworkSwitch` after its
    # warning about loads that count twice, and `NetworkSwitch branches` for dynamic branches.
    warned::Set{String}
    active_faults::Vector{BusFault}
    # Voltages of the buses before the first of the active faults
    voltages_before_fault::Vector{Float64}
end

EventQueue() = EventQueue(
    Tuple{Float64, Function, Perturbation}[],
    ActiveStateEvent[],
    Pair{StateEvent, Float64}[],
    Tuple{Float64, Perturbation}[],
    Set{String}(),
    BusFault[],
    Float64[],
)
