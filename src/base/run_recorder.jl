# Record of the model after each event of a run, and of what sets the time of the event. Only the
# sensitivities use it. Without a recorder, its functions do nothing.

"""
A perturbation at its planned time, or the start of the run with the perturbation `nothing`. It moves
only with a parameter that is this time.
"""
struct PlannedChange
    time::Float64
    perturbation::Union{Nothing, Perturbation}
end

"""
The limit number `limit` of the switched block number `block` of a device, for the `sides` that the
block has before the crossing.
"""
struct BlockLimit
    device::String
    block::Int
    limit::Int
    sides::Any
end

"""
The condition of a [`StateEvent`](@ref) or the limit of a switched block that a run crossed. Its time
moves with each parameter that changes the run.
"""
mutable struct Crossing
    const time::Float64
    const condition::Union{StateEvent, BlockLimit}
end

const EventCauses = Vector{Union{PlannedChange, Crossing}}

"""
What a run does from one event to the next one. `inputs` is a copy.
"""
struct RecordedPhase
    start::Float64
    inputs::SimulationInputs
    causes::EventCauses
    perturbations::Vector{Perturbation}
end

struct RunRecorder
    phases::Vector{RecordedPhase}
    # Causes and perturbations of the event under way
    causes::EventCauses
    perturbations::Vector{Perturbation}
    # Whether the event under way changed the model
    has_change::Base.RefValue{Bool}
    # Causes of the timers and changes that wait
    timers::IdDict{Any, EventCauses}
    # Block and number of each limit that the solver found in this step
    crossed::Vector{Tuple{Any, Int}}
    # Why the run has no sensitivity
    problems::Vector{String}
end
RunRecorder() = RunRecorder(
    RecordedPhase[],
    EventCauses(),
    Perturbation[],
    Ref(false),
    IdDict{Any, EventCauses}(),
    Tuple{Any, Int}[],
    String[],
)

"""
Copy of the inputs of a simulation for later evaluations of its model. It shares the data that no run
changes, because a component leads to the whole system.
"""
function _copy_inputs(inputs::SimulationInputs)
    shared = Any[get_network_reduction_data(inputs), inputs.network_changes]
    for wrapper in get_dynamic_injectors(inputs)
        push!(shared, PSY.get_internal(get_device(wrapper)))
    end
    append!(shared, get_device.(get_static_injectors(inputs)))
    append!(shared, get_branch.(get_dynamic_branches(inputs)))
    for load in get_static_loads(inputs)
        push!(shared, load.bus, load.loads)
    end
    copies = IdDict{Any, Any}(item => item for item in shared)
    # The function of a signal is of the user, and it can hold anything.
    for active in inputs.input_signals
        offsets = Base.deepcopy_internal(active.offsets, copies)
        copies[active] =
            ActiveSignal(offsets, active.signal, active.f, active.times, active.n_jumps)
    end
    return Base.deepcopy_internal(inputs, copies)::SimulationInputs
end

_record_start!(::Nothing, inputs, t) = nothing
function _record_start!(recorder::RunRecorder, inputs::SimulationInputs, t)
    causes = EventCauses([PlannedChange(t, nothing)])
    push!(recorder.phases, RecordedPhase(t, _copy_inputs(inputs), causes, []))
    return
end

# In an event, the cause of the event is the cause of all that follows from it. A crossing cannot
# be at the start of the run.
function _get_causes(find_condition, recorder::RunRecorder, t)
    isempty(recorder.causes) || return copy(recorder.causes)
    t == first(recorder.phases).start && return copy(first(recorder.phases).causes)
    return EventCauses([Crossing(t, find_condition())])
end

# The condition of a state event became true.
_record_timer!(::Nothing, active, t) = nothing
function _record_timer!(recorder::RunRecorder, active::ActiveStateEvent, t)
    recorder.timers[active] = _get_causes(() -> active.event, recorder, t)
    return
end

# The timer of a state event ended.
_record_action!(::Nothing, active) = nothing
_record_action!(recorder::RunRecorder, active::ActiveStateEvent) =
    union!(recorder.causes, recorder.timers[active])

_is_number(::Float64) = true
_is_number(::Any) = false

# Step in the time of an action, in seconds
const ACTION_TIME_STEP = 1e-4

"""
How the perturbation number `ix` of an action moves with the time `t` of the action: the slope of the
time of its `change`. The other data must not change, because the sensitivities do not follow them.
"""
function _get_action_slope(event::StateEvent, ix::Int, (change_time, _, now), t)
    later = vcat(event.action(t + ACTION_TIME_STEP))[ix]
    slope = 0.0
    for name in fieldnames(typeof(now))
        a, b = getfield(now, name), getfield(later, name)
        _is_number(a) && a != b || continue
        a ≈ change_time || return NaN
        slope = round((b - a) / ACTION_TIME_STEP; digits = 6)
    end
    return slope
end

# The action of a state event at the time `t` planned a change.
_record_plan!(::Nothing, change, active, ix, t) = nothing
function _record_plan!(recorder::RunRecorder, change, active::ActiveStateEvent, ix, t)
    slope = _get_action_slope(active.event, ix, change, t)
    slope in (0.0, 1.0) || push!(
        recorder.problems,
        "the action of a StateEvent uses the time in another way than `t` or `t` plus a constant",
    )
    recorder.timers[change] = if iszero(slope)
        EventCauses([PlannedChange(first(change), last(change))])
    else
        copy(recorder.causes)
    end
    return
end

_record_change!(::Nothing, change, t) = nothing
function _record_change!(recorder::RunRecorder, change, t)
    pert = last(change)
    planned = EventCauses([PlannedChange(t, pert)])
    union!(recorder.causes, pop!(recorder.timers, change, planned))
    push!(recorder.perturbations, pert)
    recorder.has_change[] = true
    return
end

# The solver found crossings: `crossings` is not zero for these limits of the `blocks`.
_record_crossings!(::Nothing, blocks, ranges, crossings) = nothing
function _record_crossings!(recorder::RunRecorder, blocks, ranges, crossings)
    for ((_, component), range) in zip(blocks, ranges)
        limit = findfirst(!iszero, view(crossings, range))
        isnothing(limit) || push!(recorder.crossed, (component, limit))
    end
    return
end

# A block turns to the `sides`: at a limit, at the end of a timer or because of this event.
_record_turn!(::Nothing, wrapper, component, sides, t) = nothing
function _record_turn!(recorder::RunRecorder, wrapper::DynamicWrapper, component, sides, t)
    old = _get_sides(wrapper, component)
    ended = filter(end_time -> _has_ended(end_time, t), _get_end_times(component, old))
    if isempty(ended)
        causes = _get_causes(recorder, t) do
            blocks = _get_switched_components(get_device(wrapper))
            block = findfirst(==(component), blocks)
            crossed = findfirst(==(component) ∘ first, recorder.crossed)
            isnothing(crossed) && push!(
                recorder.problems,
                "a $(nameof(typeof(component))) of $(PSY.get_name(wrapper)) turned at $t s without a crossing",
            )
            limit = isnothing(crossed) ? 0 : last(recorder.crossed[crossed])
            return BlockLimit(PSY.get_name(wrapper), block, limit, old)
        end
        union!(recorder.causes, causes)
    else
        foreach(e -> union!(recorder.causes, recorder.timers[(component, e)]), ended)
    end
    for end_time in _get_end_times(component, sides)
        # A timer that already ran keeps its cause.
        get!(recorder.timers, (component, end_time), copy(recorder.causes))
    end
    recorder.has_change[] = true
    return
end

# The event under way ended.
_record_phase!(::Nothing, integrator) = nothing
function _record_phase!(recorder::RunRecorder, integrator)
    phases, t = recorder.phases, integrator.t
    if recorder.has_change[]
        causes, perturbations = copy(recorder.causes), copy(recorder.perturbations)
        if last(phases).start == t
            # Another event of the same time
            same = pop!(phases)
            causes = union(same.causes, causes)
            perturbations = [same.perturbations; perturbations]
        end
        inputs = _copy_inputs(integrator.p)
        push!(phases, RecordedPhase(t, inputs, causes, perturbations))
    end
    empty!(recorder.causes)
    empty!(recorder.perturbations)
    empty!(recorder.crossed)
    recorder.has_change[] = false
    return
end
