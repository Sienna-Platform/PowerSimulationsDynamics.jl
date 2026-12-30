# Events whose time moves with a parameter. An event at `t_e` that moves by `dt` moves the states after
# it by `(f(-) - f(+)) dt`, with the equations `f` before and after the event.

"""
    struct EventTime
        perturbation::Perturbation
        field::Symbol
    end

The time of a planned perturbation, as a parameter of [`get_output_sensitivity`](@ref) and
[`get_loss_gradient`](@ref).

# Arguments:

- `perturbation::Perturbation` : One of the perturbations of the simulation
- `field::Symbol` : Name of the field with the time: `:time`, or `:clearing_time` of a [`BusFault`](@ref)

# Example

```julia
fault = BusFault(1.0, 1.1, 103)
EventTime(fault, :clearing_time)
```
"""
struct EventTime
    perturbation::Perturbation
    field::Symbol
end

_get_time_fields(::Perturbation) = (:time,)
_get_time_fields(::BusFault) = (:time, :clearing_time)
_get_time_fields(::Union{InputSignal, StateEvent}) = ()

"""
What a run needs to follow an [`EventTime`](@ref). No device depends on it.
"""
struct TimeColumn
    parameter::EventTime
    rows::Vector{Int}
end

function _make_column(sim::Simulation, p::EventTime)
    any(pert -> pert === p.perturbation, sim.perturbations) || throw(
        IS.ConflictingInputsError(
            "The $(nameof(typeof(p.perturbation))) of an EventTime is not a perturbation of the simulation.",
        ),
    )
    fields = _get_time_fields(p.perturbation)
    p.field in fields || _throw_not_found(
        "Time of $(nameof(typeof(p.perturbation)))", repr(p.field), repr.(fields),
    )
    return TimeColumn(p, Int[])
end

const SensitivityParameter = Union{DeviceParameter, EventTime}
const SensitivityColumn = Union{DeviceColumn, TimeColumn}

_to_parameter(p::SensitivityParameter) = p
_to_parameter(p::Tuple) = DeviceParameter(p)

_get_local_derivative(::TimeColumn, ::StageEquations) = Float64[]
_get_slope(::OutputFunction, ::TimeColumn, ::Phase, x, t) = 0.0

# Slope of the states at the start of the run, and their places
_get_start(column::DeviceColumn) = (get_ix_range(column.up), column.x0)
_get_start(column::TimeColumn) = (column.rows, Float64[])

_moves(::DeviceColumn, ::PlannedChange) = false
_moves((; parameter)::TimeColumn, cause::PlannedChange) =
    parameter.perturbation === cause.perturbation &&
    getfield(parameter.perturbation, parameter.field) ≈ cause.time

_get_crossing(::PlannedChange) = nothing
_get_crossing(cause::Crossing) = cause

_throw_same_time(t) = _throw_no_sensitivity(
    "two events are at the same time, $t s, and the parameters do not move them together",
)

"""
The crossing that sets the time of the event at the start of a phase, or `nothing` if its time is
planned.
"""
function _find_crossing((; causes, start)::Phase)
    crossings = filter(!isnothing, _get_crossing.(causes))
    isempty(crossings) && return nothing
    length(causes) == 1 || _throw_same_time(start)
    return only(crossings)
end

"""
Move of a planned event for a move of the parameter by one: 0 or 1.
"""
function _get_planned_move(column::SensitivityColumn, (; causes, start)::Phase)
    moves = [_moves(column, cause) for cause in causes]
    allequal(moves) || _throw_same_time(start)
    return Float64(first(moves))
end

"""
A crossing at the state `x` of a run: the `margin` to the limit, its `slope` with respect to the
variables that it reads, and its `rate` of change in time.
"""
struct CrossingPoint
    crossing::Crossing
    margin::OutputFunction
    x::Vector{Float64}
    slope::Vector{Float64}
    rate::Float64
end

_make_margin(sim::Simulation, phase::Phase, event::StateEvent) =
    only(_make_outputs(sim, phase, [event.output]))

function _make_margin(
    ::Simulation,
    (; inputs)::Phase,
    (; device, block, limit, sides)::BlockLimit,
)
    function get_margin(wrapper, x)
        component = _get_switched_components(get_device(wrapper))[block]
        measured = _measure(wrapper, component, inputs, x)
        return _get_margins(component, measured, sides)[limit]
    end
    wrapper = _find_wrapper(inputs, device)
    return OutputFunction(get_margin, _get_input_ix(wrapper, inputs), wrapper)
end

# Step of the central differences in time of the signals of the user, in seconds
const SIGNAL_TIME_STEP = 1e-6

"""
Slope in time of `f(t)`, which depends on the time only through the signals of the user.
"""
function _get_signal_slope(f, inputs::SimulationInputs, t)
    isempty(inputs.input_signals) && return zero(f(t))
    slope = (f(t + SIGNAL_TIME_STEP) .- f(t - SIGNAL_TIME_STEP)) ./ (2 * SIGNAL_TIME_STEP)
    update_input_signals!(inputs, t)
    return slope
end

"""
Derivative in time of all the variables at the present state of the `equations`.
"""
function _get_state_rate((; phase, mass, x, f, J)::StageEquations, t)
    phase.jacobian!(J, x, phase.inputs, t)
    slope = _get_signal_slope(phase.inputs, t) do time
        values = similar(x)
        phase.f!(values, x, time)
        return values
    end
    differential, algebraic = findall(!iszero, mass), findall(iszero, mass)
    rate = zeros(length(x))
    rate[differential] .= f[differential] ./ mass[differential]
    balance = J[algebraic, differential] * rate[differential] .+ slope[algebraic]
    rate[algebraic] .= -(J[algebraic, algebraic] \ balance)
    return rate
end

function CrossingPoint(sim, equations::StageEquations, solution, crossing::Crossing)
    (; phase) = equations
    t = crossing.time
    margin = _make_margin(sim, phase, crossing.condition)
    _set_state!(equations, solution, t)
    x = copy(equations.x)
    slope = _get_slope(margin, x)
    rate = LinearAlgebra.dot(slope, view(_get_state_rate(equations, t), margin.ix))
    rate += _get_signal_slope(phase.inputs, t) do time
        update_input_signals!(phase.inputs, time)
        return margin(x)
    end
    iszero(rate) &&
        _throw_no_sensitivity("at $t s, a quantity touches its limit and does not cross it")
    return CrossingPoint(crossing, margin, x, slope, rate)
end

"""
Move of the unknowns `M dx/dp` at an event for a move of its time by one second.
"""
function _get_jump(before::StageEquations, after::StageEquations)
    t = after.phase.start
    f_before, f_after = map((before, after)) do (; phase, mass, x, f)
        x .= t == phase.start ? phase.x_start : phase.x_stop
        phase.f!(f, x, t)
        return ifelse.(iszero.(mass), 0.0, f ./ mass)
    end
    # The event gives these variables a constant value.
    f_before[after.phase.resets] .= 0.0
    return after.mass .* (f_before .- f_after)
end

################################## Run of the sensitivities #################################

"""
A phase with its steps, and with the samples and crossings at the ends of these steps. `jump` is the
move of `M dx/dp` at its start for a move of the start by one second.
"""
struct PhaseSteps
    phase::Phase
    equations::StageEquations
    steps::Vector{Float64}
    samples::Dict{Float64, Vector{Sample}}
    crossings::Dict{Float64, Vector{CrossingPoint}}
    jump::Vector{Float64}
end

"""
What both directions of the sensitivities need: a run with its phases, steps and samples.
"""
struct SensitivityRun{S}
    phases::Vector{PhaseSteps}
    solution::S
end

function _make_samples(sim, equations::StageEquations, solution, outputs, times, rows)
    functions = _make_outputs(sim, equations.phase, outputs)
    samples = Dict{Float64, Vector{Sample}}()
    for row in rows
        # A signal can have another value at each time.
        _set_state!(equations, solution, times[row])
        x = copy(equations.x)
        samples[times[row]] = [
            Sample(row, column, output, x, output(x), _get_slope(output, x)) for
            (column, output) in enumerate(functions)
        ]
    end
    return samples
end

function _make_sensitivity_run(
    sim::Simulation,
    solver,
    outputs::Vector{ControlOutput},
    times::Vector{Float64},
    max_step,
    substeps;
    kwargs...,
)
    phases, solution = _record_run(sim, solver; kwargs...)
    moving = unique(filter(!isnothing, _find_crossing.(phases)))
    all_equations = StageEquations.(phases)
    all_steps = map(enumerate(all_equations)) do (k, equations)
        phase = equations.phase
        # A sample or a crossing at an event is before it.
        is_inside(t) = phase.start < t <= phase.stop || (k == 1 && t == phase.start)
        rows = findall(is_inside, times)
        samples = _make_samples(sim, equations, solution, outputs, times, rows)
        crossings = Dict{Float64, Vector{CrossingPoint}}()
        for crossing in filter(is_inside ∘ (c -> c.time), moving)
            point = CrossingPoint(sim, equations, solution, crossing)
            push!(get!(crossings, crossing.time, CrossingPoint[]), point)
        end
        points = [times; collect(keys(crossings))]
        steps = _get_step_times(phase, solution, points, max_step, substeps)
        jump = k == 1 ? zero(equations.x) : _get_jump(all_equations[k - 1], equations)
        return PhaseSteps(phase, equations, steps, samples, crossings, jump)
    end
    return SensitivityRun(all_steps, solution)
end
