# Sensitivities of the outputs of a run to its parameters, forward in time

"""
Derivatives of the outputs of a run with respect to parameters, from [`get_output_sensitivity`](@ref).

# Fields:

- `times::Vector{Float64}`
- `values::Array{Float64, 3}` : `values[i, j, k]` is the derivative of output `j` with respect to parameter `k` at time `i`, in the units of the output over those of the parameter. The time and the other parameters are constant.
- `outputs::Vector{ControlOutput}`
- `parameters::Vector` : Each a [`DeviceSensitivityParameter`](@ref), a [`PowerFlowSensitivityParameter`](@ref) or an [`EventTimeSensitivityParameter`](@ref)
"""
struct OutputSensitivity
    times::Vector{Float64}
    values::Array{Float64, 3}
    outputs::Vector{ControlOutput}
    parameters::Vector{AbstractSensitivityParameter}
end

function _get_sample_times(saveat::Real, (start, stop))
    saveat > 0.0 ||
        throw(IS.ConflictingInputsError("`saveat` must be larger than zero."))
    return unique([start:Float64(saveat):stop; stop])
end

function _get_sample_times(saveat::AbstractVector{<:Real}, (start, stop))
    times = Vector{Float64}(saveat)
    issorted(times; lt = <=) && all(t -> start <= t <= stop, times) || throw(
        IS.ConflictingInputsError(
            "The times of `saveat` must increase, and be between $start s and $stop s.",
        ),
    )
    return times
end

function _check_steps(max_step, substeps)
    max_step > 0.0 ||
        throw(IS.ConflictingInputsError("`max_step` must be larger than zero."))
    substeps >= 1 || throw(IS.ConflictingInputsError("`substeps` must be at least 1."))
    return
end

"""
    get_output_sensitivity(sim, solver, parameters, outputs; saveat, max_step = 0.02, substeps = 4, kwargs...)

Run a simulation and get the derivative of each output with respect to each parameter, as an
[`OutputSensitivity`](@ref). One run gives all of them, and each parameter adds a small cost. For the
gradient of one number with many parameters, [`get_loss_gradient`](@ref) is faster.

# Arguments:

- `sim::Simulation` : Simulation that is built and that did not run
- `solver` : Solver of the run, as in [`execute!`](@ref)
- `parameters` : Vector of [`DeviceSensitivityParameter`](@ref), of tuples `(device, component, parameter)`, of [`PowerFlowSensitivityParameter`](@ref), or of [`EventTimeSensitivityParameter`](@ref)
- `outputs` : Vector of [`ControlOutput`](@ref), or of tuples `(component, signal)`
- `saveat` : Times of the derivatives, or the time between two of them. The value at an event is the one before it.
- `max_step::Float64` : Longest step in seconds of the equations of the sensitivities.
- `substeps::Int` : Number of these steps in each step of the solver. Two times as many give an error about eight times smaller, for two times the cost.
- `kwargs...` : Options of [`execute!`](@ref), such as `abstol`

The parameters change the start of the run too. With a `DeviceSensitivityParameter`, the power flow
stays, and the states and the set points of the device follow the parameter. With a
`PowerFlowSensitivityParameter`, the power flow and the starts of all the devices follow it.
"""
function get_output_sensitivity(
    sim::Simulation,
    solver,
    parameters::AbstractVector,
    outputs::AbstractVector;
    saveat,
    max_step = 0.02,
    substeps = 4,
    kwargs...,
)
    parameters =
        AbstractSensitivityParameter[_to_parameter(p) for p in parameters]
    outputs = Vector{ControlOutput}(outputs)
    _check_steps(max_step, substeps)
    times = _get_sample_times(saveat, get_tspan(sim))
    columns, weights = _make_columns(sim, parameters)
    run = _make_sensitivity_run(sim, solver, outputs, times, max_step, substeps; kwargs...)
    foreach(column -> _check_changes(column, last.(sim.event_queue.made)), columns)
    values = zeros(length(times), length(outputs), length(parameters))

    S = zeros(get_variable_count(get_simulation_inputs(sim)), length(parameters))
    for (k, column) in enumerate(columns)
        _add_column!(S, weights, k, _get_start(column)...)
    end
    momentum = similar(S)
    G = ntuple(_ -> similar(S), length(STAGE_TIMES))
    moves = IdDict{Crossing, Vector{Float64}}()
    for phase in run.phases
        S[phase.phase.resets, :] .= 0.0
        momentum .= phase.equations.mass .* S
        if phase === first(run.phases)
            _save_samples!(values, S, phase, columns, weights, first(phase.steps))
        else
            momentum .+= phase.jump .* _get_moves(phase.phase, columns, weights, moves)'
        end
        for (t, t_next) in zip(phase.steps, phase.steps[2:end])
            _take_step!(
                S, momentum, G, phase.equations, run.solution, columns, weights, t, t_next,
            )
            _save_samples!(values, S, phase, columns, weights, t_next)
            _save_moves!(moves, S, phase, columns, weights, t_next)
        end
    end
    return OutputSensitivity(times, values, outputs, parameters)
end

# A smaller slope of the operating point is a rounding error of the power flow.
const MIN_POINT_SLOPE = 1e-9

"""
The columns of the parameters, and the `weights` of each parameter (rows) in these columns.
A parameter of the power flow has the column of its own component and those of the operating point.
"""
function _make_columns(sim::Simulation, parameters)
    columns = Any[]
    # Rows, columns and values of the weights
    entries = (Int[], Int[], Float64[])
    slopes = Pair{Int, OperatingPoint}[]
    function add_column!(column, weighted)
        push!(columns, column)
        for (result, weight) in weighted
            foreach(push!, entries, (result, length(columns), weight))
        end
        return
    end
    sys = nothing
    for (result, p) in enumerate(parameters)
        if _moves_power_flow(p)
            if isnothing(sys)
                sys = _get_power_flow_system(sim)
                op = get_operating_point(get_simulation_inputs(sim))
                _check_operating_point(op, sys)
            end
            owner = _find_modeled_owner(sim, p)
            push!(slopes, result => _get_point_slope(sim, owner, p, sys))
            add_column!(_make_direct_column(sim, owner, p), (result => 1.0,))
        else
            add_column!(_make_column(sim, p), (result => 1.0,))
        end
    end
    is_needed(entry) =
        any(abs(_get_entry(op, entry)) > MIN_POINT_SLOPE for (_, op) in slopes)
    for (entry, column) in _make_point_columns(is_needed, sim)
        add_column!(column, (result => _get_entry(op, entry) for (result, op) in slopes))
    end
    weights = SparseArrays.sparse(entries..., length(parameters), length(columns))
    return columns, SparseArrays.dropzeros!(weights)
end

_moves_power_flow(::AbstractSensitivityParameter) = false
_moves_power_flow(::PowerFlowSensitivityParameter) = true

# No equation contains a set point of the power flow: it only moves the operating point.
_make_direct_column(::Simulation, ::PSY.Component, p) = StartColumn(Int[], Float64[])

"""
Add the derivative of the column number `k`, in its `rows`, to each parameter with a weight in it.
"""
function _add_column!(S, weights, k, rows, derivative)
    for entry in SparseArrays.nzrange(weights, k)
        parameter = SparseArrays.rowvals(weights)[entry]
        view(S, rows, parameter) .+= SparseArrays.nonzeros(weights)[entry] .* derivative
    end
    return
end

function _save_samples!(values, S, phase::PhaseSteps, columns, weights, t)
    for sample in get(phase.samples, t, ())
        (; row, column, output, x, slope) = sample
        values[row, column, :] .= view(S, output.ix, :)' * slope
        values[row, column, :] .+=
            weights * [_get_slope(output, c, phase.phase, x, t) for c in columns]
    end
    return
end

"""
Move of the time of the event at the start of a phase, for each of the parameters.
"""
function _get_moves(phase::Phase, columns, weights, moves)
    planned = weights * [_get_planned_move(column, phase) for column in columns]
    crossing = _find_crossing(phase)
    return isnothing(crossing) ? planned : planned .+ moves[crossing]
end

function _save_moves!(moves, S, phase::PhaseSteps, columns, weights, t)
    for (; crossing, margin, x, slope, rate) in get(phase.crossings, t, ())
        direct = weights * [_get_slope(margin, c, phase.phase, x, t) for c in columns]
        moves[crossing] = -(view(S, margin.ix, :)' * slope .+ direct) ./ rate
    end
    return
end

"""
One step of `d(M S)/dt = J S + dF/dp` for all the parameters, the columns of `S`. The `momentum` is `M S`.
"""
function _take_step!(
    S,
    momentum,
    G,
    equations::StageEquations,
    solution,
    columns,
    weights,
    t,
    t_next,
)
    h = t_next - t
    for (j, stage_weights) in enumerate(STAGE_WEIGHTS)
        t_stage = _set_stage!(equations, solution, t, t_next, j)
        S .= momentum
        for l in 1:(j - 1)
            S .+= h * stage_weights[l] .* G[l]
        end
        derivatives =
            [_get_local_derivative(column, equations, t_stage) for column in columns]
        for (k, (column, derivative)) in enumerate(zip(columns, derivatives))
            _add_column!(S, weights, k, column.rows, h * STAGE_DIAGONAL .* derivative)
        end
        PNM.solve!(equations.factors, S)
        LinearAlgebra.mul!(G[j], equations.J, S)
        for (k, (column, derivative)) in enumerate(zip(columns, derivatives))
            _add_column!(G[j], weights, k, column.rows, derivative)
        end
    end
    momentum .= equations.mass .* S
    return
end
