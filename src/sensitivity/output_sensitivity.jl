# Sensitivities of the outputs of a run to parameters of the devices, forward in time

"""
Derivatives of the outputs of a run with respect to parameters, from [`get_output_sensitivity`](@ref).

# Fields:

- `times::Vector{Float64}`
- `values::Array{Float64, 3}` : `values[i, j, k]` is the derivative of output `j` with respect to parameter `k` at time `i`, in the units of the output over those of the parameter. The time and the other parameters are constant.
- `outputs::Vector{ControlOutput}`
- `parameters::Vector` : Each a [`DeviceSensitivityParameter`](@ref) or an [`EventTimeSensitivityParameter`](@ref)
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
- `parameters` : Vector of [`DeviceSensitivityParameter`](@ref), of tuples `(device, component, parameter)`, or of [`EventTimeSensitivityParameter`](@ref)
- `outputs` : Vector of [`ControlOutput`](@ref), or of tuples `(component, signal)`
- `saveat` : Times of the derivatives, or the time between two of them. The value at an event is the one before it.
- `max_step::Float64` : Longest step in seconds of the equations of the sensitivities.
- `substeps::Int` : Number of these steps in each step of the solver. Two times as many give an error about eight times smaller, for two times the cost.
- `kwargs...` : Options of [`execute!`](@ref), such as `abstol`

The parameters change the start of the run too: the power flow stays, and the states and the set
points of the device follow the parameter.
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
    columns = [_make_column(sim, p) for p in parameters]
    run = _make_sensitivity_run(sim, solver, outputs, times, max_step, substeps; kwargs...)
    values = zeros(length(times), length(outputs), length(parameters))

    S = zeros(get_variable_count(get_simulation_inputs(sim)), length(columns))
    for (k, column) in enumerate(columns)
        rows, x0 = _get_start(column)
        S[rows, k] .= x0
    end
    momentum = similar(S)
    G = ntuple(_ -> similar(S), length(STAGE_TIMES))
    moves = IdDict{Crossing, Vector{Float64}}()
    for phase in run.phases
        S[phase.phase.resets, :] .= 0.0
        momentum .= phase.equations.mass .* S
        if phase === first(run.phases)
            _save_samples!(values, S, phase, columns, first(phase.steps))
        else
            momentum .+= phase.jump .* _get_moves(phase.phase, columns, moves)'
        end
        for (t, t_next) in zip(phase.steps, phase.steps[2:end])
            _take_step!(S, momentum, G, phase.equations, run.solution, columns, t, t_next)
            _save_samples!(values, S, phase, columns, t_next)
            _save_moves!(moves, S, phase, columns, t_next)
        end
    end
    return OutputSensitivity(times, values, outputs, parameters)
end

function _save_samples!(values, S, phase::PhaseSteps, columns, t)
    for sample in get(phase.samples, t, ())
        (; row, column, output, x, slope) = sample
        values[row, column, :] .= view(S, output.ix, :)' * slope
        for (k, parameter) in enumerate(columns)
            values[row, column, k] += _get_slope(output, parameter, phase.phase, x, t)
        end
    end
    return
end

"""
Move of the time of the event at the start of a phase, for each of the columns.
"""
function _get_moves(phase::Phase, columns, moves)
    planned = [_get_planned_move(column, phase) for column in columns]
    crossing = _find_crossing(phase)
    return isnothing(crossing) ? planned : planned .+ moves[crossing]
end

function _save_moves!(moves, S, phase::PhaseSteps, columns, t)
    for (; crossing, margin, x, slope, rate) in get(phase.crossings, t, ())
        moves[crossing] = map(enumerate(columns)) do (k, column)
            change = LinearAlgebra.dot(view(S, margin.ix, k), slope)
            return -(change + _get_slope(margin, column, phase.phase, x, t)) / rate
        end
    end
    return
end

"""
One step of `d(M S)/dt = J S + dF/dp` for all the columns of `S`. The `momentum` is `M S`.
"""
function _take_step!(
    S,
    momentum,
    G,
    equations::StageEquations,
    solution,
    columns,
    t,
    t_next,
)
    h = t_next - t
    for (j, weights) in enumerate(STAGE_WEIGHTS)
        t_stage = _set_stage!(equations, solution, t, t_next, j)
        S .= momentum
        for l in 1:(j - 1)
            S .+= h * weights[l] .* G[l]
        end
        derivatives =
            [_get_local_derivative(column, equations, t_stage) for column in columns]
        for (k, (column, derivative)) in enumerate(zip(columns, derivatives))
            view(S, column.rows, k) .+= h * STAGE_DIAGONAL .* derivative
        end
        PNM.solve!(equations.factors, S)
        LinearAlgebra.mul!(G[j], equations.J, S)
        for (k, (column, derivative)) in enumerate(zip(columns, derivatives))
            view(G[j], column.rows, k) .+= derivative
        end
    end
    momentum .= equations.mass .* S
    return
end
