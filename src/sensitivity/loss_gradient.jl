# Gradient of a loss with respect to many parameters, backward in time

"""
    get_loss_gradient(sim, solver, parameters, outputs, loss; saveat, max_step = 0.02, substeps = 4, kwargs...)

Run a simulation and return the value of a loss and its gradient with respect to the parameters, as
`(value, gradient)`. The cost hardly depends on the number of parameters. For the derivative of each
output at each time, use [`get_output_sensitivity`](@ref).

# Arguments:

- `sim::Simulation` : Simulation that is built and that did not run
- `solver` : Solver of the run, as in [`execute!`](@ref)
- `parameters` : Vector of [`DeviceSensitivityParameter`](@ref), of tuples `(device, component, parameter)`, of [`PowerFlowSensitivityParameter`](@ref), or of [`EventTimeSensitivityParameter`](@ref)
- `outputs` : Vector of [`ControlOutput`](@ref), or of tuples `(component, signal)`
- `loss` : Function of the matrix of the outputs, with a row for each time and a column for each output. It gives one number, and it must accept the dual numbers of ForwardDiff.
- `saveat` : Times of the rows, or the time between two of them. The value at an event is the one before it.
- `max_step::Float64` : Longest step in seconds of the equations of the sensitivities.
- `substeps::Int` : Number of these steps in each step of the solver. Two times as many give an error about eight times smaller, for two times the cost.
- `kwargs...` : Options of [`execute!`](@ref), such as `abstol`

# Example

```julia
measured = 1.0 .+ 0.001 .* rand(21)
loss(y) = sum(abs2, y[:, 1] .- measured)
value, gradient = get_loss_gradient(
    sim,
    Rodas5P(),
    [("generator-102-1", :shaft, :H)],
    [("generator-102-1", :ω)],
    loss;
    saveat = 0.1,
)
```
"""
function get_loss_gradient(
    sim::Simulation,
    solver,
    parameters::AbstractVector,
    outputs::AbstractVector,
    loss;
    saveat,
    max_step = 0.02,
    substeps = 4,
    kwargs...,
)
    outputs = Vector{ControlOutput}(outputs)
    _check_steps(max_step, substeps)
    times = _get_sample_times(saveat, get_tspan(sim))
    columns, weights = _make_columns(sim, _to_parameter.(parameters))
    run = _make_sensitivity_run(sim, solver, outputs, times, max_step, substeps; kwargs...)
    foreach(column -> _check_changes(column, last.(sim.event_queue.made)), columns)
    y = zeros(length(times), length(outputs))
    for phase in run.phases, samples in values(phase.samples), sample in samples
        y[sample.row, sample.column] = sample.value
    end
    return loss(y), weights * _get_gradient(run, columns, ForwardDiff.gradient(loss, y))
end

"""
The transpose of the steps of [`get_output_sensitivity`](@ref), from the end of the run to its start.
`loss_slope` has the slope of the loss with respect to each sample.
"""
function _get_gradient(run::SensitivityRun, columns, loss_slope::Matrix{Float64})
    gradient = zeros(length(columns))
    # Slopes of the loss with respect to `S` and `M S` at the present time
    n = length(first(run.phases).equations.x)
    state, momentum = zeros(n), zeros(n)
    μ = ntuple(_ -> zeros(n), length(STAGE_TIMES))
    # Slope of the loss with respect to the time of each crossing
    pulls = IdDict{Crossing, Float64}()
    for phase in reverse(run.phases)
        steps = phase.steps
        _add_samples!(state, gradient, phase, columns, loss_slope, last(steps))
        _add_crossings!(state, gradient, phase, columns, pulls, last(steps))
        for k in length(steps):-1:2
            _take_step_back!(
                momentum, state, gradient, μ, phase.equations, run.solution, columns,
                steps[k - 1], steps[k],
            )
            state .= phase.equations.mass .* momentum
            # At the start of a phase, the samples are those of the phase before.
            k == 2 && phase !== first(run.phases) && continue
            _add_samples!(state, gradient, phase, columns, loss_slope, steps[k - 1])
            _add_crossings!(state, gradient, phase, columns, pulls, steps[k - 1])
        end
        if phase !== first(run.phases)
            pull = LinearAlgebra.dot(momentum, phase.jump)
            gradient .+= pull .* [_get_planned_move(c, phase.phase) for c in columns]
            crossing = _find_crossing(phase.phase)
            isnothing(crossing) ||
                (pulls[crossing] = get(pulls, crossing, 0.0) + pull)
        end
        state[phase.phase.resets] .= 0.0
    end
    for (k, column) in enumerate(columns)
        rows, x0 = _get_start(column)
        gradient[k] += LinearAlgebra.dot(view(state, rows), x0)
    end
    return gradient
end

function _add_samples!(state, gradient, phase::PhaseSteps, columns, loss_slope, t)
    for (; row, column, output, x, slope) in get(phase.samples, t, ())
        weight = loss_slope[row, column]
        view(state, output.ix) .+= weight .* slope
        for (k, parameter) in enumerate(columns)
            gradient[k] += weight * _get_slope(output, parameter, phase.phase, x, t)
        end
    end
    return
end

function _add_crossings!(state, gradient, phase::PhaseSteps, columns, pulls, t)
    for (; crossing, margin, x, slope, rate) in get(phase.crossings, t, ())
        weight = -pulls[crossing] / rate
        view(state, margin.ix) .+= weight .* slope
        for (k, column) in enumerate(columns)
            gradient[k] += weight * _get_slope(margin, column, phase.phase, x, t)
        end
    end
    return
end

"""
Transpose of one step: from the slope with respect to `S` at its end to the slope with respect to
the `momentum` `M S` at its start.
"""
function _take_step_back!(
    momentum,
    state,
    gradient,
    μ,
    equations::StageEquations,
    solution,
    columns,
    t,
    t_next,
)
    h = t_next - t
    fill!(momentum, 0.0)
    for j in length(STAGE_TIMES):-1:1
        t_stage = _set_stage!(equations, solution, t, t_next, j)
        weight = zeros(length(momentum))
        for l in (j + 1):length(STAGE_TIMES)
            weight .+= h * STAGE_WEIGHTS[l][j] .* μ[l]
        end
        LinearAlgebra.mul!(μ[j], equations.J', weight)
        j == length(STAGE_TIMES) && (μ[j] .+= state)
        PNM.tsolve!(equations.factors, μ[j])
        weight .+= h * STAGE_DIAGONAL .* μ[j]
        for (k, column) in enumerate(columns)
            derivative = _get_local_derivative(column, equations, t_stage)
            gradient[k] += LinearAlgebra.dot(view(weight, column.rows), derivative)
        end
        momentum .+= μ[j]
    end
    return
end
