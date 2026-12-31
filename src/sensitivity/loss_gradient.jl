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
    get_loss_gradient(sims::AbstractVector{<:Simulation}, solver, parameters, outputs, loss; kwargs...)

Run several simulations in parallel, for example one for each fault, and return the value and the
gradient of the loss of each one as `(values, gradients)`. `gradients` has a row for each entry of the
gradient and a column for each simulation, so the gradient of the sum of the losses is
`vec(sum(gradients; dims = 2))`.

`loss` is one function for all the simulations, or a vector with a function for each one. The functions
run at the same time, so they must not write in the same array. The other arguments are those of one
simulation.

Start Julia with threads, for example `julia --threads=8 --gcthreads=4,1`. The results do not depend
on their number.

# Example

```julia
sims = [Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 2.0), fault) for fault in faults]
values, gradients = get_loss_gradient(sims, Rodas5P(), parameters, outputs, loss; saveat = 0.1)
```

Build the simulations one after the other, as here: two builds from one `System` at the same time can
stop Julia.
"""
function get_loss_gradient(
    sims::AbstractVector{<:Simulation},
    solver,
    parameters::AbstractVector,
    outputs::AbstractVector,
    loss;
    kwargs...,
)
    isempty(sims) && throw(ArgumentError("There is no simulation to run."))
    allunique(objectid(get_system(sim)) for sim in sims) || throw(
        IS.ConflictingInputsError(
            "Two simulations have the same `System`, so they cannot run at the same time. Build each one with `Simulation`, which copies the `System`.",
        ),
    )
    tasks = map(sims, _get_losses(loss, length(sims))) do sim, sim_loss
        Threads.@spawn try
            get_loss_gradient(sim, solver, parameters, outputs, sim_loss; kwargs...)
        catch e
            CapturedException(e, catch_backtrace())
        end
    end
    results = fetch.(tasks)
    foreach(_check_gradient, results, 1:length(sims))
    return first.(results), reduce(hcat, last.(results))
end

_get_losses(loss, count::Int) = fill(loss, count)
function _get_losses(losses::AbstractVector, count::Int)
    length(losses) == count || throw(
        IS.ConflictingInputsError(
            "There are $count simulations and $(length(losses)) losses. Give one loss for all, or one for each simulation.",
        ),
    )
    return losses
end

_check_gradient(::Tuple, ::Int) = nothing
function _check_gradient(failure::CapturedException, k::Int)
    @error "The simulation number $k has no gradient" exception =
        (failure.ex, failure.processed_bt)
    throw(failure.ex)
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
