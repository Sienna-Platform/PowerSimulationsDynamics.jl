# Steps of the linear equations of the sensitivities along a finished run

# Diagonally implicit method of order 3 with three stages: R. Alexander, "Diagonally implicit
# Runge-Kutta methods for stiff O.D.E.'s", SIAM J. Numer. Anal. 14 (1977). All the stages have the
# same coefficient on the diagonal, and the last stage is the end of the step.
const STAGE_DIAGONAL = 0.4358665215084589994
const STAGE_TIMES = (STAGE_DIAGONAL, (1 + STAGE_DIAGONAL) / 2, 1.0)
const STAGE_WEIGHTS = (
    (STAGE_DIAGONAL, 0.0, 0.0),
    ((1 - STAGE_DIAGONAL) / 2, STAGE_DIAGONAL, 0.0),
    (
        -(6 * STAGE_DIAGONAL^2 - 16 * STAGE_DIAGONAL + 1) / 4,
        (6 * STAGE_DIAGONAL^2 - 20 * STAGE_DIAGONAL + 5) / 4,
        STAGE_DIAGONAL,
    ),
)

# A step of the run that ends this close to a sample or an event is not a step of the sensitivities.
const MIN_STEP = 1e-6

"""
Times of the steps in a phase: the samples, and each step of the run in `substeps` equal parts, or in
more of them so that none is longer than `max_step`.
"""
function _get_step_times(
    phase::Phase,
    solution,
    samples::Vector{Float64},
    max_step,
    substeps,
)
    (; start, stop) = phase
    # A sample keeps its place, also close to an event
    fixed = sort!(unique([start; filter(t -> start < t < stop, samples); stop]))
    times = [first(fixed)]
    for (a, b) in zip(fixed, fixed[2:end])
        inner = filter(t -> a + MIN_STEP < t < b - MIN_STEP, solution.t)
        for t in [unique(inner); b]
            t0 = last(times)
            n = max(substeps, ceil(Int, (t - t0) / max_step))
            append!(times, t0 .+ (t - t0) .* (1:(n - 1)) ./ n)
            push!(times, t)
        end
    end
    return times
end

"""
The equations of a phase at one stage of a step: the state `x` of the run, `f(x)`, the Jacobian `J`
and the factors of `M - h γ J`.
"""
struct StageEquations
    phase::Phase
    mass::Vector{Float64}
    x::Vector{Float64}
    f::Vector{Float64}
    J::SparseArrays.SparseMatrixCSC{Float64, Int}
    W::SparseArrays.SparseMatrixCSC{Float64, Int}
    # Places of the diagonal and of the entries of `J` in the values of `W`
    diagonal::Vector{Int}
    entries::Vector{Int}
    factors::PNM.LinearSolverCache
end

function StageEquations(phase::Phase)
    x = copy(phase.x_start)
    J = copy(phase.jacobian!.Jv)
    n = length(x)
    # The pattern of `W` has the diagonal too, and not only the entries that are not zero now
    pattern = SparseArrays.SparseMatrixCSC(
        n, n, copy(SparseArrays.getcolptr(J)), copy(SparseArrays.rowvals(J)),
        ones(SparseArrays.nnz(J)),
    )
    W = pattern + SparseArrays.sparse(1:n, 1:n, ones(n))
    find_entry(row, column) =
        only(
            k for k in SparseArrays.nzrange(W, column) if SparseArrays.rowvals(W)[k] == row
        )
    entries = [
        find_entry(SparseArrays.rowvals(J)[k], column) for column in 1:n for
        k in SparseArrays.nzrange(J, column)
    ]
    return StageEquations(
        phase,
        Vector{Float64}(LinearAlgebra.diag(get_mass_matrix(phase.inputs))),
        x,
        similar(x),
        J,
        W,
        [find_entry(i, i) for i in 1:n],
        entries,
        PNM.LinearSolverCache(PNM.linear_solver_backend("KLU"), W),
    )
end

# The events are at the ends of the phase, where the solution has two values.
function _get_state!(x, phase::Phase, solution, t)
    if t >= phase.stop
        x .= phase.x_stop
    elseif t <= phase.start
        x .= phase.x_start
    else
        solution(x, t)
    end
    return x
end

function _set_state!(equations::StageEquations, solution, t)
    (; phase, x, f) = equations
    _get_state!(x, phase, solution, t)
    phase.f!(f, x, t)
    return
end

"""
Move the equations to the stage number `stage` of a step, and factor its matrix.
"""
function _set_stage!(equations::StageEquations, solution, t0, t1, stage::Int)
    (; phase, mass, x, J, W, diagonal, entries, factors) = equations
    h = t1 - t0
    # The sum can miss the end of the phase by a rounding error.
    t = stage == length(STAGE_TIMES) ? t1 : t0 + STAGE_TIMES[stage] * h
    _set_state!(equations, solution, t)
    phase.jacobian!(J, x, phase.inputs, t)
    values = SparseArrays.nonzeros(W)
    fill!(values, 0.0)
    view(values, entries) .= -h * STAGE_DIAGONAL .* SparseArrays.nonzeros(J)
    view(values, diagonal) .+= mass
    PNM.factor!(factors, W)
    return
end

"""
Give a variant of a device the inputs, the connection and the sides that the device has in a phase.
The `references` that a perturbation set are also those of the variant.
"""
function _follow!(variant::DynamicWrapper, wrapper::DynamicWrapper, references)
    variant.connection_status[] = wrapper.connection_status[]
    for name in fieldnames(InputOffsets)
        offsets = get_input_offsets(wrapper)
        setfield!(get_input_offsets(variant), name, getfield(offsets, name))
    end
    for (name, signal) in references
        name == PSY.get_name(wrapper) || continue
        getfield(variant, signal)[] = getfield(wrapper, signal)[]
    end
    blocks = _get_switched_components(get_device(wrapper))
    for (new, old) in zip(_get_switched_components(get_device(variant)), blocks)
        _hold_sides!(variant, new, _get_sides(wrapper, old))
    end
    return
end

"""
The equations of one device in the `rows` of the system.
"""
function _get_local_equations(variant::DynamicWrapper, rows, index, phase::Phase, x)
    (; inputs, references) = phase
    wrapper = get_dynamic_injectors(inputs)[index]
    _follow!(variant, wrapper, references)
    (; ode, current) = _evaluate_device(variant, inputs, x)
    if any(bus -> wrapper in bus.injectors, get_differentiated_buses(inputs))
        current .*= BALANCE_GAIN
        states = view(x, get_ix_range(variant))
        balance_r, balance_i = view(current, 1:1), view(current, 2:2)
        mdl_current_derivative!(balance_r, balance_i, states, ode, variant)
    end
    values = [ode; current]
    if length(rows) > length(values)
        center = get_inertia_center(inputs)
        is_other(speed) = speed.ix ∉ get_ix_range(variant)
        speeds = [filter(is_other, center.speeds); _get_frame_speeds(variant)]
        push!(values, _get_center_speed(InertiaCenter(center.ix, speeds), x))
    end
    # A dead island holds its variables.
    for (ix, _) in get_network_islands(inputs).held
        values[rows .== ix] .= 0.0
    end
    return values
end

"""
Derivative of the equations with respect to a parameter, in the `rows` of its column. The unknowns
are `M dx/dp`, so a parameter of the mass matrix `M` adds `-dM/dp dx/dt`.
"""
function _get_local_derivative(column::DeviceColumn, phase::Phase, x, f, mass)
    (; up, down, rows, index, step) = column
    values =
        (
            _get_local_equations(up, rows, index, phase, x) .-
            _get_local_equations(down, rows, index, phase, x)
        ) ./ 2step
    for (k, slope) in enumerate(column.mass)
        iszero(slope) || (values[k] -= slope * f[rows[k]] / mass[rows[k]])
    end
    return values
end

_get_local_derivative(column, (; phase, x, f, mass)::StageEquations) =
    _get_local_derivative(column, phase, x, f, mass)

################################### Outputs at the samples ##################################

"""
The functions of the outputs in one phase of a run. A device has zero outputs after its trip.
"""
function _make_outputs(sim::Simulation, (; inputs, x_start, start)::Phase, outputs)
    count_changes() = count(<=(start) ∘ first, sim.event_queue.made)
    tripped = Set(
        PSY.get_name(w) for
        w in get_dynamic_injectors(inputs) if get_connection_status(w) < 1.0
    )
    return map(outputs) do output
        output.component in tripped && return OutputFunction(x -> zero(eltype(x)), Int[])
        return _output_function(sim, x_start, output, inputs, count_changes)
    end
end

"""
Slope of an output with respect to the variables that it reads.
"""
function _get_slope(output::OutputFunction, x::Vector{Float64})
    function get_value(values::AbstractVector{T}) where {T}
        y = Vector{T}(x)
        y[output.ix] .= values
        return output(y)
    end
    return ForwardDiff.gradient(get_value, x[output.ix])
end

"""
Slope of an output with respect to a parameter, with constant states. Only the outputs of the device
of the parameter have one.
"""
function _get_slope(output::OutputFunction, column::DeviceColumn, phase::Phase, x, t)
    (; inputs, references) = phase
    update_input_signals!(inputs, t)
    wrapper = get_dynamic_injectors(inputs)[column.index]
    output.device === wrapper || return 0.0
    up, down = map((column.up, column.down)) do variant
        _follow!(variant, wrapper, references)
        return output.f(variant, x)
    end
    return (up - down) / (2 * column.step)
end

"""
Value of the output number `column` at the time number `row`, and its slope at the state `x`.
"""
struct Sample
    row::Int
    column::Int
    output::OutputFunction
    x::Vector{Float64}
    value::Float64
    slope::Vector{Float64}
end

"""
A phase with the steps and the samples in it.
"""
struct PhaseSteps
    phase::Phase
    equations::StageEquations
    steps::Vector{Float64}
    samples::Dict{Float64, Vector{Sample}}
end

"""
What both directions of the sensitivities need: a run with its phases, steps and samples.
"""
struct SensitivityRun{S}
    phases::Vector{PhaseSteps}
    solution::S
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
    all_steps = map(phases) do phase
        equations = StageEquations(phase)
        steps = _get_step_times(phase, solution, times, max_step, substeps)
        # A sample at an event is the value before it.
        is_first = phase === first(phases)
        rows = findall(times) do t
            return phase.start < t <= phase.stop || (is_first && t == phase.start)
        end
        functions = _make_outputs(sim, phase, outputs)
        samples = Dict{Float64, Vector{Sample}}()
        for row in rows
            # A signal can have another value at each time.
            _set_state!(equations, solution, times[row])
            x = copy(equations.x)
            samples[times[row]] = [
                Sample(row, column, output, x, output(x), _get_slope(output, x))
                for
                (column, output) in enumerate(functions)
            ]
        end
        return PhaseSteps(phase, equations, steps, samples)
    end
    return SensitivityRun(all_steps, solution)
end
