# State with the angle of a rotor or of a grid-forming inverter, or `nothing` without one. The PLL
# of a grid-following inverter follows the voltage of the network, so its angle does not count.
_get_angle_state(wrapper::DynamicWrapper) =
    get(get_global_index(wrapper), :δ, get(get_global_index(wrapper), :θ_oc, nothing))
_get_angle_state(wrapper::DynamicWrapper{PSY.PeriodicVariableSource}) =
    get_global_index(wrapper)[:θt]

_get_angle(wrapper::DynamicWrapper, x) = x[_get_angle_state(wrapper)]
_get_angle(wrapper::StaticWrapper{PSY.Source}, x) = get_θ_ref(wrapper)

_get_units_with_angle(inputs::SimulationInputs) = [
    filter(!isnothing ∘ _get_angle_state, get_dynamic_injectors(inputs))
    filter(_is_infinite_source, get_static_injectors(inputs))
]

"""
Angle that the phase shifts of the transformers add to the voltage of each bus, relative to the
first bus of its island at the start. A loop with a phase shifter has no unique angle, so it gives
a warning, and the result is that of the path with the fewest branches.
"""
function _get_phase_shifts(inputs::SimulationInputs)
    nr, lookup = get_network_reduction_data(inputs), get_lookup(inputs)
    neighbors = [Tuple{Int, Float64}[] for _ in 1:get_bus_count(inputs)]
    # The maps have the static and the dynamic branches.
    maps = (PNM.get_reverse_direct_branch_map(nr), PNM.get_reverse_parallel_branch_map(nr))
    for (branch, (from, to)) in Iterators.flatten(maps)
        shift = PNM.get_equivalent_shift(PNM.equivalent_branch(branch, nr))
        push!(neighbors[lookup[from]], (lookup[to], -shift))
        push!(neighbors[lookup[to]], (lookup[from], shift))
    end
    shifts = fill(NaN, length(neighbors))
    around_loop = 0.0
    for start in eachindex(shifts)
        isnan(shifts[start]) || continue
        shifts[start] = 0.0
        queue = [start]
        for bus in queue, (neighbor, step) in neighbors[bus]
            if isnan(shifts[neighbor])
                shifts[neighbor] = shifts[bus] + step
                push!(queue, neighbor)
            end
            difference = rem2pi(shifts[bus] + step - shifts[neighbor], RoundNearest)
            around_loop = max(around_loop, abs(difference))
        end
    end
    around_loop > 1e-3 &&
        @warn "The phase shifts of the transformers do not add to zero around a loop, so the angle between two units has no unique value. The difference that `angle_limit` limits can be off by up to $(round(rad2deg(around_loop); digits = 1)) degrees for each such loop."
    return shifts
end

# Sizes of the entries between the buses in the static Ybus
function _get_mutual_admittances(inputs::SimulationInputs)
    n = get_bus_count(inputs)
    ybus = get_ybus(inputs)
    return abs.(ybus[1:n, 1:n]) + abs.(ybus[1:n, (n + 1):(2 * n)])
end

"""
Number of the island of each bus. `largest` has the largest size that each entry of
`_get_mutual_admittances` had: a trip leaves a rounding error of it.
"""
function _find_islands(
    inputs::SimulationInputs,
    largest::SparseArrays.SparseMatrixCSC{Float32, Int},
)
    arcs = [
        (i, j) for (i, j, y) in
        zip(SparseArrays.findnz(_get_mutual_admittances(inputs))...) if
        y > 4 * eps(Float32) * largest[i, j]
    ]
    for branch in get_dynamic_branches(inputs)
        push!(arcs, (get_bus_ix_from(branch), get_bus_ix_to(branch)))
    end
    islands = collect(1:get_bus_count(inputs))
    root(i) = islands[i] == i ? i : (islands[i] = root(islands[i]))
    for (i, j) in arcs
        islands[root(i)] = root(j)
    end
    return root.(eachindex(islands))
end

"""
Callback that stops the run when the largest difference of the angles in an island passes
`angle_limit`, and then sets `loss` to the time and the two units.
"""
function _get_synchronism_callback(sim::Simulation, angle_limit::Real, loss::Ref)
    angle_limit > 0.0 || throw(
        IS.ConflictingInputsError(
            "The `angle_limit` must be larger than zero, and it is $angle_limit.",
        ),
    )
    isinf(angle_limit) && return nothing
    inputs = get_simulation_inputs(sim)
    units = _get_units_with_angle(inputs)
    length(units) < 2 && throw(
        IS.ConflictingInputsError(
            "The `angle_limit` needs two units with an angle, and the system has $(length(units)). Machines, grid-forming inverters and sources have one.",
        ),
    )
    shifts = _get_phase_shifts(inputs)[get_bus_ix.(units)]
    # The angles at the start can differ by whole turns, which are not a loss of synchronism.
    start = [_get_angle(unit, get_initial_conditions(sim)) for unit in units] .- shifts
    offsets = shifts .+ 2π .* round.((start .- first(start)) ./ 2π)
    largest = _get_mutual_admittances(inputs)
    islands = _find_islands(inputs, largest)
    n_changes = length(sim.event_queue.made)
    function check(u, t, integrator)
        if length(sim.event_queue.made) != n_changes
            n_changes = length(sim.event_queue.made)
            largest = max.(largest, _get_mutual_admittances(inputs))
            islands = _find_islands(inputs, largest)
        end
        connected = filter(k -> get_connection_status(units[k]) > 0.0, eachindex(units))
        angles = [_get_angle(unit, u) for unit in units] .- offsets
        difference = angle_limit
        for island in unique(islands[get_bus_ix(units[k])] for k in connected)
            members = filter(k -> islands[get_bus_ix(units[k])] == island, connected)
            (high, ahead), (low, behind) =
                findmax(angles[members]), findmin(angles[members])
            high - low > difference || continue
            difference = high - low
            names = PSY.get_name.((units[members[ahead]], units[members[behind]]))
            loss[] = (time = t, units = names)
        end
        return difference > angle_limit
    end
    return SciMLBase.DiscreteCallback(check, SciMLBase.terminate!)
end

"""
    critical_clearing_time(
        perturbations::Function,
        ::Type{<:SimulationModel},
        system::PowerSystems.System,
        solver,
        tspan::NTuple{2, Float64},
        interval::NTuple{2, Float64};
        tolerance = 1e-3,
        angle_limit = π,
        kwargs...,
    )

Longest time to clear a fault without a loss of synchronism, by bisection. The result is
`(stable = t1, unstable = t2)`: the largest clearing time with a stable run and the smallest one
with an unstable run, at most `tolerance` apart.

`perturbations(t)` returns the perturbations for the clearing time `t`, as one perturbation
or a vector. It decides what `t` is: here it is the duration of the fault, which a line trip clears:

```julia
critical_clearing_time(ResidualModel, sys, IDA(), (0.0, 10.0), (0.05, 0.5)) do t
    [BusFault(1.0, 1.0 + t, 102; x = 1e-4), BranchTrip(1.0 + t, Line, "line")]
end
```

A run is stable if the largest difference of the angles in an island does not pass `angle_limit`
before the end of `tspan`. See `angle_limit` in [`execute!`](@ref) for the units that count.

- The angles are without the phase shifts of the transformers. A phase shifter in a loop gives a warning, because the angle between two units then depends on the path.
- Two islands that connect again after their angles moved apart by more than the limit are a loss of synchronism, also in phase after a full turn.
- A longer run can find a later loss of synchronism, so use a `tspan` with some swings after the fault.
- It does not see a voltage collapse, or another problem that leaves the angles together.
- The bisection finds one limit. It assumes that all shorter clearing times are stable, and all longer ones not.

It is an error if the run is unstable at the start of `interval` or stable at its end, and if a run
does not build, its solver fails, or a callback stops it before the end of `tspan`.

# Arguments:

- `perturbations::Function` : Function of the clearing time that returns the perturbations
- `::SimulationModel` : [`ResidualModel`](@ref) or [`MassMatrixModel`](@ref)
- `system` : [`PowerSystems.System`](@extref). It does not change
- `solver` : Solver of [`execute!`](@ref)
- `tspan::NTuple{2, Float64}` : Time span of each run
- `interval::NTuple{2, Float64}` : A stable and an unstable clearing time, in seconds
- `tolerance::Float64` : Default `1e-3`. Largest difference of the two times in the result, in seconds
- `angle_limit::Float64` : Default `π`, 180 degrees. Limit of the angle difference, in rad
- Additional keyword arguments go to [`Simulation`](@ref) or to [`execute!`](@ref)
"""
function critical_clearing_time(
    perturbations::Function,
    ::Type{T},
    system::PSY.System,
    solver,
    tspan::NTuple{2, Float64},
    (stable, unstable)::NTuple{2, Float64};
    tolerance = 1e-3,
    angle_limit = π,
    kwargs...,
) where {T <: SimulationModel}
    check_kwargs(
        kwargs,
        [SIMULATION_ACCEPTED_KWARGS; EXECUTE_ACCEPTED_KWARGS],
        "critical_clearing_time",
    )
    unstable > stable || throw(
        IS.ConflictingInputsError(
            "The end of the interval of clearing times must be larger than its start, and they are $unstable and $stable.",
        ),
    )
    tolerance > 0.0 || throw(
        IS.ConflictingInputsError(
            "The tolerance of the clearing time must be larger than zero, and it is $tolerance.",
        ),
    )
    select(names) = Dict(name => value for (name, value) in kwargs if name in names)
    folder = mktempdir()
    # Julia deletes `folder` at its exit, so an error keeps a copy.
    fail(time, reason, found) = error(
        "The simulation with the clearing time $time $reason. $(found)See the log in $(cp(folder, mktempdir(; cleanup = false); force = true)).",
    )
    # Each run needs its own build, because its perturbations change the inputs of the model.
    function is_stable(time, found = "")
        sim = Simulation(
            T,
            system,
            folder,
            tspan,
            perturbations(time);
            select(SIMULATION_ACCEPTED_KWARGS)...,
        )
        sim.status == BUILT || fail(time, "did not build", found)
        status = execute!(sim, solver; angle_limit, select(EXECUTE_ACCEPTED_KWARGS)...)
        status == SIMULATION_FINALIZED ||
            fail(time, "failed, which is not a loss of synchronism", found)
        results = read_results(sim)
        isnothing(get_loss_of_synchronism(results)) || return false
        get_solution(results).retcode == SciMLBase.ReturnCode.Terminated &&
            fail(time, "stopped before the end of the time span", found)
        return true
    end
    is_stable(stable) || throw(
        IS.ConflictingInputsError(
            "The system is already unstable at the smallest clearing time $stable. Use an interval that starts earlier.",
        ),
    )
    return _without_solver_advice() do
        is_stable(unstable) && throw(
            IS.ConflictingInputsError(
                "The system is still stable at the largest clearing time $unstable. Use an interval that ends later, or a longer time span.",
            ),
        )
        # Two neighboring numbers have no time between them
        while unstable - stable > max(tolerance, eps(unstable))
            middle = (stable + unstable) / 2
            found = "The runs before it put the critical clearing time between $stable and $unstable. "
            is_stable(middle, found) ? (stable = middle) : (unstable = middle)
        end
        return (; stable, unstable)
    end
end
