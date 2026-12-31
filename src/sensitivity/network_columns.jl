# Parts of the equations that contain a parameter of a load or a branch

_get_difference(up, down, step, rows, inputs::SimulationInputs) =
    _clear_held!((up .- down) ./ 2step, rows, inputs)

# A dead island holds its variables, so their equations have no derivative.
function _clear_held!(values, rows, inputs::SimulationInputs)
    for (ix, _) in get_network_islands(inputs).held
        values[rows .== ix] .= 0.0
    end
    return values
end

_check_changes(::Any, changes) = nothing

########################################### Loads ###########################################

"""
The load of a parameter alone, with the parameter a small step up and down.
"""
struct LoadColumn <: SensitivityColumn
    load::PSY.ElectricLoad
    up::StaticLoadWrapper
    down::StaticLoadWrapper
    step::Float64
    # Place of the loads of the bus in the list of loads
    index::Int
    rows::Vector{Int}
end

_get_load_variants(load::PSY.ElectricLoad, p, op::OperatingPoint, bus_ix::Int) =
    _get_variants(load, p) do
        return StaticLoadWrapper(PSY.get_bus(load), PSY.ElectricLoad[load], op, bus_ix)
    end

function _get_load_current(wrapper::StaticLoadWrapper, V_R, V_I)
    current_r, current_i = zeros(1), zeros(1)
    mdl_zip_load!(V_R, V_I, current_r, current_i, wrapper)
    return [current_r[1], current_i[1]]
end

function _make_direct_column(sim::Simulation, load::PSY.ElectricLoad, p)
    inputs = get_simulation_inputs(sim)
    index = _find_zip_load_ix(inputs, load)
    wrapper = get_static_loads(inputs)[index]
    bus_ix = get_bus_ix(wrapper)
    any(bus -> bus.bus_ix == bus_ix, get_differentiated_buses(inputs)) &&
        _throw_no_derivative(
            p,
            "its bus has no capacitance, so a small step changes the equations of the bus",
        )
    variants = _get_load_variants(load, p, get_operating_point(inputs), bus_ix)
    return LoadColumn(load, variants..., index, get_element_ix(wrapper, inputs))
end

# The number that a perturbation set does not follow the parameter.
_hold_term!(variant::StaticLoadWrapper, ::PSY.ElectricLoad, term, value) =
    setproperty!(variant, term, value)
_hold_term!(variant::StaticLoadWrapper, ::PSY.ExponentialLoad, term, value) =
    setproperty!(only(get_exp_params(variant)), term, value)

function _get_local_derivative(
    (; load, up, down, step, index, rows)::LoadColumn,
    (; inputs, set_values)::Phase, x, f, mass, t,
)
    haskey(get_tripped_loads(inputs), _load_key(load)) && return zeros(length(rows))
    wrapper = get_static_loads(inputs)[index]
    currents = map((up, down)) do variant
        held = _copy_terms(variant)
        for (type, name, term) in set_values
            (type, name) == _load_key(load) || continue
            _hold_term!(held, load, term, _get_load_terms(inputs, wrapper, load)[term])
        end
        return _get_load_current(held, x[rows]...)
    end
    return _get_difference(currents..., step, rows, inputs)
end

# Copy of a load wrapper with its own terms, and the same bus and loads
_copy_terms(wrapper::StaticLoadWrapper) = StaticLoadWrapper(
    (getfield(wrapper, k) for k in 1:9)...,
    deepcopy(get_exp_params(wrapper)),
    get_exp_names(wrapper),
    get_loads(wrapper),
    get_bus_ix(wrapper),
)

########################################## Branches #########################################

"""
A static branch with a parameter a small step up and down, with the data of the `System`.
"""
struct BranchColumn <: SensitivityColumn
    branch::PSY.ACBranch
    present::BranchState
    up::BranchState
    down::BranchState
    step::Float64
    rows::Vector{Int}
end

"""
The same for a dynamic branch. Its capacitance is in the mass matrix of its buses.
"""
struct DynamicBranchColumn <: SensitivityColumn
    up::BranchWrapper
    down::BranchWrapper
    x0::Vector{Float64}
    mass::Vector{Float64}
    step::Float64
    rows::Vector{Int}
end

function _make_direct_column(sim::Simulation, branch::PSY.ACBranch, p)
    inputs = get_simulation_inputs(sim)
    lookup, nr = get_lookup(inputs), get_network_reduction_data(inputs)
    _is_merged(branch, lookup) &&
        _throw_no_derivative(p, "both ends of the branch are at one bus of the network")
    wrappers = get_dynamic_branches(inputs)
    index = findfirst(wrapper -> get_branch(wrapper) === branch, wrappers)
    isnothing(index) || return _make_dynamic_column(sim, wrappers[index], p)
    from, to = map(bus -> lookup[PSY.get_number(bus)], _get_ends(branch))
    n = get_bus_count(inputs)
    present = _get_data_state(branch, nr)
    variants = _get_variants(() -> _get_data_state(branch, nr), branch, p)
    column = BranchColumn(branch, present, variants..., [from, to, from + n, to + n])
    _check_changes(column, sim.perturbations)
    return column
end

function _check_changes(column::BranchColumn, changes)
    any(_replaces_network, changes) || return
    throw(
        IS.ConflictingInputsError(
            "The parameters of $(PSY.get_name(column.branch)) have no sensitivity: the new network of a NetworkSwitch does not follow them. Use a BranchTrip or a BranchImpedanceChange.",
        ),
    )
end

"""
States of the branch in a phase, with the parameter a small step up and down.
"""
function _get_phase_states((; branch, present, up, down)::BranchColumn, inputs)
    key = (typeof(branch), PSY.get_name(branch))
    entries = get(get_changed_branches(inputs), key, present.entries)
    changed = BranchState(entries, present.tap, "")
    # A trip or a new multiplier is a factor on the series admittance.
    factor = real(_get_series_admittance(changed) / _get_series_admittance(present))
    return if _is_out(changed)
        _scale_series.((up, down), 0.0)
    else
        _scale_series.((up, down), factor)
    end
end

function _get_local_derivative(column::BranchColumn, (; inputs)::Phase, x, f, mass, t)
    (; step, rows) = column
    V_from, V_to = complex(x[rows[1]], x[rows[3]]), complex(x[rows[2]], x[rows[4]])
    currents = map(_get_phase_states(column, inputs)) do (; entries)
        Y11, Y12, Y21, Y22 = entries
        I_from, I_to = -(Y11 * V_from + Y12 * V_to), -(Y21 * V_from + Y22 * V_to)
        return [real(I_from), real(I_to), imag(I_from), imag(I_to)]
    end
    return _get_difference(currents..., step, rows, inputs)
end

# The only output that contains a parameter of a branch is its own current.
function _get_slope(output::OutputFunction, column::BranchColumn, (; inputs)::Phase, x, t)
    output.device === column.branch || return 0.0
    V_from, V_to = complex(x[column.rows[1]], x[column.rows[3]]),
    complex(x[column.rows[2]], x[column.rows[4]])
    up, down = map(_get_phase_states(column, inputs)) do state
        return _get_series_current(state, V_from, V_to)
    end
    return (up - down) / (2 * column.step)
end

function _make_dynamic_column(sim::Simulation, old::BranchWrapper, p)
    inputs = get_simulation_inputs(sim)
    branch, nr = get_branch(old), get_network_reduction_data(inputs)
    up, down, step = _get_variants(branch, p) do
        return BranchWrapper(
            branch,
            PNM.equivalent_branch(branch, nr),
            get_bus_ix_from(old),
            get_bus_ix_to(old),
            first(get_ix_range(old)),
            first(get_ode_ouput_range(old)),
            get_system_base_power(old),
            get_system_base_frequency(old),
        )
    end
    PSY.get_states(up) == PSY.get_states(down) == PSY.get_states(old) ||
        _throw_no_derivative(p, "a small step changes the states of the dynamic branch")
    op, rows = get_operating_point(inputs), get_element_ix(old, inputs)
    difference(f) = (f(up) .- f(down)) ./ 2step
    n_states = length(PSY.get_states(old))
    # The buses have the capacitances of the branch, as in `_adjust_states!`.
    dC =
        imag.(difference(w -> collect(get_bus_shunts(w)))) ./
        (2π * get_system_base_frequency(old))
    return DynamicBranchColumn(
        up,
        down,
        difference(wrapper -> initialize_dynamic_device!(wrapper, op)),
        [zeros(n_states); dC[1]; dC[1]; dC[2]; dC[2]],
        step,
        rows,
    )
end

_get_start(column::DynamicBranchColumn) = (get_ix_range(column.up), column.x0)

function _get_local_derivative(column::DynamicBranchColumn, phase::Phase, x, f, mass, t)
    (; up, down, step, rows) = column
    values = _get_difference(
        _get_branch_equations(up, phase.inputs, x),
        _get_branch_equations(down, phase.inputs, x),
        step, rows, phase.inputs,
    )
    return _subtract_mass!(values, column, f, mass)
end

"""
The equations of a dynamic branch alone: those of its states, and its currents into its two buses.
"""
function _get_branch_equations(branch::BranchWrapper, inputs::SimulationInputs, x)
    ω_ix = get_global_vars_update_pointers(inputs)[GLOBAL_VAR_SYS_FREQ_INDEX]
    ω_sys = iszero(ω_ix) ? 1.0 : x[ω_ix]
    ix = get_element_ix(branch, inputs)
    n_states = PSY.get_n_states(branch)
    voltages = x[ix[(n_states + 1):end]]
    ode = zeros(n_states)
    currents = [zeros(1) for _ in 1:4]
    mdl_branch_ode!(x[ix[1:n_states]], ode, voltages..., currents..., ω_sys, branch)
    ends = zip((get_bus_ix_from(branch), get_bus_ix_to(branch)), get_bus_shunts(branch))
    for (k, (bus_ix, y)) in enumerate(ends)
        current_r, current_i = currents[2k - 1], currents[2k]
        # `network_model` has the shunts at nominal frequency.
        I = y * complex(voltages[2k - 1], voltages[2k])
        current_r .-= real(I)
        current_i .-= imag(I)
        any(bus -> bus.bus_ix == bus_ix, get_differentiated_buses(inputs)) || continue
        current_r .*= BALANCE_GAIN
        current_i .*= BALANCE_GAIN
        mdl_current_derivative!(current_r, current_i, ode, branch, bus_ix)
    end
    return [ode; reduce(vcat, currents)]
end
