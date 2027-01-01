# Parts of the equations and of the start that contain the operating point of the power flow

"""
One number of an operating point. The `table` is `:voltages` or `:powers`, and the `part` is 1 or 2.
"""
struct PointEntry
    table::Symbol
    key::Union{Int, Tuple{DataType, String}}
    part::Int
end
_get_entry(op::OperatingPoint, (; table, key, part)::PointEntry) =
    getfield(op, table)[key][part]

# Step of the numbers of the operating point, in per unit or radians
const POINT_STEP = 1e-5

"""
Copy of an operating point with some of its numbers moved by `step`.
"""
function _move_point(op::OperatingPoint, entries, step)
    new = OperatingPoint(copy(op.voltages), copy(op.powers), op.constant_power_loads)
    for (; table, key, part) in entries
        values = getfield(new, table)
        values[key] = Base.setindex(values[key], values[key][part] + step, part)
    end
    return new
end

"""
Derivative of `f(op)` with respect to some numbers of the operating point that move together.
"""
function _get_point_derivative(f, op::OperatingPoint, entries)
    up, down = map(h -> f(_move_point(op, entries, h)), (POINT_STEP, -POINT_STEP))
    return (up .- down) ./ (2 * POINT_STEP)
end

# The voltage of the bus and the power of a device
function _get_point_entries(op::OperatingPoint, device::PSY.StaticInjection)
    bus, key = PSY.get_number(PSY.get_bus(device)), (typeof(device), PSY.get_name(device))
    entries = [PointEntry(:voltages, bus, part) for part in 1:2]
    haskey(op.powers, key) &&
        append!(entries, [PointEntry(:powers, key, part) for part in 1:2])
    return entries
end

"""
A start of some variables that no equation contains.
"""
struct StartColumn <: SensitivityColumn
    start_rows::Vector{Int}
    x0::Vector{Float64}
    rows::Vector{Int}
end
StartColumn(start_rows, x0) = StartColumn(start_rows, x0, Int[])
_get_start(column::StartColumn) = (column.start_rows, column.x0)
_get_local_derivative(::StartColumn, ::Phase, x, f, mass, t) = Float64[]

"""
Derivative of the internal voltage and angle of a `Source`.
"""
struct SourceColumn <: SensitivityColumn
    V_ref::Float64
    θ_ref::Float64
    # Place of the source in the list of static injectors
    index::Int
    rows::Vector{Int}
end

function _get_local_derivative(
    column::SourceColumn,
    (; inputs, set_values)::Phase, x, f, mass, t,
)
    wrapper = get_static_injectors(inputs)[column.index]
    source = get_device(wrapper)
    is_set(signal) = (typeof(source), PSY.get_name(source), signal) in set_values
    dV = is_set(:V_ref) ? 0.0 : column.V_ref
    dθ = is_set(:θ_ref) ? 0.0 : column.θ_ref
    dE = cis(get_θ_ref(wrapper)) * complex(dV, get_V_ref(wrapper) * dθ)
    dI = dE / _get_thevenin_impedance(wrapper)
    return _clear_held!(collect(reim(dI)), column.rows, inputs)
end

"""
The reference voltage of the loads of a bus. If the power flow holds the loads at constant power, this is
the voltage of the start.
"""
struct LoadReferenceColumn <: SensitivityColumn
    index::Int
    rows::Vector{Int}
end

function _get_local_derivative(
    (; index, rows)::LoadReferenceColumn,
    (; inputs)::Phase, x, f, mass, t,
)
    wrapper = get_static_loads(inputs)[index]
    V_ref = get_V_ref(wrapper)
    # The admittance of a switched shunt does not depend on the reference.
    shunts = filter(_is_admittance, get_loads(wrapper))
    terms = [_zip_load_terms(shunt, V_ref) for shunt in shunts]
    currents = map((POINT_STEP, -POINT_STEP)) do h
        variant = _copy_terms(wrapper)
        variant.P_impedance -= sum(term.P_impedance for term in terms; init = 0.0)
        variant.Q_impedance -= sum(term.Q_impedance for term in terms; init = 0.0)
        set_V_ref!(variant, V_ref + h)
        return _get_load_current(variant, x[rows]...)
    end
    return _get_difference(currents..., POINT_STEP, rows, inputs)
end

_is_admittance(::PSY.ElectricLoad) = false
_is_admittance(::PSY.SwitchedAdmittance) = true

function _make_point_column(sim::Simulation, index::Int, entry::PointEntry)
    inputs = get_simulation_inputs(sim)
    old = get_dynamic_injectors(inputs)[index]
    variants = map((POINT_STEP, -POINT_STEP)) do step
        op = _move_point(get_operating_point(inputs), (entry,), step)
        try
            _start_device(sim, old, _copy_device(get_device(old)), op)
        catch e
            _rethrow_interrupt(e)
            throw(
                IS.ConflictingInputsError(
                    "A PowerFlowSensitivityParameter moves the start of $(PSY.get_name(old)), and it does not start with a small step of it: $(sprint(showerror, e))",
                ),
            )
        end
    end
    return _make_device_column(nothing, variants, POINT_STEP, index, inputs)
end

"""
The columns of the numbers of the operating point that fulfill `is_needed`, each with its number.
"""
function _make_point_columns(is_needed, sim::Simulation)
    inputs = get_simulation_inputs(sim)
    op, n = get_operating_point(inputs), get_bus_count(inputs)
    columns = Pair{PointEntry, SensitivityColumn}[]
    for (index, wrapper) in enumerate(get_dynamic_injectors(inputs))
        entries = _get_point_entries(op, _get_static_device(sim, wrapper))
        for entry in filter(is_needed, entries)
            push!(columns, entry => _make_point_column(sim, index, entry))
        end
    end
    for (index, wrapper) in enumerate(get_static_injectors(inputs))
        rows = get_element_ix(wrapper, inputs)
        for entry in filter(is_needed, _get_point_entries(op, get_device(wrapper)))
            slopes = _get_point_derivative(op, (entry,)) do moved
                return collect(_get_internal_voltage(wrapper, moved))
            end
            push!(columns, entry => SourceColumn(slopes..., index, rows))
        end
    end
    for (index, wrapper) in enumerate(get_static_loads(inputs))
        entry = PointEntry(:voltages, PSY.get_number(PSY.get_bus(wrapper)), 1)
        op.constant_power_loads && is_needed(entry) || continue
        rows = get_element_ix(wrapper, inputs)
        push!(columns, entry => LoadReferenceColumn(index, rows))
    end
    # Joined buses are one bus of the network, and their voltages move together.
    joined = [Int[] for _ in 1:n]
    foreach(number -> push!(joined[get_lookup(inputs)[number]], number), keys(op.voltages))
    branches = [BranchWrapper[] for _ in 1:n]
    for branch in get_dynamic_branches(inputs)
        push!(branches[get_bus_ix_from(branch)], branch)
        push!(branches[get_bus_ix_to(branch)], branch)
    end
    for (ix, numbers) in enumerate(joined), part in 1:2
        entries = [PointEntry(:voltages, number, part) for number in numbers]
        any(is_needed, entries) || continue
        rows = reduce(vcat, get_ix_range.(branches[ix]); init = [ix, ix + n])
        x0 = _get_point_derivative(op, entries) do moved
            V, θ = moved.voltages[first(numbers)]
            starts = [initialize_dynamic_device!(b, moved) for b in branches[ix]]
            return reduce(vcat, starts; init = collect(reim(V * cis(θ))))
        end
        push!(columns, first(entries) => StartColumn(rows, x0))
    end
    return columns
end
