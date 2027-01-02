const MotorLoad =
    Union{PSY.SingleCageInductionMachine, PSY.SimplifiedSingleCageInductionMachine}
const DependentDevice = Union{
    PSY.ElectricLoad,
    PSY.DynamicExponentialLoad,
    PSY.CSVGN1,
    PSY.ActiveConstantPowerLoad,
    MotorLoad,
}

"""
    _get_island_role(device)

What `device` does for the voltage of its island, as an `IslandRole`. A device with a number in
[`_internal_impedance`](@ref) holds the frequency.
"""
_get_island_role(device::PSY.Device) =
    _get_island_role(_internal_impedance(device), device)
_get_island_role(wrapper::Union{DynamicWrapper, StaticWrapper}) =
    _get_island_role(get_device(wrapper))
_get_island_role(::Number, ::PSY.Device) = HOLDS_FREQUENCY
_get_island_role(::Missing, ::PSY.Device) = UNKNOWN_ROLE
_get_island_role(::Nothing, ::PSY.Device) = UNKNOWN_ROLE
_get_island_role(
    ::Nothing,
    ::Union{PSY.DynamicInverter, PSY.AggregateDistributedGenerationA},
) = FOLLOWS_VOLTAGE
_get_island_role(::Nothing, ::DependentDevice) = NEEDS_SOURCE

"""
Island of each of `n` buses after `arcs` join them. Its number is the smallest index of its buses.
"""
function _join_buses(n::Int, arcs::Vector{Tuple{Int, Int}})
    islands = collect(1:n)
    root(i) = islands[i] == i ? i : (islands[i] = root(islands[i]))
    for (i, j) in arcs
        a, b = minmax(root(i), root(j))
        islands[b] = a
    end
    return root.(eachindex(islands))
end

# Sizes of the entries between the buses in the static Ybus
function _get_mutual_admittances(inputs::SimulationInputs)
    n = get_bus_count(inputs)
    ybus = get_ybus(inputs)
    return abs.(ybus[1:n, 1:n]) + abs.(ybus[1:n, (n + 1):(2 * n)])
end

"""
Indexes of the two buses of each connection. `largest` has the largest size that each entry of
`_get_mutual_admittances` had: a trip leaves a rounding error of it.
"""
function _get_connections(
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
    return arcs
end

_find_islands(
    inputs::SimulationInputs,
    largest::SparseArrays.SparseMatrixCSC{Float32, Int},
) = _join_buses(get_bus_count(inputs), _get_connections(inputs, largest))

"""
Number of the present island of each bus
"""
_get_bus_islands(inputs::SimulationInputs) = last(last(get_network_islands(inputs).changes))

"""
Find the islands at the time `t`, and keep them if they changed.
"""
function _update_islands!(inputs::SimulationInputs, t::Float64)
    network = get_network_islands(inputs)
    network.largest = max.(network.largest, _get_mutual_admittances(inputs))
    islands = _find_islands(inputs, network.largest)
    if isempty(network.changes) || islands != _get_bus_islands(inputs)
        # The islands after the last of the events at the same time count.
        filter!(change -> first(change) != t, network.changes)
        push!(network.changes, (t, islands))
    end
    return
end

_get_connected_units(inputs::SimulationInputs) = filter(
    unit -> get_connection_status(unit) > 0.0,
    [get_dynamic_injectors(inputs); get_static_injectors(inputs)],
)

"""
Role of each island, which is the first `IslandRole` that one of its connected devices has.
"""
function _get_island_roles(inputs::SimulationInputs, islands::Vector{Int})
    roles = Dict(island => NEEDS_SOURCE for island in islands)
    for unit in _get_connected_units(inputs)
        island = islands[get_bus_ix(unit)]
        roles[island] = min(roles[island], _get_island_role(unit))
    end
    return roles
end

"""
Find the islands after an event with the perturbations `changes`, warn about those without a source
or without a frequency and about those that connect, and hold the voltage of the dead ones at zero.
`integrator.u` is the state before the algebraic equations are solved, and it gets their start values.
"""
function _check_islands!(
    integrator,
    queue::EventQueue,
    changes::Vector{<:Perturbation},
    has_cleared::Bool,
    is_first_pass::Bool,
)
    inputs = integrator.p
    network = get_network_islands(inputs)
    before, dead_before = _get_bus_islands(inputs), network.dead_buses
    _update_islands!(inputs, integrator.t)
    islands = _get_bus_islands(inputs)
    before == islands || _warn_connected_islands(integrator, before, is_first_pass)
    roles = _get_island_roles(inputs, islands)
    _warn_following_islands(inputs, roles, integrator.t)
    network.dead_buses = findall(island -> roles[island] == NEEDS_SOURCE, islands)
    network.connected_buses = setdiff(dead_before, network.dead_buses)
    isempty(network.dead_buses) && isempty(dead_before) && return
    for island in unique(islands[setdiff(network.dead_buses, dead_before)])
        bus_ixs = findall(==(island), islands)
        name = _name_buses(_get_bus_numbers(inputs, bus_ixs))
        @warn "At t = $(integrator.t) s, the island of the $name has no connected source, so its voltage goes to zero.$(_describe_dead_island(inputs, bus_ixs))"
    end
    foreach(pert -> _warn_dead_change(integrator, pert, dead_before), changes)
    _switch_off_units!(integrator, queue)
    _hold_dead_islands!(integrator)
    _start_connected_voltages!(integrator, queue.voltages_before_fault, has_cleared)
    return
end

_is_dead(inputs::SimulationInputs, bus_ix::Int) =
    bus_ix in get_network_islands(inputs).dead_buses

"""
Equations `0 = value - x` of the variables `held` of the dead islands, in the place of their own.
"""
function _hold_values!(output, x, held::Vector{Pair{Int, Float64}})
    for (ix, value) in held
        output[ix] = value - x[ix]
    end
    return
end

_is_motor(::PSY.DynamicInjection) = false
_is_motor(::MotorLoad) = true
# A motor can start again from standstill, but a load torque at standstill would turn it backwards. The
# converter of an active load has no model of a start.
_comes_back(::PSY.DynamicInjection) = false
_comes_back(::PSY.DynamicExponentialLoad) = true
_comes_back(motor::MotorLoad) = isapprox(PSY.get_C(motor), 0.0; atol = 1e-9)

# Value in a dead island of a state that was `x`. The recovery of a load stands still without voltage.
_get_held_value(::PSY.DynamicInjection, x::Float64) = 0.0
_get_held_value(::PSY.DynamicExponentialLoad, x::Float64) = x

_get_dead_units(inputs::SimulationInputs) =
    filter(unit -> _is_dead(inputs, get_bus_ix(unit)), get_dynamic_injectors(inputs))

"""
Trip the units of the dead islands that do not come back, and add their trips to the changes.
"""
function _switch_off_units!(integrator, queue::EventQueue)
    for unit in _get_dead_units(integrator.p)
        device = get_device(unit)
        (get_connection_status(unit) < 1.0 || _comes_back(device)) && continue
        _trip_unit!(integrator, unit)
        push!(queue.made, (integrator.t, GeneratorTrip(integrator.t, device)))
    end
    return
end

"""
Hold the voltages, device states and branch currents of the dead islands, and give them these values.
A capacitance and an inductance lose their energy at once.
"""
function _hold_dead_islands!(integrator)
    inputs, x = integrator.p, integrator.u
    network = get_network_islands(inputs)
    before, held = Dict(network.held), Dict{Int, Float64}()
    hold!(indexes) = foreach(ix -> held[ix] = 0.0, indexes)
    foreach(bus_ix -> hold!(_get_voltage_ix(inputs, bus_ix)), network.dead_buses)
    for unit in _get_dead_units(inputs)
        is_on = get_connection_status(unit) > 0.0
        for ix in get_ix_range(unit)
            value = get(before, ix, x[ix])
            held[ix] = is_on ? _get_held_value(get_device(unit), value) : 0.0
        end
    end
    # A trip cannot open a dynamic branch, so both of its ends are in the same island.
    for branch in get_dynamic_branches(inputs)
        _is_dead(inputs, get_bus_ix_from(branch)) && hold!(get_ix_range(branch))
    end
    network.held = collect(held)
    foreach(((ix, value),) -> x[ix] = value, network.held)
    return
end

"""
Give each of the connected buses, which had no voltage before, the voltage of the nearest live bus
as the start of the solution. If a fault clears now, this is the voltage before the fault. The
`voltages_before_fault` get values for the connected buses too, for a fault that clears later.

A capacitance starts without charge. But a load with constant power or current has no current at zero
voltage, and it can get its power through a bus with a capacitance. So each capacitance that the
connected buses join to such a load starts with this voltage too.
"""
function _start_connected_voltages!(
    integrator,
    voltages_before_fault::Vector{Float64},
    has_cleared::Bool,
)
    inputs, x = integrator.p, integrator.u
    connected = get_network_islands(inputs).connected_buses
    isempty(connected) && return
    DAE_vector = get_DAE_vector(inputs)
    arcs = _get_connections(inputs, get_network_islands(inputs).largest)
    areas = _join_buses(get_bus_count(inputs), filter(arc -> arc ⊆ connected, arcs))
    loads = filter(_needs_voltage, _get_island_loads(inputs, connected))
    charged = Set(areas[get_bus_ix(load)] for load in loads)
    _spread_voltages!(voltages_before_fault, inputs, connected)
    voltages = if has_cleared
        voltages_before_fault
    else
        _spread_voltages!(x[get_bus_range(inputs)], inputs, connected)
    end
    for bus in connected, ix in _get_voltage_ix(inputs, bus)
        DAE_vector[ix] && !(areas[bus] in charged) || (x[ix] = voltages[ix])
    end
    return
end

"""
Give each of the buses `connected` the value of the nearest other bus in `voltages`.
"""
function _spread_voltages!(
    voltages::Vector{Float64},
    inputs::SimulationInputs,
    connected::Vector{Int},
)
    arcs = _get_connections(inputs, get_network_islands(inputs).largest)
    waiting = Set(connected)
    is_done = false
    while !is_done
        found = [
            to => from for (a, b) in arcs for (from, to) in ((a, b), (b, a)) if
            to in waiting && !(from in waiting)
        ]
        for (to, from) in found
            for (ix, from_ix) in
                zip(_get_voltage_ix(inputs, to), _get_voltage_ix(inputs, from))
                voltages[ix] = voltages[from_ix]
            end
            delete!(waiting, to)
        end
        is_done = isempty(found)
    end
    return voltages
end

_name_units(units) = join(sort!(PSY.get_name.(units)), ", ")

"""
Warn once about each island in which nothing holds the frequency.
"""
function _warn_following_islands(inputs::SimulationInputs, roles, t::Float64)
    network = get_network_islands(inputs)
    islands = _get_bus_islands(inputs)
    warned = empty(network.warned)
    for (island, role) in roles
        role == FOLLOWS_VOLTAGE || continue
        bus_ixs = findall(==(island), islands)
        push!(warned, bus_ixs)
        bus_ixs in network.warned && continue
        name = _name_buses(_get_bus_numbers(inputs, bus_ixs))
        units = filter(_get_connected_units(inputs)) do unit
            return get_bus_ix(unit) in bus_ixs && _get_island_role(unit) == role
        end
        @warn "At t = $t s, the island of the $name has only sources that follow the voltage: $(_name_units(units)). Nothing holds its frequency, so its frequency and voltage can go to values that no real network has. Keep a machine or a grid-forming inverter in the island, or disconnect these units with `GeneratorTrip`."
    end
    network.warned = warned
    return
end

function _warn_start_islands(inputs::SimulationInputs, t::Float64)
    roles = _get_island_roles(inputs, _get_bus_islands(inputs))
    _warn_following_islands(inputs, roles, t)
    return
end

"""
What happens to the devices of an island that loses its voltage, for its warning.
"""
function _describe_dead_island(inputs::SimulationInputs, bus_ixs::Vector{Int})
    devices = [
        get_device(unit) for unit in _get_connected_units(inputs) if
        get_bus_ix(unit) in bus_ixs
    ]
    returning, units = filter(_comes_back, devices), filter(!_comes_back, devices)
    motors = filter(_is_motor, returning)
    has_loads =
        length(returning) > length(motors) ||
        !isempty(_get_island_loads(inputs, bus_ixs))
    text = ""
    if has_loads
        text *= " Its loads have no power, and they come back if the island connects again."
    end
    if !isempty(motors)
        text *= " These motors stop, and start from standstill if the island connects again: $(_name_units(motors))."
    end
    if !isempty(units)
        text *= " These units go off and stay off: $(_name_units(units))."
    end
    return text
end

# Index of the bus of a perturbation, or zero if it has none
_get_target_bus(::Perturbation, ::SimulationInputs) = 0
_get_target_bus(
    pert::Union{GeneratorTrip, ControlReferenceChange},
    inputs::SimulationInputs,
) = get_bus_ix(get_dynamic_injectors(inputs)[_find_device_index(inputs, pert.device)])
_get_target_bus(pert::Union{LoadTrip, LoadChange}, inputs::SimulationInputs) =
    get_bus_ix(get_static_loads(inputs)[_find_zip_load_ix(inputs, pert.device)])
_get_target_bus(pert::BusFault, inputs::SimulationInputs) =
    _get_fault_bus_ix(pert, get_lookup(inputs), get_network_reduction_data(inputs))
_get_target_bus(pert::PerturbState, inputs::SimulationInputs) =
    _get_equation_bus(inputs, _get_state_index(inputs, pert.state))

_name_target(pert::Perturbation) = PSY.get_name(pert.device)
_name_target(pert::BusFault) = "the bus $(pert.bus)"
_name_target(pert::PerturbState) = _name_target(pert.state)
_name_target((name, _)::Tuple{String, Symbol}) = name
_name_target(index::Int) = "the state $index"

"""
Warn about a perturbation at a bus that had no voltage before the event and has none after it.
"""
function _warn_dead_change(integrator, pert::Perturbation, dead_before::Vector{Int})
    bus_ix = _get_target_bus(pert, integrator.p)
    bus_ix in dead_before && _is_dead(integrator.p, bus_ix) || return
    @warn "At t = $(integrator.t) s, the $(nameof(typeof(pert))) of $(_name_target(pert)) has no effect while its island has no voltage."
    return
end

# Time in seconds to measure the frequency between two buses before an event
const ISLAND_FREQUENCY_STEP = 1e-4

"""
Frequency in Hz of the bus `i` minus that of the bus `j` before an event, from the angle between
their voltages. It is not a number without a step of the solver before the event.
"""
function _get_frequency_difference(integrator, i::Int, j::Int, is_first_pass::Bool)
    step = min(ISLAND_FREQUENCY_STEP, integrator.t - integrator.tprev)
    (is_first_pass && step > 0.0) || return NaN
    n = get_bus_count(integrator.p)
    ratio(x) = complex(x[i], x[i + n]) * complex(x[j], -x[j + n])
    change = ratio(integrator(integrator.t)) * conj(ratio(integrator(integrator.t - step)))
    return angle(change) / (2π * step)
end

"""
Warn about each two islands that an event connects, if both can have a voltage. `before` has the
island of each bus before the event.
"""
function _warn_connected_islands(integrator, before::Vector{Int}, is_first_pass::Bool)
    inputs, x = integrator.p, integrator.u
    n = get_bus_count(inputs)
    voltage(i) = complex(x[i], x[i + n])
    roles = _get_island_roles(inputs, before)
    # The connection with the largest difference between each two islands
    connections = Dict{Tuple{Int, Int}, Tuple{Int, Int}}()
    difference((i, j)) = abs(voltage(i) - voltage(j))
    for (i, j) in _get_connections(inputs, get_network_islands(inputs).largest)
        pair = minmax(before[i], before[j])
        (allequal(pair) || any(k -> roles[k] == NEEDS_SOURCE, pair)) && continue
        # The first bus is always in the first island.
        ends = before[i] == first(pair) ? (i, j) : (j, i)
        if !haskey(connections, pair) || difference(ends) > difference(connections[pair])
            connections[pair] = ends
        end
    end
    for (i, j) in values(connections)
        a, b = only(_get_bus_numbers(inputs, i)), only(_get_bus_numbers(inputs, j))
        V_a, V_b = round.(abs.((voltage(i), voltage(j))); digits = 3)
        angle_difference =
            round(rad2deg(angle(voltage(i) * conj(voltage(j)))); digits = 1)
        frequency = _get_frequency_difference(integrator, i, j, is_first_pass)
        text =
            isnan(frequency) ? "" : ", and $(round(frequency; digits = 3)) Hz in frequency"
        @warn "At t = $(integrator.t) s, a connection between the buses $a and $b joins two islands. Before it, the voltages were $V_a and $V_b per unit, and the bus $a was ahead of the bus $b by $angle_difference degrees$text. The simulation has no synchronism check, so it connects them at any difference."
    end
    return
end

# Whether zero voltage is no solution for the current of a load
_needs_voltage(load::ExpLoadParams) =
    (load.P_coeff <= 1.0 && !iszero(load.P_exp)) ||
    (load.Q_coeff <= 1.0 && !iszero(load.Q_exp))
_needs_voltage(load::StaticLoadWrapper) =
    any(
        !iszero,
        (get_P_power(load), get_P_current(load), get_Q_power(load), get_Q_current(load)),
    ) || any(_needs_voltage, get_exp_params(load))

# Loads with a current in the island with the buses `bus_ixs`
_get_island_loads(inputs::SimulationInputs, bus_ixs::Vector{Int}) = filter(
    load -> get_bus_ix(load) in bus_ixs && _has_current(load),
    get_static_loads(inputs),
)

"""
Stop with the name of the unit if its current has no path in an island without a load. The equations
give no voltage for the buses with the indexes `bus_ixs`.
"""
function _stop_at_island(integrator, bus_ixs::Vector{Int})
    inputs = integrator.p
    islands = _get_bus_islands(inputs)
    for island in sort!(unique(islands[bus_ixs]))
        buses = findall(==(island), islands)
        units = filter(unit -> get_bus_ix(unit) in buses, _get_connected_units(inputs))
        (isempty(units) || !isempty(_get_island_loads(inputs, buses))) && continue
        name = _name_buses(_get_bus_numbers(inputs, buses))
        error(
            "The network has no solution after the perturbation at time $(integrator.t), so the simulation stops. The current of $(_name_units(units)) has no path, because the island of the $name has no static load. Disconnect the unit at the same time with `GeneratorTrip`, or keep a load in the island.",
        )
    end
    return
end

_get_arcs(branch::PSY.ACTransmission) = (PSY.get_arc(branch),)
_get_arcs(transformer::PSY.ThreeWindingTransformer) =
    PSY.get_arc.(PSY.get_circuits(transformer))

"""
Throw an error for an island of `sys` with loads and without a unit. Its power flow has no solution.
A bus out of service is in no island.
"""
function _check_sources(sys::PSY.System)
    numbers = PSY.get_number.(PSY.get_components(PSY.get_available, PSY.ACBus, sys))
    lookup = Dict(number => ix for (ix, number) in enumerate(numbers))
    arcs = [
        (lookup[PSY.get_number(PSY.get_from(a))], lookup[PSY.get_number(PSY.get_to(a))])
        for branch in PSY.get_components(PSY.get_available, PSY.ACTransmission, sys)
        for a in _get_arcs(branch) if
        PSY.get_available(PSY.get_from(a)) && PSY.get_available(PSY.get_to(a))
    ]
    islands = _join_buses(length(numbers), arcs)
    get_island(device) = islands[lookup[PSY.get_number(PSY.get_bus(device))]]
    loads = PSY.get_components(_is_in_service, PSY.ElectricLoad, sys)
    roles = Dict(get_island(load) => NEEDS_SOURCE for load in loads)
    add!(unit, model) =
        roles[get_island(unit)] =
            min(get(roles, get_island(unit), NEEDS_SOURCE), _get_island_role(model))
    foreach(
        unit -> add!(unit, PSY.get_dynamic_injector(unit)),
        get_injectors_with_dynamics(sys),
    )
    foreach(unit -> add!(unit, unit), get_injection_without_dynamics(sys))
    dead = [island for (island, role) in roles if role == NEEDS_SOURCE]
    isempty(dead) && return
    names = join([_name_buses(numbers[islands .== island]) for island in sort!(dead)], "; ")
    throw(
        IS.ConflictingInputsError(
            "These islands have loads and no available unit, so the power flow has no solution: $names. Connect each of them to a unit, or remove its buses and loads.",
        ),
    )
end

"""
    get_islands(res::SimulationResults)

Islands of the network at the start of the simulation and after each event that changed them, as a
vector of `(time = t, islands = [[1, 2], [3]])`: the time in seconds, and the bus numbers of each
island. The first bus numbers of the islands increase.

Each island has its own frequency: see [`get_coi_frequency_series`](@ref) with a bus number.
"""
function PNM.get_islands(res::SimulationResults)
    numbers = sort!(collect(keys(get_bus_lookup(res))))
    return map(res.island_changes) do (time, islands)
        buses = Dict{Int, Vector{Int}}()
        for number in numbers
            push!(get!(buses, islands[_get_bus_index(res, number)], Int[]), number)
        end
        return (time = time, islands = sort!(collect(values(buses))))
    end
end
