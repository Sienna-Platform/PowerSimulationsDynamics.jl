# Perturbations that change the static network, and the entries of the Ybus

"""
    mutable struct BranchTrip <: Perturbation
        time::Float64
        branch_type::Type{<:[`PowerSystems.ACBranch`](@extref)}
        branch_name::String
    end

A BranchTrip completely disconnects a branch from the system. The branch must be static: a branch in `dynamic_branches` gives an error. A `PowerSystems.ThreeWindingTransformer` is not supported.
A trip removes the branch as it is at that time, with its shunts. A second trip of the same branch changes nothing, and a [`BranchImpedanceChange`](@ref) with multiplier 1.0 connects the branch again.
A trip can split the network: see [Islands](@ref).

# Arguments:

- `time::Float64` : Defines when the Branch Trip will happen. This time should be inside the time span considered in the Simulation
- `branch_tipe::Type{<:PowerSystems.ACBranch}` : Branch type (subtype of [`PowerSystems.ACBranch`](@extref))
- `branch_name::String` : User defined name for identifying the branch
"""
mutable struct BranchTrip <: Perturbation
    time::Float64
    branch_type::Type{<:PSY.ACBranch}
    branch_name::String
end

"""
    mutable struct BranchImpedanceChange <: Perturbation
        time::Float64
        branch_type::Type{<:PSY.ACBranch}
        branch_name::String
        multiplier::Float64
    end

A BranchImpedanceChange multiplies the series impedance of a branch, `r` and `x`, by a user defined multiplier. The shunts of the branch, such as line charging, do not change. The branch must be static: a branch in `dynamic_branches` gives an error. A `PowerSystems.ThreeWindingTransformer` is not supported.
The multiplier always refers to the impedance in the `System`, also after other changes of the same branch. After a [`NetworkSwitch`](@ref), the change keeps the tap ratio, the phase shift and the shunts of the new network, and a multiplier of 1.0 puts the impedance of the `System` back, also if the new network has another `r` or `x`. After a [`BranchTrip`](@ref), the change connects the branch again with the new impedance and its shunts, so the multiplier 1.0 models reclosing.

# Arguments:

- `time::Float64` : Defines when the Branch Impedance Change will happen. This time should be inside the time span considered in the Simulation
- `branch_tipe::Type{<:PowerSystems.ACBranch}` : Branch type (subtype of [`PowerSystems.ACBranch`](@extref))
- `branch_name::String` : User defined name for identifying the branch
- `multiplier::Float64` : Factor on the series impedance of the branch in the `System`. It must be larger than zero. For example, 2.0 doubles the impedance, and 0.5 represents two equal circuits in parallel.
"""
mutable struct BranchImpedanceChange <: Perturbation
    time::Float64
    branch_type::Type{<:PSY.ACBranch}
    branch_name::String
    multiplier::Float64
end

function _get_branch_for_perturbation(
    inputs::SimulationInputs,
    sys::PSY.System,
    perturbation::T,
) where {T <: Perturbation}
    branch = _get_connected_branch(sys, perturbation)
    _check_merged(branch, get_lookup(inputs))
    ix = findfirst(wrapper -> get_branch(wrapper) === branch, get_dynamic_branches(inputs))
    if !isnothing(ix)
        wrapper = get_dynamic_branches(inputs)[ix]
        _check_differentiated_bus(inputs, get_bus_ix_from(wrapper), perturbation)
        _check_differentiated_bus(inputs, get_bus_ix_to(wrapper), perturbation)
        throw(
            IS.ConflictingInputsError(
                "$T supports only static branches, and $(perturbation.branch_name) is a dynamic branch. Take it out of `dynamic_branches`.",
            ),
        )
    end
    return branch
end

function _check_merged(branch::PSY.ACBranch, lookup::Dict{Int, Int})
    _is_merged(branch, lookup) || return
    throw(
        IS.ConflictingInputsError(
            "The simulation cannot change $(typeof(branch)) $(PSY.get_name(branch)) or give its flow, because both ends are at one bus of the network. $MERGED_BUSES_ADVICE",
        ),
    )
end

function _get_connected_branch(sys::PSY.System, perturbation::Perturbation)
    branch = PSY.get_component(perturbation.branch_type, sys, perturbation.branch_name)
    if isnothing(branch) || !_is_connected(branch)
        throw(
            IS.ConflictingInputsError(
                "Branch $(perturbation.branch_type) $(perturbation.branch_name) not existent or unavailable in the system. Use PSY.show_components(system, $(perturbation.branch_type)) to check valid component names",
            ),
        )
    end
    return branch
end

_is_connected(branch::PSY.ACBranch) = PSY.get_available(branch)

_is_connected(branch::PSY.DiscreteControlledACBranch) =
    PSY.get_available(branch) &&
    PSY.get_branch_status(branch) == PSY.DiscreteControlledBranchStatus.CLOSED

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::BranchImpedanceChange)
    if !(0.0 < pert.multiplier < Inf)
        throw(
            IS.ConflictingInputsError(
                "The multiplier of a BranchImpedanceChange must be larger than zero, and it is $(pert.multiplier). Use a BranchTrip to disconnect the branch.",
            ),
        )
    end
    branch = _get_branch_for_perturbation(inputs, sys, pert)
    _check_two_port(branch)
    return (integrator) -> begin
        @debug "Changing impedance line $(PSY.get_name(branch)) by a factor of $(pert.multiplier)"
        _change_branch!(integrator.p, sys, branch, pert)
    end
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::BranchTrip)
    branch = _get_branch_for_perturbation(inputs, sys, pert)
    _check_two_port(branch)
    return (integrator) -> begin
        @debug "Tripping line $(PSY.get_name(branch))"
        _change_branch!(integrator.p, sys, branch, pert)
    end
end

_check_two_port(::PSY.ACTransmission) = nothing

_check_two_port(branch::PSY.ThreeWindingTransformer) = _throw_not_two_port(branch)
_check_two_port(branch::PSY.ACBranch) = _throw_not_two_port(branch)

_throw_not_two_port(branch) = throw(
    IS.ConflictingInputsError(
        "The simulation cannot change $(typeof(branch)) $(PSY.get_name(branch)) or give its flow, because it is not one branch between two AC buses.",
    ),
)

"""
Entries `(Y11, Y12, Y21, Y22)` that `branch` adds to the Ybus.
"""
function _branch_entries(branch::PSY.ACBranch, nr::PNM.NetworkReductionData)
    _check_two_port(branch)
    return ComplexF64.(PNM.ybus_branch_entries(branch, nr))
end

_round_as_ybus(entries) = ComplexF64.(ComplexF32.(entries))

"""
Part of the entries of `branch` that comes from its series impedance and tap, without shunts.
"""
function _series_entries(branch::PSY.ACBranch, nr::PNM.NetworkReductionData)
    _check_two_port(branch)
    data = PNM.equivalent_branch(branch, nr)
    y = 1.0 / complex(PNM.get_equivalent_r(data), PNM.get_equivalent_x(data))
    return _series_entries(y, _complex_tap(data))
end

_series_entries(y::ComplexF64, tap::ComplexF64) =
    (y / abs2(tap), -y / conj(tap), -y / tap, y)

# `ybus` holds the transpose of the admittance matrix. See `transform_ybus_to_rectangular`.
function ybus_update!(
    ybus::SparseArrays.SparseMatrixCSC{<:AbstractFloat, Int},
    branch::PSY.ACBranch,
    lookup::Dict{Int, Int},
    (Y11, Y12, Y21, Y22)::NTuple{4, ComplexF64},
)
    arc = PSY.get_arc(branch)
    from = lookup[PSY.get_number(PSY.get_from(arc))]
    to = lookup[PSY.get_number(PSY.get_to(arc))]
    n = _count_buses(lookup)
    for (row, col, Y) in
        ((from, from, Y11), (to, from, Y12), (from, to, Y21), (to, to, Y22))
        ybus[row, col] += real(Y)
        ybus[row, col + n] += imag(Y)
        ybus[row + n, col] -= imag(Y)
        ybus[row + n, col + n] += real(Y)
    end
    return
end

# NOTE: A FixedAdmittance ybus_update! method intentionally does not exist.
# FixedAdmittance is folded into the static Ybus by PNM.Ybus(sys) at build time
# (see _wrap_static_injectors / _wrap_loads in simulation_inputs.jl) and is
# never updated dynamically. If a FixedAdmittance perturbation is added in the
# future, the new ybus_update! method must mirror the rectangular four-entry
# pattern used for ACBranch above, since ybus_rectangular is real-valued Float32.

"""
Set the entries of `branch` in the Ybus, which are `present` now, to `entries`.
"""
function ybus_update!(
    inputs::SimulationInputs,
    branch::PSY.ACBranch,
    present::NTuple{4, ComplexF64},
    entries::NTuple{4, ComplexF64},
)
    lookup = get_lookup(inputs)
    change = _round_as_ybus(entries) .- _round_as_ybus(present)
    ybus_update!(get_ybus_changes(inputs), branch, lookup, change)
    get_changed_branches(inputs)[(typeof(branch), PSY.get_name(branch))] = entries
    arc = PSY.get_arc(branch)
    buses = [lookup[PSY.get_number(bus)] for bus in (PSY.get_from(arc), PSY.get_to(arc))]
    for row in buses, col in buses
        _update_admittance!(inputs, row, col)
    end
    return
end

"""
Set the admittance between two buses, or of one bus, from the elements that remain there. This
leaves no rounding errors of the elements that are out, which would still join two islands.
"""
function _update_admittance!(inputs::SimulationInputs, row::Int, col::Int)
    n = get_bus_count(inputs)
    ybus, original = get_ybus(inputs), get_original_ybus(inputs)
    # The Ybus holds the transpose. See `transform_ybus_to_rectangular`.
    rows, cols = [col, col + n], [row, row + n]
    if isempty(get_network_elements(inputs))
        # The elements in the matrix of a NetworkSwitch are not known.
        ybus[rows, cols] = original[rows, cols] + get_ybus_changes(inputs)[rows, cols]
        return
    end
    y = zero(ComplexF64)
    is_original = true
    for element in get_network_elements(inputs)[row]
        entries = get(get_changed_branches(inputs), element.key, element.entries)
        y_element = _get_admittance(element, entries, row, col)
        y += y_element
        is_original &= y_element == _get_admittance(element, element.entries, row, col)
    end
    ybus[rows, cols] =
        is_original ? original[rows, cols] : [real(y) imag(y); -imag(y) real(y)]
    return
end

"""
Add the admittance `y` of a shunt at the bus with index `bus_ix` to a network matrix.
"""
function ybus_update!(
    ybus::SparseArrays.SparseMatrixCSC{Float64, Int},
    bus_ix::Int,
    y::ComplexF64,
)
    ix_i = bus_ix + size(ybus, 1) ÷ 2
    ybus[bus_ix, bus_ix] += real(y)
    ybus[bus_ix, ix_i] += imag(y)
    ybus[ix_i, bus_ix] -= imag(y)
    ybus[ix_i, ix_i] += real(y)
    return
end

"""
Data of a `PowerNetworkMatrices.Ybus` at the time of its [`NetworkSwitch`](@ref): the index of each
bus, and the arc, the Ybus entries and the complex tap of each branch by type and name.
"""
struct CompleteNetwork
    lookup::Dict{Int, Int}
    branches::Dict{
        Tuple{DataType, String},
        @NamedTuple{
            arc::Tuple{Int, Int},
            entries::NTuple{4, ComplexF64},
            tap::ComplexF64,
        }
    }
end

function CompleteNetwork(ybus::PNM.Ybus)
    nr = PNM.get_network_reduction_data(ybus)
    lookup = _complete_lookup(ybus.lookup[1], nr)
    maps = (
        PNM.get_reverse_direct_branch_map(nr),
        PNM.get_reverse_parallel_branch_map(nr),
    )
    branches = Dict(
        (typeof(branch), PNM.get_name(branch)) =>
            (
                arc = PNM.get_arc_tuple(branch, nr),
                entries = ComplexF64.(PNM.ybus_branch_entries(branch, nr)),
                tap = ComplexF64(_complex_tap(PNM.equivalent_branch(branch, nr))),
            )
        for branch in Iterators.flatten(keys.(maps))
    )
    mutual = Dict{Tuple{Int, Int}, ComplexF64}()
    for ((from, to), (_, Y12, Y21, _)) in values(branches)
        mutual[(from, to)] = get(mutual, (from, to), 0.0im) + Y12
        mutual[(to, from)] = get(mutual, (to, from), 0.0im) + Y21
    end
    # The Ybus points to the branches of the user, which can have other data by now.
    is_in_matrix((from, to)) = isapprox(
        ybus.data[lookup[from], lookup[to]],
        mutual[(from, to)];
        rtol = 1e-5,
    )
    filter!(branches) do (_, (arc, _))
        return is_in_matrix(arc) && is_in_matrix(reverse(arc))
    end
    return CompleteNetwork(lookup, branches)
end

"""
    NetworkSwitch(time::Float64, ybus::AbstractMatrix{<:Complex})
    NetworkSwitch(time::Float64, ybus::PowerNetworkMatrices.Ybus)

Allows to modify directly the admittance matrix, Ybus, used in the Simulation.
This allows the user to perform branch modifications, three phase faults (with impedance larger than zero) or branch trips, as long as the new Ybus provided captures that perturbation.
The new Ybus replaces the whole network, with all earlier changes. A later [`BranchTrip`](@ref) or [`BranchImpedanceChange`](@ref) starts from the branch as it is in the new Ybus, also if the branch is out or has another impedance there.
A `PowerNetworkMatrices.Ybus` has the entries of each branch. A matrix tells only which branches of the `System` are in, from the admittance between two buses. If it does not tell the state of a branch, for example with one of two equal circuits out or with a new impedance, a later trip or change of the branch is an error. See [Branches After a NetworkSwitch](@ref).

The two kinds of Ybus are different if the simulation has dynamic branches:

- A matrix holds only the static elements, so it must not contain the dynamic branches. If it does, they act twice, and the build gives a warning.
- A `PowerNetworkMatrices.Ybus` is the complete network. The simulation takes its dynamic branches out of it, and the build gives an error if one of them is missing, or has another impedance, ratio or line charging `b`. Make the `NetworkSwitch` before you change the `System` again, because the matrix does not hold the data of each branch.

Build a `PowerNetworkMatrices.Ybus` with `include_constant_impedance_loads = false`. The simulation has its own model of the loads, so with the default they count twice, and the build gives a warning.

# Arguments:

- `time::Float64` : Defines when the Network Switch will happen. This time should be inside the time span considered in the Simulation
- `ybus` : Complex admittance matrix, dense or sparse, with the buses in the order of `PowerNetworkMatrices.Ybus(sys)`, or a `PowerNetworkMatrices.Ybus`.
"""
mutable struct NetworkSwitch <: Perturbation
    time::Float64
    ybus_rectangular::SparseArrays.SparseMatrixCSC{Float32, Int}
    # A plain matrix has none.
    network::Union{Nothing, CompleteNetwork}
    function NetworkSwitch(
        time::Float64,
        ybus_::AbstractMatrix{<:Complex},
        network = nothing,
    )
        ybus = SparseArrays.SparseMatrixCSC{Complex{Float32}, Int}(ybus_)
        n_bus = size(ybus)[1]
        sub_nets = PNM.find_subnetworks(ybus, collect(1:n_bus))
        length(sub_nets) > 1 && throw(IS.DataFormatError("Network not connected"))
        # TODO: Improve performance here
        ybus_rect = transform_ybus_to_rectangular(ybus)
        new(time, ybus_rect, network)
    end
end

function NetworkSwitch(time::Float64, ybus::PNM.Ybus)
    return NetworkSwitch(time, ybus.data, CompleteNetwork(ybus))
end

"""
Largest entry of a column of the static Ybus that can be a rounding error, for a bus whose
dynamic branches with a total admittance `y_dynamic` were taken out of it in single precision.
"""
_get_rounding_limit(column, y_dynamic) =
    4 * eps(Float32) * (maximum(abs, column) + y_dynamic)

_get_admittance(branch::BranchWrapper) = 1 / abs(complex(get_r(branch), get_x(branch)))

# The static Ybus of a NetworkSwitch, with the later changes of its branches, has more than
# rounding errors at the bus.
function _is_in_ybus(
    ybus::SparseArrays.SparseMatrixCSC{Float32, Int},
    bus::AlgebraicBus,
    inputs,
)
    column = ybus[:, bus.bus_ix]
    limit = _get_rounding_limit(column, sum(_get_admittance, bus.branches))
    return any(y -> abs(y) > limit, column + get_ybus_changes(inputs)[:, bus.bus_ix])
end

"""
Ybus of a [`NetworkSwitch`](@ref) with only the static elements.
"""
function _get_static_ybus(switch::NetworkSwitch, inputs::SimulationInputs)
    ybus = copy(switch.ybus_rectangular)
    _remove_dynamic_branches!(ybus, switch.network, inputs)
    return ybus
end

_remove_dynamic_branches!(ybus, ::Nothing, ::SimulationInputs) = nothing

function _remove_dynamic_branches!(
    ybus::SparseArrays.SparseMatrixCSC{Float32, Int},
    network::CompleteNetwork,
    inputs::SimulationInputs,
)
    y_dynamic = zeros(get_bus_count(inputs))
    for wrapper in get_dynamic_branches(inputs)
        branch = get_branch(wrapper)
        network_reduction_data = get_network_reduction_data(inputs)
        entries = _branch_entries(branch, network_reduction_data)
        arc, other = get(
            network.branches,
            (typeof(branch), PSY.get_name(branch)),
            (nothing, entries),
        )
        if arc != PNM.get_arc_tuple(branch, network_reduction_data) ||
           !isapprox(collect(other), collect(entries); rtol = 1e-5)
            throw(
                IS.ConflictingInputsError(
                    "The Ybus of a NetworkSwitch must contain the dynamic branch $(PSY.get_name(branch)) as it is in the simulation, because a NetworkSwitch cannot change a dynamic branch. Take the branch out of `dynamic_branches`, or use a matrix with only the static elements.",
                ),
            )
        end
        ybus_update!(ybus, branch, get_lookup(inputs), .-entries)
        for ix in (get_bus_ix_from(wrapper), get_bus_ix_to(wrapper))
            y_dynamic[ix] += _get_admittance(wrapper)
        end
    end
    for ix in findall(!iszero, y_dynamic)
        _clear_small_entries!(ybus, ix, y_dynamic[ix])
    end
    return
end

function _clear_small_entries!(
    ybus::SparseArrays.SparseMatrixCSC{Float32, Int},
    bus_ix::Int,
    y_dynamic::Float64,
)
    limit = _get_rounding_limit(ybus[:, bus_ix], y_dynamic)
    values = SparseArrays.nonzeros(ybus)
    for col in (bus_ix, bus_ix + size(ybus, 2) ÷ 2), k in SparseArrays.nzrange(ybus, col)
        abs(values[k]) <= limit && (values[k] = 0)
    end
    return
end

_check_buses(::Nothing, ::SimulationInputs) = nothing

function _check_buses(network::CompleteNetwork, inputs::SimulationInputs)
    network.lookup == get_lookup(inputs) && return
    throw(
        IS.ConflictingInputsError(
            "The Ybus of a NetworkSwitch has other bus numbers than the network of the simulation. Make it from the same System or from a copy of it.",
        ),
    )
end

_warn_double_elements(::Perturbation, ::SimulationInputs, ::PSY.System, warned) = nothing

"""
Warn if the new Ybus has loads or dynamic branches that the simulation also has. A run has one
warning of each kind.
"""
function _warn_double_elements(
    switch::NetworkSwitch,
    inputs::SimulationInputs,
    sys::PSY.System,
    warned,
)
    # `get_affect` gives the error.
    size(switch.ybus_rectangular) == size(get_ybus(inputs)) || return
    _warn_double_branches(switch.network, switch, inputs, warned)
    _warn_double_loads(switch, inputs, sys, warned)
    return
end

# The simulation takes the dynamic branches out of this network.
_warn_double_branches(::CompleteNetwork, switch, inputs, warned) = nothing

# If the new Ybus has the dynamic branches between two buses, its change there is their admittance.
function _warn_double_branches(::Nothing, switch, inputs, warned)
    "NetworkSwitch branches" in warned && return
    n = get_bus_count(inputs)
    change = switch.ybus_rectangular - get_ybus(inputs)
    ybus = zero(change)
    for wrapper in get_dynamic_branches(inputs)
        branch = get_branch(wrapper)
        entries = _branch_entries(branch, get_network_reduction_data(inputs))
        ybus_update!(ybus, branch, get_lookup(inputs), entries)
    end
    double = filter(get_dynamic_branches(inputs)) do wrapper
        from, to = get_bus_ix_from(wrapper), get_bus_ix_to(wrapper)
        return isapprox(change[from, [to, to + n]], ybus[from, [to, to + n]]; rtol = 1e-3)
    end
    isempty(double) && return
    push!(warned, "NetworkSwitch branches")
    names = join(PSY.get_name.(get_branch.(double)), ", ")
    @warn "The matrix of the NetworkSwitch at $(switch.time) s contains the dynamic branches $names, and the simulation has its own model of them, so they act twice. Use a matrix with only the static elements, or a `PowerNetworkMatrices.Ybus` of the complete network. This warning names only the first switch, and other switches can have this error."
    return
end

const MAX_NAMED_BUSES = 10

function _name_buses(numbers::Vector{Int})
    sorted = sort(numbers)
    length(sorted) == 1 && return "bus $(only(sorted))"
    n_more = length(sorted) - MAX_NAMED_BUSES
    more = n_more > 0 ? " and $n_more more" : ""
    return "buses $(join(first(sorted, MAX_NAMED_BUSES), ", "))$more"
end

_get_bus_numbers(inputs::SimulationInputs, bus_ixs) =
    [number for (number, ix) in get_lookup(inputs) if ix in bus_ixs]

# A line without a tap changes the sum of a row of the Ybus only by its charging. So the change of
# the conductance in this sum is the load of the bus, also if the switch changes lines. A load
# without active power needs a switch that changes no line at the bus.
function _warn_double_loads(switch, inputs, sys, warned)
    "NetworkSwitch" in warned && return
    loads = Dict{Int, ComplexF64}()
    for load in PSY.get_components(PSY.get_available, ZIPLoads, sys)
        ix = get(get_lookup(inputs), PSY.get_number(PSY.get_bus(load)), 0)
        terms = _zip_load_terms(load, 1.0)
        loads[ix] = get(loads, ix, 0.0im) + complex(terms.P_impedance, -terms.Q_impedance)
    end
    n = get_bus_count(inputs)
    change = _get_static_ybus(switch, inputs) - get_original_ybus(inputs)
    double = filter(loads) do (ix, y)
        iszero(ix) && return false
        limit = 4 * eps(Float32) * maximum(abs, switch.ybus_rectangular[:, ix])
        # The matrix holds the transpose. See `transform_ybus_to_rectangular`.
        G, B = sum(change[1:n, ix]), sum(change[1:n, ix + n])
        is_equal(a, b) = isapprox(a, b; atol = limit, rtol = 1e-3)
        abs(real(y)) > 10 * limit && return is_equal(G, real(y))
        return abs(imag(y)) > 10 * limit && is_equal(B, imag(y))
    end
    isempty(double) && return
    push!(warned, "NetworkSwitch")
    name = _name_buses(_get_bus_numbers(inputs, keys(double)))
    @warn "The Ybus of the NetworkSwitch at $(switch.time) s contains the constant impedance loads at $name, and the simulation has its own model of them, so they count twice. Build it with `PowerNetworkMatrices.Ybus(system; include_constant_impedance_loads = false)`. This warning names only the first switch, and other switches can have this error."
    return
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::NetworkSwitch)
    if size(pert.ybus_rectangular) != size(get_ybus(inputs))
        throw(
            IS.ConflictingInputsError(
                "The Ybus of a NetworkSwitch has $(size(pert.ybus_rectangular, 1) ÷ 2) buses, and the network of the simulation has $(get_bus_count(inputs)).",
            ),
        )
    end
    _check_buses(pert.network, inputs)
    ybus = _get_static_ybus(pert, inputs)
    for bus in get_differentiated_buses(inputs)
        _is_in_ybus(ybus, bus, inputs) && _throw_differentiated_bus(bus, pert)
        _clear_small_entries!(ybus, bus.bus_ix, sum(_get_admittance, bus.branches))
    end
    return (integrator) -> begin
        copyto!(get_ybus(integrator.p), ybus)
        copyto!(get_original_ybus(integrator.p), ybus)
        empty!(get_network_elements(integrator.p))
        # The new network replaces all the static elements.
        for bus in get_balanced_buses(integrator.p)
            push!(empty!(bus.static_elements), ybus)
        end
        empty!(get_changed_branches(integrator.p))
        fill!(get_ybus_changes(integrator.p), 0.0)
        push!(get_network_changes(integrator.p), pert)
        return
    end
end
