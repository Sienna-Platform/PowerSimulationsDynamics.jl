# State of the static branches in the network during a run. The events and the results both take it
# from here. The Ybus of PowerNetworkMatrices names its branches, and gives the entries of each one.
# A plain matrix has only their sum, so it tells only which branches of the `System` are in.

# Largest number of parallel branches for the search of those that are in a plain matrix
const MAX_PARALLEL_BRANCHES = 8

"""
State of a static branch in the network
"""
struct BranchState
    # Ybus entries `(Y11, Y12, Y21, Y22)`, with zeros for a branch that is out
    entries::NTuple{4, ComplexF64}
    tap::ComplexF64
    # Why the state is not known, if so. It is then the one of the `System`.
    problem::String
end

"""
State of `branch` in service with the data of the `System`
"""
function _get_data_state(branch::PSY.ACBranch, nr::PNM.NetworkReductionData)
    tap = _complex_tap(PNM.equivalent_branch(branch, nr))
    return BranchState(_branch_entries(branch, nr), tap, "")
end

"""
State of `branch` in the `System`
"""
_get_start_state(branch::PSY.ACBranch, nr::PNM.NetworkReductionData) =
    _set_status(_get_data_state(branch, nr), _is_connected(branch))

_is_known(state::BranchState) = isempty(state.problem)
_is_out(state::BranchState) = all(iszero, state.entries)
_get_series_admittance(state::BranchState) = -state.entries[3] * state.tap

_get_branch_factor(::BranchTrip) = 0.0
_get_branch_factor(pert::BranchImpedanceChange) = 1.0 / pert.multiplier

"""
State of a branch with the `factor` on the series admittance of `state`. With zero it is out, with its
shunts.
"""
function _scale_series(state::BranchState, factor::Real)
    iszero(factor) && return BranchState(zero.(state.entries), state.tap, "")
    series = _series_entries(_get_series_admittance(state), state.tap)
    return BranchState(state.entries .+ (factor - 1.0) .* series, state.tap, "")
end

_set_status(state::BranchState, is_in::Bool) = is_in ? state : _scale_series(state, 0.0)

"""
The tap and the shunts of `state` with the series admittance of `data`
"""
function _replace_series(state::BranchState, data::BranchState)
    change = _get_series_admittance(data) - _get_series_admittance(state)
    entries = state.entries .+ _series_entries(change, state.tap)
    return BranchState(entries, state.tap, "")
end

# The same branch with its ends in the other order, so the tap is at the other end
_reverse(state::BranchState) = BranchState(reverse(state.entries), 1.0 / state.tap, "")

"""
Static branches between two buses during a run
"""
mutable struct BranchArc
    from_ix::Int
    to_ix::Int
    branches::Vector{PSY.ACBranch}
    elements::Vector{NetworkElement}
    # Each branch in service with the data of the `System`
    data::Vector{BranchState}
    # Each branch in service with the multiplier 1.0: the impedance of the `System`, and the tap and
    # the shunts of the network now
    base::Vector{BranchState}
    states::Vector{BranchState}
    # Whether a plain matrix can hold a branch with other data than in the `System`
    has_other_data::Bool
    # Ybus entries `(Y12, Y21)` of the dynamic branches, and those of the static network now
    dynamic_entries::NTuple{2, ComplexF64}
    present::NTuple{2, ComplexF64}
end

function BranchArc(
    branch::PSY.ACBranch,
    sys::PSY.System,
    dynamic_branches,
    lookup::Dict{Int, Int},
    nr::PNM.NetworkReductionData,
)
    ends = PNM.get_arc_tuple(branch, nr)
    from_ix, to_ix = lookup[ends[1]], lookup[ends[2]]
    arc =
        BranchArc(from_ix, to_ix, [], [], [], [], [], false, (0.0im, 0.0im), (0.0im, 0.0im))
    maps = (PNM.get_reverse_direct_branch_map(nr), PNM.get_reverse_parallel_branch_map(nr))
    connected = Iterators.map(first, Iterators.flatten(maps))
    for other in Iterators.flatten((connected, _get_open_branches(sys)))
        PNM.get_arc_tuple(other, nr) in (ends, reverse(ends)) || continue
        data = _get_data_state(other, nr)
        state = _set_status(data, _is_connected(other))
        from, to = map(number -> lookup[number], PNM.get_arc_tuple(other, nr))
        key = (typeof(other), PNM.get_name(other))
        element = NetworkElement(key, from, to, state.entries)
        y = _get_mutual_entries(arc, element, state)
        if other in dynamic_branches
            arc.dynamic_entries = arc.dynamic_entries .+ y
            continue
        end
        push!(arc.branches, other)
        push!(arc.elements, element)
        push!(arc.data, data)
        push!(arc.base, data)
        push!(arc.states, state)
        arc.present = arc.present .+ y
    end
    return arc
end

# Branches between two AC buses that the network of the `System` does not have
_get_open_branches(sys::PSY.System) = filter(
    branch -> _has_two_ports(branch) && !_is_connected(branch),
    collect(PSY.get_components(PSY.ACTransmission, sys)),
)

_has_two_ports(::PSY.ACTransmission) = true
_has_two_ports(::PSY.ThreeWindingTransformer) = false

# Entries `(Y12, Y21)` between the buses of the arc, of an element with this state
_get_mutual_entries(arc::BranchArc, element::NetworkElement, state::BranchState) = (
    _get_admittance(element, state.entries, arc.from_ix, arc.to_ix),
    _get_admittance(element, state.entries, arc.to_ix, arc.from_ix),
)

_change_arc!(::BranchArc, ::Perturbation, ::PSY.System) = nothing

function _change_arc!(
    arc::BranchArc,
    pert::Union{BranchTrip, BranchImpedanceChange},
    sys::PSY.System,
)
    branch = PSY.get_component(pert.branch_type, sys, pert.branch_name)
    ix = findfirst(b -> b === branch, arc.branches)
    isnothing(ix) && return
    state = _scale_series(arc.base[ix], _get_branch_factor(pert))
    arc.present =
        arc.present .+ _get_mutual_entries(arc, arc.elements[ix], state) .-
        _get_mutual_entries(arc, arc.elements[ix], arc.states[ix])
    arc.states[ix] = state
    return
end

function _change_arc!(arc::BranchArc, switch::NetworkSwitch, ::PSY.System)
    Y, n = switch.ybus_rectangular, size(switch.ybus_rectangular, 1) ÷ 2
    # The matrix holds the transpose. See `transform_ybus_to_rectangular`.
    get_entry(row, col) = ComplexF64(complex(Y[col, row], Y[col, row + n]))
    y = (get_entry(arc.from_ix, arc.to_ix), get_entry(arc.to_ix, arc.from_ix))
    # A plain matrix has only the static branches.
    isnothing(switch.network) || (y = y .- arc.dynamic_entries)
    # The Ybus has single precision. The scale leaves out the diagonal, which has the shunt of a fault.
    data = map((e, state) -> _get_mutual_entries(arc, e, state), arc.elements, arc.data)
    in_service = data[_is_connected.(arc.branches)]
    scale = sum(abs ∘ first, in_service; init = 0.0) + abs(first(arc.dynamic_entries))
    scale = max(scale, abs(first(y)))
    is_equal(a, b) = all(abs.(a .- b) .<= 4 * eps(Float32) * scale)
    is_same = is_equal(y, arc.present)
    arc.present = y
    _set_named_states!(arc, switch.network) && return
    if !is_same
        arc.has_other_data |= any(_has_other_data.(arc.states, arc.data))
        arc.base = copy(arc.data)
        arc.states = _find_states(arc, data, is_equal)
    end
    for (i, branch) in enumerate(arc.branches)
        if _is_connected(branch) && is_equal(data[i], (0.0, 0.0))
            arc.states[i] = _get_unknown_state(
                arc,
                i,
                "its admittance is below the precision of the new Ybus",
            )
        end
    end
    return
end

_has_other_data(state::BranchState, data::BranchState) =
    !_is_out(state) && !isapprox(collect(state.entries), collect(data.entries))

function _get_unknown_state(arc::BranchArc, ix::Int, problem::String)
    start = _set_status(arc.data[ix], _is_connected(arc.branches[ix]))
    return BranchState(start.entries, start.tap, problem)
end

"""
Set the states from the branches that a `PowerNetworkMatrices.Ybus` has on the arc, and return
whether this is possible. It is not for a plain matrix, or if the entries there are of other branches.
"""
_set_named_states!(::BranchArc, ::Nothing) = false
function _set_named_states!(arc::BranchArc, network::CompleteNetwork)
    ends = (arc.from_ix, arc.to_ix)
    get_ends(named) = map(number -> network.lookup[number], named.arc)
    on_arc = filter(network.branches) do (_, named)
        return get_ends(named) in (ends, reverse(ends))
    end
    isempty(on_arc) && !all(iszero, arc.present) && return false
    arc.has_other_data = false
    for (i, element) in enumerate(arc.elements)
        if !haskey(on_arc, element.key)
            arc.base[i] = arc.data[i]
            arc.states[i] = _set_status(arc.data[i], false)
            continue
        end
        named = on_arc[element.key]
        state = BranchState(named.entries, named.tap, "")
        base = _replace_series(state, arc.data[i])
        is_reversed = get_ends(named) != (element.from_ix, element.to_ix)
        arc.states[i], arc.base[i] =
            is_reversed ? _reverse.((state, base)) : (state, base)
    end
    return true
end

"""
States after a plain matrix that changed the entries of the arc. The branches that are in are the set
whose entries `data` add up to the entries there. If a branch had other data, another set can add up
to the same entries, so the matrix does not tell.
"""
function _find_states(arc::BranchArc, data, is_equal)
    n = length(data)
    make_unknown(problem) = [_get_unknown_state(arc, i, problem) for i in 1:n]
    if is_equal(arc.present, (0.0, 0.0))
        arc.has_other_data = false
        return _set_status.(arc.data, false)
    end
    arc.has_other_data && return make_unknown(
        "a branch there had other data than in the `System`, for example from a BranchImpedanceChange, so the matrix does not tell which branches are in",
    )
    n > MAX_PARALLEL_BRANCHES &&
        return make_unknown(
            "it has more than $(MAX_PARALLEL_BRANCHES - 1) parallel branches",
        )
    get_sum(set) = reduce((a, b) -> a .+ b, data[set]; init = (0.0im, 0.0im))
    sets = [[isodd(k >> (i - 1)) for i in 1:n] for k in 0:(2^n - 1)]
    filter!(set -> is_equal(get_sum(set), arc.present), sets)
    isempty(sets) && return make_unknown(
        "the new Ybus has another admittance there than the branches of the `System`, from a new impedance, tap or branch",
    )
    return map(1:n) do i
        allequal(set[i] for set in sets) &&
            return _set_status(arc.data[i], first(sets)[i])
        return _get_unknown_state(
            arc,
            i,
            "parallel branches with the same data give the same Ybus, so the matrix cannot tell which one is out",
        )
    end
end

"""
State of `branch` at the start and after each of the `changes`, which are perturbations in the order
of the run.
"""
function _get_branch_states(
    branch::PSY.ACBranch,
    changes,
    sys::PSY.System,
    dynamic_branches,
    lookup::Dict{Int, Int},
    nr::PNM.NetworkReductionData,
)
    states = [_get_start_state(branch, nr)]
    arc = BranchArc(branch, sys, dynamic_branches, lookup, nr)
    ix = findfirst(b -> b === branch, arc.branches)
    isnothing(ix) && return fill(only(states), length(changes) + 1)
    for pert in changes
        _change_arc!(arc, pert, sys)
        push!(states, arc.states[ix])
    end
    return states
end

_replaces_network(::Perturbation) = false
_replaces_network(::NetworkSwitch) = true

"""
Ybus entries of `branch` in the network after the `changes`, which are perturbations in the order of
the run. An error if a [`NetworkSwitch`](@ref) does not tell them.
"""
function _get_present_entries(
    branch::PSY.ACBranch,
    changes,
    sys::PSY.System,
    dynamic_branches,
    lookup::Dict{Int, Int},
    nr::PNM.NetworkReductionData,
)
    any(_replaces_network, changes) || return _branch_entries(branch, nr)
    states = _get_branch_states(branch, changes, sys, dynamic_branches, lookup, nr)
    state = last(states)
    _is_known(state) && return state.entries
    # The first state is that of the start, so this is the first change without a known state.
    switch = changes[findlast(_is_known, states)]
    name = PSY.get_name(branch)
    throw(
        IS.ConflictingInputsError(
            "The NetworkSwitch at $(switch.time) s changes the branches between the buses of $name, and the state of $name after it is not known: $(state.problem). A later BranchTrip or BranchImpedanceChange of $name must start from this state. Use a Ybus of PowerNetworkMatrices in the NetworkSwitch, which names its branches, or a BranchTrip in place of the NetworkSwitch.",
        ),
    )
end

"""
Ybus entries of `branch` after its change `pert`, which follows the `changes`
"""
function _get_new_entries(
    branch::PSY.ACBranch,
    pert::Union{BranchTrip, BranchImpedanceChange},
    changes,
    sys::PSY.System,
    dynamic_branches,
    lookup::Dict{Int, Int},
    nr::PNM.NetworkReductionData,
)
    any(_replaces_network, changes) ||
        return _scale_series(_get_data_state(branch, nr), _get_branch_factor(pert)).entries
    args = (sys, dynamic_branches, lookup, nr)
    return last(_get_branch_states(branch, [changes; pert], args...)).entries
end

# What the functions of the state of a branch need from the simulation
_get_network_data(inputs::SimulationInputs, sys::PSY.System) = (
    sys,
    get_branch.(get_dynamic_branches(inputs)),
    get_lookup(inputs),
    get_network_reduction_data(inputs),
)

"""
Change the entries of `branch` in the Ybus, from those that it has there now, and keep the
perturbation for the later ones.
"""
function _change_branch!(
    inputs::SimulationInputs,
    sys::PSY.System,
    branch::PSY.ACBranch,
    pert::Union{BranchTrip, BranchImpedanceChange},
)
    changes, data = get_network_changes(inputs), _get_network_data(inputs, sys)
    present = get(get_changed_branches(inputs), (typeof(branch), PSY.get_name(branch))) do
        return _get_present_entries(branch, changes, data...)
    end
    entries = _get_new_entries(branch, pert, changes, data...)
    ybus_update!(inputs, branch, present, entries)
    push!(changes, pert)
    return
end

"""
Throw the error of a planned change of a branch with an unknown state before the run.
"""
_check_branch_state(::Perturbation, earlier, ::SimulationInputs, ::PSY.System) = nothing
function _check_branch_state(
    pert::Union{BranchTrip, BranchImpedanceChange},
    earlier,
    inputs::SimulationInputs,
    sys::PSY.System,
)
    data = _get_network_data(inputs, sys)
    _get_present_entries(_get_connected_branch(sys, pert), earlier, data...)
    return
end
