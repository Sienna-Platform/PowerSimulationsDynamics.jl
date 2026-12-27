"""
State of the static `branch` at the start and after each of the `changes` of a run: vector of
`(time, state)`.
"""
_get_branch_history(branch::PSY.ACBranch, changes, args...) = collect(
    zip([-Inf; first.(changes)], _get_branch_states(branch, last.(changes), args...)),
)

_get_branch_history(res::SimulationResults, branch::PSY.ACBranch) = _get_branch_history(
    branch,
    get_changes(res),
    get_system(res),
    _get_dynamic_branches(res),
    get_bus_lookup(res),
    get_network_reduction_data(res),
)

_get_dynamic_branches(res::SimulationResults) = [
    _get_ac_branch(res, name) for
    (name, states) in get_global_index(res) if haskey(states, :Il_R)
]

function _get_branch_history(sim::Simulation, branch::PSY.ACBranch)
    data = _get_network_data(get_simulation_inputs(sim), get_system(sim))
    return _get_branch_history(branch, sim.event_queue.made, data...)
end

"""
Warn about the first change after which the state of `branch` is not known, and return whether
there is one.
"""
function _warn_unknown_state(branch::PSY.ACBranch, history)
    ix = findfirst(!_is_known ∘ last, history)
    isnothing(ix) && return false
    time, state = history[ix]
    @warn "The NetworkSwitch at $time s changes the branches between the buses of $(PSY.get_name(branch)), and its state is not known: $(state.problem). The result takes $(PSY.get_name(branch)) as it is in the `System`. Use a BranchTrip or a BranchImpedanceChange to change one branch, or a Ybus of PowerNetworkMatrices, which names its branches."
    return true
end

"""
State of a branch at each of the times `ts`.
"""
function _get_state_series(history, ts::Vector{Float64})
    series = Vector{BranchState}(undef, length(ts))
    for (time, state) in history
        series[_first_index_after(ts, time):end] .= Ref(state)
    end
    return series
end
