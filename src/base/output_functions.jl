# Functions of the state vector for the outputs of a device, a branch or a bus

function _get_output_bus_ix(inputs::SimulationInputs, bus::PSY.ACBus)
    return get(get_lookup(inputs), PSY.get_number(bus)) do
        throw(
            IS.ConflictingInputsError(
                "$(PSY.get_name(bus)) is not in the network of the simulation, because a network reduction merged it into another bus.",
            ),
        )
    end
end

"""
Function of the state vector that gives the current magnitude in the series element of a branch.
A static branch follows the perturbations that changed it, and has no current while it is out.
"""
function _branch_current_function(sim::Simulation, branch::PSY.ACBranch)
    inputs = get_simulation_inputs(sim)
    name = PSY.get_name(branch)
    states = get(make_global_state_map(inputs), name, OrderedDict{Symbol, Int}())
    if haskey(states, :Il_R)
        ix_r, ix_i = states[:Il_R], states[:Il_I]
        return x -> hypot(x[ix_r], x[ix_i])
    end
    changes = Iterators.flatten((sim.perturbations, last.(sim.event_queue.made)))
    if !_is_connected(branch) && !any(_replaces_network, changes)
        throw(
            IS.ConflictingInputsError(
                "$name has no current, because it is unavailable or open in the system, and no NetworkSwitch connects it.",
            ),
        )
    end
    arc = PSY.get_arc(branch)
    from = _get_output_bus_ix(inputs, PSY.get_from(arc))
    to = _get_output_bus_ix(inputs, PSY.get_to(arc))
    n = get_bus_count(inputs)
    # Number of changes that the run made, and the state of the branch after them
    start = _get_start_state(branch, get_network_reduction_data(inputs))
    last_change, is_warned = Ref((-1, start)), Ref(false)
    return function (x)
        n_changes = length(sim.event_queue.made)
        if first(last_change[]) != n_changes
            history = _get_branch_history(sim, branch)
            last_change[] = (n_changes, last(last(history)))
            since = findlast(_is_known ∘ last, history) + 1
            is_warned[] || (is_warned[] = _warn_unknown_state(branch, history[since:end]))
        end
        state = last(last_change[])
        # The magnitude has no slope at zero, but the current of a tripped branch stays there.
        _is_out(state) && return zero(eltype(x))
        # This entry is the series admittance over the tap, with a negative sign.
        y, tap = state.entries[3], state.tap
        current = y * (complex(x[from], x[from + n]) - tap * complex(x[to], x[to + n]))
        return hypot(real(current), imag(current))
    end
end

"""
Function of the state vector of the system that gives the value of an output.
"""
function _output_function(sim::Simulation, x0::Vector{Float64}, output::ControlOutput)
    inputs = get_simulation_inputs(sim)
    name, signal = output.component, output.signal
    valid = Symbol[]

    wrappers = get_dynamic_injectors(inputs)
    wrapper_ix = findfirst(w -> PSY.get_name(w) == name, wrappers)
    if !isnothing(wrapper_ix)
        wrapper = wrappers[wrapper_ix]
        _check_not_tripped(wrapper)
        append!(valid, keys(_device_outputs(wrapper, inputs, x0)))
        signal in valid && return x -> _device_outputs(wrapper, inputs, x)[signal]
    end

    states = get(make_global_state_map(inputs), name, OrderedDict{Symbol, Int}())
    if haskey(states, signal)
        ix = states[signal]
        return x -> x[ix]
    end
    union!(valid, keys(states))

    bus = PSY.get_component(PSY.ACBus, get_system(sim), name)
    if !isnothing(bus)
        ix_r = _get_output_bus_ix(inputs, bus)
        ix_i = ix_r + get_bus_count(inputs)
        signal == :Vm && return x -> hypot(x[ix_r], x[ix_i])
        signal == :θ && return x -> atan(x[ix_i], x[ix_r])
        append!(valid, (:Vm, :θ))
    end

    branch = PSY.get_component(PSY.ACBranch, get_system(sim), name)
    if !isnothing(branch)
        signal == :Im && return _branch_current_function(sim, branch)
        push!(valid, :Im)
    end

    isempty(valid) && throw(
        IS.ConflictingInputsError(
            "$name is not a dynamic device, a branch or a bus of the simulation.",
        ),
    )
    throw(
        IS.ConflictingInputsError(
            "$name does not have the output $(repr(signal)). Its valid outputs are: $(join(repr.(valid), ", "))",
        ),
    )
end
