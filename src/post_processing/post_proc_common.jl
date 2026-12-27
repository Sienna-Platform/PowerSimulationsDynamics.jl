function make_global_state_map(inputs::SimulationInputs)
    dic = inputs.global_state_map
    if !isempty(dic)
        return dic
    end
    device_wrappers = get_dynamic_injectors(inputs)
    branches_wrappers = get_dynamic_branches(inputs)
    buses_diffs = get_voltage_buses_ix(inputs)
    n_buses = get_bus_count(inputs)
    for d in device_wrappers
        dic[PSY.get_name(d)] = OrderedDict{Symbol, Int}(get_global_index(d)...)
    end
    if !isempty(branches_wrappers)
        for br in branches_wrappers
            dic[PSY.get_name(br)] = OrderedDict{Symbol, Int}(get_global_index(br)...)
        end
    end
    if !isempty(buses_diffs)
        for ix in buses_diffs
            dic["V_$(ix)"] = OrderedDict{Symbol, Int}(:R => ix, :I => ix + n_buses)
        end
    end
    return dic
end

"""
    get_state_index(sim::Simulation, name::String, state::Symbol)

Index of a state in the vector of all the states, which the action of a [`StateEvent`](@ref) receives, and which `get_solution` gives at each time.
Another simulation of the same system with the same options has the same index.

# Arguments

- `sim::Simulation` : Simulation object
- `name::String` : Name of the device or of the dynamic branch
- `state::Symbol` : Symbol of the state, such as `:ω`
"""
get_state_index(sim::Simulation, name::String, state::Symbol) =
    get_state_index(get_simulation_inputs(sim), name, state)

function get_state_index(inputs::SimulationInputs, name::String, state::Symbol)
    states = get(make_global_state_map(inputs), name, OrderedDict{Symbol, Int}())
    return get(states, state) do
        throw(
            IS.ConflictingInputsError("The simulation has no state $state of $name."),
        )
    end
end

function get_state_from_ix(global_index::MAPPING_DICT, idx::Int)
    for (name, device_ix) in global_index
        if idx ∈ values(device_ix)
            state = [state for (state, number) in device_ix if number == idx]
            IS.@assert_op length(state) == 1
            return name, state[1]
        end
    end
    error("State with index $(idx) not found in the global index")
end
