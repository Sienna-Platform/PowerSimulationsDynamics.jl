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
    center = get_inertia_center(inputs)
    if !isnothing(center)
        dic[INERTIA_CENTER_NAME] = OrderedDict{Symbol, Int}(:ω => center.ix)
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
        reason = [
            _explain_missing_state(get_device(wrapper), state) for
            wrapper in get_dynamic_injectors(inputs) if PSY.get_name(wrapper) == name
        ]
        throw(
            IS.ConflictingInputsError(
                "The simulation has no state $state of $name.$(join(reason))",
            ),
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

# Time derivative of a state at the times `ts` of its series.
function _post_proc_derivative_series(solution, ix::Int, ts::Vector{Float64}, dt)
    # The second of the two points of the solver at an event has the derivative after it.
    is_after(k) = isnothing(dt) && k > 1 && ts[k] == ts[k - 1] < solution.t[end]
    times = [is_after(k) ? nextfloat(ts[k]) : ts[k] for k in eachindex(ts)]
    return solution(times, Val{1}; idxs = ix).u
end

# Without the steps of the solver, the values between two points are on a straight line.
_check_dense(solution) =
    solution.dense || throw(
        IS.ConflictingInputsError(
            "This series needs all the steps of the solver. Run `execute!` without `saveat`, `dense` and `save_everystep`, and give the times to the `dt` of the series.",
        ),
    )

# Speed of the network frame
function _system_frequency_series(
    res::SimulationResults,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    if get_global_vars_update_pointers(res)[GLOBAL_VAR_SYS_FREQ_INDEX] == 0
        ω_sys = 1.0
    else
        ω_sys_state = get_state_from_ix(
            get_global_index(res),
            get_global_vars_update_pointers(res)[GLOBAL_VAR_SYS_FREQ_INDEX],
        )
        ω_sys = post_proc_state_series(res, ω_sys_state, dt, unique_timestamps)[2]
    end
    return ω_sys
end
