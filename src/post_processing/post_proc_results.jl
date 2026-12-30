# Print the bus voltages and the states at the values `x`. `devices` and `branches` give each name
# with its pairs of a state and its index in `x`.
function _show_states(
    system::PSY.System,
    bus_lookup::Dict{Int, Int},
    x::Vector{Float64},
    devices,
    branches,
)
    bus_size = _count_buses(bus_lookup)
    println("Voltage Variables")
    println("====================")
    buses_sorted =
        sort(
            collect(PSY.get_components(PSY.get_available, PSY.Bus, system));
            by = x -> PSY.get_number(x),
        )
    for bus in buses_sorted
        println(PSY.get_name(bus))
        println("====================")
        bus_ix = bus_lookup[PSY.get_number(bus)]
        V_R = x[bus_ix]
        V_I = x[bus_ix + bus_size]
        Vm = sqrt(V_R^2 + V_I^2)
        θ = angle(V_R + V_I * 1im)
        print("Vm ", round(Vm; digits = 4), "\n")
        print("θ ", round(θ; digits = 4), "\n")
        println("====================")
    end
    println("====================")
    for (name, states) in devices
        println("Differential States")
        println(name)
        println("====================")
        for (s, ix) in states
            print(s, " ", round(x[ix]; digits = 4), "\n")
        end
        println("====================")
    end
    if !isempty(branches)
        println("====================")
        println("Line Current States")
        for (name, states) in branches
            println("====================")
            println("Line " * name)
            for (s, ix) in states
                print(s, " ", round(x[ix]; digits = 5), "\n")
            end
            println("====================")
        end
    end
    return
end

function _show_states(sim::Simulation, x::Vector{Float64})
    inputs = get_simulation_inputs(sim)
    global_state_map = make_global_state_map(inputs)
    get_indexes(wrapper) =
        PSY.get_name(wrapper) =>
            [
                s => global_state_map[PSY.get_name(wrapper)][s] for
                s in PSY.get_states(wrapper)
            ]
    return _show_states(
        get_system(sim),
        get_lookup(inputs),
        x,
        map(get_indexes, get_dynamic_injectors(inputs)),
        map(get_indexes, get_dynamic_branches(inputs)),
    )
end

"""
    show_states_initial_value(sim::Simulation)

Function to print initial states.

# Arguments

- `sim::Simulation` : Simulation object that contains the initial condition
"""
show_states_initial_value(sim::Simulation) =
    _show_states(sim, get_initial_conditions(sim))

"""
    show_states_final_value(sim::Simulation)

Function to print the bus voltages and the states at the end of the run, from [`get_final_operating_point`](@ref). The states of a unit that tripped are zero. A simulation without a finished run gives an error.

# Arguments

- `sim::Simulation` : Simulation object after [`execute!`](@ref)
"""
show_states_final_value(sim::Simulation) =
    _show_states(sim, get_final_operating_point(sim))
