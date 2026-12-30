# Systems and runs for the tests of the perturbations

const EVENT_GENERATOR = "generator-102-1"

# One machine and two circuits to a source. All the impedances are reactances.
function build_event_omib()
    sys = PSB.build_system(PSB.PSIDTestSystems, "psid_test_omib"; force_build = true)
    for (number, voltage) in ((101, 1.05), (102, 1.04))
        PSY.set_voltage_setpoint!(PSY.get_bus(sys, number), voltage)
    end
    line = only(get_components(Line, sys))
    second = Line(;
        name = "second-circuit",
        available = true,
        arc = PSY.get_arc(line),
        r = 0.0,
        x = 2 * PSY.get_x(line, u"SU"),
        b = (from = 0.0, to = 0.0),
        rating = 2.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, second)
    return sys
end

function build_event_threebus(; loads = identity)
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        "psid_test_threebus_marconato";
        force_build = true,
    )
    for (number, voltage) in ((101, 1.02), (102, 1.0142), (103, 1.0059))
        PSY.set_voltage_setpoint!(PSY.get_bus(sys, number), voltage)
    end
    foreach(loads, get_components(PSY.StandardLoad, sys))
    return sys
end

# The Ybus of the system with one more line, from bus 101 to bus 103
function ybus_with_new_line(sys)
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
    lookup = PNM.get_bus_lookup(ybus)
    connected = copy(ybus.data)
    from, to = lookup[101], lookup[103]
    connected[[from, to], [from, to]] += [1 -1; -1 1] / (0.01 + 0.1im)
    return connected
end

# Three buses with the line from bus 101 to bus 103 out of service
function build_open_ring()
    sys = build_event_threebus()
    remove_component!(sys, get_component(Line, sys, "BUS 1-BUS 3-i_1"))
    return sys
end

# The same unit with another exciter or governor.
function replace_controls!(
    sys;
    avr = nothing,
    governor = nothing,
    pss = nothing,
    machine = nothing,
    shaft = nothing,
    name = EVENT_GENERATOR,
)
    generator = get_component(ThermalStandard, sys, name)
    unit = get_dynamic_injector(generator)
    new_unit = DynamicGenerator(;
        name = name,
        frequency_ref = PSY.get_frequency_ref(unit),
        synchronous_machine_dynamics = something(
            machine,
            PSY.get_synchronous_machine_dynamics(unit),
        ),
        shaft = something(shaft, PSY.get_shaft(unit)),
        excitation_system_dynamics = something(
            avr,
            PSY.get_excitation_system_dynamics(unit),
        ),
        turbine_governor_dynamics = something(
            governor,
            PSY.get_turbine_governor_dynamics(unit),
        ),
        power_system_stabilizer_dynamics = something(
            pss,
            PSY.get_power_system_stabilizer_dynamics(unit),
        ),
    )
    remove_component!(sys, unit)
    add_component!(sys, new_unit, generator)
    return sys
end

event_device(sys, name = EVENT_GENERATOR) = get_component(DynamicInjection, sys, name)
event_reference(sys, signal, value; time = 0.5) =
    ControlReferenceChange(time, event_device(sys), signal, value)

event_simulation(model, sys, events; tspan = (0.0, 2.0), kwargs...) = Simulation(
    model,
    sys,
    mktempdir(),
    tspan,
    events;
    console_level = Logging.Error,
    kwargs...,
)

function run_event_case(
    model,
    solver,
    sys,
    events;
    tol = 1e-8,
    maxiters = 100_000,
    kwargs...,
)
    sim = event_simulation(model, sys, events; kwargs...)
    @test sim.status == PSID.BUILT
    @test execute!(
        sim,
        solver;
        abstol = tol,
        reltol = tol,
        saveat = 0.01,
        maxiters = maxiters,
    ) == PSID.SIMULATION_FINALIZED
    return sim
end

event_solution(sim) = read_results(sim).solution
event_log(sim) =
    read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)

function solution_difference(a, b)
    @test event_solution(a).t == event_solution(b).t
    return maximum(
        maximum(abs, x - y) for (x, y) in zip(event_solution(a).u, event_solution(b).u)
    )
end

function solution_movement(sim)
    states = event_solution(sim).u
    return maximum(maximum(abs, u - states[1]) for u in states)
end

# Classical machine behind its reactance against a source, with a fault at the machine bus.
# The voltages of the two buses follow from the currents at each instant.
struct HandNetwork
    E::Float64
    E_source::ComplexF64
    y_machine::ComplexF64
    y_source::ComplexF64
end

function machine_voltage_and_power(network::HandNetwork, δ, y_line, y_fault)
    E = network.E * cis(δ)
    Y = [
        network.y_source+y_line -y_line
        -y_line network.y_machine+y_line+y_fault
    ]
    _, V = Y \ [network.y_source * network.E_source, network.y_machine * E]
    return V, real(E * conj(network.y_machine * (E - V)))
end
