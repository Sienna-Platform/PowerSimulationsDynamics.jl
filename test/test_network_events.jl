"""
Test events that change the voltage by a large factor, and a `NetworkSwitch` with a Ybus of
PowerNetworkMatrices.
"""

using PowerSystems: @u_str
include(joinpath(TEST_FILES_DIR, "utils", "fault_cases.jl"))

const NETWORK_TOLERANCES = (abstol = 1e-9, reltol = 1e-9, maxiters = 10_000_000)

# The current of the line is a state, and only the load holds the voltage of bus 2.
function build_light_load_case()
    sys = build_radial_case(; line = UNIT_LINE, load = (b = 0.0,))
    remove_component!(sys, get_component(StandardLoad, sys, "load"))
    return sys, add_case_load!(sys, 2)
end

# The step of Newton diverges here, and the trust region finds the solution. The operating point is
# unstable, so the event comes before a run can leave it.
@testset "A bus loses most of its load, $power" for power in (0.03, 0.01, 0.003)
    voltages = map((
        (ResidualModel, IDA(), (;)),
        (MassMatrixModel, Rodas5P(), (;)),
        (MassMatrixModel, Rodas5P(), (; sparse_jacobian = true)),
    )) do (model, solver, options)
        sys, load = build_light_load_case()
        transform_load_to_constant_power(load)
        change = LoadChange(1e-5, load, :P_ref_power, power)
        sim =
            run_fault_case(model, solver, sys, change; solver_kwargs = (;), options...)
        solution = read_results(sim).solution
        ix = PSID.get_lookup(sim.inputs)[2]
        voltage(u) = hypot(u[ix], u[ix + PSID.get_bus_count(sim.inputs)])
        return voltage(solution.u[findlast(==(1e-5), solution.t)]) / voltage(sim.x0_init)
    end
    # The current of the line does not jump, so the voltage falls with the power.
    @test all(isapprox(power / 0.1; rtol = 1e-5), voltages)
end

# The voltage rises as the conductance falls, to 2000 times its start of 0.999 per unit, which
# is a solution.
@testset "A voltage above the limit gives the bus and the limit, $(nameof(model)), $sparse_jacobian" for (
        model,
        solver,
    ) in FAULT_SOLVERS,
    sparse_jacobian in (false, true)

    sys, load = build_light_load_case()
    change = LoadChange(0.02, load, :P_ref_impedance, 5e-5)
    sim = fault_simulation(model, sys, change; sparse_jacobian)
    @test sim.status == PSID.BUILT
    status = execute!(sim, solver; console_level = Logging.Error + 1)
    @test status == PSID.SIMULATION_FAILED
    log = fault_log(sim)
    @test occursin("the limit of 1000.0 per unit", log)
    @test occursin("The voltage of the bus 2 goes to 1998", log)
    @test occursin("Give the bus a capacitance", log)
end

add_test_shunt!(sys) = add_component!(
    sys,
    FixedAdmittance(; name = "shunt", available = true, bus = PSY.get_bus(sys, 1), Y = 0.5),
)

@testset "NetworkSwitch with the Ybus of PowerNetworkMatrices" begin
    network(sys) = PSID.PNM.Ybus(sys; include_constant_impedance_loads = false)
    static_network = (; all_lines_dynamic = false)
    dynamic_network = (; all_lines_dynamic = true)
    sys = build_unit_case(fixed_generator(machine_sauerpai()))
    add_case_load!(sys, 2)
    # The Ybus is the complete network, also if the line is dynamic.
    for (model, solver) in FAULT_SOLVERS, options in (static_network, dynamic_network)
        switch = NetworkSwitch(0.02, network(sys))
        complete = copy(switch.ybus_rectangular)
        sim = fault_simulation(model, sys, switch; options...)
        @test execute!(sim, solver; NETWORK_TOLERANCES...) == PSID.SIMULATION_FINALIZED
        for bus in 1:2, t in (0.0201, 0.05, 0.1)
            @test abs(voltage_at(sim, bus, t) - voltage_at(sim, bus, 0.0)) < 1e-5
        end
        @test switch.ybus_rectangular == complete
    end

    # The new network does not have the dynamic line as it is in the simulation.
    changed = deepcopy(sys)
    line = get_component(Line, changed, "line")
    PSY.set_x!(line, 2 * PSY.get_x(line, u"SU") * u"SU")
    switch = NetworkSwitch(0.02, network(changed))
    sim = fault_simulation(MassMatrixModel, sys, switch; dynamic_network...)
    @test sim.status == PSID.BUILD_FAILED
    @test occursin("dynamic branch line", fault_log(sim))

    # The buses of another system
    changed = deepcopy(sys)
    PSY.set_bus_number!(changed, PSY.get_bus(changed, 2), 20)
    switch = NetworkSwitch(0.02, network(changed))
    for model in (MassMatrixModel, ResidualModel)
        sim = fault_simulation(model, sys, switch; static_network...)
        @test sim.status == PSID.BUILD_FAILED
        @test occursin("other bus numbers", fault_log(sim))
    end

    # By default, the Ybus has the constant impedance loads.
    warning = "include_constant_impedance_loads"
    for change! in (identity, add_test_shunt!)
        for (ybus, has_loads) in ((PSID.PNM.Ybus, true), (network, false))
            changed = deepcopy(sys)
            change!(changed)
            switch = NetworkSwitch(0.02, ybus(changed))
            sim = fault_simulation(MassMatrixModel, sys, switch; static_network...)
            @test sim.status == PSID.BUILT
            @test occursin(warning, fault_log(sim)) == has_loads
        end
    end

    # One warning, also if the action of a StateEvent makes the switch at each call.
    ybus = PSID.PNM.Ybus(sys)
    fault = BusFault(0.02, 0.03, 2; r = 0.01)
    event =
        StateEvent(ControlOutput("BUS 2", :Vm), t -> NetworkSwitch(t, ybus); below = 0.5)
    sim = run_fault_case(
        MassMatrixModel,
        Rodas5P(),
        sys,
        [fault, event];
        static_network...,
    )
    @test length(get_state_event_times(read_results(sim))) == 1
    @test count("they count twice", fault_log(sim)) == 1
    @test occursin("other switches can have this error", fault_log(sim))
end
