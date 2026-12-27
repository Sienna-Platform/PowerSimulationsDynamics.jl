"""
Test that the DAE, mass matrix and delay solvers of the latest solver packages run PSID
models, and that AutoAbstol changes the tolerance of the integrator.
"""

using OrdinaryDiffEqRosenbrock: Rodas4, Rodas5, Rodas5P

# Voltage setpoints by bus number; the REF bus of these cases holds only a Source.
function build_solver_case(name::String, voltages::Dict{Int, Float64})
    # The raw files of some cases have 50 Hz in their header.
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        name;
        force_build = true,
        frequency = 60.0,
    )
    for bus in get_components(ACBus, sys)
        PSY.set_voltage_setpoint!(bus, voltages[get_number(bus)])
    end
    return sys
end

function add_solver_case_degov!(sys)
    generator = first(get_components(ThermalStandard, sys))
    unit = get_dynamic_injector(generator)
    governor = PSY.DEGOV(;
        T1 = 0.0,
        T2 = 0.0,
        T3 = 0.0,
        K = 18.0,
        T4 = 12.0,
        T5 = 5.0,
        T6 = 0.2,
        Td = 0.5,
        P_ref = 0.0,
    )
    delayed_unit = DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = PSY.get_frequency_ref(unit),
        synchronous_machine_dynamics = PSY.get_synchronous_machine_dynamics(unit),
        shaft = PSY.get_shaft(unit),
        excitation_system_dynamics = PSY.get_excitation_system_dynamics(unit),
        turbine_governor_dynamics = governor,
        power_system_stabilizer_dynamics = PSY.get_power_system_stabilizer_dynamics(unit),
    )
    remove_component!(sys, unit)
    add_component!(sys, delayed_unit, generator)
    return sys
end

function reference_step(sys)
    device = only(get_components(DynamicInjection, sys))
    return ControlReferenceChange(1.0, device, :P_ref, PSY.get_P_ref(device) + 0.1)
end

# Perturb the case and return all the states of its only dynamic device.
function run_solver_case(sys, model, solver; step = reference_step(sys), kwargs...)
    device = only(get_components(DynamicInjection, sys))
    sim = Simulation(model, sys, mktempdir(), (0.0, 4.0), step)
    @test sim.status == PSID.BUILT
    status = execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.05, kwargs...)
    @test status == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    series = [
        get_state_series(results, (get_name(device), s)) for s in PSY.get_states(device)
    ]
    # Fixed sample times, because AutoAbstol saves every step.
    return [x[argmin(abs.(t .- tq))] for tq in 0.05:0.1:3.95, (t, x) in series]
end

max_difference(a, b) = maximum(abs, a - b)

build_solver_omib() = build_solver_case("psid_test_omib", Dict(101 => 1.05, 102 => 1.04))
# Voltages of the raw file; this inverter is unstable at higher setpoints.
build_solver_droop() =
    build_solver_case("psid_test_droop_inverter", Dict(101 => 1.00001, 102 => 1.0))

@testset "Test IDA and Rodas give the same trajectories" begin
    for sys in (build_solver_omib(), build_solver_droop())
        ida = run_solver_case(sys, ResidualModel, IDA())
        for solver in (Rodas4(), Rodas5(), Rodas5P())
            rodas = run_solver_case(sys, MassMatrixModel, solver)
            @test size(rodas) == size(ida)
            @test max_difference(rodas, ida) < 1e-4
        end
        # The perturbation moves the states by much more than the solver tolerance.
        @test max_difference(ida, ida[1:1, :] .* ones(size(ida, 1))) > 1e-2
    end
end

@testset "Test a delay model with MethodOfSteps" begin
    sys = add_solver_case_degov!(build_solver_omib())
    # DEGOV ignores P_ref, so the line impedance doubles instead.
    line = get_name(only(get_components(Line, sys)))
    step = BranchImpedanceChange(1.0, Line, line, 2.0)
    rodas4 = run_solver_case(
        sys,
        MassMatrixModel,
        MethodOfSteps(Rodas4(; autodiff = AutoFiniteDiff()));
        step = step,
        JUMP_OPTIONS...,
    )
    rodas5p = run_solver_case(
        sys,
        MassMatrixModel,
        MethodOfSteps(Rodas5P(; autodiff = AutoFiniteDiff()));
        step = step,
        JUMP_OPTIONS...,
    )
    @test max_difference(rodas4, rodas5p) < 1e-4
    # The default solver differentiates the model with respect to time with dual numbers.
    default = run_solver_case(
        sys,
        MassMatrixModel,
        MethodOfSteps(Rodas4());
        step = step,
        JUMP_OPTIONS...,
    )
    @test max_difference(default, rodas4) < 1e-4
    @test max_difference(rodas4, rodas4[1:1, :] .* ones(size(rodas4, 1))) > 1e-2
end

@testset "Test a run with AutoAbstol" begin
    sys = build_solver_omib()
    ida = run_solver_case(sys, ResidualModel, IDA())
    @test max_difference(
        run_solver_case(sys, ResidualModel, IDA(); auto_abstol = true),
        ida,
    ) <
          1e-4
    rodas = run_solver_case(sys, MassMatrixModel, Rodas4(); auto_abstol = true)
    @test max_difference(rodas, ida) < 1e-4

    # The callback sets abstol from the largest state seen.
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    integrator = SciMLBase.init(
        sim.problem,
        Rodas4();
        callback = PSID.AutoAbstol(),
        initializealg = SciMLBase.NoInit(),
        abstol = 1e-9,
        reltol = 1e-6,
    )
    SciMLBase.step!(integrator)
    @test integrator.opts.abstol == maximum(integrator.u) * 1e-6
end

@testset "Test execute! options" begin
    sys = build_solver_omib()
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    # The solvers ignore `maxtime`, so the run would not stop at this time. The results need all the
    # states, and `save_idxs` changes their order.
    for bad in (
        (; qmax = 2.0),
        (; abstoll = 1e-6),
        (; maxtime = 10.0),
        (; save_idxs = [6, 5, 4, 3, 2, 1]),
    )
        @test_throws ArgumentError execute!(sim, Rodas5P(); bad...)
        @test sim.status == PSID.BUILT
    end
    callbacks = copy(sim.callbacks)
    for _ in 1:2
        status = execute!(
            sim,
            Rodas5P();
            auto_abstol = true,
            saveat = 0.1,
            dtmax = 0.05,
            abstol = 1e-8,
            reltol = 1e-8,
            enable_progress_bar = false,
            calculate_error = false,
            console_level = Logging.Error,
            file_level = Logging.Info,
        )
        @test status == PSID.SIMULATION_FINALIZED
        # AutoAbstol saves every step, on top of the saveat points.
        @test length(read_results(sim).solution.t) > 11
        @test sim.callbacks == callbacks
    end
end
