"""
Test the stop at a loss of synchronism, and the critical clearing time of classical machines
against the equal-area criterion.
"""

using PowerSystems: @u_str

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))

const CLEARING_SOLVERS = ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
const CLEARING_POWER = 0.9
const SOURCE_UNIT = "InfBus"
const RECEIVING_UNIT = "generator-101-1"
const FAULT_START = 0.5

add_classical_machine!(sys, generator; H) = add_component!(
    sys,
    DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = 60.0,
        synchronous_machine_dynamics = BaseMachine(; R = 0.0, Xd_p = 0.3, eq_p = 1.0),
        shaft = SingleMass(; H, D = 0.0),
        excitation_system_dynamics = avr_fixed(),
        turbine_governor_dynamics = tg_none(),
        power_system_stabilizer_dynamics = pss_none(),
    ),
    generator,
)

"""
Machine without damping at bus 102 that sends power over two circuits without losses to bus 101:
to a source, or to a machine with the inertia `H_receiving`.
"""
function build_clearing_case(; H = 3.0, H_receiving = Inf)
    sys = build_event_omib()
    generator = only(get_components(ThermalStandard, sys))
    PSY.set_active_power_setpoint!(generator, CLEARING_POWER * u"SU")
    remove_component!(sys, get_dynamic_injector(generator))
    add_classical_machine!(sys, generator; H)
    isinf(H_receiving) && return sys

    remove_component!(sys, only(get_components(Source, sys)))
    receiving = ThermalStandard(;
        name = RECEIVING_UNIT,
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = PSY.get_bus(sys, 101),
        active_power_setpoint = -CLEARING_POWER,
        reactive_power_setpoint = 0.0,
        rating = 2.0,
        active_power_limits = (min = -2.0, max = 2.0),
        reactive_power_limits = (min = -2.0, max = 2.0),
        ramp_limits = nothing,
        operation_cost = PSY.ThermalGenerationCost(nothing),
        base_power = 100.0,
        input_basis = u"CU",
    )
    add_component!(sys, receiving)
    add_classical_machine!(sys, receiving; H = H_receiving)
    return sys
end

"""
The case with a source and both circuits as transformers without a tap ratio, which turn the voltage
by the angles `alphas`. The angles have no effect on the swing if they are equal.
"""
function build_shift_case(alphas...; P = CLEARING_POWER)
    sys = build_clearing_case()
    PSY.set_active_power_setpoint!(only(get_components(ThermalStandard, sys)), P * u"SU")
    names = ("BUS 1-BUS 2-i_1", "second-circuit")
    for (name, alpha) in zip(names, alphas)
        line = get_component(Line, sys, name)
        remove_component!(sys, line)
        circuit = PSY.TransformerCircuit(;
            available = true,
            arc = PSY.get_arc(line),
            r = 0.0,
            x = PSY.get_x(line, u"CU"),
            alpha,
            rating = 2.0,
            base_power = 100.0,
            base_voltage_primary = 230.0,
            base_voltage_secondary = 230.0,
            input_basis = u"CU",
        )
        # A capacitance at each bus, for the dynamic branches
        transformer = TwoWindingTransformer(;
            name,
            circuit,
            magnetizing_shunt = 0.01im,
            shunt_location = PSY.TwoWindingTransformerShuntLocation.SPLIT,
            input_basis = u"CU",
        )
        add_component!(sys, transformer)
    end
    return sys
end

"""
Angle of the machine at the start, and the time to clear a bolted fault at its bus by the
equal-area criterion. No power flows in the fault, so the machine has a constant acceleration.

`x_end` is the reactance behind bus 101, and `x_after` that of the circuits after the fault.
"""
function equal_area(sys, x_end, x_after; H = 3.0, H_receiving = Inf)
    V1, V2, x_machine, P = 1.05, 1.04, 0.3, CLEARING_POWER
    x_line = PSY.get_x(get_component(Line, sys, "BUS 1-BUS 2-i_1"), u"SU")
    x_both = x_line / 1.5
    V = V2 * cis(asin(P * x_both / (V1 * V2)))
    current = (V - V1) / (im * x_both)
    E, E_end = V + im * x_machine * current, V1 - im * x_end * current
    P_max = abs(E) * abs(E_end) / (x_machine + x_after * x_line + x_end)
    δ_start = angle(E / E_end)
    δ_max = π - asin(P / P_max)
    # P (δ_clear - δ_start) = ∫ (P_max sin(δ) - P) dδ from δ_clear to δ_max
    δ_clear = acos(P / P_max * (δ_max - δ_start) + cos(δ_max))
    # The difference of two angles moves as one machine with both inertias in parallel.
    acceleration = 2π * 60.0 * P * (1 / 2H + 1 / 2H_receiving)
    return δ_start, sqrt(2 * (δ_clear - δ_start) / acceleration), acceleration
end

bolted_fault(duration) = BusFault(FAULT_START, FAULT_START + duration, 102; x = 1e-6)
fault_with_trip(duration) = [
    bolted_fault(duration),
    BranchTrip(FAULT_START + duration, Line, "second-circuit"),
]
clearing_time(f, sys, (model, solver), interval; kwargs...) = critical_clearing_time(
    f,
    model,
    sys,
    solver,
    (0.0, 6.0),
    interval;
    abstol = 1e-8,
    reltol = 1e-8,
    kwargs...,
)
source_reactance(sys) = PSY.get_X_th(only(get_components(Source, sys)), u"SU")

function test_interval(result, exact; tolerance = 1e-3)
    @test 0.0 < result.unstable - result.stable <= tolerance
    @test result.stable - 1e-4 < exact < result.unstable + 1e-4
    return
end

@testset "Test the clearing time of one machine against the equal-area criterion" begin
    sys = build_clearing_case()
    x_source = source_reactance(sys)
    for (f, x_after) in ((bolted_fault, 2 / 3), (fault_with_trip, 1.0))
        _, exact, _ = equal_area(sys, x_source, x_after)
        @test 0.1 < exact < 0.5
        for solver in CLEARING_SOLVERS
            test_interval(clearing_time(f, sys, solver, (0.05, 0.8)), exact)
        end
        fine = clearing_time(f, sys, last(CLEARING_SOLVERS), (0.05, 0.8); tolerance = 1e-5)
        test_interval(fine, exact; tolerance = 1e-5)
    end
end

@testset "Test that a search gives the advice about the solver in its first run" begin
    is_known = Bool[]
    function fault(duration)
        push!(is_known, PSID._is_solver_known())
        return bolted_fault(duration)
    end
    sys = build_clearing_case()
    clearing_time(fault, sys, last(CLEARING_SOLVERS), (0.05, 0.8); tolerance = 0.1)
    @test length(is_known) > 3
    @test is_known == (1:length(is_known) .> 1)
    @test !PSID._is_solver_known()
end

@testset "Test the clearing time of two machines without a source" begin
    sys = build_clearing_case(; H_receiving = 5.0)
    _, exact, _ = equal_area(sys, 0.3, 1.0; H_receiving = 5.0)
    for solver in CLEARING_SOLVERS,
        frequency_reference in (ReferenceBus(), ConstantFrequency())

        result =
            clearing_time(fault_with_trip, sys, solver, (0.05, 0.8); frequency_reference)
        test_interval(result, exact)
    end
end

const SHIFTS = (30, -30, 60, -60, 150, -150)

@testset "Test a phase shift does not change the clearing time, P = $P" for P in (0.9, 0.4)
    result(degrees) = clearing_time(
        bolted_fault,
        build_shift_case(deg2rad(degrees), deg2rad(degrees); P),
        last(CLEARING_SOLVERS),
        (0.02, 1.5),
    )
    expected = result(0)
    @testset "$degrees degrees" for degrees in SHIFTS
        @test result(degrees) == expected
    end
end

@testset "Test the phase shifts between buses, dynamic = $dynamic" for dynamic in
                                                                       (false, true)
    function bus_angles(alphas...)
        sim = event_simulation(
            MassMatrixModel,
            build_shift_case(alphas...),
            PSID.Perturbation[];
            all_branches_dynamic = dynamic,
        )
        inputs = PSID.get_simulation_inputs(sim)
        @test length(PSID.get_dynamic_branches(inputs)) == 2 * dynamic
        V = [complex(sim.x0_init[k], sim.x0_init[k + 2]) for k in 1:2]
        return angle(V[2] / V[1]), inputs
    end
    without_shift, _ = bus_angles(0.0, 0.0)
    for alpha in deg2rad.(SHIFTS)
        with_shift, inputs = bus_angles(alpha, alpha)
        shifts = @test_logs PSID._get_phase_shifts(inputs)
        @test cis(shifts[2] - shifts[1]) ≈ cis(with_shift - without_shift) atol = 1e-6
    end
    # The angle between the buses is not one number with a phase shifter in a loop.
    _, inputs = bus_angles(deg2rad(10.0), 0.0)
    @test_logs (:warn, r"up to 10.0 degrees") PSID._get_phase_shifts(inputs)
end

@testset "Test the clearing time does not need the end of the time span in the results" begin
    sys = build_clearing_case()
    for (solver, options) in (
        (first(CLEARING_SOLVERS), (; saveat = collect(0.0:0.5:1.5))),
        (last(CLEARING_SOLVERS), (; saveat = collect(0.0:0.5:1.5))),
        (last(CLEARING_SOLVERS), (; save_end = false)),
    )
        search(; kwargs...) = clearing_time(
            bolted_fault,
            sys,
            solver,
            (0.05, 0.8);
            tolerance = 0.2,
            kwargs...,
        )
        @test search(; options...) == search()
    end
end

@testset "Test a tolerance smaller than the distance of two numbers" begin
    n_runs = Ref(0)
    function fault(duration)
        n_runs[] += 1
        n_runs[] > 4 && error("The search does not end")
        return bolted_fault(duration > 0.5 ? 0.8 : 0.05)
    end
    interval = (0.5, nextfloat(0.5))
    result = clearing_time(
        fault,
        build_clearing_case(),
        last(CLEARING_SOLVERS),
        interval;
        tolerance = 1e-20,
    )
    @test (result.stable, result.unstable) == interval
end

@testset "Test the errors of the clearing time" begin
    sys = build_clearing_case()
    search(interval; f = bolted_fault, kwargs...) =
        clearing_time(f, sys, last(CLEARING_SOLVERS), interval; kwargs...)
    @test_throws "already unstable at the smallest clearing time 0.7" search((0.7, 0.8))
    @test_throws "still stable at the largest clearing time 0.1" search((0.05, 0.1))
    @test_throws "must be larger" search((0.2, 0.1))
    @test_throws "tolerance" search((0.05, 0.8); tolerance = 0.0)
    @test_throws "tolrance" search((0.05, 0.8); tolrance = 1.0)
    # A run that fails is not a loss of synchronism.
    silent = (; console_level = Logging.Error + 1)
    no_bus(duration) = BusFault(FAULT_START, FAULT_START + duration, 999; x = 1e-6)
    @test_throws "did not build" search((0.05, 0.8); f = no_bus, silent...)
    @test_throws "failed" search((0.05, 0.8); maxiters = 5, silent...)
    stop = PSID.SciMLBase.DiscreteCallback(
        (u, t, integrator) -> t > 0.9,
        PSID.SciMLBase.terminate!,
    )
    for solver in CLEARING_SOLVERS
        @test_throws "stopped before the end" clearing_time(
            bolted_fault,
            sys,
            solver,
            (0.05, 0.8);
            callback = stop,
        )
    end
    # The error keeps the result so far, and the log.
    fails_between(duration) =
        0.1 < duration < 0.7 ? no_bus(duration) : bolted_fault(duration)
    message = try
        search((0.05, 0.8); f = fails_between, silent...)
        ""
    catch e
        sprint(showerror, e)
    end
    @test occursin("between 0.05 and 0.8", message)
    folder = match(r"See the log in (\S+)\.$", message)
    @test !isnothing(folder) && !isempty(readdir(only(folder.captures)))
end

run_limited(sys, events, (model, solver); limit = π, t_end = 3.0, kwargs...) =
    let sim = event_simulation(model, sys, events; tspan = (0.0, t_end), kwargs...)
        @test sim.status == PSID.BUILT
        @test execute!(
            sim,
            solver;
            abstol = 1e-8,
            reltol = 1e-8,
            dtmax = 1e-3,
            angle_limit = limit,
        ) == PSID.SIMULATION_FINALIZED
        sim
    end

@testset "Test a run stops at a loss of synchronism" begin
    sys = build_clearing_case()
    δ_start, _, acceleration = equal_area(sys, source_reactance(sys), 1.0)
    fault = bolted_fault(10.0)
    for solver in CLEARING_SOLVERS, limit in (Float64(π), 2.0)
        sim = run_limited(sys, fault, solver; limit)
        loss = get_loss_of_synchronism(read_results(sim))
        exact = FAULT_START + sqrt(2 * (limit - δ_start) / acceleration)
        # The run stops at the end of the step in which the difference passes the limit.
        @test 0.0 <= loss.time - exact + 1e-6 <= 1e-3 + 2e-6
        @test loss.units == (EVENT_GENERATOR, SOURCE_UNIT)
        @test last(event_solution(sim).t) == loss.time
        @test occursin("lost synchronism", event_log(sim))
    end
    # Without the limit, the run goes to its end.
    sim = run_limited(sys, fault, last(CLEARING_SOLVERS); limit = Inf)
    @test isnothing(get_loss_of_synchronism(read_results(sim)))
    @test last(event_solution(sim).t) == 3.0
    δ = last(get_state_series(read_results(sim), (EVENT_GENERATOR, :δ)))
    @test last(δ) > 2π
end

@testset "Test only units in one island count" begin
    sys = build_clearing_case(; H_receiving = 5.0)
    trips = [BranchTrip(0.5, Line, name) for name in ("BUS 1-BUS 2-i_1", "second-circuit")]
    receiving = event_device(sys, RECEIVING_UNIT)
    for solver in CLEARING_SOLVERS,
        events in (trips, [GeneratorTrip(0.5, receiving)])

        sim = run_limited(sys, events, solver; frequency_reference = ConstantFrequency())
        results = read_results(sim)
        # The machine speeds up alone, away from the angle of the other one.
        @test last(last(get_state_series(results, (EVENT_GENERATOR, :δ)))) > 4π
        @test isnothing(get_loss_of_synchronism(results))
    end
    # A second loss is possible after the two islands connect again.
    close = [BranchImpedanceChange(1.5, Line, "second-circuit", 1.0)]
    sim = run_limited(sys, [trips; close], last(CLEARING_SOLVERS))
    loss = get_loss_of_synchronism(read_results(sim))
    @test 1.5 <= loss.time <= 1.5 + 1e-3
    @test loss.units == (EVENT_GENERATOR, RECEIVING_UNIT)
end

@testset "Test the units with an angle, $name" for (name, units) in (
    ("psid_test_threebus_machine_vsm", 3),
    ("psid_test_droop_inverter", 2),
    ("psid_test_gfoll_inverter", 1),
)
    sys = build_input_case(name)
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    @test length(PSID._get_units_with_angle(PSID.get_simulation_inputs(sim))) == units
    units > 1 && continue
    # A limit without two angles to compare can never act.
    @test execute!(
        sim,
        Rodas5P();
        angle_limit = π,
        console_level = Logging.Error + 1,
    ) == PSID.SIMULATION_FAILED
    @test occursin("needs two units", event_log(sim))
end
