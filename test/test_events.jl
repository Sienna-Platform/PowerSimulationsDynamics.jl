"""
Test that each perturbation restarts the solver from a consistent state, that perturbations at
the same time act in order, and that a three-phase fault agrees with a solution written by hand.
"""

using PowerSystems: @u_str
import SparseArrays

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/jacobian_cases.jl"))

# The two solvers share the models, but not the way to restart.
function test_event_solvers(sys, events; tols = (1e-8,), limit = 1e-5, kwargs...)
    for tol in tols
        ida = run_event_case(ResidualModel, IDA(), sys, events; tol = tol, kwargs...)
        rodas =
            run_event_case(MassMatrixModel, Rodas5P(), sys, events; tol = tol, kwargs...)
        @test solution_difference(ida, rodas) < limit
        @test solution_movement(rodas) > 100 * limit
    end
    return
end

# With A5 and no denominator, x_p3 of an IEEEST is the derivative of its input, the speed.
# Test it after the events at `time`, and return its jump.
function test_speed_derivative(sim, time)
    inputs = PSID.get_simulation_inputs(sim)
    states = PSID.make_global_state_map(inputs)[EVENT_GENERATOR]
    solution = event_solution(sim)
    before = solution.u[findfirst(==(time), solution.t)]
    after = solution.u[findlast(==(time), solution.t)]
    f = similar(after)
    MassMatrixModel(inputs, after, PSID.SimCache)(f, after, inputs, time)
    ω = states[:ω]
    @test after[states[:x_p3]] ≈ f[ω] / PSID.get_mass_matrix(inputs)[ω, ω] rtol = 1e-4
    return abs(after[states[:x_p3]] - before[states[:x_p3]])
end

# Trips a device and removes the equation of its speed from the step for the states of a model
# of index 2, so that step has no solution.
struct SingularTrip <: PSID.Perturbation
    time::Float64
    device::DynamicInjection
end

function PSID.get_affect(inputs::PSID.SimulationInputs, sys::System, pert::SingularTrip)
    trip = PSID.get_affect(inputs, sys, GeneratorTrip(pert.time, pert.device))
    ix = PSID.make_global_state_map(inputs)[get_name(pert.device)][:ω]
    return integrator -> begin
        trip(integrator)
        PSID.get_mass_matrix(integrator.p)[ix, ix] = -PSID.INDEX_2_STEP
    end
end

@testset "Test IDA continues after each perturbation with low tolerances" begin
    sys = build_event_omib()
    ω_index =
        let inputs = PSID.get_simulation_inputs(
                event_simulation(ResidualModel, sys, PSID.Perturbation[]),
            )
            PSID.make_global_state_map(inputs)[EVENT_GENERATOR][:ω]
        end
    step = PSY.get_P_ref(event_device(sys)) + 0.1
    for event in (
        event_reference(sys, :P_ref, step),
        BranchTrip(0.5, Line, "second-circuit"),
        BranchImpedanceChange(0.5, Line, "second-circuit", 5.0),
        SourceBusVoltageChange(0.5, only(get_components(Source, sys)), :V_ref, 1.0),
        # IDA lost this change without a restart.
        PerturbState(0.5, ω_index, 0.01),
    )
        test_event_solvers(sys, [event]; tols = (1e-8, 1e-10))
    end
end

@testset "Test perturbations of a system with machines and loads" begin
    sys = build_event_threebus()
    # The load at the bus of the source barely moves the rest.
    load = get_component(PSY.StandardLoad, sys, "load1021")
    for event in (
        BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1"),
        event_reference(sys, :V_ref, 1.05),
        GeneratorTrip(0.5, event_device(sys, "generator-103-1")),
        LoadChange(0.5, load, :P_ref_impedance, 1.0),
        LoadTrip(0.5, load),
        BusFault(0.5, 0.6, 103; r = 1e-4),
    )
        test_event_solvers(sys, [event]; tols = (1e-8, 1e-10))
    end
    # A run does not change the System of the user, and a second run repeats the first.
    @test PSY.get_available(load)
    sim = event_simulation(ResidualModel, sys, LoadTrip(0.5, load))
    runs = map(1:2) do _
        @test execute!(sim, IDA(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return event_solution(sim).u
    end
    @test maximum(maximum(abs, a - b) for (a, b) in zip(runs...)) < 1e-5
end

@testset "Test the solution shows the jump of a perturbation" begin
    sys = build_event_omib()
    trip = BranchTrip(0.5, Line, "second-circuit")
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
        sim = run_event_case(model, solver, sys, [trip])
        inputs = PSID.get_simulation_inputs(sim)
        solution = event_solution(sim)
        @test solution.u[1] == PSID.get_initial_conditions(sim)
        ix = findall(==(0.5), solution.t)
        @test length(ix) == 2
        before, after = solution.u[ix]
        differential = PSID.get_DAE_vector(inputs)
        @test before[differential] == after[differential]
        @test maximum(abs, before - solution.u[1]) < 1e-7
        @test maximum(abs, before - after) > 1e-3

        # The state after the trip solves the equations of the new network.
        f = similar(after)
        MassMatrixModel(inputs, after, PSID.SimCache)(f, after, inputs, 0.5)
        @test maximum(abs, f[.!differential]) < 1e-10
        MassMatrixModel(inputs, after, PSID.SimCache)(f, before, inputs, 0.5)
        @test maximum(abs, f[.!differential]) > 1e-2
    end
end

@testset "Test perturbations at the same time act in the given order" begin
    sys = build_event_omib()
    trip = BranchTrip(0.5, Line, "second-circuit")
    first_step = event_reference(sys, :P_ref, 0.9)
    last_step = event_reference(sys, :P_ref, 0.6)
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
        both = run_event_case(model, solver, sys, [first_step, trip, last_step])
        expected = run_event_case(model, solver, sys, [last_step, trip])
        # The order of the additions in the Ybus and the steps are the same, so the runs are equal.
        @test solution_difference(both, expected) < 1e-9
        @test PSID.get_P_ref(only(both.inputs.dynamic_injectors)) == 0.6
        @test count(==(0.5), event_solution(both).t) == 2

        # Times that differ by rounding count as one.
        late = event_reference(sys, :P_ref, 0.6; time = 0.5 + eps(0.5))
        rounded = run_event_case(model, solver, sys, [trip, late])
        @test rounded.tstops == [0.5]
        @test solution_difference(rounded, expected) < 1e-9
    end
end

@testset "Test repeated perturbations of one load" begin
    sys = build_event_threebus()
    load = get_component(PSY.StandardLoad, sys, "load1021")
    ratio = PSY.get_base_power(load) / PSY.get_base_power(sys)
    exponential = map(1:2) do i
        ld = PSY.ExponentialLoad(;
            name = "exponential-$i",
            available = true,
            bus = PSY.get_bus(sys, 102),
            active_power = 0.1 * i,
            reactive_power = 0.05 * i,
            alpha = 2.0,
            beta = 2.0,
            base_power = 100.0,
            max_active_power = 1.0,
            max_reactive_power = 1.0,
            input_basis = u"CU",
        )
        add_component!(sys, ld)
        return ld
    end
    inputs = PSID.SimulationInputs(ResidualModel, sys, ConstantFrequency())
    apply!(event) = PSID.get_affect(inputs, sys, event)(MockIntegrator(inputs))
    wrapper = only(filter(w -> PSY.get_name(w) == "BUS 2", PSID.get_static_loads(inputs)))
    apply!(LoadChange(0.5, load, :P_ref_impedance, 0.8))
    apply!(LoadChange(0.5, load, :P_ref_impedance, 0.6))
    apply!(LoadChange(0.5, load, :Q_ref_power, 0.3))
    @test PSID.get_P_impedance(wrapper) ≈ 0.6 * ratio
    @test PSID.get_Q_power(wrapper) ≈ 0.3 * ratio
    for _ in 1:2
        apply!(LoadTrip(0.5, load))
        @test abs(PSID.get_P_impedance(wrapper)) < 1e-12
        @test abs(PSID.get_Q_impedance(wrapper)) < 1e-12
        @test abs(PSID.get_Q_power(wrapper)) < 1e-12
    end
    # The trip of the first load leaves the second one in place.
    apply!(LoadTrip(0.5, exponential[1]))
    apply!(LoadChange(0.5, exponential[2], :P_ref_power, 0.4))
    @test [p.P_exp for p in PSID.get_exp_params(wrapper)] ≈ [0.0, 0.4]
    apply!(LoadTrip(0.5, exponential[2]))
    @test all(iszero(p.P_exp) && iszero(p.Q_exp) for p in PSID.get_exp_params(wrapper))
    # A change after a trip connects each type of load again, with its terms before the trip.
    apply!(LoadChange(0.5, exponential[2], :P_ref_power, 0.5))
    @test [p.P_exp for p in PSID.get_exp_params(wrapper)] ≈ [0.0, 0.5]
    @test [p.Q_exp for p in PSID.get_exp_params(wrapper)] ≈ [0.0, 0.1]
    Q_impedance = PSY.get_impedance_reactive_power(load, u"SU")
    @test Q_impedance > 0.01
    apply!(LoadChange(0.5, load, :P_ref_impedance, 0.7))
    @test PSID.get_P_impedance(wrapper) ≈ 0.7 * ratio
    @test PSID.get_Q_impedance(wrapper) ≈ Q_impedance
    @test PSID.get_Q_power(wrapper) ≈ 0.3 * ratio
end

@testset "Test a $T of an unavailable load is ignored" for (T, change) in (
    (LoadTrip, ()),
    (LoadChange, (:P_ref_impedance, 0.5)),
)
    sys = build_event_threebus()
    load = get_component(PSY.StandardLoad, sys, "load1021")
    # The simulation then has no load at this bus.
    PSY.set_available!(load, false)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 0.2),
        T(0.1, load, change...),
    )
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    @test all(u -> isapprox(u, sim.x0_init; atol = 1e-6), read_results(sim).solution.u)
end

@testset "Test perturbations with time constants of zero" begin
    # The field voltage of this exciter is algebraic.
    sys = replace_controls!(
        build_event_threebus();
        avr = PSY.SEXS(; Ta_Tb = 0.1, Tb = 10.0, K = 20.0, Te = 0.0, V_lim = (-10.0, 10.0)),
    )
    inputs = PSID.get_simulation_inputs(
        event_simulation(ResidualModel, sys, PSID.Perturbation[]),
    )
    differential = PSID.get_DAE_vector(inputs)
    @test differential == .!iszero.(LinearAlgebra.diag(PSID.get_mass_matrix(inputs)))
    @test !differential[PSID.make_global_state_map(inputs)[EVENT_GENERATOR][:Vf]]
    for events in (
        [event_reference(sys, :V_ref, 1.05)],
        [BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1")],
        [BusFault(0.5, 0.6, 102; r = 1e-4), BranchTrip(0.6, Line, "BUS 1-BUS 2-i_1")],
        [GeneratorTrip(0.5, event_device(sys))],
    )
        test_event_solvers(sys, events; tols = (1e-8, 1e-10), limit = 5e-5)
    end
end

event_stabilizer(; filter...) = replace_controls!(
    build_event_threebus();
    avr = PSY.SEXS(; Ta_Tb = 0.1, Tb = 10.0, K = 20.0, Te = 0.1, V_lim = (-10.0, 10.0)),
    pss = PSY.IEEEST(;
        input_code = 1,
        remote_bus_control = 0,
        A1 = 0.0,
        A2 = 0.0,
        A3 = 0.0,
        A4 = 0.0,
        A5 = 0.0,
        A6 = 0.0,
        T1 = 0.2,
        T2 = 0.05,
        T3 = 0.2,
        T4 = 0.05,
        T5 = 5.0,
        T6 = 5.0,
        Ks = 1.0,
        Ls_lim = (-0.1, 0.1),
        Vcu = 0.0,
        Vcl = 0.0,
        filter...,
    ),
)

@testset "Test perturbations of a stabilizer without its filter" begin
    sys = event_stabilizer()
    for events in (
        [event_reference(sys, :V_ref, 1.05)],
        [BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1")],
        [BusFault(0.5, 0.6, 102; r = 1e-3), BranchTrip(0.6, Line, "BUS 1-BUS 2-i_1")],
    )
        test_event_solvers(sys, events; tols = (1e-8, 1e-10), limit = 5e-5)
    end
end

@testset "Test perturbations of a model of index 2" begin
    # This stabilizer needs the derivative of its input, a state that is not in its own equation.
    sys = event_stabilizer(; A5 = 0.05)
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    inputs = PSID.get_simulation_inputs(sim)
    x0 = PSID.get_initial_conditions(sim)
    algebraic = findall(!, PSID.get_DAE_vector(inputs))
    J = PSID.get_jacobian(MassMatrixModel, inputs, x0, false).Jv[algebraic, algebraic]
    @test LinearAlgebra.rank(J) < length(algebraic)
    trip = BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1")
    fault = BusFault(0.5, 0.6, 102; r = 1e-3)
    # IDA can stop below these tolerances, because its error test includes those states.
    for (events, tol, limit) in (
        ([event_reference(sys, :V_ref, 1.05)], 1e-7, 5e-5),
        ([trip], 1e-7, 5e-5),
        ([fault, BranchTrip(0.6, Line, "BUS 1-BUS 2-i_1")], 1e-6, 5e-4),
    )
        test_event_solvers(sys, events; tols = (tol,), limit = limit)
    end

    sim = event_simulation(ResidualModel, sys, trip; console_level = Logging.Error + 1)
    @test execute!(
        sim,
        IDA();
        abstol = 1e-10,
        reltol = 1e-10,
        console_level = Logging.Error + 1,
    ) == PSID.SIMULATION_FAILED
    # The user learns the cause and what to do.
    @test occursin("(x_p3 of $EVENT_GENERATOR)", event_log(sim))
    @test occursin("Use a MassMatrixModel with a solver such as Rodas5P", event_log(sim))

    # An event without a solution for these states stops the simulation.
    other = event_device(sys, "generator-103-1")
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P())),
        sparse_jacobian in (true, false)

        sim = event_simulation(
            model,
            sys,
            SingularTrip(0.5, other);
            console_level = Logging.Error + 1,
            sparse_jacobian,
        )
        @test execute!(sim, solver; console_level = Logging.Error + 1) ==
              PSID.SIMULATION_FAILED
        # The network has a solution here.
        @test occursin("stops at the perturbation at time 0.5", event_log(sim))
        @test occursin("equations: x_p3 of $EVENT_GENERATOR", event_log(sim))
        @test !occursin("The network has no solution", event_log(sim))
    end

    # The states of this machine and stabilizer jump by more than their size.
    sys = build_controls_case(; pss = pss_input(; input_code = 1, A5 = 0.05))
    sim = run_event_case(
        MassMatrixModel,
        Rodas5P(),
        sys,
        [BusFault(0.5, 0.6, 102; r = 1e-3)];
        tol = 1e-9,
    )
    @test test_speed_derivative(sim, 0.6) > 0.1
end

@testset "The step at an event is the same with a sparse Jacobian" begin
    sys = build_controls_case(; pss = pss_input(; input_code = 1, A5 = 0.05))
    fault = BusFault(0.5, 0.6, 102; r = 1e-3)
    dense, sparse = map((false, true)) do sparse_jacobian
        sim = run_event_case(
            MassMatrixModel,
            Rodas5P(),
            sys,
            [fault];
            tol = 1e-9,
            sparse_jacobian,
        )
        @test test_speed_derivative(sim, 0.6) > 0.1
        return sim
    end
    @test solution_difference(dense, sparse) < 1e-6
end

@testset "The rank test of a sparse Jacobian" begin
    singular = [1.0 2.0 0.0; 2.0 4.0 0.0; 0.0 1.0 3.0]
    state = copy(PSID.Random.default_rng())
    for (J, is_regular) in (
        (singular, false),
        (singular + LinearAlgebra.I, true),
        # The factors exist, and the matrix is singular within the rounding error.
        ([1.0 2.0 0.0; 2.0 nextfloat(4.0) 0.0; 0.0 1.0 3.0], false),
        (zeros(0, 0), true),
        # The factors of a symmetric matrix have no pivots.
        ([0.0 1.0; 1.0 0.0], true),
        ([0.0 1.0 1.0; 1.0 0.0 1.0; 1.0 1.0 0.0], true),
        ([1.0 0.0; 0.0 1e-17], false),
    )
        @test PSID._is_index_1(J) == is_regular
        is_regular && !isempty(J) &&
            @test PSID._estimate_condition(J) ≈ LinearAlgebra.cond(J, 1)
        @test PSID._is_index_1(SparseArrays.sparse(J)) == is_regular
    end
    # The random numbers of the user do not change.
    @test copy(PSID.Random.default_rng()) == state

    dense, sparse = PSID._get_null_vectors.((singular, SparseArrays.sparse(singular)))
    @test size(dense) == size(sparse) == (3, 1)
    @test maximum(abs, singular * sparse) < 1e-14
    # Sparse vectors without this step are almost parallel here.
    parallel = [1.0 1e4 1e4+1; 0.0 0.0 0.0; 0.0 0.0 0.0]
    dense, sparse = PSID._get_null_vectors.((parallel, SparseArrays.sparse(parallel)))
    @test sparse' * sparse ≈ LinearAlgebra.I
    @test sparse * sparse' ≈ dense * dense'
    # The solver of an event accepts a singular matrix, dense or sparse.
    b = singular * [1.0, 2.0, 3.0]
    for J in (singular, SparseArrays.sparse(singular))
        solution = PSID.solve_trust_region(
            (r, x) -> r .= singular * x .- b,
            (matrix, x) -> matrix .= J,
            zeros(3),
            J;
            ftol = 1e-9,
        )
        @test solution.f_converged
        @test singular * solution.zero ≈ b
    end
end

# Model, solver and options of the three ways that a step at an event can take
const EVENT_SETUPS = (
    (ResidualModel, IDA(), (;)),
    (MassMatrixModel, Rodas5P(), (;)),
    (MassMatrixModel, Rodas5P(), (; sparse_jacobian = true)),
)

load_at_bus(sys, number) =
    only(get_components(l -> get_number(get_bus(l)) == number, PSY.StandardLoad, sys))

# Its voltage goes to zero, and the bus 101 keeps its source.
function test_dead_event_island(sim, buses = (102, 103))
    log = event_log(sim)
    @test count(
        "buses $(join(buses, ", ")) has no connected source, so its voltage goes to zero",
        log,
    ) == 1
    results = read_results(sim)
    for bus in buses
        ts, V = get_voltage_magnitude_series(results, bus)
        @test all(iszero, V[ts .> 0.5])
    end
    @test last(last(get_voltage_magnitude_series(results, 101))) > 0.9
    return
end

# The current of these loads has no path at a voltage other than zero.
@testset "An island without a source has zero voltage, $model, $options" for (
        model,
        solver,
        options,
    ) in EVENT_SETUPS,
    (loads, buses_without_load) in (
        (transform_load_to_constant_current, [102]),
        (transform_load_to_constant_power, Int[]),
    )

    sys = build_event_threebus(; loads)
    events = PSID.Perturbation[
        BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1"),
        BranchTrip(0.5, Line, "BUS 1-BUS 3-i_1"),
        GeneratorTrip(0.5, event_device(sys, "generator-102-1")),
        GeneratorTrip(0.5, event_device(sys, "generator-103-1")),
    ]
    append!(events, LoadTrip.(0.5, load_at_bus.(Ref(sys), buses_without_load)))
    sim = event_simulation(model, sys, events; tspan = (0.0, 0.6), options...)
    @test execute!(sim, solver; console_level = Logging.Error + 1) ==
          PSID.SIMULATION_FINALIZED
    test_dead_event_island(sim)
end

# The buses 102 and 103 lose bus 101 and their machines, and keep two loads with this power.
function island_events(sys, power)
    events = PSID.Perturbation[
        BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1"),
        BranchTrip(0.5, Line, "BUS 1-BUS 3-i_1"),
        GeneratorTrip(0.5, event_device(sys, "generator-102-1")),
        GeneratorTrip(0.5, event_device(sys, "generator-103-1")),
    ]
    for bus in (102, 103), (signal, value) in ((:P_ref_power, power), (:Q_ref_power, 0.0))
        push!(events, LoadChange(0.5, load_at_bus(sys, bus), signal, value))
    end
    return events
end

# An entry that stays between the island and the source would give a voltage below the limit.
@testset "An island of small loads without a source has zero voltage, $model, $options" for (
        model,
        solver,
        options,
    ) in EVENT_SETUPS,
    power in (3e-5, 1e-4, 3e-4)

    sys = build_event_threebus(; loads = transform_load_to_constant_power)
    events = island_events(sys, power)
    sim = event_simulation(model, sys, events; tspan = (0.0, 0.6), options...)
    @test execute!(sim, solver; console_level = Logging.Error + 1) ==
          PSID.SIMULATION_FINALIZED
    test_dead_event_island(sim)
end

# Four buses in a ring, and bus 104 has no device.
function build_event_ring()
    sys = build_event_threebus(; loads = transform_load_to_constant_power)
    bus = ACBus(;
        number = 104,
        name = "BUS 4",
        available = true,
        bustype = ACBusTypes.PQ,
        voltage_limits = (min = 0.8, max = 1.2),
        base_voltage = PSY.get_base_voltage(PSY.get_bus(sys, 102)),
        voltage_setpoint = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, bus)
    for (number, r, x) in ((102, 0.0043, 0.203), (103, 0.0056, 0.083))
        arc = PSY.Arc(; from = PSY.get_bus(sys, number), to = bus)
        add_component!(sys, arc)
        line = Line(;
            name = "ring-$number",
            available = true,
            arc,
            r,
            x,
            b = (from = 0.0, to = 0.0),
            rating = 50.0,
            angle_limits = (min = -1.0, max = 1.0),
            input_basis = u"CU",
        )
        add_component!(sys, line)
    end
    return sys
end

# The rows of this Ybus do not sum to zero in single precision, so Newton finds voltages.
@testset "An island in a ring without a source has zero voltage, $model, $options" for (
    model,
    solver,
    options,
) in EVENT_SETUPS
    sys = build_event_ring()
    sim = event_simulation(
        model,
        sys,
        island_events(sys, 0.01);
        tspan = (0.0, 0.6),
        options...,
    )
    @test execute!(sim, solver; console_level = Logging.Error + 1) ==
          PSID.SIMULATION_FINALIZED
    test_dead_event_island(sim, (102, 103, 104))
end

# From the voltages of a bolted fault, Newton finds the low voltage solution of the load.
@testset "A constant power load connects when the last fault clears, $model, $options" for (
    model,
    solver,
    options,
) in EVENT_SETUPS
    sys = build_event_threebus()
    load = load_at_bus(sys, 103)
    fault(number, start, stop) = BusFault(start, stop, number; r = 1e-5)
    trips = [
        LoadChange(0.1, load, signal, 0.0) for
        signal in (:P_ref_impedance, :Q_ref_impedance)
    ]
    function run(faults, time)
        events = [trips; LoadChange(time, load, :P_ref_power, 0.5); faults]
        sim = run_event_case(model, solver, sys, events; tspan = (0.0, 0.8), options...)
        _, V = get_voltage_magnitude_series(read_results(sim), 103; dt = [0.62, 0.8])
        return V
    end
    for faults in ([fault(103, 0.5, 0.6)], [fault(103, 0.5, 0.6), fault(102, 0.55, 0.6)])
        # The voltages are normal if the load connects a little later.
        expected = run(faults, 0.601)
        @test minimum(expected) > 0.8
        @test run(faults, 0.6) ≈ expected atol = 5e-3
    end
end

@testset "A failed run without a hidden state does not name one" begin
    # Without the Ybus, no equation has the voltage of bus 104.
    open_lines!(integrator) = fill!(integrator.p.ybus_rectangular, 0.0)
    callback = PSID.SciMLBase.DiscreteCallback((u, t, _) -> t == 0.1, open_lines!)
    sim = event_simulation(ResidualModel, build_event_ring(), PSID.Perturbation[])
    options = (; callback, tstops = [0.1], console_level = Logging.Error + 1)
    @test execute!(sim, IDA(); options...) == PSID.SIMULATION_FAILED
    @test occursin("The simulation failed with return code", event_log(sim))
    @test !occursin("do not appear in their own equations", event_log(sim))
end

@testset "A run that fails at its start leaves no results of the run before" begin
    sim = run_event_case(ResidualModel, IDA(), build_event_omib(), PSID.Perturbation[])
    results = read_results(sim)
    # This solver is not for a ResidualModel.
    @test execute!(sim, Rodas5P(); console_level = Logging.Error + 1) ==
          PSID.SIMULATION_FAILED
    @test isnothing(read_results(sim))
    @test results.solution.retcode == SciMLBase.ReturnCode.Success
end

@testset "The step near the load limit, $sparse_jacobian" for sparse_jacobian in
                                                              (false, true)
    sys = build_event_threebus(; loads = transform_load_to_constant_current)
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[]; sparse_jacobian)
    # Largest error of the algebraic equations after the step, or `Inf` without a solution
    function step_error(current)
        run = deepcopy(sim)
        model = MassMatrixModel(run.inputs, run.x0_init, PSID.SimCache)
        integrator = (; u = run.x0_init, p = run.inputs, t = 0.5)
        change = LoadChange(0.5, load_at_bus(sys, 103), :P_ref_current, current)
        PSID.get_affect(run.inputs, sys, change)(integrator)
        try
            PSID._solve_algebraic_states!(integrator, model, run.problem.f.jac)
        catch
            return Inf
        end
        residual = similar(integrator.u)
        PSID._evaluate_model!(residual, integrator.u, model, integrator)
        return maximum(abs, residual[.!PSID.get_DAE_vector(run.inputs)])
    end
    low, high = 0.5, 14.0
    for _ in 1:40
        middle = (low + high) / 2
        isfinite(step_error(middle)) ? (low = middle) : (high = middle)
    end
    for distance in (1e-2, 1e-6, 1e-10, 1e-11, 1e-12, 1e-13)
        @test step_error(low * (1 - distance)) < 1e-8
    end
end

delay_governor(Td) = PSY.DEGOV(;
    T1 = 0.0,
    T2 = 0.0,
    T3 = 0.0,
    K = 18.0,
    T4 = 12.0,
    T5 = 5.0,
    T6 = 0.2,
    Td,
    P_ref = 0.0,
)

@testset "Test perturbations of a delay model" begin
    sys = replace_controls!(build_event_omib(); governor = delay_governor(0.5))
    events =
        [BusFault(0.6, 0.7, 102; x = 0.01), BranchTrip(0.7, Line, "second-circuit")]
    a, b = map((Rodas4(), Rodas5P())) do solver
        sim = run_event_case(MassMatrixModel, MethodOfSteps(solver), sys, events)
        inputs = PSID.get_simulation_inputs(sim)
        solution = event_solution(sim)
        @test solution.u[1] == PSID.get_initial_conditions(sim)
        after = solution.u[findlast(==(0.7), solution.t)]
        f = similar(after)
        history(p, t; idxs) = after[idxs]
        MassMatrixModel(inputs, after, PSID.SimCache)(f, after, history, inputs, 0.7)
        @test maximum(abs, f[.!PSID.get_DAE_vector(inputs)]) < 1e-10
        return sim
    end
    # Between steps the solvers interpolate algebraic states with less accuracy.
    differential = PSID.get_DAE_vector(PSID.get_simulation_inputs(a))
    @test event_solution(a).t == event_solution(b).t
    @test maximum(
        maximum(abs, (x - y)[differential]) for
        (x, y) in zip(event_solution(a).u, event_solution(b).u)
    ) < 1e-5
    @test solution_movement(a) > 1e-2
end

# Until the delay ends, the governor gives the torque from before the trip, as a fixed torque does.
@testset "Test the trip of $tripped in a delay model" for tripped in
                                                          (
    "generator-102-1",
    "generator-103-1",
)
    function run_trip(governor, solver)
        sys = replace_controls!(build_event_threebus(); governor)
        trip = GeneratorTrip(0.5, event_device(sys, tripped))
        return read_results(run_event_case(MassMatrixModel, solver, sys, [trip]))
    end
    other = only(setdiff(("generator-102-1", "generator-103-1"), (tripped,)))
    times = 0.0:0.01:2.0
    function largest_difference(a, b, is_compared = :)
        series = (
            run -> get_state_series(run, (other, :ω); dt = 0.01),
            run -> get_activepower_series(run, other; dt = 0.01),
        )
        return maximum(series) do get_series
            return maximum(abs, (last(get_series(a)) - last(get_series(b)))[is_compared])
        end
    end
    delayed = run_trip(delay_governor(0.5), MethodOfSteps(Rodas5P()))
    fixed = run_trip(tg_none(), Rodas5P())
    # The governor of 102 trips with its unit.
    if tripped == EVENT_GENERATOR
        @test largest_difference(delayed, fixed) < 1e-6
    else
        @test largest_difference(delayed, fixed, times .<= 1.0) < 1e-6
        # A small delay gives the results of the model without a delay.
        short = run_trip(delay_governor(1e-3), MethodOfSteps(Rodas5P()))
        none = run_trip(delay_governor(0.0), Rodas5P())
        effect = largest_difference(delayed, none)
        @test effect > 1e-4
        @test largest_difference(short, none) < 0.01 * effect
    end
end

# Stabilizer and governor of the units below, with a filter that can have equal constants in its
# numerator and denominator
jump_stabilizer(; filter...) =
    build_controls_case(; pss = pss_input(; input_code = 4, filter...), tg = tg_type1())
governor_without_lags(; filter...) = PSY.DEGOV(;
    T1 = 0.0,
    T2 = 0.0,
    T3 = 0.0,
    K = 18.0,
    T4 = 0.0,
    T5 = 0.0,
    T6 = 0.0,
    Td = 0.5,
    P_ref = 0.0,
    filter...,
)
jump_governor(; filter...) =
    replace_controls!(build_event_omib(); governor = governor_without_lags(; filter...))
const JUMP_CASES = (
    (
        "IEEEST",
        jump_stabilizer,
        (; A1 = 0.05, A5 = 0.05),
        (; A5 = 0.05),
        "x_p3" => "A1",
        sys -> event_reference(sys, :P_ref, 0.51),
        Rodas5P(),
    ),
    (
        "DEGOV",
        jump_governor,
        (; T1 = 0.05, T3 = 0.05, T4 = 0.1, T5 = 0.1),
        (; T3 = 0.05, T5 = 0.1, T6 = 0.02),
        "x_ecb1" => "T1",
        _ -> PerturbState(0.5, (EVENT_GENERATOR, :ω), 1e-4),
        MethodOfSteps(Rodas5P()),
    ),
)

@testset "Test a jump in the input of a block without time constants, $name" for (
    name,
    build,
    equal,
    improper,
    (state, parameter),
    event,
    solver,
) in JUMP_CASES
    # Equal constants cancel, so this block also gives its input, with a regular equation.
    ω, ω_equal = map((build(), build(; equal...))) do sys
        sim = run_event_case(MassMatrixModel, solver, sys, [event(sys)]; tol = 1e-10)
        return last(
            get_state_series(read_results(sim), (EVENT_GENERATOR, :ω); dt = 0.01),
        )
    end
    @test ω ≈ ω_equal atol = 1e-8
    @test maximum(abs, ω .- 1.0) > 5e-5

    # A numerator without a lag needs the derivative of the jump.
    sys = build(; improper...)
    for sparse_jacobian in (false, true)
        sim = event_simulation(
            MassMatrixModel,
            sys,
            event(sys);
            sparse_jacobian,
            console_level = Logging.Error + 1,
        )
        @test execute!(sim, solver; console_level = Logging.Error + 1) ==
              PSID.SIMULATION_FAILED
        @test occursin("follow a jump at once: $state of $EVENT_GENERATOR.", event_log(sim))
        @test occursin("above zero to $parameter of $EVENT_GENERATOR.", event_log(sim))
        @test !occursin("The network has no solution", event_log(sim))
    end
end

lagless_exciter() = PSY.ESAC1A(;
    Tr = 0.0,
    Tb = 0.0,
    Tc = 0.0,
    Ka = 40.0,
    Ta = 0.0,
    Va_lim = (-14.5, 14.5),
    Te = 0.8,
    Kf = 0.03,
    Tf = 1.0,
    Kc = 0.2,
    Kd = 0.38,
    Ke = 1.0,
    E_sat = (3.0, 4.0),
    Se = (0.03, 0.1),
    Vr_lim = (-5.43, 6.03),
)

@testset "The Jacobian of blocks without time constants, $name, $model" for (
        name,
        build,
        states,
    ) in (
        ("IEEEST", event_stabilizer, (:x_p1, :x_p2, :x_p3, :x_p4)),
        (
            "IEEEST with A5",
            () -> event_stabilizer(; A5 = 0.05),
            (:x_p1, :x_p2, :x_p3),
        ),
        (
            "DEGOV",
            () -> jump_governor(; Td = 0.0),
            (:x_ecb1, :x_ecb2, :x_act1, :x_act2),
        ),
        (
            "ESAC1A",
            () -> replace_controls!(build_event_threebus(); avr = lagless_exciter()),
            (:Vm, :Vr1, :Vr2),
        ),
    ),
    model in (ResidualModel, MassMatrixModel)

    sys = build()
    # Only the mass matrix model takes a governor with a delay.
    model == ResidualModel && !isempty(PSID.get_system_delays(sys)) && continue
    sim = event_simulation(model, sys, PSID.Perturbation[])
    @test sim.status == PSID.BUILT
    index = PSID.make_global_state_map(sim.inputs)[EVENT_GENERATOR]
    differential = PSID.get_DAE_vector(sim.inputs)
    @test !any(state -> differential[index[state]], states)
    test_jacobians(sim)
end

@testset "Test the error for a jump of the current of a filter without capacitance" begin
    sys = build_input_case("psid_test_threebus_machine_vsm")
    inverter = only(get_components(DynamicInverter, sys))
    name = get_name(inverter)
    PSY.set_cf!(PSY.get_filter(inverter), 0.0)
    jump = PerturbState(0.5, (name, :ir_filter), 0.01)
    sim = event_simulation(MassMatrixModel, sys, jump; console_level = Logging.Error + 1)
    @test execute!(sim, Rodas5P(); console_level = Logging.Error + 1) ==
          PSID.SIMULATION_FAILED
    @test occursin("at once: vi_filter of $name, vr_filter of $name.", event_log(sim))
    @test occursin("Give a value above zero to cf of $name.", event_log(sim))

    # A jump of the speed breaks only the governor, and the filter is not named.
    unit = get_name(only(get_components(DynamicGenerator, sys)))
    governor = governor_without_lags(; T3 = 0.05, T5 = 0.1, T6 = 0.02)
    replace_controls!(sys; governor, name = unit)
    jump = PerturbState(0.5, (unit, :ω), 1e-4)
    sim = event_simulation(MassMatrixModel, sys, jump; console_level = Logging.Error + 1)
    solver = MethodOfSteps(Rodas5P())
    @test execute!(sim, solver; console_level = Logging.Error + 1) == PSID.SIMULATION_FAILED
    @test occursin("at once: x_ecb1 of $unit. ", event_log(sim))
    @test occursin("Give a value above zero to T1 of $unit.", event_log(sim))
end

@testset "Test a perturbation without a solution stops the simulation" begin
    sys = build_event_threebus(; loads = transform_load_to_constant_power)
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P())),
        sparse_jacobian in (true, false)

        # The loads need more power than a bus at zero voltage can give.
        fault = BusFault(0.5, 0.6, 102; r = 1e-4)
        sim = event_simulation(model, sys, fault; sparse_jacobian)
        @test execute!(sim, solver; console_level = Logging.Error + 1) ==
              PSID.SIMULATION_FAILED
        @test occursin("no solution after the perturbation at time 0.5", event_log(sim))
        # The results before the failure stay.
        results = read_results(sim)
        @test event_solution(sim).retcode == SciMLBase.ReturnCode.Failure
        @test last(event_solution(sim).t) == 0.5
        _, voltage = get_voltage_magnitude_series(results, 102)
        @test voltage[end] ≈ voltage[1] rtol = 1e-6
        @test occursin("Simulation Results", sprint(show, MIME"text/plain"(), results))
        fault = BusFault(0.5, 0.6, 102; r = 0.5)
        run_event_case(model, solver, sys, [fault]; sparse_jacobian)
    end
end

@testset "Test PerturbState changes only differential states" begin
    sys = build_event_threebus()
    # The index of a bus voltage, and one after the last state
    for index in (1, 10_000)
        sim = event_simulation(
            ResidualModel,
            sys,
            PerturbState(0.5, index, 0.01);
            console_level = Logging.Error + 1,
        )
        @test sim.status == PSID.BUILD_FAILED
        @test occursin("because it is not a differential state", event_log(sim))
    end
end

@testset "Test PerturbState by the name of the state" begin
    sys = build_event_omib()
    state = (EVENT_GENERATOR, :ω)
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
        by_name = run_event_case(model, solver, sys, PerturbState(0.5, state, 0.01))
        inputs = PSID.get_simulation_inputs(by_name)
        index = PSID.make_global_state_map(inputs)[EVENT_GENERATOR][:ω]
        @test get_state_index(by_name, EVENT_GENERATOR, :ω) == index
        by_index = run_event_case(model, solver, sys, PerturbState(0.5, index, 0.01))
        @test solution_difference(by_name, by_index) == 0.0

        # The new value does not depend on the value before the event
        first_change = PerturbState(0.5, state, 0.01)
        event = PerturbState(0.5, state, 1.02; is_absolute = true)
        absolute = run_event_case(model, solver, sys, [first_change, event])
        after = findlast(==(0.5), event_solution(absolute).t)
        @test event_solution(absolute).u[after][index] == 1.02
    end

    # A device or a state that the simulation does not have
    built = event_simulation(ResidualModel, sys, PSID.Perturbation[])
    for name in (("generator", :ω), (EVENT_GENERATOR, :ω_oc))
        event = PerturbState(0.5, name, 0.01)
        sim = event_simulation(
            ResidualModel,
            sys,
            event;
            console_level = Logging.Error + 1,
        )
        @test sim.status == PSID.BUILD_FAILED
        message = "no state $(last(name)) of $(first(name))"
        @test occursin(message, event_log(sim))
        @test_throws message get_state_index(built, name...)
    end
end

@testset "Test the times, stops and callbacks of a simulation" begin
    sys = build_event_omib()
    trip(time) = BranchTrip(time, Line, "second-circuit")
    for time in (0.0, -1.0)
        sim = event_simulation(
            ResidualModel,
            sys,
            trip(time);
            console_level = Logging.Error + 1,
        )
        @test sim.status == PSID.BUILD_FAILED
        @test occursin("must be later than the start", event_log(sim))
    end
    sim = event_simulation(ResidualModel, sys, trip(3.0))
    @test occursin("time 3.0 does not act", event_log(sim))
    @test isempty(sim.tstops)
    # 0.1 + 0.2 is more than 0.3, and it acts with the event at the end of the simulation.
    @test PSID._get_event_times([0.1 + 0.2, 0.3], (0.0, 0.3)) == [0.3]
    @test_logs PSID._get_event_times([0.1 + 0.2, 0.3], (0.0, 0.3))
    @test_logs (:warn, r"does not act") PSID._get_event_times([0.1 + 0.2], (0.0, 0.3))

    # Stops and callbacks of the user do not remove those of the perturbations.
    calls = Float64[]
    callback = SciMLBase.DiscreteCallback(
        (u, t, integrator) -> t == 0.7,
        integrator -> push!(calls, integrator.t),
    )
    for tstops in ((0.3, 0.7), 0.3:0.4:0.7, 0.3, [1])
        sim = event_simulation(ResidualModel, sys, trip(0.5))
        @test execute!(sim, IDA(); tstops) == PSID.SIMULATION_FINALIZED
        @test issubset(tstops, event_solution(sim).t)
    end
    sim = event_simulation(ResidualModel, sys, trip(0.5))
    @test sim.tstops == [0.5]
    @test execute!(sim, IDA(); tstops = [0.5, 0.7], callback = callback) ==
          PSID.SIMULATION_FINALIZED
    @test calls == [0.7]
    @test count(==(0.5), event_solution(sim).t) == 2
    @test solution_movement(sim) > 1e-3

    # A run that passes the time of an event without a stop does not end as finalized.
    skip = SciMLBase.DiscreteCallback(
        (u, t, integrator) -> SciMLBase.first_tstop(integrator) == 0.5,
        SciMLBase.pop_tstop!;
        save_positions = (false, false),
    )
    sim = event_simulation(MassMatrixModel, sys, trip(0.5))
    @test execute!(
        sim,
        Rodas5P();
        callback = skip,
        dtmax = 0.1,
        console_level = Logging.Error + 1,
    ) ==
          PSID.SIMULATION_FAILED
    @test occursin("did not stop at the perturbation times [0.5]", event_log(sim))
    @test event_solution(sim).retcode == SciMLBase.ReturnCode.Failure
end

@testset "Test the arguments of BusFault" begin
    @test_throws "must be later" BusFault(1.0, 1.0, 101; r = 1e-4)
    @test_throws "must be later" BusFault(1.0, 0.9, 101; r = 1e-4)
    @test_throws "cannot be zero" BusFault(1.0, 1.1, 101)
    for (r, x) in ((-1e-4, 0.0), (0.0, -1e-4), (NaN, 0.0), (0.0, Inf))
        @test_throws "cannot be negative" BusFault(1.0, 1.1, 101; r = r, x = x)
    end
    sys = build_event_omib()
    sim = event_simulation(ResidualModel, sys, PSID.Perturbation[])
    @test_throws "bus 999" PSID.get_events(sim, BusFault(0.5, 0.6, 999; r = 1e-4))
end

@testset "Test the network during and after a BusFault" begin
    sys = build_event_threebus()
    network(inputs) = PSID.get_ybus(inputs) .+ PSID.get_total_shunts(inputs)
    for dynamic_branches in (String[], ["BUS 1-BUS 3-i_1"]),
        (r, x) in ((1e-4, 0.0), (0.0, 1e-4), (3e-4, 2e-4))

        for line in get_components(Line, sys)
            PSY.set_b!(line, (from = 0.05 * u"SU", to = 0.05 * u"SU"))
        end
        sim = event_simulation(
            ResidualModel,
            sys,
            PSID.Perturbation[];
            dynamic_branches = dynamic_branches,
        )
        inputs = PSID.get_simulation_inputs(sim)
        original = network(inputs)
        integrator = MockIntegrator(inputs)
        run!(event) = event[2](integrator)
        start, clear = PSID.get_events(sim, BusFault(0.5, 0.6, 103; r = r, x = x))
        trip = only(PSID.get_events(sim, BranchTrip(0.6, Line, "BUS 1-BUS 2-i_1")))
        @test (start[1], clear[1]) == (0.5, 0.6)

        run!(start)
        n = PSID.get_bus_count(inputs)
        ix = PSID.get_lookup(inputs)[103]
        shunt = SparseArrays.spzeros(ComplexF32, n, n)
        shunt[ix, ix] = 1 / complex(r, x)
        expected = original + PSID.transform_ybus_to_rectangular(shunt)
        @test maximum(abs, network(inputs) - expected) < 1e-6 / hypot(r, x)

        # A second fault at the bus and a trip do not leave a rest.
        second = PSID.get_events(sim, BusFault(0.5, 0.7, 103; r = 1e-2))
        run!(second[1])
        run!(trip)
        run!(clear)
        run!(second[2])
        run!(
            only(
                PSID.get_events(
                    sim,
                    BranchImpedanceChange(0.8, Line, "BUS 1-BUS 2-i_1", 1.0),
                ),
            ),
        )
        for (value, entry) in zip(network(inputs), original)
            @test abs(value - entry) <= max(1e-6 * abs(entry), 1e-10)
        end
    end
end

@testset "Test a BusFault against equations written by hand" begin
    V1, V2, P, t_fault, t_clear, t_end = 1.05, 1.04, 0.5, 0.5, 0.6, 2.0
    sys = build_event_omib()
    generator = only(get_components(ThermalStandard, sys))
    unit = get_dynamic_injector(generator)
    machine = PSY.get_synchronous_machine_dynamics(unit)
    H, D = PSY.get_H(PSY.get_shaft(unit)), PSY.get_D(PSY.get_shaft(unit))
    source = only(get_components(Source, sys))
    x_first = PSY.get_x(get_component(Line, sys, "BUS 1-BUS 2-i_1"), u"SU")
    @test PSY.get_active_power_setpoint(generator, u"SU") == P
    @test PSY.get_base_power(unit) == PSY.get_base_power(sys)
    @test iszero(PSY.get_R(machine)) && iszero(PSY.get_R_th(source, u"SU"))

    # Steady state. The second circuit has twice the reactance of the first.
    y_both, y_one = 1.5 / (im * x_first), 1.0 / (im * x_first)
    V = V2 * cis(asin(P / (abs(y_both) * V1 * V2)))
    current = y_both * (V - V1)
    x_machine, x_source = PSY.get_Xd_p(machine), PSY.get_X_th(source, u"SU")
    E = V + im * x_machine * current
    network = HandNetwork(
        abs(E),
        V1 - im * x_source * current,
        1 / (im * x_machine),
        1 / (im * x_source),
    )

    for (r, x) in ((1e-4, 0.0), (0.0, 1e-3), (0.02, 0.05))
        y_fault = 1 / complex(r, x)
        function swing!(du, u, (y_line, y_shunt), t)
            _, P_electric = machine_voltage_and_power(network, u[1], y_line, y_shunt)
            du[1] = 2 * π * 60.0 * (u[2] - 1.0)
            du[2] = (P - P_electric - D * (u[2] - 1.0) / u[2]) / (2 * H)
            return
        end
        solve_hand(u0, tspan, p) =
            solve(ODEProblem(swing!, u0, tspan, p), Tsit5(); abstol = 1e-12, reltol = 1e-12)
        faulted = solve_hand([angle(E), 1.0], (t_fault, t_clear), (y_both, y_fault))
        cleared = solve_hand(faulted.u[end], (t_clear, t_end), (y_one, 0.0))

        events = [
            BusFault(t_fault, t_clear, 102; r = r, x = x),
            BranchTrip(t_clear, Line, "second-circuit"),
        ]
        for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
            sim = run_event_case(model, solver, sys, events; tol = 1e-10)
            solution = event_solution(sim)
            states = PSID.make_global_state_map(sim.inputs)[EVENT_GENERATOR]
            bus_ix = PSID.get_lookup(sim.inputs)[102]
            voltages = [complex(u[bus_ix], u[bus_ix + 2]) for u in solution.u]
            δ = [u[states[:δ]] for u in solution.u]
            ω = [u[states[:ω]] for u in solution.u]

            # The last point of each time is the state after the events.
            stage(t) = t < t_fault ? 1 : (t < t_clear ? 2 : 3)
            points = [findlast(==(t), solution.t) for t in unique(solution.t)]
            errors = map(points) do i
                t = solution.t[i]
                (δ_hand, ω_hand), y = if stage(t) == 1
                    ([angle(E), 1.0], (y_both, 0.0))
                elseif stage(t) == 2
                    (faulted(t), (y_both, y_fault))
                else
                    (cleared(t), (y_one, 0.0))
                end
                V_hand, _ = machine_voltage_and_power(network, δ_hand, y...)
                return max(
                    abs(δ[i] - δ_hand),
                    abs(ω[i] - ω_hand),
                    abs(voltages[i] - V_hand),
                )
            end
            @test maximum(errors) < 1e-6
            @test maximum(abs, δ .- δ[1]) > 5e-2
        end
    end
end

@testset "Test the branch flows around a BusFault cleared by a line trip" begin
    sys = build_event_omib()
    first_line = get_component(Line, sys, "BUS 1-BUS 2-i_1")
    # The sum of the two times differs from the clearing time by a rounding error.
    clearing_time = 0.5 + 0.1 + 0.1
    for trip_time in (clearing_time, nextfloat(clearing_time))
        # A signal has no event time, and it does not change a branch.
        signal = InputSignal(ControlInput(EVENT_GENERATOR, :τm), t -> 0.0)
        events = [
            BranchTrip(trip_time, Line, "second-circuit"),
            signal,
            BusFault(0.5, clearing_time, 102; r = 1e-3),
        ]
        sim = run_event_case(ResidualModel, IDA(), sys, events; tol = 1e-8)
        results = read_results(sim)
        t = event_solution(sim).t
        @test sim.tstops == [0.5, clearing_time]
        voltage(bus) =
            let ix = PSID.get_lookup(sim.inputs)[bus], n = PSID.get_bus_count(sim.inputs)
                [complex(u[ix], u[ix + n]) for u in event_solution(sim).u]
            end
        drop = voltage(101) .- voltage(102)
        connected = t .< clearing_time
        connected[findfirst(==(clearing_time), t)] = true
        for (name, x, factor) in (
            (get_name(first_line), PSY.get_x(first_line, u"SU"), 1.0),
            ("second-circuit", 2 * PSY.get_x(first_line, u"SU"), connected),
        )
            current =
                complex.(
                    last(
                        get_real_current_branch_flow(
                            results,
                            name;
                            unique_timestamps = false,
                        ),
                    ),
                    last(
                        get_imaginary_current_branch_flow(
                            results,
                            name;
                            unique_timestamps = false,
                        ),
                    ),
                )
            @test maximum(abs, current .- factor .* drop ./ (im * x)) < 1e-10
        end

        @test last(connected) == false
        during = (0.5 .< t .< clearing_time)
        @test maximum(abs.(voltage(102))[during]) < 0.1
        @test abs(last(voltage(102))) > 0.9
    end
end

@testset "Test a BusFault at a bus with dynamic branches" begin
    sys = build_event_threebus()
    for line in get_components(Line, sys)
        PSY.set_b!(line, (from = 0.05 * u"SU", to = 0.05 * u"SU"))
    end
    second = Line(;
        name = "second-circuit",
        available = true,
        arc = PSY.get_arc(get_component(Line, sys, "BUS 1-BUS 3-i_1")),
        r = 0.02,
        x = 0.15,
        b = (from = 0.0, to = 0.0),
        rating = 2.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, second)
    # The reactance of the source and the capacitance of a dynamic branch at its bus make an
    # oscillation of 1e9 rad/s without damping, so only the
    # case without a dynamic branch at that bus runs at 1e-10.
    both_ends = ["BUS 1-BUS 3-i_1", "BUS 2-BUS 3-i_1"]
    for dynamic_branches in (["BUS 2-BUS 3-i_1"], both_ends),
        (r, x) in ((1e-3, 0.0), (1e-3, 1e-3))

        events =
            [BusFault(0.5, 0.6, 103; r = r, x = x), BranchTrip(0.6, Line, "second-circuit")]
        test_event_solvers(
            sys,
            events;
            tols = dynamic_branches == both_ends ? (1e-8,) : (1e-8, 1e-10),
            limit = 1e-4,
            maxiters = 3_000_000,
            dynamic_branches = dynamic_branches,
        )
        sim = run_event_case(
            ResidualModel,
            IDA(),
            sys,
            events;
            dynamic_branches = dynamic_branches,
            maxiters = 3_000_000,
        )
        ix = PSID.get_lookup(sim.inputs)[103]
        @test PSID.get_DAE_vector(sim.inputs)[ix]
        t, V = get_voltage_magnitude_series(read_results(sim), 103)
        @test maximum(V[0.51 .<= t .<= 0.59]) < 0.1
        @test last(V) > 0.9
    end
end

@testset "The getters name a device that does not exist, $get_series" for get_series in (
    get_frequency_series,
    get_field_voltage_series,
    get_field_current_series,
    get_pss_output_series,
    get_mechanical_torque_series,
)
    sys = build_event_omib()
    sim = event_simulation(ResidualModel, sys, PSID.Perturbation[]; tspan = (0.0, 0.1))
    @test execute!(sim, IDA()) == PSID.SIMULATION_FINALIZED
    @test_throws "nope not found" get_series(read_results(sim), "nope")
    # The source has no dynamic model
    source = get_name(only(get_components(Source, sys)))
    @test_throws "Dynamic model of $source not found" get_series(read_results(sim), source)
end

@testset "The printed values at the end of a run, $model" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    sys = build_event_threebus()
    line, tripped = "BUS 1-BUS 2-i_1", "generator-103-1"
    trip = GeneratorTrip(0.5, event_device(sys, tripped))
    options = (; dynamic_branches = [line])
    @test_throws "no finished run" show_states_final_value(
        event_simulation(model, sys, trip; options...),
    )
    sim = run_event_case(model, solver, sys, trip; options...)
    printed = mktemp() do path, io
        redirect_stdout(() -> show_states_final_value(sim), io)
        flush(io)
        return read(path, String)
    end
    x = last(event_solution(sim).u)
    index = PSID.make_global_state_map(sim.inputs)
    bar = "="^20
    ix = PSID.get_lookup(sim.inputs)[102]
    V = complex(x[ix], x[ix + 3])
    @test occursin(
        "BUS 2\n$bar\nVm $(round(abs(V); digits = 4))\nθ $(round(angle(V); digits = 4))\n",
        printed,
    )
    states_of(name) = split(split(printed, "\n$name\n$bar\n")[2], "\n$bar")[1]
    ω, Vf = (round(x[index[EVENT_GENERATOR][s]]; digits = 4) for s in (:ω, :Vf))
    @test issubset(["ω $ω", "Vf $Vf"], split(states_of(EVENT_GENERATOR), "\n"))
    @test all(endswith(" 0.0"), split(states_of(tripped), "\n"))
    Il_R = round(x[index[line][:Il_R]]; digits = 5)
    @test occursin("Line $line\nIl_R $Il_R\n", printed)
end
