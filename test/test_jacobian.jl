"""
Test the sparse Jacobian against the dense one after each type of event and for models outside the
package, and its use by the KLU solver. `test_equations.jl` has the test for each device.
"""

using PowerSimulationsDynamics: VoltageDip, VoltageLogic

import LinearAlgebra
import SparseArrays

# All the models outside the package, so that the test of their Jacobian knows each of them
include(joinpath(TEST_FILES_DIR, "utils/bess_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/fault_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/island_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))
include(joinpath(TEST_FILES_DIR, "utils/jacobian_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/reec_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/reecb_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/regfma1_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/regfmb1_cases.jl"))

const JACOBIAN_SOLVERS =
    ((ResidualModel, IDA(; linear_solver = :KLU)), (MassMatrixModel, Rodas5P()))

# A package of the solvers, which the test environment does not name
const LinearSolve =
    only(m for m in values(Base.loaded_modules) if nameof(m) == :LinearSolve)

load_at(sys, bus) =
    only(get_components(l -> get_number(get_bus(l)) == bus, PSY.StandardLoad, sys))

# Each event with a system. The events act until the end of the run.
const JACOBIAN_EVENTS = (
    "BranchTrip" =>
        () -> (build_event_threebus(), sys -> BranchTrip(0.1, Line, "BUS 1-BUS 2-i_1")),
    "BranchImpedanceChange" =>
        () -> (
            build_event_threebus(),
            sys -> BranchImpedanceChange(0.1, Line, "BUS 1-BUS 2-i_1", 2.0),
        ),
    "NetworkSwitch" =>
        () -> (build_open_ring(), sys -> NetworkSwitch(0.1, ybus_with_new_line(sys))),
    "BusFault" =>
        () -> (build_event_threebus(), sys -> BusFault(0.1, 1.0, 103; r = 0.05)),
    "ControlReferenceChange" =>
        () ->
            (build_event_threebus(), sys -> event_reference(sys, :V_ref, 1.05; time = 0.1)),
    "SourceBusVoltageChange" =>
        () -> (
            build_event_omib(),
            sys -> SourceBusVoltageChange(
                0.1,
                only(get_components(Source, sys)),
                :V_ref,
                1.0,
            ),
        ),
    "GeneratorTrip" =>
        () -> (
            build_event_threebus(),
            sys -> GeneratorTrip(0.1, event_device(sys, "generator-103-1")),
        ),
    "LoadChange" =>
        () -> (
            build_event_threebus(),
            sys -> LoadChange(
                0.1,
                load_at(sys, 103),
                :P_ref_impedance,
                1.0,
            ),
        ),
    "LoadTrip" =>
        () -> (
            build_event_threebus(),
            sys -> LoadTrip(0.1, load_at(sys, 103)),
        ),
    "PerturbState" =>
        () -> (
            build_event_threebus(),
            sys -> PerturbState(0.1, (EVENT_GENERATOR, :ω), 1e-3),
        ),
    "InputSignal" =>
        () -> (
            build_event_threebus(),
            sys -> InputSignal(ControlInput(EVENT_GENERATOR, :V_ref), t -> 0.01 * sin(t)),
        ),
    "StateEvent" =>
        () -> (
            build_event_threebus(),
            sys -> StateEvent(
                ControlOutput("BUS 3", :Vm),
                t -> BusFault(t, t + 1.0, 103; r = 0.05);
                below = 2.0,
            ),
        ),
)

@testset "The sparse Jacobian after a $name, $model" for (name, build) in JACOBIAN_EVENTS,
    (model, solver) in JACOBIAN_SOLVERS

    sys, event = build()
    sim = event_simulation(
        model,
        sys,
        event(sys);
        tspan = (0.0, 0.2),
        sparse_jacobian = true,
    )
    @test sim.status == PSID.BUILT
    test_jacobians(sim)
    pattern = copy(sim.problem.f.jac.Jv)
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    test_jacobians(sim)
    # The event adds no entry.
    @test SparseArrays.rowvals(pattern) ==
          SparseArrays.rowvals(sim.problem.f.jac.Jv) ==
          SparseArrays.rowvals(PSID._get_jacobian(sim).Jv)
end

@testset "The sparse Jacobian with a dead island, $model" for (model, solver) in
                                                              JACOBIAN_SOLVERS
    sys = build_two_areas()
    add_modeled_load!(sys, "motor", 7, 0.1, small_motor)
    add_modeled_load!(sys, "active", 7, 0.1, ActiveLoad)
    add_modeled_load!(sys, "dynamic", 7, 0.1, recovery_load)
    add_island_load!(sys, "power", 7, 0.1; kind = :constant)
    trip(number) = GeneratorTrip(0.1, get_dynamic_injector(unit_at(sys, number)))
    sim = event_simulation(
        model,
        sys,
        [trip(1); trip(2); open_ties(sys, 0.1, (7, 8))];
        tspan = (0.0, 0.2),
        frequency_reference = ConstantFrequency(),
        dynamic_branches = get_name.(branches_between(sys, 6, 7)),
        sparse_jacobian = true,
    )
    @test sim.status == PSID.BUILT
    pattern = copy(sim.problem.f.jac.Jv)
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    test_jacobians(sim)
    @test SparseArrays.rowvals(pattern) == SparseArrays.rowvals(sim.problem.f.jac.Jv)
    # Each variable of the dead island has only its own equation.
    x = get_final_operating_point(sim)
    J = Matrix(sim.problem.f.jac.Jv)
    sim.problem.f.jac(J, x)
    ix = PSID.get_lookup(sim.inputs)[7]
    @test findall(!iszero, J[ix, :]) == [ix]
    @test J[ix, ix] == -1.0
end

# The voltage of the two buses without capacitance needs the derivative of their currents.
@testset "The sparse Jacobian of differentiated buses, $name, $model" for (name, unit) in (
        ("machine", fixed_generator(machine_sauerpai())),
        ("inverter", case_inverter(; filter = filter_with(0.0, 0.0))),
    ),
    (model, _) in JACOBIAN_SOLVERS

    sys = add_step_up_transformer!(build_unit_case(unit), 3)
    add_step_up_transformer!(sys, 4; name = "second", magnetizing_shunt = -0.05im)
    fault = BusFault(0.02, 1.0, 2; r = 0.05)
    sim = fault_simulation(
        model,
        sys,
        fault;
        all_lines_dynamic = false,
        all_branches_dynamic = true,
    )
    @test sim.status == PSID.BUILT
    @test length(PSID.get_differentiated_buses(sim.inputs)) == 2
    test_jacobians(sim)
end

const TESTED_TYPES = Set{Type}()
function add_tested_types!(sim)
    for wrapper in PSID.get_dynamic_injectors(sim.inputs)
        union!(TESTED_TYPES, component_types(typeof(PSID.get_device(wrapper))))
    end
    return
end

@testset "The sparse Jacobian of a grid-forming inverter, $name, $model" for (
        name,
        build,
    ) in (
        ("REGFM_A1", () -> build_unit_case(gfm_for)),
        ("REGFM_B1", () -> build_unit_case(b1_for)),
    ),
    (model, solver) in JACOBIAN_SOLVERS

    fault = BusFault(0.02, 1.0, 2; r = 0.01)
    sim = fault_simulation(model, build(), fault)
    @test sim.status == PSID.BUILT
    add_tested_types!(sim)
    test_jacobians(sim)
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    test_jacobians(sim)
end

# Both models have the same Jacobian, so one is enough here.
@testset "The sparse Jacobian of a battery, $(first(mode)), $model" for mode in BESS_MODES,
    (model, _) in first(JACOBIAN_SOLVERS, 1)

    sim = bess_simulation(bess_case(bess_parameters(; mode[2]...)); model)
    add_tested_types!(sim)
    test_jacobians(sim)
end

@testset "The sparse Jacobian of an exciter with a compound source, $model" for (
    model,
    _,
) in
                                                                                JACOBIAN_SOLVERS
    sys = build_controls_case(; machine = ac_machine(), avr = ac_esst3a(; Ki = 0.5))
    sim = event_simulation(model, sys, PSID.Perturbation[])
    @test sim.status == PSID.BUILT
    add_tested_types!(sim)
    test_jacobians(sim)
end

# Blocks that change their equations during a run, with the events that make them change
const SWITCH_CASES = (
    (
        "limiter of EX4VSA",
        () -> build_controls_case(;
            machine = ac_machine(),
            avr = ac_ex4vsa(; Iflim = 0.6, Spar = 2.0),
        ),
        _ -> PSID.Perturbation[],
        (
            (true, false, false),
            (true, true, false),
            (true, true, true),
            (true, false, true),
        ),
    ),
    (
        "output of PSS2C",
        () -> build_controls_case(;
            pss = PSS2C(;
                DUAL_INPUT_PSS...,
                PSS2B_DATA...,
                PSS2C_DATA...,
                PSS_Hysteresis_param = (0.72, 0.85),
            ),
        ),
        sys -> event_reference(sys, :P_ref, 0.95),
        ((false,), (true,)),
    ),
)

@testset "KLU gives the results of the dense solver when the $name changes, $model" for (
        name,
        build,
        event,
        all_sides,
    ) in SWITCH_CASES,
    (model, dense_solver, klu) in (
        (ResidualModel, IDA(), IDA(; linear_solver = :KLU)),
        (MassMatrixModel, Rodas5P(), Rodas5P(; linsolve = LinearSolve.KLUFactorization())),
    )

    sys = build()
    dense, sparse = map((dense_solver, klu)) do solver
        sparse_jacobian = solver === klu
        return run_event_case(model, solver, sys, event(sys); sparse_jacobian)
    end
    for sim in (dense, sparse)
        # The first entry is the start of the run.
        block = only(PSID._get_switched_blocks(sim.inputs))
        @test length(PSID._get_side_changes(block...)) > 1
    end
    # The solvers save the time of the change too, which is not exactly the same.
    times = 0.0:0.01:2.0
    states = map(sim -> Array(event_solution(sim)(times)), (dense, sparse))
    @test maximum(abs, states[1] - states[2]) < 1e-5
    @test maximum(abs, states[2] .- states[2][:, 1]) > 1e-3
    for sides in all_sides
        PSID._with_sides((_...) -> sides, () -> test_jacobians(sparse), sparse.inputs)
    end
end

const REEC_RATES = (; Rrpwr = 2.0, Iqr_lims = (min = -5.0, max = 5.0))
const REEC_LOGIC = (;
    Vdip_lim = (min = 0.9, max = 1.1),
    T_hld = 0.05,
    T_hld2 = 0.05,
    V_blk_lim = (min = 0.7, max = 1.2),
    T_blk = 0.05,
)

# Sides of a block with the logic of REEC_D. The other blocks keep theirs.
give_logic(logic, _, ::RECurrentControlD) = logic
give_logic(logic, _, ::RECurrentControlB) = VoltageDip(logic.is_dip, 0.1)
give_logic(_, block...) = PSID._get_sides(block...)

# The logic of REEC_D changes the equations and not the entries. Both models have the
# same Jacobian, so one is enough here.
@testset "The sparse Jacobian of a converter for weak grids, $name, $model" for (
        name,
        sys,
    ) in (
        "REGC_C" => regc_case(regc_parameters(; REEC_RATES...)),
        "REEC_B without its plant control" => reecb_case(
            reecb_parameters(; REEC_RATES..., Q_Flag = true, V_Flag = true),
        ),
        "REEC_B, dip logic" => reecb_case(
            reecb_parameters(; T_iq = 0.0, Vdip_lim = REEC_LOGIC.Vdip_lim),
        ),
        "REEC_B, power factor" => reecb_case(
            reecb_parameters(;
                PF_Flag = true,
                Q_Flag = true,
                V_Flag = true,
                Vdip_lim = REEC_LOGIC.Vdip_lim,
            ),
        ),
        "REEC_D, Q over V" => reec_case(reec_parameters(; REEC_LOGIC...)),
        "REEC_D, all controls" => reec_case(
            reec_parameters(;
                REEC_RATES...,
                REEC_LOGIC...,
                PF_Flag = true,
                V_Flag = true,
                Q_Flag = true,
                dP_lim = (min = -1.0, max = 1.0),
            ),
        ),
        "REEC_D, plant control" => reec_case(
            reec_parameters(;
                REEC_LOGIC...,
                V_Flag = true,
                Q_Flag = true,
                plant = plant_parameters(;
                    active = (; Freq_Flag = true),
                    reactive = (; Ref_Flag = true, K_c = 0.05, V_frz = 0.7),
                ),
            ),
        ),
    ),
    (model, solver) in first(JACOBIAN_SOLVERS, 1)

    source = only(get_components(Source, sys))
    dip = [
        SourceBusVoltageChange(t, source, :V_ref, V) for (t, V) in ((0.1, 0.4), (0.2, 1.0))
    ]
    sim = regc_simulation(sys, dip; model, tspan = (0.0, 0.6))
    @test sim.status == PSID.BUILT
    add_tested_types!(sim)
    test_jacobians(sim)
    for logic in (VoltageLogic(; is_dip = true), VoltageLogic(; is_blocked = true))
        PSID._with_sides(
            (block...) -> give_logic(logic, block...),
            () -> test_jacobians(sim),
            sim.inputs,
        )
    end
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    test_jacobians(sim)
end

@testset "The Jacobian tests have the grid-forming, compound source and weak grid models" begin
    types = (
        PSY.ActiveGridFormingControllerA,
        PSY.ReactiveGridFormingControllerA,
        PSY.GridFormingVoltageControllerA,
        PSY.GridFormingConverter,
        PSY.ActiveGridFormingControllerB,
        PSY.ReactiveGridFormingControllerB,
        PSY.GridFormingVoltageControllerB,
        PSY.LimitedPLL,
        PSY.ESST3A,
        PSY.RenewableEnergyConverterTypeC,
        PSY.RECurrentControlD,
        PSY.ActiveRenewableControllerAD,
        PSY.ReactiveRenewableControllerAD,
        PSY.ActiveOuterBESSController,
        PSY.ReactiveOuterBESSController,
    )
    @test isempty(setdiff(types, TESTED_TYPES))
end

@testset "KLU gives the results of the dense solver, $name" for name in
                                                                (
    "NetworkSwitch",
    "BusFault",
)
    sys, event = Dict(JACOBIAN_EVENTS)[name]()
    for (model, dense_solver, klu) in (
        (ResidualModel, IDA(), IDA(; linear_solver = :KLU)),
        (MassMatrixModel, Rodas5P(), Rodas5P(; linsolve = LinearSolve.KLUFactorization())),
    )
        dense, sparse = map((dense_solver, klu)) do solver
            sparse_jacobian = solver === klu
            return run_event_case(model, solver, sys, event(sys); sparse_jacobian)
        end
        @test solution_difference(dense, sparse) < 1e-5
        @test solution_movement(sparse) > 1e-3
    end
end

# Blocks where a state or the output is equal to a limit, with the values of the input and the states
const BLOCKS_AT_A_TIE = (
    "low pass at a moving upper limit" => (
        x -> PSID.low_pass_nonwindup_mass_matrix(x[1], x[2], 1.0, 0.1, -Inf, x[3]),
        [1.0, 0.5, 0.5],
    ),
    "low pass at a moving lower limit" => (
        x -> PSID.low_pass_nonwindup_mass_matrix(x[1], x[2], 1.0, 0.1, x[3], Inf),
        [-1.0, 0.5, 0.5],
    ),
    "PI control of a measurement at a limit" => (
        x -> PSID.pi_block_nonwindup(1.0 - x[1], x[2], 1.0, 2.0, 0.0, 1.0),
        [0.5, 0.25],
    ),
    "lead-lag above the limit, with its target at the limit" => (
        x -> PSID.lead_lag_mass_matrix_nonwindup(
            x[1] - x[2],
            x[3],
            1.0,
            0.5,
            1.0,
            0.0,
            1.0,
        ),
        [1.5, 0.5, 1.4],
    ),
    "lead-lag of a measurement at a limit" => (
        x -> PSID.lead_lag_mass_matrix_nonwindup(3.0 - x[1], x[2], 1.0, 0.5, 1.0, 0.0, 1.0),
        [1.0, 0.0],
    ),
)

@testset "The derivatives of a $name do not depend on the chunks" for (
    name,
    (block, x),
) in BLOCKS_AT_A_TIE
    f = collect ∘ block
    @test first(f(x)) in (0.5, 1.0)
    in_chunks(N) =
        PSID.ForwardDiff.jacobian(
            f,
            x,
            PSID.ForwardDiff.JacobianConfig(f, x, PSID.ForwardDiff.Chunk(N)),
        )
    @test in_chunks(1) == in_chunks(length(x))
    # The output moves with a limit that moves
    if startswith(name, "low pass")
        @test first(in_chunks(1) * [0.0, 1.0, 1.0]) == 1.0
    end
end

# Equal limits leave no free side, so the output moves only with them.
@testset "The output of a $name between equal limits has the derivatives of the limit" for (
    name,
    block,
    x,
    expected,
) in (
    (
        "low pass",
        x -> PSID.low_pass_nonwindup_mass_matrix(x[1], x[2], 1.0, 0.1, 0.5, 0.5),
        [0.5, 0.5],
        [0.0, 0.0],
    ),
    (
        "low pass with a moving limit",
        x -> PSID.low_pass_nonwindup_mass_matrix(x[1], x[2], 1.0, 0.1, x[3], x[3]),
        [0.5, 0.5, 0.5],
        [0.0, 0.0, 1.0],
    ),
    (
        "low pass with limits that cross by rounding",
        x -> PSID.low_pass_nonwindup_mass_matrix(x[1], x[2], 1.0, 0.1, nextfloat(0.5), 0.5),
        [0.5, 0.5],
        [0.0, 0.0],
    ),
    (
        "PI control",
        x -> PSID.pi_block_nonwindup(x[1], x[2], 1.0, 2.0, 0.5, 0.5),
        [0.0, 0.25],
        [0.0, 0.0],
    ),
    (
        "lead-lag",
        x -> PSID.lead_lag_mass_matrix_nonwindup(x[1], x[2], 1.0, 0.5, 1.0, 0.5, 0.5),
        [0.5, 0.25],
        [0.0, 0.0],
    ),
)
    @test first(block(x)) ≈ 0.5
    @test PSID.ForwardDiff.gradient(first ∘ block, x) == expected
end

# A type for each system or model would compile the equations again each time.
@testset "The Jacobian has one type for all systems and both models" begin
    types = map((build_event_omib, build_event_threebus)) do build
        sys = build()
        return map((ResidualModel, MassMatrixModel)) do model
            sim = Simulation(model, sys, mktempdir(), (0.0, 1.0))
            jacobian = PSID.get_jacobian(model, sim.inputs, sim.x0_init, true)
            return length(sim.x0_init) => typeof(jacobian)
        end
    end
    (small, _), (large, _) = types
    @test first(small) < 12 < first(large)
    @test allequal(last.((types[1]..., types[2]...)))
end

@testset "The residual does not copy its inputs for each device" begin
    sim = event_simulation(MassMatrixModel, build_event_threebus(), PSID.Perturbation[])
    x, cache = sim.x0_init, PSID.SimCache(PSID.system_mass_matrix!, sim.inputs)
    out = similar(x)
    residual!() = PSID.system_mass_matrix!(out, x, nothing, sim.inputs, cache, 0.0)
    residual!()
    # The devices allocate 1.8 kB. A copy of the inputs has 0.4 kB for each of the 6 elements.
    @test (@allocated residual!()) < 3000
end

@testset "The results do not depend on sparse_jacobian, $name, $model" for name in (
        "BranchTrip",
        "BusFault",
        "GeneratorTrip",
        "NetworkSwitch",
    ),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys, event = Dict(JACOBIAN_EVENTS)[name]()
    dense, sparse, default = map((false, true, nothing)) do is_sparse
        options = isnothing(is_sparse) ? (;) : (; sparse_jacobian = is_sparse)
        return run_event_case(model, solver, sys, event(sys); options...)
    end
    @test sparse.problem.f.jac_prototype isa SparseArrays.SparseMatrixCSC
    @test dense.problem.f.jac_prototype isa Matrix
    @test typeof(default.problem.f.jac_prototype) ==
          typeof((model == ResidualModel ? sparse : dense).problem.f.jac_prototype)
    @test solution_difference(dense, sparse) < 1e-5
    @test solution_movement(sparse) > 1e-3
end

@testset "KLU with a dense Jacobian says what to do" begin
    for (model, solver) in (
        (ResidualModel, IDA(; linear_solver = :KLU)),
        (MassMatrixModel, Rodas5P(; linsolve = LinearSolve.KLUFactorization())),
    )
        sim = event_simulation(
            model,
            build_event_threebus(),
            PSID.Perturbation[];
            console_level = Logging.AboveMaxLevel,
            sparse_jacobian = false,
        )
        @test execute!(sim, solver) == PSID.SIMULATION_FAILED
        @test occursin("Use `sparse_jacobian = true` in the Simulation", event_log(sim))
    end

    # With a sparse Jacobian, such an error has another cause.
    sim = event_simulation(ResidualModel, build_event_threebus(), PSID.Perturbation[])
    @test PSID._explain_error(ErrorException("nonzeros"), sim) == ""
end

# Text on the console during `f`
function console_text(f)
    path = tempname()
    open(io -> redirect_stderr(f, io), path, "w")
    return read(path, String)
end

@testset "The build recommends a sparse Jacobian only for a large system, $model" for (
    model,
    option,
) in (
    (MassMatrixModel, "`sparse_jacobian = true` in the Simulation."),
    (ResidualModel, "in the Simulation and the solver `IDA(; linear_solver = :KLU)`."),
)
    sys = build_event_threebus()
    small, large = PSID.SPARSE_JACOBIAN_SIZE, PSID.LARGE_SYSTEM_SIZE
    for (n, matrix, console_level, in_log, on_console) in (
        (small - 1, zeros, nothing, false, false),
        (small, zeros, nothing, true, false),
        (large - 1, zeros, nothing, true, false),
        (large, zeros, nothing, true, true),
        (large, zeros, Logging.Error, true, false),
        (large, SparseArrays.spzeros, nothing, false, false),
    )
        options = isnothing(console_level) ? (;) : (; console_level)
        sim = Simulation(
            model,
            sys,
            mktempdir(),
            (0.0, 1.0),
            PSID.Perturbation[];
            options...,
        )
        text = console_text() do
            logger = PSID.configure_logging(sim, "w")
            recommend() = PSID._recommend_sparse_jacobian(model, matrix(n, n))
            Logging.with_logger(recommend, logger)
            close(logger)
        end
        @test occursin("$n states", text) == on_console
        @test occursin(option, replace(text, r"\s*\n│?\s*" => " ")) == on_console
        @test occursin(option, event_log(sim)) == in_log
    end
end

@testset "The recommendation is one time on the console for a large system" begin
    sys, power_flow = build_wecc_240()
    text = console_text() do
        Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 1.0),
            PSID.Perturbation[];
            power_flow,
        )
    end
    @test count("Use `sparse_jacobian = true`", text) == 1
end

@testset "The error of KLU for a new entry says what to do" begin
    sys = build_open_ring()
    connected = PSID.transform_ybus_to_rectangular(ybus_with_new_line(sys))
    change!(integrator) = copyto!(integrator.p.ybus_rectangular, connected)
    callback = PSID.SciMLBase.DiscreteCallback((u, t, integrator) -> t == 0.1, change!)
    sim = event_simulation(
        ResidualModel,
        sys,
        PSID.Perturbation[];
        console_level = Logging.AboveMaxLevel,
    )
    @test execute!(sim, IDA(; linear_solver = :KLU); callback, tstops = [0.1]) ==
          PSID.SIMULATION_FAILED
    @test occursin("Use the dense solver", event_log(sim))

    # That solver gets the new entries from the same function.
    dense = forward_diff_jacobian(sim, sim.x0_init)
    J = zero(dense)
    sim.problem.f.jac(J, sim.x0_init)
    @test J ≈ dense rtol = 1e-12
    @test SparseArrays.nnz(SparseArrays.sparse(J) .* iszero.(sim.problem.f.jac.Jv)) >= 4
end

# The simulation with a row of zeros in the evaluations `singular` of its Jacobian
function make_singular!(sim, singular)
    (; Jf, Jv, x, mass_matrix) = sim.problem.f.jac
    count = Ref(0)
    function with_zero_row(J, args...)
        Jf(J, args...)
        count[] += 1
        count[] in singular || return
        foreach(n -> iszero(J[1, n]) || (J[1, n] = 0.0), axes(J, 2))
        return
    end
    jac = PSID.JacobianFunctionWrapper{PSID.NoDelays, typeof(with_zero_row), typeof(Jv)}(
        with_zero_row,
        Jv,
        x,
        mass_matrix,
    )
    f = PSID.SciMLBase.DAEFunction{true}(sim.problem.f.f; jac, jac_prototype = Jv)
    sim.problem = PSID.SciMLBase.remake(sim.problem; f)
    return count
end

# IDA must take a smaller step after a singular matrix.
@testset "IDA after a singular Jacobian, $linear_solver" for linear_solver in (:Dense, :KLU)
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse/GENROU")
    files = joinpath.(folder, ("ThreeBusMulti.raw", "ThreeBus_GENROU.dyr"))
    sys, _ = load_case(files...)
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    fault = BusFault(0.5, 0.6, 102; r = 0.01)
    simulate(singular) = begin
        sim = event_simulation(
            ResidualModel,
            sys,
            fault;
            console_level = Logging.AboveMaxLevel,
        )
        count = make_singular!(sim, singular)
        solver = IDA(; linear_solver)
        status = execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.01)
        @test count[] > 10
        return sim, status
    end
    good, _ = simulate(())
    once, status = simulate(10)
    @test status == PSID.SIMULATION_FINALIZED
    @test solution_difference(good, once) < 1e-6

    always, status = simulate(10:typemax(Int))
    @test status == PSID.SIMULATION_FAILED
    @test always.results.solution.retcode == PSID.SciMLBase.ReturnCode.ConvergenceFailure
    @test occursin("failed with return code ConvergenceFailure", event_log(always))
end

# A solver of Sundials for a matrix with 3 rows, and a function that solves for the next matrix
function klu_solver()
    S = Base.get_extension(PSID, :PowerSimulationsDynamicsSundialsExt).Sundials
    context = Ref{S.SUNContext}(C_NULL)
    S.SUNContext_Create(C_NULL, Base.unsafe_convert(Ptr{S.SUNContext}, context))
    x, b = S.NVector(zeros(3), context[]), S.NVector([1.0, 2.0, 3.0], context[])
    A = S.SUNSparseMatrix(3, 3, 5, S.CSC_MAT, context[])
    solver = S.SUNLinSol_KLU(x, A, context[])
    function solve(matrix)
        copyto!(A, matrix)
        flag = S.SUNLinSolSetup(solver, A)
        flag == 0 || return flag, Inf
        S.SUNLinSolSolve(solver, A, x, b, 0.0)
        return flag, maximum(abs, convert(Vector, x) - Matrix(matrix) \ convert(Vector, b))
    end
    return solver, solve
end

# The first pivots are `a` and `-a`. The matrix is regular for each `a`, and singular if `b` is zero.
klu_matrix(a, b = 1.0) =
    PSID.SparseArrays.sparse([1, 2, 3, 2, 3], [1, 2, 2, 3, 3], [-2.0, a, b, b, -a])

@testset "KLU takes new pivots when one of them becomes $a" for a in
                                                                (0.0, 1e-300, 1e-30, 1e-16)
    extension = Base.get_extension(PSID, :PowerSimulationsDynamicsSundialsExt)
    solver, solve = klu_solver()
    extension._replace_factorization!(solver)
    for matrix in (klu_matrix(1.0), klu_matrix(a), klu_matrix(1.0), klu_matrix(a))
        flag, difference = solve(matrix)
        @test flag == 0
        @test difference < 1e-12
    end
    # IDA can go on after a positive flag
    @test first(solve(klu_matrix(0.0, 0.0))) > 0
    flag, difference = solve(klu_matrix(1.0))
    @test flag == 0
    @test difference < 1e-12
end

# A write at another place would damage the solver.
@testset "Another KLU solver in Sundials gives a warning and no change" begin
    extension = Base.get_extension(PSID, :PowerSimulationsDynamicsSundialsExt)
    solver, _ = klu_solver()
    operations = extension._get_operations(solver)
    before = [unsafe_load(operations, n) for n in 1:12]
    # `tol` is the first field
    tolerance = Ptr{Float64}(extension.Sundials.SUNLinSol_KLUGetCommon(solver))
    unsafe_store!(tolerance, 0.002)
    @test_logs (:warn, r"another KLU solver than expected") begin
        extension._replace_factorization!(solver)
    end
    @test before == [unsafe_load(operations, n) for n in 1:12]
end

@testset "KLU runs when the output of a PSS2C turns on" begin
    name = "generator-102-1"
    sys = build_controls_case(;
        avr = PSY.SEXS(; Ta_Tb = 0.4, Tb = 5.0, K = 20.0, Te = 0.1, V_lim = (-5.0, 5.0)),
        pss = PSS2C(;
            DUAL_INPUT_PSS...,
            PSS2B_DATA...,
            PSS2C_DATA...,
            Ks1 = 20.0,
            PSS_Hysteresis_param = (0.72, 0.85),
        ),
    )
    unit = get_component(DynamicGenerator, sys, name)
    step = ControlReferenceChange(0.5, unit, :P_ref, 0.75)
    sim = input_simulation(sys, step; tspan = (0.0, 4.0))
    pss = PSY.get_power_system_stabilizer_dynamics(
        PSID.get_device(PSID.get_dynamic_wrapper(sim.inputs, name)),
    )
    @test PSY.get_hysteresis_binary_logic(pss) == 0
    test_jacobians(sim)
    PSY.set_hysteresis_binary_logic!(pss, 1)
    test_jacobians(sim)

    PSID.reset!(sim)
    @test execute!(sim, IDA(; linear_solver = :KLU)) == PSID.SIMULATION_FINALIZED
    _, power = get_activepower_series(read_results(sim), name)
    @test first(power) < 0.72 && maximum(power) > 0.85
end

@testset "A NetworkSwitch with more buses gives a clear error" begin
    sys = build_event_threebus()
    # The new network has more buses than the simulation has states.
    ring =
        [i == j ? -20im : mod(i - j, 40) in (1, 39) ? 10im : 0im for i in 1:40, j in 1:40]
    sim = event_simulation(
        ResidualModel,
        sys,
        NetworkSwitch(0.1, ring);
        console_level = Logging.AboveMaxLevel,
    )
    @test sim.status == PSID.BUILD_FAILED
    @test occursin("has 40 buses, and the network of the simulation has 3", event_log(sim))
end

@testset "The build of a large system allocates no matrix of n x n" begin
    sys, artifact = build_wecc_240()
    for model in (ResidualModel, MassMatrixModel)
        sim = event_simulation(
            model,
            sys,
            PSID.Perturbation[];
            power_flow = artifact,
            sparse_jacobian = true,
        )
        @test sim.status == PSID.BUILT
        PSID._get_jacobian(sim)
        # A buffer of n x n numbers has 38 MiB, and this build allocates 7 MiB.
        @test (@allocated PSID._get_jacobian(sim)) < 15 * 2^20

        # The step at an event has only sparse matrices too.
        trip = BranchTrip(0.0, Line, "CORONADO    -1101-PALOVRDE    -1401-i_1")
        PSID.get_affect(sim.inputs, sys, trip)((; p = sim.inputs))
        solver_model = model(sim.inputs, sim.x0_init, PSID.SimCache)
        jacobian = sim.problem.f.jac
        solve_event() = PSID._solve_algebraic_states!(
            (; u = copy(sim.x0_init), p = sim.inputs, t = 0.0),
            solver_model,
            jacobian,
        )
        solve_event()
        # It allocates 31 MiB, and with dense matrices 260 MiB.
        @test (@allocated solve_event()) < 60 * 2^20
    end
end

@testset "A run of a large system with dense factors of IDA recommends KLU" begin
    sys, power_flow = build_wecc_240()
    for (linear_solver, sparse_jacobian, is_dense) in
        ((:Dense, true, true), (:KLU, true, false), (:Dense, false, false))
        sim = Simulation(
            ResidualModel,
            sys,
            mktempdir(),
            (0.0, 1e-3),
            PSID.Perturbation[];
            power_flow,
            sparse_jacobian,
        )
        text = console_text(() -> execute!(sim, IDA(; linear_solver)))
        @test sim.status == PSID.SIMULATION_FINALIZED
        @test count("Use `IDA(; linear_solver = :KLU)`", text) == is_dense
        is_dense || continue
        text = console_text() do
            PSID._without_solver_advice(() -> execute!(sim, IDA(; linear_solver)))
        end
        @test !occursin("Use `IDA(; linear_solver = :KLU)`", text)
    end
    small = event_simulation(ResidualModel, build_event_threebus(), PSID.Perturbation[])
    execute!(small, IDA())
    @test !occursin("Use `IDA(; linear_solver = :KLU)`", event_log(small))
end
