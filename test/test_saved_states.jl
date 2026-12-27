"""
Start a simulation from the states of another one, in the middle of a transient. The two
simulations must then give the same results.
"""

include(joinpath(TEST_FILES_DIR, "utils", "equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "network_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "exciter_diagrams_ac.jl"))

const SAVE_TIME = 0.08
const SAVED_FAULT = BusFault(0.02, 0.05, 102; r = 0.05)
const SAVED_FAULT_AT_2 = BusFault(0.02, 0.05, 2; r = 0.05)

build_step_up_case() =
    add_step_up_transformer!(
        build_unit_case(fixed_generator(machine_sauerpai())),
        3,
    )

# Name, system, events of the first and of the second run, and options of the simulations
const SAVED_CASES = (
    ("one machine", build_event_omib, [SAVED_FAULT], PSID.Perturbation[], (;)),
    ("three buses", build_event_threebus, [SAVED_FAULT], PSID.Perturbation[], (;)),
    (
        "center of inertia",
        build_equation_case,
        [SAVED_FAULT],
        PSID.Perturbation[],
        (frequency_reference = CenterOfInertia(),),
    ),
    (
        "dynamic lines",
        build_three_bus_case,
        [SAVED_FAULT],
        PSID.Perturbation[],
        (all_lines_dynamic = true,),
    ),
    (
        "bus without capacitance",
        build_step_up_case,
        [SAVED_FAULT_AT_2],
        PSID.Perturbation[],
        (all_branches_dynamic = true,),
    ),
)

const SAVED_SOLVERS = (
    ("IDA with KLU", ResidualModel, IDA(; linear_solver = :KLU), true),
    ("Rodas5P", MassMatrixModel, Rodas5P(), false),
)

# `Simulation!` writes the set points in the system, and the second run needs them.
saved_simulation(model, sys, events, tspan; kwargs...) = Simulation!(
    model,
    sys,
    mktempdir(),
    tspan,
    events;
    console_level = Logging.Error + 1,
    kwargs...,
)
const RESIDUAL_WARNING = "do not satisfy the algebraic equations"
const ZERO_WARNING = "are all zero"
run_saved!(sim, solver) =
    execute!(sim, solver; abstol = 1e-9, reltol = 1e-9, maxiters = 10_000_000)

@testset "Start from the states of a transient, $name, $solver_name" for (
        name,
        build,
        first_events,
        second_events,
        options,
    ) in SAVED_CASES,
    (solver_name, model, solver, sparse_jacobian) in SAVED_SOLVERS

    sys = build()
    full = saved_simulation(
        model,
        sys,
        first_events,
        (0.0, 0.12);
        sparse_jacobian,
        options...,
    )
    @test run_saved!(full, solver) == PSID.SIMULATION_FINALIZED
    x0 = event_solution(full)(SAVE_TIME)
    @test maximum(abs, x0 - event_solution(full)(0.0)) > 1e-2
    restarted = saved_simulation(
        model,
        sys,
        second_events,
        (SAVE_TIME, 0.12);
        initialize_simulation = false,
        initial_conditions = x0,
        sparse_jacobian,
        options...,
    )
    @test restarted.status == PSID.BUILT
    @test !occursin(RESIDUAL_WARNING, event_log(restarted))
    @test !occursin(ZERO_WARNING, event_log(restarted))
    @test run_saved!(restarted, solver) == PSID.SIMULATION_FINALIZED
    times = range(SAVE_TIME, 0.12; length = 50)
    difference = event_solution(restarted)(times) - event_solution(full)(times)
    @test maximum(abs, difference) < 1e-5
end

# A fault at the time of the start comes from a condition that is true there.
@testset "Start in a fault, $solver_name, $(nameof(typeof(frequency_reference)))" for (
        solver_name,
        model,
        solver,
        sparse_jacobian,
    ) in SAVED_SOLVERS,
    frequency_reference in (ReferenceBus(), CenterOfInertia())

    sys = build_equation_case()
    options = (; sparse_jacobian, frequency_reference)
    fault(start, duration) = BusFault(start, start + duration, 103; r = 0.05)
    full =
        saved_simulation(model, sys, [fault(0.02, 0.1)], (0.0, 0.3); options...)
    @test run_saved!(full, solver) == PSID.SIMULATION_FINALIZED
    restarted = saved_simulation(
        model,
        sys,
        [StateEvent(ControlOutput("BUS 3", :Vm), t -> fault(t, 0.04); below = 0.5)],
        (SAVE_TIME, 0.3);
        initialize_simulation = false,
        initial_conditions = event_solution(full)(SAVE_TIME),
        options...,
    )
    @test restarted.status == PSID.BUILT
    @test run_saved!(restarted, solver) == PSID.SIMULATION_FINALIZED
    times = range(SAVE_TIME + 0.001, 0.3; length = 50)
    difference = event_solution(restarted)(times) - event_solution(full)(times)
    @test maximum(abs, difference) < 1e-5
end

# The states `x` of `sim` in the order of `other`, which has a part of the units
function states_for(other, sim, x)
    n, n_other = PSID.get_bus_count(sim.inputs), PSID.get_bus_count(other.inputs)
    y = zeros(length(other.x0_init))
    for (number, ix) in PSID.get_lookup(other.inputs)
        ix_sim = PSID.get_lookup(sim.inputs)[number]
        y[[ix, ix + n_other]] = x[[ix_sim, ix_sim + n]]
    end
    states = PSID.make_global_state_map(sim.inputs)
    for (name, unit) in PSID.make_global_state_map(other.inputs), (state, ix) in unit
        y[ix] = x[states[name][state]]
    end
    return y
end

@testset "A warning for states that do not fit the network, $model" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    start(sys, t, x0) = event_log(
        saved_simulation(
            model,
            sys,
            PSID.Perturbation[],
            (t, 0.2);
            initialize_simulation = false,
            initial_conditions = x0,
        ),
    )
    function run_first(sys, event)
        sim = saved_simulation(model, sys, [event], (0.0, 0.2))
        @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
        return sim, event_solution(sim)
    end

    # The states before the end of the fault do not fit the network after it.
    sys = build_event_threebus()
    _, solution = run_first(sys, BusFault(0.02, 0.1, 102; r = 0.05))
    log = start(sys, 0.1, solution(0.1; continuity = :left))
    @test count(RESIDUAL_WARNING, log) == 1
    @test occursin("at bus 102", log)
    @test occursin("solution(t; continuity = :right)", log)
    @test !occursin(RESIDUAL_WARNING, start(sys, 0.1, solution(0.1; continuity = :right)))

    # Without its unit, bus 103 has another voltage in the power flow.
    name = "generator-103-1"
    sys = build_event_threebus()
    sim, solution = run_first(sys, GeneratorTrip(0.02, event_device(sys, name)))
    # The states of a unit that tripped are zero, and they satisfy the algebraic equations.
    log = start(sys, 0.05, solution(0.05))
    @test !occursin(RESIDUAL_WARNING, log)
    @test count(ZERO_WARNING, log) == 1
    @test occursin("The given states of $name are all zero", log)
    unit = get_component(ThermalStandard, sys, name)
    bus = PSY.get_bus(unit)
    remove_component!(sys, get_dynamic_injector(unit))
    remove_component!(sys, unit)
    PSY.set_bustype!(bus, ACBusTypes.PQ)
    other = saved_simulation(model, deepcopy(sys), PSID.Perturbation[], (0.0, 0.2))
    log = start(sys, 0.05, states_for(other, sim, solution(0.05)))
    @test count(RESIDUAL_WARNING, log) == 1
    @test occursin("at bus 103", log)
    @test !occursin(ZERO_WARNING, log)
end

@testset "A start at rest has derivatives of zero, $name" for (
    name,
    build,
    _,
    events,
    options,
) in SAVED_CASES
    sys = build()
    start(; kwargs...) = saved_simulation(
        ResidualModel,
        sys,
        events,
        (0.0, 0.2);
        options...,
        kwargs...,
    )
    sim = start()
    saved = start(; initialize_simulation = false, initial_conditions = sim.x0_init)
    @test all(iszero, sim.problem.du0)
    @test all(iszero, saved.problem.du0)
end

@testset "A second run starts from the given states again, $name, $solver_name" for (
        name,
        build,
        first_events,
        second_events,
        options,
    ) in SAVED_CASES[[
        2,
        5,
    ]],
    (solver_name, model, solver, sparse_jacobian) in SAVED_SOLVERS

    sys = build()
    start(events, tspan; kwargs...) =
        saved_simulation(model, sys, events, tspan; sparse_jacobian, options..., kwargs...)
    full = start(first_events, (0.0, 0.12))
    @test run_saved!(full, solver) == PSID.SIMULATION_FINALIZED
    x0 = event_solution(full)(SAVE_TIME)
    given = copy(x0)
    restart(sys) = Simulation(
        model,
        sys,
        mktempdir(),
        (SAVE_TIME, 0.12),
        second_events;
        initialize_simulation = false,
        initial_conditions = x0,
        console_level = Logging.Error + 1,
        sparse_jacobian,
        options...,
    )
    sim = restart(sys)
    start_states = copy(sim.x0_init)
    @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
    first_run = event_solution(sim)
    @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
    @test sim.x0_init == first(event_solution(sim).u) == start_states
    @test event_solution(sim).t == first_run.t
    @test event_solution(sim).u == first_run.u

    # A new parameter changes the run and not its start.
    double_inertia!(sys) =
        foreach(get_components(DynamicGenerator, sys)) do unit
            shaft = PSY.get_shaft(unit)
            PSY.set_H!(shaft, 2 * PSY.get_H(shaft))
        end
    double_inertia!(PSID.get_system(sim))
    double_inertia!(sys)
    other = restart(sys)
    for changed in (sim, other)
        @test run_saved!(changed, solver) == PSID.SIMULATION_FINALIZED
    end
    @test first(event_solution(sim).u) == start_states
    @test last(event_solution(sim).u) == last(event_solution(other).u)
    @test maximum(abs, last(event_solution(sim).u) - last(first_run.u)) > 1e-6
    @test x0 == given
end

build_shunt_case() = add_step_up_transformer!(
    build_unit_case(fixed_generator(machine_sauerpai())),
    3;
    magnetizing_shunt = -0.05im,
)
move_shunt!(sys) = PSY.set_shunt_location!(
    only(get_components(TwoWindingTransformer, sys)),
    PSY.TwoWindingTransformerShuntLocation.SECONDARY,
)
replace_unit!(sys) = replace_controls!(sys)
saved_sexs() = SEXS(; Ta_Tb = 0.4, Tb = 5.0, K = 20.0, Te = 0.1, V_lim = (-5.0, 5.0))
saved_governor() = SteamTurbineGov1(;
    R = 0.05,
    T1 = 0.2,
    valve_position_limits = (min = 0.0, max = 1.5),
    T2 = 0.3,
    T3 = 0.8,
    D_T = 0.0,
    DB_h = 0.0,
    DB_l = 0.0,
    T_rate = 0.0,
)

# Only the change with an `AVRFixed` gives another number of states.
@testset "A second run checks what the given states mean, $name, $(nameof(model))" for (
        name,
        build,
        change!,
        fits,
        options,
    ) in (
        ("no change", build_event_threebus, identity, true, (;)),
        (
            "fewer states",
            build_event_threebus,
            sys -> replace_controls!(sys; avr = AVRFixed(1.0)),
            false,
            (;),
        ),
        ("the same components again", build_event_threebus, replace_unit!, true, (;)),
        (
            "same names of the states",
            build_event_threebus,
            sys -> replace_controls!(sys; avr = avr_type2()),
            false,
            (;),
        ),
        (
            "other names of the states",
            build_event_threebus,
            sys -> replace_controls!(sys; avr = saved_sexs(), governor = saved_governor()),
            false,
            (;),
        ),
        (
            "shunt of a dynamic transformer",
            build_shunt_case,
            move_shunt!,
            false,
            (; all_branches_dynamic = true),
        ),
    ),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = build()
    start(; kwargs...) = saved_simulation(
        model,
        sys,
        PSID.Perturbation[],
        (0.0, 0.1);
        options...,
        kwargs...,
    )
    x0 = start().x0_init
    sim = start(; initialize_simulation = false, initial_conditions = x0)
    @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
    change!(sys)
    if fits
        @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
        @test first(event_solution(sim).u) == x0
    else
        changed = options == (;) ? EVENT_GENERATOR : "step-up"
        # A second try must not take the changed system as the right one.
        for _ in 1:2
            @test run_saved!(sim, solver) == PSID.SIMULATION_FAILED
            @test isnothing(read_results(sim))
            log = event_log(sim)
            @test occursin("The given states do not fit $changed", log)
            @test occursin("make a new `Simulation`", log)
            PSID.reset!(sim)
        end
        # With the equilibrium as the start, the same change is right.
        @test run_saved!(start(), solver) == PSID.SIMULATION_FINALIZED
    end
end

@testset "A second run without perturbations keeps no callback, $(nameof(model))" for (
    model,
    solver,
) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    sys = replace_controls!(build_event_threebus(); avr = ac_ex4vsa())
    sim = saved_simulation(model, sys, PSID.Perturbation[], (0.0, 0.1))
    @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
    @test !isempty(sim.callbacks)
    replace_controls!(sys; avr = AVRSimple(1.0))
    @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
    @test isempty(sim.callbacks) && isempty(sim.tstops)
end

@testset "A new build removes the results of the build before" begin
    sys = build_event_threebus()
    sim = saved_simulation(MassMatrixModel, sys, PSID.Perturbation[], (0.0, 0.1))
    @test run_saved!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    PSID.build!(sim)
    @test isnothing(read_results(sim))
    # The solver of the other model gives an error before the run has results.
    @test run_saved!(sim, IDA()) == PSID.SIMULATION_FAILED
    @test isnothing(read_results(sim))
end

const CHANGED_LINE = "BUS 1-BUS 2-i_1"
set_line!(sys, value) =
    PSY.set_available!(get_component(Line, sys, CHANGED_LINE), value)
line_out!(sys) = set_line!(sys, false)
line_in!(sys) = set_line!(sys, true)
function add_line!(sys)
    arc = PSY.get_arc(get_component(Line, sys, CHANGED_LINE))
    return add_pi_line!(sys, "new", arc, 0.01, 0.12, (0.01, 0.01))
end
const NAMED_LINE = (dynamic_branches = [CHANGED_LINE],)
const OTHER_LINE = (dynamic_branches = ["BUS 2-BUS 3-i_1"],)
const ALL_LINES = (all_lines_dynamic = true,)

# `changed` is the line that the given states do not fit.
@testset "A second run selects the dynamic lines again, $name, $make, $(nameof(model))" for (
        name,
        first!,
        change!,
        options,
        n_lines,
        changed,
    ) in (
        ("no change", identity, identity, ALL_LINES, 3, ""),
        ("line goes out", identity, line_out!, ALL_LINES, 2, CHANGED_LINE),
        ("line comes in", line_out!, line_in!, ALL_LINES, 3, CHANGED_LINE),
        ("new line", identity, add_line!, ALL_LINES, 4, "new"),
        ("named line goes out", identity, line_out!, NAMED_LINE, 0, CHANGED_LINE),
        ("another line comes in", line_out!, line_in!, OTHER_LINE, 1, ""),
        ("another line is new", identity, add_line!, OTHER_LINE, 1, ""),
    ),
    make in (Simulation, Simulation!),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = build_three_bus_case()
    first!(sys)
    start(; kwargs...) = make(
        model,
        sys,
        mktempdir(),
        (0.0, 0.1);
        console_level = Logging.Error + 1,
        options...,
        kwargs...,
    )
    # The set points of the equilibrium must be in the system for a start from given states.
    x0 = Simulation!(model, sys, mktempdir(), (0.0, 0.1); options...).x0_init
    given = (; initialize_simulation = false, initial_conditions = x0)
    sims = (start(), start(; given...))
    for sim in sims
        @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
    end
    foreach(change!, unique(objectid, (sys, PSID.get_system.(sims)...)))
    if iszero(n_lines)
        for sim in sims
            @test run_saved!(sim, solver) == PSID.SIMULATION_FAILED
            @test occursin(
                "not available AC branches of the System: $changed",
                event_log(sim),
            )
        end
        @test_throws IS.ConflictingInputsError start()
        continue
    end
    for (sim, kwargs) in zip(sims, ((;), given))
        if !isempty(changed) && kwargs == given
            @test run_saved!(sim, solver) == PSID.SIMULATION_FAILED
            @test occursin("The given states do not fit $changed ", event_log(sim))
            continue
        end
        status = run_saved!(sim, solver)
        # The states of the old network can be a bad start for IDA, also in a new simulation.
        @test status == PSID.SIMULATION_FINALIZED || kwargs == given
        @test length(PSID.get_dynamic_branches(sim.inputs)) == n_lines
        new = start(; kwargs...)
        @test run_saved!(new, solver) == status
        @test event_solution(sim).t == event_solution(new).t
        @test event_solution(sim).u == event_solution(new).u
        @test PSID._get_state_layout(sim.inputs) == PSID._get_state_layout(new.inputs)
    end
end

function set_unit!(sys, is_in_service)
    unit = get_component(ThermalStandard, sys, EVENT_GENERATOR)
    PSY.set_available!(unit, is_in_service)
    if is_in_service
        PSY.set_bustype!(get_bus(unit), ACBusTypes.PV)
    else
        PSY.set_bustype!(get_bus(unit), ACBusTypes.PQ)
    end
    return sys
end
unit_out!(sim) = set_unit!(PSID.get_system(sim), false)
unit_in!(sim) = set_unit!(PSID.get_system(sim), true)
function new_bus!(sim)
    sys = PSID.get_system(sim)
    line = first(sort!(collect(get_components(Line, sys)); by = get_name))
    return split_line!(
        sys,
        line,
        (0.01, 0.06, (0.0, 0.0)),
        (0.01, 0.06, (0.0, 0.0)),
    )
end

@testset "The error of the given states names what changed, $name" for (
    name,
    build,
    events,
    change!,
    options,
    changed,
) in (
    (
        "unit goes out",
        build_event_threebus,
        PSID.Perturbation[],
        unit_out!,
        (;),
        EVENT_GENERATOR,
    ),
    # The states of the unit at bus 103 move.
    (
        "unit comes in",
        () -> set_unit!(build_event_threebus(), false),
        PSID.Perturbation[],
        unit_in!,
        (;),
        EVENT_GENERATOR,
    ),
    ("new bus", build_event_threebus, PSID.Perturbation[], new_bus!, (;), "bus 3"),
)
    sys = build()
    start(; kwargs...) =
        saved_simulation(ResidualModel, sys, events, (0.0, 0.1); options..., kwargs...)
    x0 = start().x0_init
    sim = start(; initialize_simulation = false, initial_conditions = x0)
    @test run_saved!(sim, IDA()) == PSID.SIMULATION_FINALIZED
    change!(sim)
    @test run_saved!(sim, IDA()) == PSID.SIMULATION_FAILED
    log = event_log(sim)
    @test occursin("The given states do not fit $changed ", log)
    @test occursin("Make a new `Simulation` with the states of the new system.", log)
end

# The other unit then holds the angle of the power flow.
function set_reference_unit!(sys, is_in_service)
    unit, other =
        [get_component(ThermalStandard, sys, "generator-$k-1") for k in (101, 102)]
    PSY.set_available!(unit, is_in_service)
    if is_in_service
        PSY.set_bustype!(get_bus(unit), ACBusTypes.REF)
        PSY.set_bustype!(get_bus(other), ACBusTypes.PV)
    else
        PSY.set_bustype!(get_bus(unit), ACBusTypes.PQ)
        PSY.set_bustype!(get_bus(other), ACBusTypes.REF)
    end
    return
end

# `changed` is the part that the given states do not fit.
@testset "A second run with another unit or frame, $name, $(nameof(model))" for (
        name,
        (first_frame, second_frame),
        (is_in_first, is_in_second),
        changed,
    ) in (
        (
            "reference unit goes out",
            (CenterOfInertia(), CenterOfInertia()),
            (true, false),
            "generator-101-1",
        ),
        (
            "reference unit comes in",
            (CenterOfInertia(), CenterOfInertia()),
            (false, true),
            "generator-101-1",
        ),
        (
            "center to reference bus",
            (CenterOfInertia(), ReferenceBus()),
            (true, true),
            "the center of inertia",
        ),
        (
            "constant frequency to center",
            (ConstantFrequency(), CenterOfInertia()),
            (true, true),
            "the center of inertia",
        ),
        # These two frames have the same states.
        (
            "reference bus to constant frequency",
            (ReferenceBus(), ConstantFrequency()),
            (true, true),
            "",
        ),
    ),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = build_equation_case()
    set_reference_unit!(sys, is_in_first)
    load = only(get_components(StandardLoad, sys))
    start(frequency_reference; kwargs...) = saved_simulation(
        model,
        sys,
        [LoadChange(0.02, load, :P_ref_impedance, 1.3)],
        (0.0, 0.1);
        frequency_reference,
        kwargs...,
    )
    given =
        (; initialize_simulation = false, initial_conditions = start(first_frame).x0_init)
    sims = (start(first_frame), start(first_frame; given...))
    for sim in sims
        @test run_saved!(sim, solver) == PSID.SIMULATION_FINALIZED
        sim.frequency_reference = second_frame
    end
    set_reference_unit!(sys, is_in_second)
    for (sim, kwargs) in zip(sims, ((;), given))
        if isempty(changed) || isempty(kwargs)
            new = start(second_frame; kwargs...)
            for run in (sim, new)
                @test run_saved!(run, solver) == PSID.SIMULATION_FINALIZED
            end
            @test event_solution(sim).t == event_solution(new).t
            @test event_solution(sim).u == event_solution(new).u
        else
            @test run_saved!(sim, solver) == PSID.SIMULATION_FAILED
            @test occursin("The given states do not fit $changed ", event_log(sim))
        end
    end
end
