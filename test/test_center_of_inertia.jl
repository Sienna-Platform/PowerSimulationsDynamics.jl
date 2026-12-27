"""
Test the network frame that turns at the speed of the center of inertia: its state, its events, and
its results against the other frames. `test_equations.jl` compares the frames for each device.
"""

import SparseArrays

include(joinpath(TEST_FILES_DIR, "utils", "network_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "jacobian_cases.jl"))

const COI_SOLVERS = (
    (MassMatrixModel, Rodas5P(), false),
    (MassMatrixModel, Rodas5P(), true),
    (ResidualModel, IDA(), true),
    (ResidualModel, IDA(; linear_solver = :KLU), true),
)
const COI_UNITS = ("generator-101-1", "generator-102-1")
const COI = ("CenterOfInertia", :ω)

governed_machine(; kwargs...) =
    equation_generator(machine_marconato(); tg = tg_type2(), kwargs...)
build_governed_case(unit = governed_machine()) =
    build_equation_case(unit; reference = governed_machine())
droop_unit(generator) = equation_inverter(
    generator;
    outer_control_droop()...,
    reference_frame_rotation = no_pll(),
)
unit_trip(sys, name, time) = GeneratorTrip(time, event_device(sys, name))
load_change(sys, value; time = 0.1) =
    LoadChange(time, only(get_components(StandardLoad, sys)), :P_ref_impedance, value)
last_value(series) = last(last(series))

function run_frame(
    sys,
    events,
    frequency_reference;
    model = MassMatrixModel,
    solver = Rodas5P(),
    tspan = (0.0, 5.0),
    tol = 1e-6,
    kwargs...,
)
    sim = event_simulation(model, sys, events; tspan, frequency_reference, kwargs...)
    @test sim.status == PSID.BUILT
    @test execute!(sim, solver; abstol = tol, reltol = tol) == PSID.SIMULATION_FINALIZED
    return sim
end

@testset "Trip of $tripped in the frame of the center of inertia, $model, $(nameof(typeof(solver))), sparse = $sparse_jacobian" for (
        model,
        solver,
        sparse_jacobian,
    ) in COI_SOLVERS,
    (tripped, other) in (COI_UNITS, reverse(COI_UNITS))

    sys = build_equation_case()
    events = [unit_trip(sys, tripped, 0.5)]
    sim = run_frame(sys, events, CenterOfInertia(); model, solver, sparse_jacobian)
    results = read_results(sim)
    constant = read_results(run_frame(sys, events, ConstantFrequency()))
    # A frame at another speed than the network needs thousands of points.
    @test length(get_solution(results).t) < 300
    @test length(get_solution(constant).t) > 3000
    speed(run) = last_value(get_state_series(run, (other, :ω)))
    voltage(run) = last_value(get_voltage_magnitude_series(run, 103))
    @test speed(results) < 0.95
    @test speed(results) ≈ speed(constant) atol = 1e-5
    @test voltage(results) ≈ voltage(constant) atol = 1e-5
    # The frame has the speed of the unit that stays.
    @test last_value(get_state_series(results, COI)) ≈ speed(results) atol = 1e-8
end

@testset "Trip of the last unit" begin
    sys = build_equation_case()
    events = [unit_trip(sys, name, time) for (name, time) in zip(COI_UNITS, (0.5, 1.0))]
    sim = run_frame(sys, events, CenterOfInertia(); model = ResidualModel, solver = IDA())
    ts, ω = get_state_series(read_results(sim), COI)
    @test ω[findlast(<=(1.0), ts)] < 0.99
    @test all(≈(1.0; atol = 1e-8), ω[ts .> 1.0])
end

@testset "The frame has the frequency of the center of inertia, $name" for (name, unit) in (
    ("two machines", equation_generator(machine_marconato())),
    (
        "FiveMassShaft",
        equation_generator(machine_marconato(); shaft = shaft_fivemass()),
    ),
    ("virtual inertia", equation_inverter),
    ("droop", droop_unit),
)
    # The same H on another base is another inertia.
    function unit_on_other_base(generator)
        PSY.rebase_component!(generator, 150.0)
        device = unit(generator)
        device.base_power = 150.0
        return device
    end
    sys = build_equation_case(unit_on_other_base; reference = governed_machine())
    events = [load_change(sys, 1.5), unit_trip(sys, last(COI_UNITS), 1.0)]
    sim = run_frame(sys, events, CenterOfInertia(); tspan = (0.0, 2.0), tol = 1e-8)
    results = read_results(sim)
    ω = last(get_state_series(results, COI; unique_timestamps = false))
    @test maximum(abs, ω .- 1.0) > 1e-3
    expected = last(get_coi_frequency_series(results; unique_timestamps = false))
    @test ω ≈ expected atol = 1e-7 norm = v -> maximum(abs, v)
end

@testset "The sparse Jacobian with the center of inertia, $name, $model" for (
        name,
        unit,
        options,
    ) in (
        ("FiveMassShaft", governed_machine(; shaft = shaft_fivemass()), (;)),
        ("virtual inertia", equation_inverter, (;)),
        ("dynamic lines", equation_inverter, (all_lines_dynamic = true,)),
    ),
    (model, solver) in
    ((ResidualModel, IDA(; linear_solver = :KLU)), (MassMatrixModel, Rodas5P()))

    sys = set_exact_lines!(build_governed_case(unit))
    # A trip at a bus with capacitance is valid with dynamic lines too.
    sim = event_simulation(
        model,
        sys,
        [unit_trip(sys, last(COI_UNITS), 0.1)];
        tspan = (0.0, 0.2),
        sparse_jacobian = true,
        frequency_reference = CenterOfInertia(),
        options...,
    )
    @test sim.status == PSID.BUILT
    test_jacobians(sim)
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    test_jacobians(sim)
end

@testset "Small signal results do not depend on the frame, $name" for (name, unit) in (
    ("two machines", governed_machine()),
    ("virtual inertia", equation_inverter),
)
    sys = build_governed_case(unit)
    sims = map((CenterOfInertia(), ReferenceBus(), ConstantFrequency())) do frame
        return event_simulation(
            MassMatrixModel,
            sys,
            PSID.Perturbation[];
            frequency_reference = frame,
        )
    end
    signals = map(small_signal_analysis.(sims)) do x
        @test count(λ -> abs(λ) < 1e-6, x.eigenvalues) == 1
        @test sort!(collect(keys(x.participation_factors))) == collect(COI_UNITS)
        moving = filter(λ -> abs(λ) > 1e-6, x.eigenvalues)
        return sort(moving; by = λ -> (round(real(λ); digits = 5), imag(λ)))
    end
    responses = map(sims) do sim
        linear = PSID.linearize(
            sim;
            inputs = [PSID.ControlInput(first(COI_UNITS), :V_ref)],
            outputs = [
                PSID.ControlOutput("BUS 3", :Vm),
                PSID.ControlOutput(first(COI_UNITS), :ω),
            ],
        )
        return PSID.frequency_response(linear, [0.1, 1.0, 10.0, 100.0])
    end
    for k in 2:3
        @test signals[1] ≈ signals[k] atol = 1e-7
        @test responses[1] ≈ responses[k] rtol = 1e-9
    end
end

@testset "A long run away from the nominal frequency, $model" for (model, solver, _) in
                                                                  COI_SOLVERS[[1, 3]]
    sys = build_governed_case()
    events = [load_change(sys, 1.5)]
    runs = map((CenterOfInertia(), ReferenceBus())) do frame
        return read_results(
            run_frame(sys, events, frame; model, solver, tspan = (0.0, 300.0)),
        )
    end
    speed(run) = last_value(get_state_series(run, (first(COI_UNITS), :ω)))
    @test abs(speed(runs[1]) - 1.0) > 5e-3
    @test speed(runs[1]) ≈ speed(runs[2]) atol = 1e-6
    @test length(get_solution(runs[1]).t) < 1.5 * length(get_solution(runs[2]).t)
end

@testset "One frame for two islands" begin
    sys = build_governed_case()
    load = StandardLoad(;
        name = "load-102",
        available = true,
        bus = PSY.get_bus(sys, 102),
        base_power = 100.0,
        impedance_active_power = 0.4,
        max_impedance_active_power = 0.4,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    trips = [BranchTrip(0.5, Line, "BUS $k-i_1") for k in ("1-BUS 2", "2-BUS 3")]
    runs = map((CenterOfInertia(), ConstantFrequency())) do frame
        return read_results(run_frame(sys, trips, frame; tol = 1e-8))
    end
    speeds = map(name -> get_state_series(runs[1], (name, :ω)), COI_UNITS)
    @test abs(last_value(speeds[1]) - last_value(speeds[2])) > 1e-3
    for name in COI_UNITS
        speed(run) = last_value(get_state_series(run, (name, :ω)))
        @test speed(runs[1]) ≈ speed(runs[2]) atol = 1e-6
    end
    for bus in 101:103
        voltage(run) = last_value(get_voltage_magnitude_series(run, bus))
        @test voltage(runs[1]) ≈ voltage(runs[2]) atol = 1e-6
    end
end

@testset "A frame at constant speed for $name" for (name, build, text) in (
    ("an infinite source", build_event_omib, "has an infinite source"),
    (
        "units without inertia",
        () -> build_equation_case(droop_unit; reference = droop_unit),
        "has no unit with inertia",
    ),
)
    sys = build()
    constant, sim = map((ConstantFrequency(), CenterOfInertia())) do frequency_reference
        return event_simulation(
            MassMatrixModel,
            sys,
            PSID.Perturbation[];
            frequency_reference,
        )
    end
    @test sim.status == PSID.BUILT
    @test sim.x0_init == constant.x0_init
    @test occursin(text, event_log(sim))
    @test !haskey(PSID.make_global_state_map(sim.inputs), first(COI))
end

# A machine or a PLL starts at the nominal speed, and a virtual inertia does not.
@testset "A start away from the nominal frequency" begin
    unit(generator) = equation_inverter(generator; reference_frame_rotation = no_pll())
    sys = build_equation_case(unit; reference = unit)
    for name in COI_UNITS
        event_device(sys, name).frequency_ref = 60.6
    end
    sim = run_frame(sys, PSID.Perturbation[], CenterOfInertia(); tspan = (0.0, 1.0))
    states = PSID.make_global_state_map(sim.inputs)
    speed = sim.x0_init[states[first(COI)][last(COI)]]
    @test speed - 1.0 > 1e-4
    @test all(≈(speed), [sim.x0_init[states[name][:ω_oc]] for name in COI_UNITS])
    solution = event_solution(sim)
    @test maximum(abs, solution(1.0) - solution(0.0)) < 1e-6
end

@testset "A second run after a trip, $model" for (model, solver, _) in COI_SOLVERS[[1, 3]]
    sys = build_equation_case()
    events = [unit_trip(sys, first(COI_UNITS), 0.5)]
    sim = run_frame(sys, events, CenterOfInertia(); model, solver)
    first_run = event_solution(sim)
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    @test event_solution(sim).t == first_run.t
    @test event_solution(sim).u == first_run.u
end

@testset "ReferenceBus warns about the trip of its unit" begin
    sys = build_equation_case()
    text = "The network frame has the speed of generator-101-1"
    low_voltage(name) =
        StateEvent(ControlOutput("BUS 3", :Vm), t -> unit_trip(sys, name, t); below = 0.5)
    count_warnings(frame, event) = count(
        text,
        event_log(
            event_simulation(MassMatrixModel, sys, [event]; frequency_reference = frame),
        ),
    )
    reference, other = COI_UNITS
    @test count_warnings(ReferenceBus(), unit_trip(sys, reference, 0.5)) == 1
    @test count_warnings(ReferenceBus(), low_voltage(reference)) == 1
    @test count_warnings(ReferenceBus(), unit_trip(sys, other, 0.5)) == 0
    @test count_warnings(CenterOfInertia(), unit_trip(sys, reference, 0.5)) == 0
    @test count_warnings(ConstantFrequency(), unit_trip(sys, reference, 0.5)) == 0
end

# A renewable unit at bus 102 and a small machine at bus 103. The stator fluxes of the machine are
# states, so its current cannot hold the voltage at the instant of the trip.
function build_renewable_case()
    sys = build_equation_case(equation_renewable(outer_control_TypeAB()))
    add_generator!(
        sys,
        "third",
        equation_generator(machine_marconato());
        bus = 103,
        base_power = 60.0,
    )
    return sys
end

@testset "Trip beside a renewable unit, $frame, $model" for frame in
                                                            (
        CenterOfInertia(),
        ReferenceBus(),
        ConstantFrequency(),
    ),
    (model, solver, _) in COI_SOLVERS[[1, 3]]

    sys = build_renewable_case()
    events = [load_change(sys, 1.3), unit_trip(sys, first(COI_UNITS), 0.3)]
    sim = run_frame(sys, events, frame; model, solver, tspan = (0.0, 0.8))
    voltage = last_value(get_voltage_magnitude_series(read_results(sim), 102))
    @test 0.95 < voltage < 1.15

    # Without the lag of its voltage, the current of the renewable unit falls with the voltage.
    converter = PSY.get_converter(event_device(sys, last(COI_UNITS)))
    PSY.get_ext(converter)["voltage_filter_time_constant"] = 0.0
    sim = event_simulation(
        model,
        sys,
        events;
        tspan = (0.0, 0.8),
        frequency_reference = frame,
        console_level = Logging.Error + 1,
    )
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FAILED
    log = event_log(sim)
    @test occursin("The network has no solution after the perturbation at time 0.3", log)
    @test occursin(
        "The current of generator-102-1 follows the voltage without a delay. This can also be a cause: try `voltage_filter_time_constant` above zero.",
        log,
    )
end

# The load step has no solution with any lag. A voltage that is a state does not jump at the step.
@testset "Load step beside a renewable unit, voltage is a state: $is_state" for is_state in
                                                                                (
    false,
    true,
)
    sys = set_exact_lines!(
        build_equation_case(equation_renewable(outer_control_TypeAB())),
    )
    converter = PSY.get_converter(event_device(sys, last(COI_UNITS)))
    PSY.get_ext(converter)["voltage_filter_time_constant"] = 0.0
    load = only(get_components(StandardLoad, sys))
    lines = filter(collect(get_components(Line, sys))) do line
        arc = PSY.get_arc(line)
        is_state &&
            issetequal(get_number.((PSY.get_from(arc), PSY.get_to(arc))), (101, 102))
    end
    sim = event_simulation(
        MassMatrixModel,
        sys,
        [LoadChange(0.1, load, :P_ref_power, 40.0)];
        tspan = (0.0, 0.3),
        dynamic_branches = get_name.(lines),
        console_level = Logging.Error + 1,
    )
    @test length(PSID.get_voltage_buses_ix(sim.inputs)) == 2 * is_state
    @test execute!(sim, Rodas5P(); abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FAILED
    log = event_log(sim)
    @test occursin("The network has no solution after the perturbation at time 0.1", log)
    @test occursin("The current of generator-102-1 follows", log) == !is_state
end

function build_case_with_name(name)
    sys = build_equation_case()
    generator = get_component(ThermalStandard, sys, first(COI_UNITS))
    device = get_dynamic_injector(generator)
    remove_component!(sys, device)
    PSY.set_name!(sys, generator, name)
    PSY.set_name!(device, name)
    add_component!(sys, device, generator)
    return sys
end
function build_case_with_line_name(name)
    sys = build_equation_case()
    PSY.set_name!(sys, first(get_components(Line, sys)), name)
    return sys
end
build_simulation(sys; kwargs...) = event_simulation(
    MassMatrixModel,
    sys,
    PSID.Perturbation[];
    console_level = Logging.Error + 1,
    kwargs...,
)

@testset "A device cannot have the name CenterOfInertia" begin
    name = "CenterOfInertia"
    sys = build_case_with_name(name)
    @test_throws "Give the DynamicGenerator $name another name." build_simulation(sys)
    sys = build_case_with_line_name(name)
    @test_throws "Give the Line $name another name." build_simulation(
        sys;
        dynamic_branches = [name],
    )
end

@testset "A unit that comes in cannot have the name CenterOfInertia" begin
    name = "CenterOfInertia"
    sys = build_equation_case()
    add_generator!(
        sys,
        name,
        equation_generator(machine_marconato());
        bus = 103,
        base_power = 60.0,
    )
    set_in_service!(sys, value) =
        PSY.set_available!(get_component(ThermalStandard, sys, name), value)
    set_in_service!(sys, false)
    sim = build_simulation(sys; tspan = (0.0, 0.1), frequency_reference = CenterOfInertia())
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    set_in_service!(PSID.get_system(sim), true)
    @test execute!(sim, Rodas5P()) != PSID.SIMULATION_FINALIZED
    @test occursin("Give the DynamicGenerator $name another name.", event_log(sim))
end

# The three buses have the names `V_1` to `V_3` in the results if their voltages are states.
@testset "A device cannot have the name of a voltage that is a state" begin
    for (build, type) in
        ((build_case_with_name, DynamicGenerator), (build_case_with_line_name, Line))
        sim = build_simulation(build("V_1"); all_lines_dynamic = true)
        @test sim.status == PSID.BUILD_FAILED
        @test occursin("Give the $(nameof(type)) V_1 another name.", event_log(sim))
        sim = build_simulation(build("V_4"); all_lines_dynamic = true)
        @test sim.status == PSID.BUILT
        @test keys(PSID.make_global_state_map(sim.inputs)) ⊇ ["V_1", "V_4"]
    end
    sim = build_simulation(build_case_with_name("V_1"))
    @test sim.status == PSID.BUILT
    @test haskey(PSID.make_global_state_map(sim.inputs)["V_1"], :ω)
end
