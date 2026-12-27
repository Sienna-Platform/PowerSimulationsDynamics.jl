"""
Test the frequency that the controls measure at their bus: the filter, the hold at a low voltage,
the results, the analyses and the checks of the build. `test_equations.jl` has the test of the two
frames and of the Jacobian for each device.
"""

using OrdinaryDiffEqRosenbrock: Rodas5P

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/jacobian_cases.jl"))

frequency_stabilizer(; A1 = 0.05, kwargs...) = pss_input(; input_code = 2, A1, kwargs...)

# Machines without stator fluxes, so the voltage has no fast oscillation after an event
slow_machine(; kwargs...) = equation_generator(machine_oneDoneQ(); kwargs...)
frequency_case(unit = slow_machine()) =
    build_equation_case(unit; reference = slow_machine())

function dera_case(; kwargs...)
    sys = frequency_case()
    add_dera!(sys, "unit"; freq_flag = 1)
    unit = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
    for (field, value) in kwargs
        getproperty(PSY, Symbol(:set_, field, :!))(unit, value)
    end
    return sys
end

droop_plant(; droop = 20.0) =
    frequency_case(equation_renewable(outer_control_droop_TypeAB(droop)))

stabilizer_case(pss) = frequency_case(slow_machine(; pss))

function slow_plant(T_freq)
    sys = droop_plant()
    plant = get_component(PSY.DynamicInverter, sys, "generator-102-1")
    PSY.set_T_freq!(PSY.get_active_power_control(plant), T_freq)
    return sys
end

dual_stabilizer(T, data; kwargs...) = T(; DUAL_INPUT_PSS..., data..., kwargs...)

# Name, system, device that measures and the time constant of its measurement
const FREQUENCY_CASES = (
    ("DERA", dera_case, "unit", 0.02),
    ("DERA, slow", () -> dera_case(; Trf = 0.1), "unit", 0.1),
    ("renewable plant", droop_plant, "generator-102-1", 0.02),
    ("IEEEST", () -> stabilizer_case(frequency_stabilizer()), "generator-102-1", 0.02),
    (
        "IEEEST, slow",
        () -> stabilizer_case(frequency_stabilizer(; T_freq = 0.1)),
        "generator-102-1",
        0.1,
    ),
    ("renewable plant, slow", () -> slow_plant(0.1), "generator-102-1", 0.1),
    (
        "PSS2A",
        () -> stabilizer_case(dual_stabilizer(PSS2A, (;); input_code_1 = 2)),
        "generator-102-1",
        0.02,
    ),
    (
        "PSS2B, input 2",
        () -> stabilizer_case(dual_stabilizer(PSS2B, PSS2B_DATA; input_code_2 = 2)),
        "generator-102-1",
        0.02,
    ),
    (
        "PSS2C, both inputs",
        () -> stabilizer_case(
            dual_stabilizer(
                PSS2C,
                (; PSS2B_DATA..., PSS2C_DATA...);
                input_code_1 = 2,
                input_code_2 = 2,
            ),
        ),
        "generator-102-1",
        0.02,
    ),
)

# First-order lag of a signal, exact for straight lines between the times
function lag_response(times, x, T, start)
    y = similar(x)
    y[1] = start
    for k in 2:length(times)
        h = times[k] - times[k - 1]
        slope = (x[k] - x[k - 1]) / h
        y[k] = x[k] - T * slope + (y[k - 1] - x[k - 1] + T * slope) * exp(-h / T)
    end
    return y
end

# Angle of a bus voltage in a frame at nominal frequency, after 0.1 s
function absolute_angle(solution, inputs, bus, times)
    ix, n = PSID.get_lookup(inputs)[bus], PSID.get_bus_count(inputs)
    ω_ix = PSID.get_global_vars_update_pointers(inputs)[PSID.GLOBAL_VAR_SYS_FREQ_INDEX]
    x = [solution(t; continuity = :right) for t in times]
    θ = [angle(complex(u[ix], u[ix + n])) for u in x]
    for k in 2:length(θ)
        θ[k] += 2π * round((θ[k - 1] - θ[k]) / 2π)
    end
    iszero(ω_ix) && return θ
    ω = getindex.(x, ω_ix) .- 1.0
    areas = diff(times) .* (ω[2:end] .+ ω[1:(end - 1)]) ./ 2
    return θ .+ 2π * 60.0 .* [0.0; cumsum(areas)]
end

const FREQUENCY_EVENTS = (
    "load step" =>
        sys -> [
            LoadChange(0.1, only(get_components(StandardLoad, sys)), :P_ref_impedance, 1.5),
        ],
    # The machine at bus 101 keeps only a small load.
    "two islands" =>
        sys -> [
            BusFault(0.1, 1.0, 101; r = 5.0);
            [
                BranchTrip(0.1, Line, get_name(line)) for
                line in get_components(Line, sys) if
                get_number(PSY.get_from(PSY.get_arc(line))) == 101
            ]
        ],
)

@testset "The measured frequency is a lag of the bus frequency, $name, $event, $(nameof(typeof(frame)))" for (
        name,
        build,
        unit,
        T,
    ) in FREQUENCY_CASES,
    (event, events) in FREQUENCY_EVENTS,
    frame in (ConstantFrequency(), ReferenceBus())

    # The island of the plant has no other source.
    startswith(name, "renewable plant") && event == "two islands" && continue
    sys = build()
    sim = event_simulation(
        MassMatrixModel,
        sys,
        events(sys);
        tspan = (0.0, 0.6),
        frequency_reference = frame,
    )
    @test sim.status == PSID.BUILT
    states =
        PSY.get_states(only(filter(w -> get_name(w) == unit, sim.inputs.dynamic_injectors)))
    @test count(==(:θ_freq), states) == 1
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    solution = get_solution(results)
    output(t; kwargs...) = filter_output(solution, sim.inputs, unit, T, t; kwargs...)
    @test output(0.0) ≈ 1.0 atol = 1e-9
    @test output(0.1) ≈ 1.0 atol = 1e-6
    times = collect(range(0.1, 0.6; length = 20_001))
    φ = absolute_angle(solution, sim.inputs, 102, times)
    _, θ0 = get_voltage_angle_series(results, 102; dt = [0.0])
    φ_f = lag_response(times, φ, T, only(θ0))
    expected = 1.0 .+ (φ .- φ_f) ./ (T * 2π * 60.0)
    @test maximum(abs, expected .- 1.0) > 1e-3
    @test maximum(abs, expected .- output.(times; side = :right)) < 1e-6
    if event == "two islands"
        other = absolute_angle(solution, sim.inputs, 101, times)
        @test abs((other[end] - φ[end]) - (other[1] - φ[1])) > 1.0
    end
end

@testset "A plant with a droop helps the frequency" begin
    # The load falls, so the frequency rises.
    change = map((0.0, 20.0)) do droop
        results = read_results(run_load_step(droop_plant(; droop), ConstantFrequency()))
        _, P = get_activepower_series(results, "generator-102-1")
        _, ω = get_frequency_series(results, "generator-101-1")
        (P = last(P) - first(P), ω = last(ω) - 1.0)
    end
    @test abs(change[1].P) < 1e-3
    @test change[2].P < -0.05
    @test 0.0 < change[2].ω < 0.6 * change[1].ω
end

######################################### Hold #############################################

const FREQUENCY_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

get_unit(sim, name) = only(filter(w -> get_name(w) == name, sim.inputs.dynamic_injectors))
function hold_changes(sim, name)
    unit = get_unit(sim, name)
    changes = PSID._get_side_changes(unit, PSID.get_device(unit))
    return [(t, sides[1], sides[2]) for (t, sides) in changes]
end
# The changes of the output after the start, without the starts of the delay
function hold_events(sim, name)
    changes = hold_changes(sim, name)
    return [new for (old, new) in zip(changes, changes[2:end]) if old[2] != new[2]]
end
hold_times(sim, name) = getindex.(hold_events(sim, name), 1)

# The frequency that the controls get
function measured_output(sim, name, T, t; side = :left)
    changes = hold_changes(sim, name)
    k = findlast(change -> side == :left ? change[1] < t : change[1] <= t, changes)
    _, is_active, ω = changes[k]
    return is_active ? ω : filter_output(event_solution(sim), sim.inputs, name, T, t; side)
end

load_step(sys, time = 0.05) =
    LoadChange(time, only(get_components(StandardLoad, sys)), :P_ref_impedance, 1.5)
bus_fault(t_on, t_off; r = 1e-3) = BusFault(t_on, t_off, 102; r)

run_hold_case(
    sys,
    events;
    tspan = (0.0, 0.5),
    model = MassMatrixModel,
    solver = Rodas5P(),
) =
    run_event_case(model, solver, sys, events; tspan)

@testset "The measured frequency holds in a fault, $name, $model" for (
        name,
        build,
        unit,
        T,
    ) in FREQUENCY_CASES,
    (model, solver) in FREQUENCY_SOLVERS

    sys = build()
    sim = run_hold_case(sys, [load_step(sys), bus_fault(0.1, 0.2)]; model, solver)
    solution = event_solution(sim)
    output(t, side) = filter_output(solution, sim.inputs, unit, T, t; side)
    held = output(0.1, :left)
    @test abs(held - 1.0) > 1e-4
    @test first(hold_changes(sim, unit)) == (-Inf, false, 1.0)
    # The voltage is back at 0.2 s.
    @test hold_events(sim, unit) == [(0.1, true, held), (0.25, false, held)]
    # The output starts again at the held value.
    @test output(0.25, :right) ≈ held atol = 1e-9
    ix = PSID.get_global_index(get_unit(sim, unit))[:θ_freq]
    ψ = solution(0.1; continuity = :right)[ix]
    @test solution(0.15)[ix] ≈ ψ * exp(-0.05 / T) atol = 1e-6
    # A second run starts again without a hold.
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    @test hold_events(sim, unit) == [(0.1, true, held), (0.25, false, held)]
    @test event_solution(sim).u == solution.u
end

@testset "The hold in special cases, $model" for (model, solver) in FREQUENCY_SOLVERS
    run(sys, events; tspan = (0.0, 0.5)) = run_hold_case(sys, events; tspan, model, solver)
    @testset "Two events in one hold" begin
        sys = stabilizer_case(frequency_stabilizer())
        load = only(get_components(StandardLoad, sys))
        second = LoadChange(0.15, load, :P_ref_impedance, 1.0)
        sim = run(sys, [load_step(sys), bus_fault(0.1, 0.2), second])
        (t_on, is_on, held), (t_off, is_off, value) = hold_events(sim, EVENT_GENERATOR)
        @test (t_on, is_on, t_off, is_off) == (0.1, true, 0.25, false)
        @test held == value
    end
    @testset "A new fault at the time of the return" begin
        sys = stabilizer_case(frequency_stabilizer())
        sim = run(sys, [load_step(sys), bus_fault(0.1, 0.2), bus_fault(0.2, 0.3)])
        @test hold_times(sim, EVENT_GENERATOR) ≈ [0.1, 0.35]
    end
    @testset "A new fault in the delay, at its end, and after it" begin
        for (t, times) in ((0.22, [0.1, 0.31]), (0.25, [0.1, 0.34]), (0.27, [0.1, 0.25]))
            sys = stabilizer_case(frequency_stabilizer())
            second = bus_fault(t, t + 0.04)
            sim = run(sys, [load_step(sys), bus_fault(0.1, 0.2), second])
            @test hold_times(sim, EVENT_GENERATOR)[1:2] ≈ times
            # The held value is the one before the first fault.
            solution = event_solution(sim)
            held = filter_output(solution, sim.inputs, EVENT_GENERATOR, 0.02, 0.1)
            @test last.(hold_events(sim, EVENT_GENERATOR)[1:2]) == [held, held]
        end
    end
    @testset "Other events at the end of the delay" begin
        sys = stabilizer_case(frequency_stabilizer())
        sim = run(sys, [load_step(sys, 0.25), bus_fault(0.1, 0.2)])
        @test hold_times(sim, EVENT_GENERATOR) == [0.1, 0.25]
        # The output has no jump, because the hold ends after the load step.
        solution = event_solution(sim)
        held = last(first(hold_events(sim, EVENT_GENERATOR)))
        @test filter_output(
            solution,
            sim.inputs,
            EVENT_GENERATOR,
            0.02,
            0.25;
            side = :right,
        ) ≈ held atol = 1e-9
    end
    @testset "A fault that a state event makes" begin
        sys = stabilizer_case(frequency_stabilizer())
        second =
            StateEvent(ControlOutput("BUS 2", :Vm), t -> bus_fault(t, t + 0.1); below = 0.7)
        sim = run(sys, [load_step(sys), bus_fault(0.1, 0.2; r = 0.1), second])
        (t_on, _, held), (t_off, _, _) = hold_events(sim, EVENT_GENERATOR)
        @test (t_on, t_off) == (0.1, 0.25)
        # The held value is the one before the first fault.
        output = filter_output(event_solution(sim), sim.inputs, EVENT_GENERATOR, 0.02, 0.1)
        @test held == output
    end
    @testset "A trip in a hold" begin
        sys = stabilizer_case(frequency_stabilizer())
        # In the fault, and in the delay after it
        for time in (0.15, 0.22)
            trip = GeneratorTrip(time, event_device(sys))
            sim = run(sys, [load_step(sys), bus_fault(0.1, 0.2), trip])
            @test hold_times(sim, EVENT_GENERATOR) == [0.1]
            ix = PSID.get_ix_range(get_unit(sim, EVENT_GENERATOR))
            @test all(iszero, event_solution(sim)(0.4)[ix])
        end
    end
    @testset "Two devices at the same bus" begin
        sys = stabilizer_case(frequency_stabilizer())
        add_dera!(sys, "unit"; freq_flag = 1)
        sim = run(sys, [load_step(sys), bus_fault(0.1, 0.2)])
        for name in ("unit", EVENT_GENERATOR)
            @test hold_times(sim, name) == [0.1, 0.25]
        end
    end
    @testset "The limits of the hold" begin
        # The first fault leaves the voltage between the two limits, and the second one below.
        sys = stabilizer_case(frequency_stabilizer())
        V_of(r) = begin
            sim = run(sys, [bus_fault(0.1, 0.2; r)]; tspan = (0.0, 0.2))
            u = event_solution(sim)(0.1; continuity = :right)
            hypot(u[2], u[2 + 3])
        end
        r = 0.05
        for _ in 1:20
            r *= 0.315 / V_of(r)
        end
        @test 0.31 < V_of(r) < 0.32
        sim = run(sys, [bus_fault(0.1, 0.12; r)]; tspan = (0.0, 0.2))
        @test isempty(hold_events(sim, EVENT_GENERATOR))
        faults = [bus_fault(0.1, 0.12), bus_fault(0.12, 0.14; r)]
        sim = run(sys, faults; tspan = (0.0, 0.2))
        @test hold_times(sim, EVENT_GENERATOR) ≈ [0.1, 0.19]
        # The voltage does not come back to 0.33 per unit, so the hold has no end.
        faults = [bus_fault(0.1, 0.12), bus_fault(0.12, 0.3; r)]
        sim = run(sys, faults; tspan = (0.0, 0.3))
        @test hold_times(sim, EVENT_GENERATOR) == [0.1]
    end
end

# One machine at a source, with the given voltage at both buses
function source_case(V)
    pss = frequency_stabilizer()
    sys = build_controls_case(; avr = AVRSimple(1.0), pss)
    foreach(bus -> PSY.set_voltage_setpoint!(bus, V), get_components(ACBus, sys))
    generator = only(get_components(ThermalStandard, sys))
    PSY.set_active_power_setpoint!(generator, 0.05 * u"CU")
    return sys, only(get_components(Source, sys)), get_name(generator)
end

@testset "A run that starts in a hold, $model" for (model, solver) in FREQUENCY_SOLVERS
    sys, source, name = source_case(0.28)
    back = SourceBusVoltageChange(0.1, source, :V_ref, 1.0)
    sim = run_hold_case(sys, [back]; model, solver)
    @test first(hold_changes(sim, name)) == (-Inf, true, 1.0)
    @test only(hold_times(sim, name)) ≈ 0.15
    @test last(only(hold_events(sim, name))) == 1.0
    ix = PSID.get_global_index(get_unit(sim, name))[:θ_freq]
    @test sim.x0_init[ix] == 0.0
    @test event_solution(sim)(0.1)[ix] ≈ 0.0 atol = 1e-9
    # The same start from given states
    Simulation!(model, sys, mktempdir(), (0.0, 0.5))
    again = event_simulation(
        model,
        sys,
        [back];
        tspan = (0.0, 0.5),
        initialize_simulation = false,
        initial_conditions = sim.x0_init,
    )
    unit = get_unit(again, name)
    @test PSID._get_sides(unit, PSID.get_device(unit)) == (true, 1.0, Inf)
    # The analysis uses the start and not the end of the run.
    @test_throws "not an equilibrium" small_signal_analysis(sim)
    analysis = @test_logs (:warn, r"not an equilibrium") small_signal_analysis(
        sim;
        operating_point = sim.x0_init,
    )
    values = analysis.eigenvalues
    @test values ≈ get_eigenvalues(small_signal_analysis(again))
    @test !PSID.get_frequency_hold(get_unit(sim, name)).is_active
    @test any(λ -> isapprox(λ, -1 / 0.02; atol = 1e-6), values)
    # An event at the time of the return that takes the voltage down again
    down = StateEvent(
        ControlOutput("BUS 2", :Vm),
        t -> SourceBusVoltageChange(t, source, :V_ref, 0.28);
        above = 0.6,
    )
    sim = run_hold_case(sys, [back, down]; model, solver)
    @test length(sim.event_queue.made) == 2
    @test isempty(hold_events(sim, name))
end

# The voltage of the source falls from 1.0 to 0.1 in 0.5 s and comes back, without an event.
function periodic_case()
    sys, source, name = source_case(1.0)
    dynamic_source = PSY.PeriodicVariableSource(;
        name = get_name(source),
        R_th = PSY.get_R_th(source, u"CU"),
        X_th = PSY.get_X_th(source, u"CU"),
        internal_voltage_bias = 0.55,
        internal_voltage_frequencies = [2π],
        internal_voltage_coefficients = [(0.0, 0.45)],
    )
    add_component!(sys, dynamic_source, source)
    return sys, name
end

@testset "A voltage that crosses the limits slowly, $model" for (model, solver) in
                                                                FREQUENCY_SOLVERS
    sys, name = periodic_case()
    sim = run_hold_case(sys, PSID.Perturbation[]; tspan = (0.0, 1.0), model, solver)
    (t_on, _, held), (t_off, _, value) = hold_events(sim, name)
    # The hold ends 0.05 s after the voltage is back.
    dt = [t_on, t_off - 0.05]
    _, V = get_voltage_magnitude_series(read_results(sim), 102; dt)
    @test V ≈ [0.3, 0.33] atol = 1e-6
    @test held == value
    solution = event_solution(sim)
    output(t, side) = filter_output(solution, sim.inputs, name, 0.02, t; side)
    @test output(t_on, :left) ≈ held atol = 1e-9
    @test output(t_off, :right) ≈ held atol = 1e-9
end

# At the start of the second fault, the output of the filter is still a peak.
@testset "The hold goes on in a second fault, $name, $(nameof(typeof(solver)))" for (
        name,
        build,
        t_on,
    ) in (
        ("renewable plant", droop_plant, 0.21),
        ("IEEEST", () -> stabilizer_case(frequency_stabilizer()), 0.22),
    ),
    (model, solver) in FREQUENCY_SOLVERS

    sys = build()
    events = [load_step(sys), bus_fault(0.1, 0.2), bus_fault(t_on, 0.3)]
    sim = run_hold_case(sys, events; tspan = (0.0, 0.3), model, solver)
    solution = event_solution(sim)
    free(t) = filter_output(solution, sim.inputs, EVENT_GENERATOR, 0.02, t)
    output(t) = measured_output(sim, EVENT_GENERATOR, 0.02, t)
    held = free(0.1)
    @test hold_times(sim, EVENT_GENERATOR) == [0.1]
    @test abs(free(t_on) - held) > 0.3 / 60
    @test all(==(held), output.(0.11:0.01:0.3))
end

# The saved states do not contain the hold, so the new run starts without one.
@testset "A start from saved states in the delay" begin
    sys = stabilizer_case(frequency_stabilizer())
    events = [bus_fault(0.1, 0.2)]
    run(; kwargs...) =
        Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 0.3), events; kwargs...)
    sim = run()
    tolerances = (abstol = 1e-8, reltol = 1e-8)
    @test execute!(sim, Rodas5P(); tolerances...) == PSID.SIMULATION_FINALIZED
    solution = event_solution(sim)
    x0 = solution(0.23)
    free = filter_output(solution, sim.inputs, EVENT_GENERATOR, 0.02, 0.23)
    # The filter runs in the delay from the held value, so it gives the frequency of the bus.
    held = last(first(hold_events(sim, EVENT_GENERATOR)))
    times = collect(range(0.2, 0.23; length = 20_001))
    φ = absolute_angle(solution, sim.inputs, 102, times)
    gain = 0.02 * 2π * 60.0
    φ_f = lag_response(times, φ, 0.02, first(φ) - gain * (held - 1.0))
    @test free ≈ 1.0 + (last(φ) - last(φ_f)) / gain atol = 1e-6
    restarted = Simulation!(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.23, 0.3);
        initialize_simulation = false,
        initial_conditions = x0,
    )
    @test execute!(restarted, Rodas5P(); tolerances...) == PSID.SIMULATION_FINALIZED
    @test hold_changes(restarted, EVENT_GENERATOR) == [(-Inf, false, 1.0)]
    @test measured_output(restarted, EVENT_GENERATOR, 0.02, 0.23; side = :right) ≈ free
end

##################################### Results and analyses ##################################

# This stabilizer follows its input at once, so a jump of its frequency would be in the output.
@testset "The stabilizer output in a hold" begin
    pss = dual_stabilizer(
        PSS2A,
        (; T6 = 0.0, M_rtf = 1, N_rtf = 1, Vst_lim = (-5.0, 5.0));
        input_code_1 = 2,
    )
    sys = stabilizer_case(pss)
    sim = run_hold_case(sys, [load_step(sys), bus_fault(0.1, 0.2)])
    results = read_results(sim)
    held = last(first(hold_events(sim, EVENT_GENERATOR)))
    t, V_pss = get_pss_output_series(results, EVENT_GENERATOR; unique_timestamps = false)
    for time in (0.1, 0.2, 0.25)
        before, after = V_pss[t .== time]
        @test before ≈ after atol = 1e-6
    end
    # The load step is a jump of the angle, and the filter gives it to the output.
    before, after = V_pss[t .== 0.05]
    @test abs(after - before) > 1e-4
    dt = [0.05, 0.1, 0.15, 0.2, 0.3]
    _, sampled = get_pss_output_series(results, EVENT_GENERATOR; dt)
    _, unique_values = get_pss_output_series(results, EVENT_GENERATOR)
    @test sampled[[1, 2, 4]] ≈ [V_pss[findfirst(==(time), t)] for time in dt[[1, 2, 4]]]
    @test length(unique_values) == length(unique(t))
end

@testset "The analysis of a run that ends in a hold" begin
    sys, name = periodic_case()
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[]; tspan = (0.0, 0.5))
    analyze() = (
        get_eigenvalues(small_signal_analysis(sim)),
        get_state_matrix(
            linearize(
                sim;
                inputs = [ControlInput(name, :V_ref)],
                outputs = [ControlOutput(name, :P)],
            ),
        ),
    )
    start = analyze()
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    hold = PSID.get_frequency_hold(get_unit(sim, name))
    ω = hold.ω
    @test hold.is_active
    @test analyze() == start
    @test (hold.is_active, hold.ω, hold.end_time) == (true, ω, Inf)
end

@testset "The Jacobian of a measured frequency, $name, $model" for (name, build, unit, _) in
                                                                   FREQUENCY_CASES,
    model in (MassMatrixModel, ResidualModel)

    sim = event_simulation(model, build(), PSID.Perturbation[])
    @test sim.status == PSID.BUILT
    wrapper = get_unit(sim, unit)
    hold = PSID.get_frequency_hold(wrapper)
    # Without a hold, in a hold, and in the delay at its end
    for (is_active, end_time) in ((false, Inf), (true, Inf), (true, 0.1))
        hold.is_active, hold.ω, hold.end_time = is_active, 1.01, end_time
        test_jacobians(sim)
    end
end

@testset "KLU gives the results of the dense solver in a hold, $name" for (
    name,
    build,
    _,
    _,
) in
                                                                          FREQUENCY_CASES
    runs = map((IDA(), IDA(; linear_solver = :KLU))) do solver
        sys = build()
        events = [load_step(sys), bus_fault(0.1, 0.2)]
        run_hold_case(sys, events; model = ResidualModel, solver)
    end
    _, V = get_voltage_magnitude_series(read_results(runs[1]), 102; dt = 0.01)
    _, V_KLU = get_voltage_magnitude_series(read_results(runs[2]), 102; dt = 0.01)
    @test V ≈ V_KLU atol = 1e-5
end

function count_filter_allocations(wrapper, states, ode, V_r, V_i, ω)
    PSID._get_measured_frequency(wrapper, states, V_r, V_i)
    PSID._mdl_frequency_ode!(states, ode, V_r, V_i, ω, wrapper)
    return @allocated begin
        PSID._get_measured_frequency(wrapper, states, V_r, V_i)
        PSID._mdl_frequency_ode!(states, ode, V_r, V_i, ω, wrapper)
    end
end

@testset "The filter does not allocate, $name" for (name, build, unit, _) in FREQUENCY_CASES
    sim = event_simulation(MassMatrixModel, build(), PSID.Perturbation[])
    wrapper = get_unit(sim, unit)
    states = view(sim.x0_init, PSID.get_ix_range(wrapper))
    @test count_filter_allocations(wrapper, states, zeros(length(states)), 1.0, 0.1, 1.0) ==
          0
    dual = PSID.ForwardDiff.Dual{Nothing}(1.0, 1.0, 0.0)
    @test count_filter_allocations(
        wrapper,
        states .* dual,
        similar(states .* dual),
        dual,
        dual,
        dual,
    ) ==
          0
end

##################################### Checks of the build ###################################

function dera_validation(freq_flag, Trf)
    generator = only(get_components(ThermalStandard, first(source_case(1.0))))
    device = dera(generator, freq_flag)
    PSY.set_Trf!(device, Trf)
    return device
end

@testset "The checks of the filter of DERA" begin
    @test isnothing(PSID.is_valid(dera_validation(1, 0.02)))
    @test_throws "`Trf` = 0.0" PSID.is_valid(dera_validation(1, 0.0))
    # Without a droop, the frequency has no effect, so its time constant has none.
    device = dera_validation(1, 0.0)
    PSY.set_D_dn!(device, 0.0)
    PSY.set_D_up!(device, 0.0)
    @test isnothing(PSID.is_valid(device))
    sys = dera_case(; Trf = 0.0)
    unit = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
    PSY.set_D_dn!(unit, 0.0)
    PSY.set_D_up!(unit, 0.0)
    sim = run_hold_case(sys, [load_step(sys)]; tspan = (0.0, 0.2))
    @test all(all(isfinite, x) for x in event_solution(sim).u)
    # Without the frequency control, a time constant of zero is valid as before.
    sys = frequency_case()
    add_dera!(sys, "unit"; freq_flag = 0)
    unit = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
    PSY.set_Trf!(unit, 0.0)
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    @test sim.status == PSID.BUILT
    @test :Fmeas in PSY.get_states(get_unit(sim, "unit"))
    for (Trf, has_warning) in ((0.16, false), (0.17, true))
        sys = dera_case(; Trf)
        sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
        text = "Device unit: the filter of the frequency measures at most"
        @test occursin(text, event_log(sim)) == has_warning
    end
end

@testset "A time constant of zero for the frequency is an error" begin
    sim = event_simulation(
        MassMatrixModel,
        slow_plant(0.0),
        PSID.Perturbation[];
        console_level = Logging.Error + 1,
    )
    @test sim.status == PSID.BUILD_FAILED
    @test occursin("`T_freq` = 0.0", event_log(sim))
end

# The input of code 2 jumps with the voltage angle, and this stabilizer would need its derivative.
@testset "An IEEEST without a lag for its bus frequency" begin
    build(; kwargs...) = PSID.is_valid(
        slow_machine(; pss = pss_input(; A5 = 0.1, kwargs...))(
            only(get_components(ThermalStandard, first(source_case(1.0)))),
        ),
    )
    @test_throws "Device $EVENT_GENERATOR: the IEEEST" build(; input_code = 2)
    @test isnothing(build(; input_code = 1))
    for lag in (:A1, :A3)
        @test isnothing(build(; input_code = 2, lag => 0.05))
    end
end

# After a fault, the stator fluxes turn the voltage angle fast. A longer `Trf` hides more of it, and
# the delay of the hold keeps the rest from the controls.
@testset "The peak of the frequency after a hold" begin
    unit = equation_generator(machine_marconato())
    peaks = map((0.02, 0.05, 0.1)) do Trf
        sys = build_equation_case(unit; reference = unit)
        add_dera!(sys, "unit"; freq_flag = 1)
        device = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
        PSY.set_Trf!(device, Trf)
        PSY.set_D_dn!(device, 0.0)
        sim = event_simulation(
            MassMatrixModel,
            sys,
            [bus_fault(0.1, 0.2)];
            tspan = (0.0, 0.35),
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        solution = event_solution(sim)
        times = range(nextfloat(0.2), 0.35; length = 6001)
        ix = PSID.get_global_index(get_unit(sim, "generator-101-1"))[:ω]
        largest(output, times) =
            60.0 * maximum(t -> abs(output(t; side = :right) - solution(t)[ix]), times)
        free(t; side) = filter_output(solution, sim.inputs, "unit", Trf, t; side)
        output(t; side) = measured_output(sim, "unit", Trf, t; side)
        return (largest(free, filter(<(0.25), times)), largest(output, times))
    end
    in_delay = first.(peaks)
    @test in_delay[1] > 5.0
    @test in_delay[1] > 2.0 * in_delay[2] > 4.0 * in_delay[3]
    @test all(<(1.0), last.(peaks))
end
