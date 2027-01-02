"""
Test the islands after a split against a separate simulation of each one, and the messages for the
islands without a source, without a frequency or without a path for a current.
"""

using PowerSystems: @u_str

include(joinpath(TEST_FILES_DIR, "utils", "equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "island_cases.jl"))

# Each solver, one with the dense Jacobian and one with the sparse one
const ISLAND_SETUPS = (
    (MassMatrixModel, Rodas5P(), (;)),
    (ResidualModel, IDA(; linear_solver = :KLU), (; sparse_jacobian = true)),
)

names_at(sys, numbers) = [get_name(unit_at(sys, number)) for number in numbers]

function compare_area(
    sys,
    area,
    units;
    reference = nothing,
    ties = ((7, 8),),
    unit_trips = PSID.Perturbation[],
    kwargs...,
)
    events = [unit_trips; open_ties(sys, SPLIT_TIME, ties...)]
    whole = run_islands(sys, events; tol = 1e-9, kwargs...)
    alone, trips = build_area_alone(sys, area, SPLIT_TIME; reference)
    only_area = run_islands(alone, trips; tol = 1e-9, kwargs...)
    difference = area_difference(whole, only_area, area, names_at(sys, units))
    @test difference.V < 1e-6
    @test difference.ω < 1e-7
    @test difference.P < 2e-5
    log = event_log(whole)
    @test isempty(unit_trips) == !occursin("connected source", log)
    @test !occursin("follow the voltage", log)
    return whole, only_area
end

@testset "Two islands with machines" begin
    sys = build_two_areas()
    sim, _ = compare_area(sys, FIRST_AREA, (1, 2); reference = 1)
    @test get_islands(read_results(sim)) == [
        (time = 0.0, islands = [collect(1:11)]),
        (time = SPLIT_TIME, islands = [FIRST_AREA, SECOND_AREA]),
    ]
    compare_area(sys, SECOND_AREA, (3, 4))
end

@testset "An island with one machine and a load" begin
    sys = build_two_areas()
    load = only(get_components(l -> get_number(get_bus(l)) == 7, StandardLoad, sys))
    # 400 MW go from bus 7 to bus 5.
    set_impedance_active_power!(
        load,
        (get_impedance_active_power(load, u"SU") - 4.0) * u"SU",
    )
    add_island_load!(sys, "load-5", 5, 4.0)
    compare_area(sys, [1, 5], (1,); reference = 1, ties = ((5, 6),))
end

@testset "An island with only grid-forming inverters, $name" for (name, unit) in (
    ("virtual inertia", equation_inverter),
    ("droop", droop_inverter),
)
    sys = build_two_areas(; units = Dict(3 => unit, 4 => unit))
    compare_area(sys, SECOND_AREA, (3, 4))
end

@testset "An island beside an infinite source" begin
    sys = build_two_areas()
    generator = unit_at(sys, 3)
    remove_component!(sys, get_dynamic_injector(generator))
    remove_component!(sys, generator)
    add_source_to_ref(sys, 0.01)
    compare_area(sys, FIRST_AREA, (1, 2); reference = 1)
end

@testset "An island with dynamic lines" begin
    sys = build_two_areas()
    names = get_name.(branches_between(sys, 6, 7))
    compare_area(sys, FIRST_AREA, (1, 2); reference = 1, dynamic_branches = names)
end

@testset "Two islands at the start" begin
    sys = build_two_areas()
    foreach(line -> set_available!(line, false), branches_between(sys, 7, 8))
    # They take the place of the flow of 400 MW between the areas.
    first_load = add_island_load!(sys, "balance-7", 7, 4.0)
    add_island_load!(sys, "balance-9", 9, -4.0)
    set_bustype!(PSY.get_bus(sys, 1), ACBusTypes.REF)
    change(load) = LoadChange(SPLIT_TIME, load, :P_ref_impedance, 4.5)
    whole = run_islands(sys, change(first_load); tol = 1e-9)
    @test get_islands(read_results(whole)) ==
          [(time = 0.0, islands = [FIRST_AREA, SECOND_AREA])]
    alone, _ = build_area_alone(sys, FIRST_AREA, SPLIT_TIME)
    load = get_component(StandardLoad, alone, "balance-7")
    only_area = run_islands(alone, change(load); tol = 1e-9)
    difference = area_difference(whole, only_area, FIRST_AREA, names_at(sys, (1, 2)))
    @test all(<(1e-7), difference)
end

trip_units(sys, time, numbers) =
    [GeneratorTrip(time, get_dynamic_injector(unit_at(sys, n))) for n in numbers]

# Bus 7 loses its lines, or the first area loses its units and then its lines.
dead_bus_events(sys) = open_ties(sys, SPLIT_TIME, (6, 7), (7, 8))
dead_area_events(sys) =
    [trip_units(sys, SPLIT_TIME, (1, 2)); open_ties(sys, SPLIT_TIME, (7, 8))]

# The voltage of the buses is zero between the two times, and they have no frequency.
function test_dead_buses(res, buses, time, stop = Inf)
    is_dead(ts) = time .< ts .< stop
    for bus in buses
        ts, V = get_voltage_magnitude_series(res, bus)
        @test any(is_dead(ts))
        @test all(iszero, V[is_dead(ts)])
        for series in (get_frequency_series, get_coi_frequency_series)
            @test all(isnan, last(series(res, bus))[is_dead(ts)])
        end
    end
    return
end

# The device has no current and no power between the two times.
function test_no_power(res, name, time, stop = Inf)
    for series in (
        get_activepower_series,
        get_reactivepower_series,
        get_real_current_series,
        get_imaginary_current_series,
    )
        ts, values = series(res, name)
        @test all(iszero, values[time .< ts .< stop])
    end
    return
end

@testset "A dead island has zero voltage, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    for loads in (
        transform_load_to_constant_impedance,
        transform_load_to_constant_current,
        transform_load_to_constant_power,
    )
        sys = build_two_areas()
        load = only(get_components(l -> get_number(get_bus(l)) == 7, StandardLoad, sys))
        loads(load)
        for (get_dead_events, time, buses, name) in (
            (dead_bus_events, SPLIT_TIME, [7], "bus 7"),
            (dead_area_events, SPLIT_TIME, FIRST_AREA, "buses 1, 2, 5, 6, 7"),
        )
            sim = run_islands(sys, get_dead_events(sys); model, solver, options...)
            warning = "At t = $time s, the island of the $name has no connected source, so its voltage goes to zero. Its loads have no power, and they come back if the island connects again."
            @test count(warning, event_log(sim)) == 1
            @test count("connected source", event_log(sim)) == 1
            res = read_results(sim)
            test_dead_buses(res, buses, time)
            test_no_power(res, get_name(load), time)
            @test last(last(get_voltage_magnitude_series(res, 9))) > 0.9
        end
    end
end

@testset "A dead area changes nothing in the other one" begin
    sys = build_two_areas()
    unit_trips = trip_units(sys, SPLIT_TIME, (3, 4))
    whole, alone = compare_area(sys, FIRST_AREA, (1, 2); reference = 1, unit_trips)
    # A dead island adds only its own modes to those of the live one.
    modes, own_modes = map((whole, alone)) do sim
        operating_point = get_final_operating_point(sim)
        return get_eigenvalues(small_signal_analysis(sim; operating_point))
    end
    @test all(isfinite, modes)
    @test all(λ -> minimum(abs, modes .- λ) < 1e-3 * max(1.0, abs(λ)), own_modes)
    # The start of the run is no equilibrium of the new network.
    @test_throws "is not an equilibrium" linearize(
        whole;
        inputs = ControlInput[],
        outputs = [ControlOutput("BUS 7", :Vm)],
    )
end

@testset "The trips of several loads at a bus leave no term behind" begin
    sys = build_two_areas()
    # The sum of 0.3 and 0.6, less both of them, is not zero in double precision.
    loads = [
        add_island_load!(sys, "load-$P", 7, P; kind = :constant) for P in (0.3, 0.6)
    ]
    add_island_load!(sys, "balance-7", 7, -0.9)
    sim = run_islands(sys, LoadTrip.(SPLIT_TIME, loads))
    wrapper = only(
        filter(
            l -> PSID.get_bus_ix(l) == PSID.get_lookup(sim.inputs)[7],
            PSID.get_static_loads(sim.inputs),
        ),
    )
    @test iszero(PSID.get_P_power(wrapper))
end

@testset "The loads of a dead island come back, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses()
    add_island_load!(sys, "impedance", 12, 0.3, 0.05)
    add_island_load!(sys, "power", 13, 0.2, 0.02; kind = :constant)
    add_island_load!(sys, "current", 13, 0.1; kind = :current)
    add_modeled_load!(sys, "dynamic", 13, 0.1, recovery_load)
    names = ("impedance", "power", "current", "dynamic")
    close_time = 1.0
    events =
        [open_ties(sys, SPLIT_TIME, (9, 12)); close_ties(sys, close_time, (9, 12))]
    res = read_results(run_islands(sys, events; model, solver, tol = 1e-9, options...))
    test_dead_buses(res, (12, 13), SPLIT_TIME, close_time)
    foreach(name -> test_no_power(res, name, SPLIT_TIME, close_time), names)
    for name in names
        ts, P = get_activepower_series(res, name)
        @test last(P) ≈ first(P) rtol = 0.02
    end
    # The recovery of the dynamic load stands still in the dead island.
    ts, x_p = get_state_series(res, ("dynamic", :x_p))
    is_dead = SPLIT_TIME .< ts .< close_time
    @test allequal(x_p[is_dead])
    @test first(x_p[is_dead]) ≈ 1.0 atol = 0.01
end

# The load gets its power through buses with a capacitance, which have no charge in the dead island.
@testset "A load behind a capacitance comes back, $kind, $model, $options" for (
        model,
        solver,
        options,
    ) in ISLAND_SETUPS,
    kind in (:constant, :current)

    row = build_radial_buses((12, 13, 14); charging = 0.05)
    row_events = [open_ties(row, SPLIT_TIME, (9, 12)); close_ties(row, 1.0, (9, 12))]
    area = build_two_areas()
    area_events = [dead_area_events(area); close_ties(area, 1.0, (7, 8))]
    lines = get_name.(branches_between(area, 6, 7))
    # The small capacitance of the lines 6-7 cannot hold more constant power, also without a split.
    P_area = kind == :constant ? 0.01 : 0.1
    for (sys, bus, P, events, dynamic_branches) in (
        (row, 14, 0.2, row_events, ["radial-13"]),
        (area, 5, P_area, area_events, lines),
    )
        add_island_load!(sys, "load", bus, P, P / 10; kind)
        sim = run_islands(sys, events; model, solver, dynamic_branches, options...)
        res = read_results(sim)
        test_dead_buses(res, (bus,), SPLIT_TIME, 1.0)
        V, power =
            last.(
                last.((
                    get_voltage_magnitude_series(res, bus),
                    get_activepower_series(res, "load"),
                ))
            )
        @test V > 0.4
        @test power ≈ (kind == :constant ? P : P * V) rtol = 0.1
    end
end

@testset "A capacitance starts without charge beside another dead area, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses(; charging = 0.05)
    add_island_load!(sys, "impedance", 13, 0.2)
    # This load needs a voltage at its start, but it gets no power through the buses 12 and 13.
    add_island_load!(sys, "power", 7, 0.1; kind = :constant)
    events = [
        dead_bus_events(sys)
        open_ties(sys, SPLIT_TIME, (9, 12))
        close_ties(sys, 1.0, (6, 7), (9, 12))
    ]
    dynamic_branches = ["radial-13"]
    res = read_results(
        run_islands(sys, events; model, solver, dynamic_branches, options...),
    )
    for bus in (12, 13)
        ts, V = get_voltage_magnitude_series(res, bus; unique_timestamps = false)
        @test count(==(1.0), ts) == 2
        @test V[findlast(==(1.0), ts)] < 1e-6
        @test last(V) > 0.9
    end
end

@testset "A load too large for the connection stops the run with the name of its island" begin
    sys = build_radial_buses((12, 13, 14); charging = 0.05)
    load = add_island_load!(sys, "load", 14, 0.2; kind = :constant)
    events = [
        open_ties(sys, SPLIT_TIME, (9, 12))
        LoadChange(0.7, load, :P_ref_power, 100.0)
        close_ties(sys, 1.0, (9, 12))
    ]
    status = PSID.SIMULATION_FAILED
    log = event_log(run_islands(sys, events; status, dynamic_branches = ["radial-13"]))
    @test occursin("The island of the buses 12, 13, 14 connects again at this time.", log)
    @test !occursin("near a fault", log)
end

# From the voltages of a bolted fault, Newton finds the low voltage solution of the load.
@testset "A constant power load connects when a fault clears, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses()
    load = add_island_load!(sys, "power", 13, 0.2, 0.02; kind = :constant)
    add_island_load!(sys, "impedance", 13, 0.3, 0.05)
    fault(number, start, stop) = BusFault(start, stop, number; r = 1e-5)
    connect(time) = LoadChange(time, load, :P_ref_power, 0.2)
    function voltages(events)
        res = read_results(run_islands(sys, events; model, solver, options...))
        dt = [1.01, 1.11, 1.4]
        return reduce(
            hcat,
            [last(get_voltage_magnitude_series(res, bus; dt)) for bus in (9, 12, 13)],
        )
    end
    island(close_time) =
        [open_ties(sys, SPLIT_TIME, (9, 12)); close_ties(sys, close_time, (9, 12))]
    long, late = fault(9, 0.9, 1.0), fault(10, 0.95, 1.0)
    # The trip of the lines gives zero voltage at bus 13, which starts the fault 0.4 s later.
    start_fault = StateEvent(
        ControlOutput(PSY.get_name(PSY.get_bus(sys, 13)), :Vm),
        t -> fault(9, t, t + 0.1);
        below = 0.5,
        delay = 0.4,
    )
    cases = (
        (1.0, [long]),
        (1.0, [long, late]),
        (1.0, [long; island(1.0)]),
        (1.0, [long; late; island(1.0)]),
        (1.0, [start_fault; island(1.0)]),
        # Another fault starts when the first one clears.
        (1.0, [long, fault(7, 1.0, 1.1)]),
        (1.0, [fault(7, 1.0, 1.1), long]),
        (1.1, [long, fault(9, 1.0, 1.1)]),
        # The buses connect in the fault.
        (1.0, [long; island(0.95)]),
    )
    for (connection_time, events) in cases
        events = [LoadTrip(SPLIT_TIME, load); events]
        # The voltages are normal if the load connects a little later.
        expected = voltages([events; connect(connection_time + 1e-3)])
        @test minimum(expected[end, :]) > 0.8
        result = voltages([events; connect(connection_time)])
        @test result ≈ expected atol = 5e-3
    end
end

@testset "An event on a dead device gives a warning, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses()
    tripped = add_island_load!(sys, "tripped", 12, 0.3)
    changed = add_island_load!(sys, "changed", 13, 0.2; kind = :constant)
    dynamic = add_modeled_load!(sys, "dynamic", 13, 0.1, recovery_load)
    motor = add_modeled_load!(sys, "motor", 13, 0.1, small_motor)
    later = [
        LoadTrip(0.7, tripped),
        LoadChange(0.7, changed, :P_ref_power, 0.4),
        ControlReferenceChange(0.7, get_dynamic_injector(dynamic), :P_ref, 0.4),
        PerturbState(0.7, ("dynamic", :x_p), 0.5),
        PerturbState(0.7, ("motor", :ωr), 0.5),
        GeneratorTrip(0.7, get_dynamic_injector(motor)),
        BusFault(0.7, 0.8, 13; r = 0.1),
    ]
    split = open_ties(sys, SPLIT_TIME, (9, 12))
    connection = close_ties(sys, 1.0, (9, 12))
    sim = run_islands(sys, [split; later; connection]; model, solver, options...)
    log = event_log(sim)
    for text in (
        "LoadTrip of tripped",
        "LoadChange of changed",
        "ControlReferenceChange of dynamic",
        "PerturbState of dynamic",
        "PerturbState of motor",
        "GeneratorTrip of motor",
        "BusFault of the bus 13",
    )
        warning = "At t = 0.7 s, the $text has no effect while its island has no voltage."
        @test count(warning, log) == 1
    end
    res = read_results(sim)
    test_dead_buses(res, (12, 13), SPLIT_TIME, 1.0)
    # The changes of the loads and the trips count after the connection. The states kept their values.
    test_no_power(res, "tripped", SPLIT_TIME)
    test_no_power(res, "motor", SPLIT_TIME)
    @test last(last(get_activepower_series(res, "changed"))) ≈ 0.4 atol = 1e-6
    ts, x_p = get_state_series(res, ("dynamic", :x_p))
    @test allequal(x_p[SPLIT_TIME .< ts .< 1.0])
end

@testset "An injection with constant power is no source" begin
    sys = build_radial_buses()
    add_island_load!(sys, "impedance", 12, 1.0)
    add_island_load!(sys, "injection", 12, -0.9; kind = :constant)
    add_island_load!(sys, "far-impedance", 13, 0.1)
    sim = run_islands(sys, open_ties(sys, SPLIT_TIME, (9, 12)))
    test_dead_buses(read_results(sim), (12, 13), SPLIT_TIME)
end

@testset "An island of exponential loads, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    for exponents in
        ((0.0, 0.0), (1.0, 1.0), (3.0, 1.0), (2.5, 1.2), (5.0, 5.0), (8.0, 6.0))
        sys = build_radial_buses()
        # Bus 12 has no load and no shunt.
        add_exponential_load!(sys, "load-13", 13, 0.2, exponents)
        events = [open_ties(sys, SPLIT_TIME, (9, 12)); close_ties(sys, 1.0, (9, 12))]
        sim = run_islands(sys, events; model, solver, options...)
        res = read_results(sim)
        test_dead_buses(res, (12, 13), SPLIT_TIME, 1.0)
        test_no_power(res, "load-13", SPLIT_TIME, 1.0)
        @test last(last(get_voltage_magnitude_series(res, 13))) > 0.9
    end
end

@testset "A dead bus with a fault, $model, $options" for (model, solver, options) in
                                                         ISLAND_SETUPS
    sys = build_two_areas()
    # No device is at bus 8. The fault clears before the bus connects again.
    events = [
        open_ties(sys, SPLIT_TIME, (7, 8), (8, 9))
        BusFault(SPLIT_TIME, 0.8, 8; r = 1.0);
        close_ties(sys, 1.0, (8, 9))
    ]
    sim = run_islands(sys, events; model, solver, options...)
    @test occursin(
        "the island of the bus 8 has no connected source, so its voltage goes to zero.\n",
        event_log(sim),
    )
    res = read_results(sim)
    test_dead_buses(res, (8,), SPLIT_TIME, 1.0)
    @test last(last(get_voltage_magnitude_series(res, 8))) > 0.5
end

@testset "Two dead islands, and one that splits again, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses()
    add_island_load!(sys, "load-12", 12, 0.3; kind = :constant)
    add_island_load!(sys, "load-13", 13, 0.2; kind = :constant)
    events = [
        dead_bus_events(sys)
        open_ties(sys, SPLIT_TIME, (9, 12))
        open_ties(sys, 0.7, (12, 13))
        close_ties(sys, 0.9, (9, 12))
        close_ties(sys, 1.1, (12, 13))
    ]
    sim = run_islands(sys, events; model, solver, options...)
    log = event_log(sim)
    # The parts of a dead island were dead before.
    @test count("no connected source", log) == 2
    @test occursin("At t = $SPLIT_TIME s, the island of the bus 7 has", log)
    @test occursin("At t = $SPLIT_TIME s, the island of the buses 12, 13 has", log)
    @test !occursin("joins two islands", log)
    res = read_results(sim)
    for (bus, stop) in ((7, Inf), (12, 0.9), (13, 1.1))
        test_dead_buses(res, bus, SPLIT_TIME, stop)
    end
    for name in ("load-12", "load-13")
        ts, P = get_activepower_series(res, name)
        @test last(P) ≈ first(P) atol = 1e-6
    end
end

@testset "Dynamic lines in a dead island, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    # The second load needs a voltage at a bus with a capacitance.
    for kind in (:impedance, :constant)
        sys = build_two_areas()
        add_island_load!(sys, "load", 7, 0.1; kind)
        lines = branches_between(sys, 6, 7)
        events = [dead_area_events(sys); close_ties(sys, 1.0, (7, 8))]
        dynamic_branches = get_name.(lines)
        sim = run_islands(sys, events; model, solver, dynamic_branches, options...)
        res = read_results(sim)
        test_dead_buses(res, FIRST_AREA, SPLIT_TIME, 1.0)
        for line in lines, state in (:Il_R, :Il_I)
            ts, current = get_state_series(res, (get_name(line), state))
            @test all(iszero, current[SPLIT_TIME .< ts .< 1.0])
            @test maximum(abs, current[ts .> 1.0]) > 1e-3
        end
        @test last(last(get_voltage_magnitude_series(res, 7))) > 0.4
    end
end

@testset "A unit without a path for its current stops the run, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    machine = equation_generator(machine_marconato())
    sys = build_two_areas(; units = Dict(1 => machine))
    status = PSID.SIMULATION_FAILED
    events = open_ties(sys, SPLIT_TIME, (1, 5))
    log = event_log(run_islands(sys, events; model, solver, status, options...))
    @test occursin(
        "The network has no solution after the perturbation at time $SPLIT_TIME, so the simulation stops. The current of generator-1-1 has no path, because the island of the bus 1 has no static load",
        log,
    )
    # Without the unit, the bus is dead.
    events = [trip_units(sys, SPLIT_TIME, (1,)); events]
    sim = run_islands(sys, events; model, solver, options...)
    test_dead_buses(read_results(sim), (1,), SPLIT_TIME)
end

# A grid-following inverter with 50 MW and a load of `P` per unit at bus 8, which lose the network
function run_following_island(P; kwargs...)
    sys = build_two_areas()
    add_generator!(sys, "follower", following_inverter; bus = 8)
    set_active_power_setpoint!(
        get_component(ThermalStandard, sys, "follower"),
        0.5 * u"CU",
    )
    add_island_load!(sys, "load-8", 8, P)
    events = open_ties(sys, SPLIT_TIME, (7, 8), (8, 9))
    return run_islands(sys, events; kwargs...)
end

@testset "Nothing holds the frequency of an island of grid-following inverters, $frame" for frame in
                                                                                            (
    ConstantFrequency(),
    ReferenceBus(),
)
    sim = run_following_island(0.3; frequency_reference = frame)
    @test count(
        "the island of the bus 8 has only sources that follow the voltage: follower",
        event_log(sim),
    ) == 1
    res = read_results(sim)
    times = collect(0.6:0.05:1.4)
    ω = last(get_frequency_series(res, 8; dt = times))
    @test all(<(0.8), ω)
    # The slope of the angle from the values of the voltage
    step = 1e-5
    angles(t) = last(get_voltage_angle_series(res, 8; dt = t))
    turned = rem2pi.(angles(times .+ step) - angles(times .- step), RoundNearest)
    frame_speed = PSID._system_frequency_series(res, times, true)
    @test ω ≈ frame_speed .+ turned ./ (2 * step * 2π * 60) atol = 1e-5
    # The rate of change is the slope of the frequency, also with times from the start.
    ω_at(t) = last(get_frequency_series(res, 8; dt = t))
    slope = (ω_at(times .+ 1e-3) - ω_at(times .- 1e-3)) ./ 2e-3
    @test last(get_rocof_series(res, 8; dt = [0.0; times]))[2:end] ≈ slope atol = 1e-3
    ts, rate = get_rocof_series(res, 8)
    @test all(isfinite, rate[0.6 .< ts .< 1.4])
    # The other buses keep the frequency of their machines.
    @test all(>(0.9), last(get_frequency_series(res, 9; dt = times)))
end

@testset "The frequency of the angle needs all the steps" begin
    res = read_results(run_following_island(0.5))
    @test last(last(get_frequency_series(res, 8))) ≈ 1.0 atol = 0.01
    sim = run_following_island(0.5)
    PSID.reset!(sim)
    @test execute!(sim, Rodas5P(); saveat = 0.1) == PSID.SIMULATION_FINALIZED
    res = read_results(sim)
    ω = @test_logs (:warn, r"bus 8.*saveat") match_mode = :any last(
        get_frequency_series(res, 8),
    )
    @test isnan(last(ω))
    @test_logs min_level = Logging.Warn get_frequency_series(res, 9)
end

@testset "The role of a device in an island" begin
    sys = build_two_areas(; units = Dict(1 => equation_inverter, 2 => following_inverter))
    role(number) = PSID._get_island_role(get_dynamic_injector(unit_at(sys, number)))
    @test role(1) == PSID.HOLDS_FREQUENCY
    @test role(2) == PSID.FOLLOWS_VOLTAGE
    @test role(3) == PSID.HOLDS_FREQUENCY
    @test PSID._get_island_role(PSY.Source(nothing)) == PSID.HOLDS_FREQUENCY
    @test PSID._get_island_role(StandardLoad(nothing)) == PSID.NEEDS_SOURCE
    @test PSID._get_island_role(PSY.CSVGN1(nothing)) == PSID.NEEDS_SOURCE
    for load in (
        PSY.SingleCageInductionMachine,
        PSY.SimplifiedSingleCageInductionMachine,
        PSY.ActiveConstantPowerLoad,
    )
        @test PSID._get_island_role(load(nothing)) == PSID.NEEDS_SOURCE
    end
    # The simulation knows nothing about a model without a method.
    @test PSID._get_island_role(missing, PSY.Source(nothing)) == PSID.UNKNOWN_ROLE
end

@testset "Motors stop with a dead island and start again, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    for motor in (small_motor, small_motor_3rd)
        sys = build_radial_buses()
        add_modeled_load!(sys, "motor", 12, 0.05, motor)
        add_island_load!(sys, "impedance", 13, 0.3)
        events = [open_ties(sys, SPLIT_TIME, (9, 12)); close_ties(sys, 0.7, (9, 12))]
        sim = run_islands(sys, events; model, solver, tspan = (0.0, 15.0), options...)
        log = event_log(sim)
        @test count(
            "the island of the buses 12, 13 has no connected source, so its voltage goes to zero. Its loads have no power, and they come back if the island connects again. These motors stop, and start from standstill if the island connects again: motor.\n",
            log,
        ) == 1
        @test !occursin("joins two islands", log)
        res = read_results(sim)
        test_dead_buses(res, (12, 13), SPLIT_TIME, 0.7)
        test_no_power(res, "motor", SPLIT_TIME, 0.7)
        ts, ωr = get_state_series(res, ("motor", :ωr))
        @test all(iszero, ωr[SPLIT_TIME .< ts .< 0.7])
        @test all(>=(0.0), ωr)
        @test last(ωr) ≈ first(ωr) atol = 1e-3
        _, P = get_activepower_series(res, "motor")
        @test last(P) ≈ first(P) rtol = 0.01
    end
end

@testset "Units of a dead island stay off, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses()
    add_modeled_load!(sys, "active", 12, 0.5, ActiveLoad)
    # A load torque at standstill would turn this motor backwards.
    constant_torque(load) = PSY.SingleCageInductionMachine(;
        name = get_name(load),
        SMALL_MOTOR...,
        A = 0.5,
    )
    add_modeled_load!(sys, "crane", 13, 0.05, constant_torque)
    add_island_load!(sys, "impedance", 13, 0.3)
    events = [
        open_ties(sys, SPLIT_TIME, (9, 12))
        GeneratorTrip(0.6, get_dynamic_injector(get_component(PowerLoad, sys, "active")))
        close_ties(sys, 0.7, (9, 12))
    ]
    sim = run_islands(sys, events; model, solver, options...)
    log = event_log(sim)
    @test occursin("These units go off and stay off: active, crane.\n", log)
    @test occursin("At t = 0.6 s, the GeneratorTrip of active has no effect", log)
    res = read_results(sim)
    test_dead_buses(res, (12, 13), SPLIT_TIME, 0.7)
    foreach(name -> test_no_power(res, name, SPLIT_TIME), ("active", "crane"))
    @test last(last(get_activepower_series(res, "impedance"))) > 0.2
end

@testset "A CSVGN1 of a dead island stays off, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_radial_buses()
    add_island_load!(sys, "impedance", 13, 0.3)
    bus = PSY.get_bus(sys, 13)
    set_bustype!(bus, ACBusTypes.PV)
    PSY.set_voltage_setpoint!(bus, 0.97)
    source = Source(;
        name = "svc",
        available = true,
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        bus,
        R_th = 0.0,
        X_th = 0.0,
        active_power_limits = (min = -1.0, max = 1.0),
        reactive_power_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, source)
    # It gives from -30 to 30 Mvar.
    compensator = PSY.CSVGN1(;
        name = "svc",
        K = 20.0,
        T1 = 0.0,
        T2 = 1.0,
        T3 = 0.15,
        T4 = 1.0,
        T5 = 0.005,
        Rmin = 0.0,
        Vmax = 1.0,
        Vmin = 0.0,
        CBase = 30.0,
        R_th = 0.0,
        X_th = 0.0,
        base_power = 60.0,
    )
    set_dynamic_injector!(source, compensator)
    events = [open_ties(sys, SPLIT_TIME, (9, 12)); close_ties(sys, 0.7, (9, 12))]
    sim = run_islands(sys, events; model, solver, options...)
    @test occursin("These units go off and stay off: svc.", event_log(sim))
    res = read_results(sim)
    test_dead_buses(res, (12, 13), SPLIT_TIME, 0.7)
    ts, Q = get_reactivepower_series(res, "svc")
    @test all(>(0.05), Q[ts .< SPLIT_TIME])
    @test all(iszero, Q[ts .> SPLIT_TIME])
    @test last(last(get_voltage_magnitude_series(res, 13))) > 0.9
end

@testset "A bus that goes above 1000 per unit stops the run, $model, $options" for (
    model,
    solver,
    options,
) in ISLAND_SETUPS
    sys = build_two_areas(; units = Dict(1 => equation_generator(machine_marconato())))
    # The fluxes of the machine hold its current, which has only this load as a path.
    add_island_load!(sys, "small", 1, 1e-3)
    status = PSID.SIMULATION_FAILED
    events = open_ties(sys, SPLIT_TIME, (1, 5))
    log = event_log(run_islands(sys, events; model, solver, status, options...))
    @test occursin(
        "with a voltage below the limit of 1000.0 per unit, so the simulation stops. The voltage of the bus 1 goes to ",
        log,
    )
end

@testset "A motor beside a grid-following inverter" begin
    sys = build_radial_buses()
    add_generator!(sys, "follower", following_inverter; bus = 12)
    set_active_power_setpoint!(
        get_component(ThermalStandard, sys, "follower"),
        0.5 * u"CU",
    )
    add_modeled_load!(sys, "motor", 12, 0.2, Ind_Motor3rd)
    add_island_load!(sys, "impedance", 13, 0.3)
    log = event_log(run_islands(sys, open_ties(sys, SPLIT_TIME, (9, 12))))
    @test occursin("12, 13 has only sources that follow the voltage: follower.", log)
    @test !occursin("no connected source", log)
end

@testset "The connection of two islands gives a warning, $model" for (model, solver, _) in
                                                                     ISLAND_SETUPS
    sys = build_two_areas()
    close_time = 1.0
    events = [open_ties(sys, SPLIT_TIME, (7, 8)); close_ties(sys, close_time, (7, 8))]
    sim = run_islands(sys, events; model, solver, tol = 1e-9)
    res = read_results(sim)
    islands = [FIRST_AREA, SECOND_AREA]
    @test get_islands(res) == [
        (time = 0.0, islands = [collect(1:11)]),
        (time = SPLIT_TIME, islands = islands),
        (time = close_time, islands = [collect(1:11)]),
    ]
    number = raw"(-?[\d.e-]+)"
    text = match(
        Regex(
            "At t = 1.0 s, a connection between the buses 7 and 8 joins two islands. Before it, the voltages were $number and $number per unit, and the bus 7 was ahead of the bus 8 by $number degrees, and $number Hz in frequency",
        ),
        event_log(sim),
    )
    V_a, V_b, angle_difference, frequency = parse.(Float64, text.captures)
    before(series, bus; t = close_time) = only(last(series(res, bus; dt = [t])))
    @test V_a ≈ before(get_voltage_magnitude_series, 7) atol = 1e-3
    @test V_b ≈ before(get_voltage_magnitude_series, 8) atol = 1e-3
    angles(t) =
        before(get_voltage_angle_series, 7; t) - before(get_voltage_angle_series, 8; t)
    @test abs(rem2pi(angles(close_time) - deg2rad(angle_difference), RoundNearest)) < 2e-3
    slope = rem2pi(angles(close_time) - angles(close_time - 1e-3), RoundNearest) / 1e-3
    @test frequency ≈ slope / 2π atol = 0.02
    # A connection to an island without a source is not one of two live islands.
    dead = [dead_bus_events(sys); close_ties(sys, close_time, (6, 7))]
    log = event_log(run_islands(sys, dead; model, solver))
    @test occursin("the island of the bus 7 has no connected source", log)
    @test !occursin("joins two islands", log)
end

@testset "A connection between equal voltages gives a warning" begin
    sys = build_two_areas()
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    u = copy(sim.x0_init)
    n = PSID.get_bus_count(sim.inputs)
    u[1:n] .= 1.0
    u[(n + 1):(2n)] .= 0.0
    lookup = PSID.get_lookup(sim.inputs)
    before = ones(Int, n)
    foreach(bus -> before[lookup[bus]] = 2, SECOND_AREA)
    integrator = (; p = sim.inputs, u, t = 1.0, tprev = 1.0)
    @test_logs (:warn, r"joins two islands.* by 0\.0 degrees") PSID._warn_connected_islands(
        integrator,
        before,
        false,
    )
end

@testset "An island of loads without a unit at the start" begin
    sys = build_two_areas()
    foreach(l -> set_available!(l, false), branches_between(sys, 6, 7))
    foreach(l -> set_available!(l, false), branches_between(sys, 7, 8))
    @test_throws r"loads and no available unit.*: bus 7\. " event_simulation(
        MassMatrixModel,
        sys,
        PSID.Perturbation[],
    )
    # A motor is no source for the power flow.
    add_modeled_load!(sys, "motor", 7, 0.5, Ind_Motor)
    @test_throws r"loads and no available unit.*: bus 7\. " event_simulation(
        MassMatrixModel,
        sys,
        PSID.Perturbation[],
    )
    # The loads of a bus out of service need no unit, also with a branch in service there.
    set_available!(PSY.get_bus(sys, 7), false)
    set_available!(first(branches_between(sys, 6, 7)), true)
    @test isnothing(PSID._check_sources(sys))
end
