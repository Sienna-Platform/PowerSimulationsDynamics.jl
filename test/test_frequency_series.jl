"""
Test the frequency of the center of inertia and of the buses against the speeds of the machines, the
swing equation, the derivative of the voltage angles and a network solved by hand.
"""

using PowerSystems: @u_str

include(joinpath(TEST_FILES_DIR, "utils", "input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "event_cases.jl"))

const STEP_TIME = 0.5
const BASE_SPEED = 2π * 60

largest_value(x) = maximum(abs, x)

# The series of the rate of change need all the steps of the solver.
function run_frequency_case(
    sys,
    events;
    model = MassMatrixModel,
    solver = Rodas5P(),
    kwargs...,
)
    sim = event_simulation(model, sys, events; kwargs...)
    @test sim.status == PSID.BUILT
    @test execute!(sim, solver; abstol = 1e-10, reltol = 1e-10, maxiters = 10^6) ==
          PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

# Frequency of a bus from the derivative of its voltage angle and the speed of the frame
function angle_frequency(res, bus, ts)
    h = 1e-5
    angle_at(t) = last(get_voltage_angle_series(res, bus; dt = t))
    slope = rem2pi.(angle_at(ts .+ h) .- angle_at(ts .- h), RoundNearest) ./ 2h
    return PSID._system_frequency_series(res, ts, true) .+ slope ./ BASE_SPEED
end

function build_ninebus(machine = machine_simple_anderson())
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests/WSCC 9 bus.raw"))
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    for unit in get_components(Generator, sys)
        device = DynamicGenerator(;
            name = get_name(unit),
            frequency_ref = 60.0,
            synchronous_machine_dynamics = machine,
            shaft = shaft_no_damping(),
            excitation_system_dynamics = avr_type1(),
            turbine_governor_dynamics = tg_none(),
            power_system_stabilizer_dynamics = pss_none(),
            base_power = get_base_power(unit),
        )
        add_component!(sys, device, unit)
    end
    return sys
end

const NINEBUS_UNITS = ("generator-1-1", "generator-2-1", "generator-3-1")
const LOAD_BUS = 5

ninebus_load(sys, bus = LOAD_BUS) =
    only(get_components(x -> PSY.get_number(PSY.get_bus(x)) == bus, StandardLoad, sys))

function line_name(sys, a, b)
    is_line(x) =
        Set(PSY.get_number.((PSY.get_from(PSY.get_arc(x)), PSY.get_to(PSY.get_arc(x))))) ==
        Set((a, b))
    return get_name(only(get_components(is_line, Line, sys)))
end

load_step(sys; factor = 1.2) = LoadChange(
    STEP_TIME,
    ninebus_load(sys),
    :P_ref_impedance,
    factor * get_impedance_active_power(ninebus_load(sys), u"SU"),
)

@testset "One machine: its speed is the frequency of all the buses" begin
    sys = build_event_omib()
    source = only(get_components(Source, sys))
    remove_component!(sys, source)
    unit = get_component(ThermalStandard, sys, EVENT_GENERATOR)
    PSY.set_bustype!(PSY.get_bus(sys, 101), ACBusTypes.PQ)
    PSY.set_bustype!(PSY.get_bus(sys, 102), ACBusTypes.REF)
    load = StandardLoad(;
        name = "load",
        available = true,
        bus = PSY.get_bus(sys, 101),
        base_power = 100.0,
        impedance_active_power = 0.4,
        max_impedance_active_power = 0.4,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    change = LoadChange(STEP_TIME, load, :P_ref_impedance, 0.45)
    trip = BranchTrip(1.0, Line, "second-circuit")
    for frame in (ReferenceBus(), ConstantFrequency()),
        (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

        res = run_frequency_case(
            sys,
            [change, trip];
            model,
            solver,
            frequency_reference = frame,
        )
        ω = last(get_frequency_series(res, EVENT_GENERATOR; unique_timestamps = false))
        @test largest_value(ω .- 1.0) > 1e-3
        series = [
            get_coi_frequency_series(res; unique_timestamps = false),
            get_coi_frequency_series(res, 101; unique_timestamps = false),
            get_frequency_series(res, 101; unique_timestamps = false),
            get_frequency_series(res, 102; unique_timestamps = false),
        ]
        errors = [largest_value(last(x) .- ω) for x in series]
        @test maximum(errors) < 1e-12
    end
end

@testset "The rate of change after a load step is that of the swing equation" begin
    sys = build_ninebus()
    res = run_frequency_case(sys, [load_step(sys)])
    devices = [event_device(sys, name) for name in NINEBUS_UNITS]
    MVA = PSY.get_base_power.(devices)
    inertia = sum(PSY.get_H.(PSY.get_shaft.(devices)) .* MVA) / PSY.get_base_power(sys)
    ts, rate = get_coi_rocof_series(res; unique_timestamps = false)
    before, after = findall(==(STEP_TIME), ts)
    # Without losses in the stators, the power that the units gain comes from their inertia.
    power(k) = sum(
        last(get_activepower_series(res, name; unique_timestamps = false))[k] for
        name in NINEBUS_UNITS
    )
    expected = -(power(after) - power(before)) / (2 * inertia)
    @test rate[after] ≈ expected rtol = 1e-4
    @test abs(rate[before]) < 1e-6
    # The mean of the speeds with the weights by hand
    speeds = [last(get_frequency_series(res, name)) for name in NINEBUS_UNITS]
    @test last(get_coi_frequency_series(res)) ≈ sum(MVA .* speeds) ./ sum(MVA) atol = 1e-12
end

# A voltage that is a sum `D1 * e1 + D2 * e2` of voltages with constant size turns at the mean of
# their speeds with the weights `real(D * e / v)`. The frequency divider has `D`, as if `e = v`.
@testset "The size of the terms that the frequency divider neglects" begin
    sys = build_event_omib()
    unit = event_device(sys)
    line = only(get_components(x -> get_name(x) != "second-circuit", Line, sys))
    source = only(get_components(Source, sys))
    x_source =
        PSY.get_X_th(source, u"CU") * PSY.get_base_power(sys) / PSY.get_base_power(source)
    y_line = 1 / PSY.get_x(line, u"SU")
    trip = BranchTrip(STEP_TIME, Line, "second-circuit")
    res = run_frequency_case(sys, [trip]; tspan = (0.0, 3.0))
    # The start of the simulation sets the voltage of the machine in its copy of the system.
    machine = PSY.get_synchronous_machine_dynamics(event_device(PSID.get_system(res)))
    @test iszero(PSY.get_R_th(source, u"CU")) && iszero(PSY.get_R(machine))
    y_unit = PSY.get_base_power(unit) / PSY.get_base_power(sys) / PSY.get_Xd_p(machine)
    ts = collect(0.51:0.01:2.9)
    D = y_unit / (y_unit + 1 / (x_source + 1 / y_line))
    speed = last(get_frequency_series(res, EVENT_GENERATOR; dt = ts)) .- 1.0
    δ = last(get_state_series(res, (EVENT_GENERATOR, :δ); dt = ts))
    V = last(get_voltage_magnitude_series(res, 102; dt = ts))
    θ = last(get_voltage_angle_series(res, 102; dt = ts))
    weight = D .* PSY.get_eq_p(machine) .* cos.(δ .- θ) ./ V
    ω = last(get_frequency_series(res, 102; dt = ts)) .- 1.0
    ω_angle = angle_frequency(res, 102, ts) .- 1.0
    @test largest_value(ω .- D .* speed) < 1e-10
    @test largest_value(ω_angle .- weight .* speed) < 1e-9
end

# Limit of the difference between the divider and the derivative of the angle. The emf of a machine
# turns in its rotor while the rotor fluxes change, and the divider does not have this speed. The
# rest is the error of the weights times the difference between the speeds.
function difference_limit(res, ts)
    turns = map(NINEBUS_UNITS) do name
        ed(t) = last(get_state_series(res, (name, :ed_pp); dt = t))
        eq(t) = last(get_state_series(res, (name, :eq_pp); dt = t))
        emf_angle(t) = atan.(ed(t), eq(t))
        return largest_value(emf_angle(ts .+ 1e-5) .- emf_angle(ts .- 1e-5)) / 2e-5
    end
    speeds = [last(get_frequency_series(res, name; dt = ts)) for name in NINEBUS_UNITS]
    return maximum(turns) / BASE_SPEED +
           0.1 * largest_value(max.(speeds...) .- min.(speeds...))
end

# Largest errors of the frequency and of its rate at `buses`, against the voltage angle, and the
# largest rate of the angle. The docs page and the docstrings have the `expected` numbers.
function test_errors(res, buses, ts, expected)
    frequency, rate, angle_rate = 0.0, 0.0, 0.0
    for bus in buses
        ω = last(get_frequency_series(res, bus; dt = ts))
        slope =
            (
                angle_frequency(res, bus, ts .+ 5e-4) .-
                angle_frequency(res, bus, ts .- 5e-4)
            ) ./
            1e-3
        frequency = max(frequency, largest_value(ω .- angle_frequency(res, bus, ts)))
        series = last(get_rocof_series(res, bus; dt = ts))
        rate = max(rate, largest_value(series .- slope))
        angle_rate = max(angle_rate, largest_value(slope))
    end
    for (value, number) in zip((frequency, rate, angle_rate), expected)
        @test value ≈ number rtol = 0.05
    end
    return
end

@testset "The frequency of a bus is the derivative of its voltage angle" begin
    for frame in (ReferenceBus(), ConstantFrequency(), CenterOfInertia()),
        n_dynamic in (0, 1)

        sys = build_ninebus()
        trip = BranchTrip(1.0, Line, line_name(sys, 8, 9))
        res = run_frequency_case(
            sys,
            [load_step(sys), trip];
            frequency_reference = frame,
            tspan = (0.0, 4.0),
            dynamic_branches = [line_name(sys, 7, 5)][1:n_dynamic],
        )
        for ts in (collect(0.6:0.01:0.99), collect(1.1:0.01:3.9))
            limit = difference_limit(res, ts)
            for bus in 1:9
                ω = last(get_frequency_series(res, bus; dt = ts))
                difference = largest_value(ω .- angle_frequency(res, bus, ts))
                @test difference < limit
                # The formula has most of the deviation of the frequency
                @test difference < 0.02 * largest_value(ω .- 1.0)
            end
        end
        # From 2 ms to 0.1 s after the trip, and later
        first_errors = ((9.8e-4, 0.057, 0.052), (3.0e-2, 34.0, 34.0))[n_dynamic + 1]
        test_errors(res, 1:9, collect(1.002:0.001:1.099), first_errors)
        test_errors(res, 1:9, collect(1.11:0.01:3.89), (1.4e-4, 1.3e-3, 6.8e-3))
    end
end

@testset "Each island has its own frequency" begin
    sys = build_ninebus()
    times = (STEP_TIME, 1.0)
    trips = [
        BranchTrip(t, Line, line_name(sys, ends...)) for
        (t, ends) in zip(times, ((7, 5), (8, 9)))
    ]
    for frame in (ReferenceBus(), ConstantFrequency(), CenterOfInertia())
        res =
            run_frequency_case(sys, trips; frequency_reference = frame, tspan = (0.0, 1.5))
        ts = collect(1.01:0.01:1.49)
        speeds = [last(get_frequency_series(res, name; dt = ts)) for name in NINEBUS_UNITS]
        for bus in (2, 7, 8)
            @test last(get_frequency_series(res, bus; dt = ts)) ≈ speeds[2] atol = 1e-12
            @test last(get_coi_frequency_series(res, bus; dt = ts)) ≈ speeds[2] atol = 1e-12
        end
        @test largest_value(speeds[2] - speeds[1]) > 1e-3
        MVA = PSY.get_base_power.([event_device(sys, name) for name in NINEBUS_UNITS])
        others = (MVA[1] .* speeds[1] .+ MVA[3] .* speeds[3]) ./ (MVA[1] + MVA[3])
        for bus in (1, 3, 4, 5, 6, 9)
            ω = last(get_frequency_series(res, bus; dt = ts))
            @test all(min.(speeds[1], speeds[3]) .<= ω .<= max.(speeds[1], speeds[3]))
            @test last(get_coi_frequency_series(res, bus; dt = ts)) ≈ others atol = 1e-12
            # The two machines swing far apart, by 60 degrees.
            @test largest_value(ω .- angle_frequency(res, bus, ts)) <
                  difference_limit(res, ts)
        end
        buses = (1, 3, 4, 5, 6, 9)
        test_errors(res, buses, collect(1.002:0.001:1.099), (6.0e-3, 0.36, 0.31))
        test_errors(res, buses, collect(1.11:0.01:1.47), (1.1e-3, 0.012, 0.031))
        @test last(get_coi_frequency_series(res; dt = ts)) ≈
              (MVA[2] .* speeds[2] .+ (MVA[1] + MVA[3]) .* others) ./ sum(MVA) atol = 1e-12
    end
end

@testset "Parallel branches with different phase shifts leave the network one by one" begin
    sys = build_ninebus()
    line = get_component(Line, sys, line_name(sys, 8, 9))
    circuit = PSY.TransformerCircuit(;
        available = true,
        arc = PSY.get_arc(line),
        rating = 2.0,
        tap = 1.0,
        alpha = deg2rad(10.0),
        r = 0.01,
        x = 0.1,
        base_power = 100.0,
        base_voltage_primary = 230.0,
        base_voltage_secondary = 230.0,
        input_basis = u"CU",
    )
    transformer = TwoWindingTransformer(;
        name = "shifter",
        circuit = circuit,
        magnetizing_shunt = 0.0im,
        input_basis = u"CU",
    )
    add_component!(sys, transformer)
    other = deepcopy(sys)
    remove_component!(other, get_component(Line, other, get_name(line)))
    trips = [
        BranchTrip(0.1, Line, get_name(line)),
        BranchTrip(0.2, Line, line_name(sys, 7, 5)),
        BranchTrip(0.3, TwoWindingTransformer, "shifter"),
    ]
    res = run_frequency_case(sys, trips; tspan = (0.0, 0.5))
    networks = last.(PSID._get_networks(res))
    alone = PNM.Ybus(other; include_constant_impedance_loads = false).data
    ends = [PSID._get_bus_index(res, bus) for bus in (8, 9)]
    for (from, to) in (ends, reverse(ends))
        @test networks[2].entries[from, to] ≈ alone[from, to] rtol = 1e-6
    end
    @test sort(PSID._get_island(last(networks).entries, first(ends))) ==
          sort([PSID._get_bus_index(res, bus) for bus in (2, 7, 8)])
    ts = collect(0.31:0.01:0.49)
    speed = last(get_frequency_series(res, NINEBUS_UNITS[2]; dt = ts))
    @test last(get_coi_frequency_series(res, 8; dt = ts)) ≈ speed atol = 1e-12
    @test last(get_frequency_series(res, 8; dt = ts)) ≈ speed atol = 1e-12
end

@testset "A NetworkSwitch gives the same frequency as the change of the branch" begin
    sys = build_ninebus()
    name, dynamic = line_name(sys, 8, 9), line_name(sys, 7, 5)
    other = deepcopy(sys)
    line = get_component(Line, other, name)
    PSY.set_r!(line, 2 * PSY.get_r(line, u"SU") * u"SU")
    PSY.set_x!(line, 2 * PSY.get_x(line, u"SU") * u"SU")
    get_ybus() = PNM.Ybus(other; include_constant_impedance_loads = false)
    complete = NetworkSwitch(STEP_TIME, get_ybus())
    set_available!(get_component(Line, other, dynamic), false)
    static = NetworkSwitch(STEP_TIME, get_ybus().data)
    trip = BranchTrip(1.0, Line, line_name(sys, 6, 4))
    ts = collect(0.55:0.05:1.45)
    runs =
        map((BranchImpedanceChange(STEP_TIME, Line, name, 2.0), complete, static)) do event
            return run_frequency_case(
                sys,
                [event, trip];
                dynamic_branches = [dynamic],
                tspan = (0.0, 1.5),
            )
        end
    for bus in 1:9
        change, switches... =
            [last(get_frequency_series(res, bus; dt = ts)) for res in runs]
        @test maximum(largest_value, Ref(change) .- switches) < 1e-7
    end
end

@testset "A tripped unit leaves the mean without a peak" begin
    sys = build_ninebus()
    trip = GeneratorTrip(STEP_TIME, event_device(sys, "generator-3-1"))
    res = run_frequency_case(sys, [trip])
    names = NINEBUS_UNITS[1:2]
    MVA = PSY.get_base_power.([event_device(sys, name) for name in names])
    ts, ω = get_coi_frequency_series(res)
    after = ts .> STEP_TIME
    speeds = [last(get_frequency_series(res, name)) for name in names]
    @test ω[after] ≈ (sum(MVA .* speeds) ./ sum(MVA))[after] atol = 1e-12
    # Constant turbine torque
    power = sum(last(get_activepower_series(res, name)) for name in names)
    H =
        PSY.get_H(PSY.get_shaft(event_device(sys, names[1]))) * sum(MVA) /
        PSY.get_base_power(sys)
    _, rate = get_coi_rocof_series(res)
    swing = (power[1] .- power) ./ (2 * H)
    @test largest_value((rate .- swing)[after]) < 1e-3 * largest_value(swing)
    @test all(isfinite, last(get_rocof_series(res, 3)))
end

@testset "No value at a low voltage, and no false peak at a fault" begin
    sys = build_ninebus()
    fault = BusFault(STEP_TIME, 0.6, 7; x = 1e-4)
    res = run_frequency_case(sys, [fault]; tspan = (0.0, 1.0))
    ts, V = get_voltage_magnitude_series(res, 7; unique_timestamps = false)
    ω = last(get_frequency_series(res, 7; unique_timestamps = false))
    rate = last(get_rocof_series(res, 7; unique_timestamps = false))
    @test any(V .< 0.3)
    @test isnan.(ω) == (V .< 0.3) == isnan.(rate)
    acceleration = maximum(NINEBUS_UNITS) do name
        ω = last(get_state_series(res, (name, :ω); unique_timestamps = false))
        same = diff(ts) .> 1e-9
        return largest_value(diff(ω)[same] ./ diff(ts)[same])
    end
    finite(x) = filter(isfinite, x)
    for bus in 1:9
        @test largest_value(finite(last(get_rocof_series(res, bus)))) <=
              1.001 * acceleration
    end
end

# The machine of the three-bus case and an inverter
function build_inverter_case(outer_control)
    sys = build_event_threebus()
    unit = get_component(ThermalStandard, sys, EVENT_GENERATOR)
    remove_component!(sys, get_dynamic_injector(unit))
    inverter = DynamicInverter(
        EVENT_GENERATOR,
        60.0,
        converter_low_power(),
        outer_control...,
        inner_control(),
        dc_source_lv(),
        pll(),
        filt(),
    )
    add_component!(sys, inverter, unit)
    return sys
end

@testset "An inverter and the frequency of its bus, $name" for (name, outer) in (
    ("virtual inertia", outer_control()),
    ("droop", outer_control_droop()),
    ("oscillator", outer_voc()),
)
    sys = build_inverter_case(outer)
    res = run_frequency_case(
        sys,
        [event_reference(sys, :P_ref, PSY.get_P_ref(event_device(sys)) + 0.1)];
        tspan = (0.0, 3.0),
    )
    ts = collect(0.7:0.01:2.9)
    # The saved speed of the inverter is the derivative of the angle of its voltage.
    speed = last(get_frequency_series(res, EVENT_GENERATOR; dt = ts))
    θ(t) = last(get_state_series(res, (EVENT_GENERATOR, :θ_oc); dt = t))
    slope = (θ(ts .+ 1e-5) .- θ(ts .- 1e-5)) ./ 2e-5 ./ BASE_SPEED
    ω = last(get_frequency_series(res, 102; dt = ts))
    ω_angle = angle_frequency(res, 102, ts)
    @test largest_value(speed .- 1.0) > 5e-5
    @test largest_value(speed .- 1.0 .- slope) < 1e-9
    # A tenth of the deviation is the error of the weights.
    @test largest_value(ω .- ω_angle) < 0.1 * largest_value(speed .- 1.0)
end

function build_periodic_source_case()
    sys = build_event_threebus()
    source = only(get_components(Source, sys))
    device = PeriodicVariableSource(;
        name = EVENT_GENERATOR * "-source",
        R_th = PSY.get_R_th(source, u"CU"),
        X_th = PSY.get_X_th(source, u"CU"),
        internal_angle_frequencies = [2π],
        internal_angle_coefficients = [(0.01, 0.0)],
    )
    PSY.set_name!(sys, source, get_name(device))
    add_component!(sys, device, source)
    return sys
end

# The states of a tripped unit are zero, and some speeds are then infinite.
@testset "The buses keep a frequency after the trip of the unit with $name" for (
    name,
    build,
    device,
) in (
    ("a machine", build_event_threebus, EVENT_GENERATOR),
    ("virtual inertia", () -> build_inverter_case(outer_control()), EVENT_GENERATOR),
    ("a droop", () -> build_inverter_case(outer_control_droop()), EVENT_GENERATOR),
    ("an oscillator", () -> build_inverter_case(outer_voc()), EVENT_GENERATOR),
    ("a periodic source", build_periodic_source_case, EVENT_GENERATOR * "-source"),
)
    sys = build()
    @test !isnothing(PSID._internal_impedance(event_device(sys, device)))
    trip = GeneratorTrip(STEP_TIME, event_device(sys, device))
    res = run_frequency_case(sys, [trip]; tspan = (0.0, 1.0))
    ts = collect(0.51:0.01:1.0)
    connected = setdiff(
        get_name.(get_components(DynamicInjection, sys)),
        (device,),
    )
    speeds = [last(get_frequency_series(res, unit; dt = ts)) for unit in connected]
    isempty(get_components(x -> get_name(x) != device, Source, sys)) ||
        push!(speeds, ones(length(ts)))
    for bus in (101, 102, 103)
        ω = last(get_frequency_series(res, bus; dt = ts))
        @test all(min.(speeds...) .- 1e-12 .<= ω .<= max.(speeds...) .+ 1e-12)
        @test all(isfinite, last(get_rocof_series(res, bus)))
    end
end

@testset "Only a change of the branches or the units makes a new network" begin
    sys = build_event_threebus()
    changes = [
        event_reference(sys, :P_ref, 0.5; time = 0.1);
        event_reference(sys, :P_ref, 0.6; time = 0.2);
        GeneratorTrip(STEP_TIME, event_device(sys))
    ]
    res = run_frequency_case(sys, changes; tspan = (0.0, 0.6))
    @test first.(PSID._get_networks(res)) == [-Inf, STEP_TIME]
end

@testset "Devices without a speed of their own" begin
    # A source and a grid-following inverter
    sys = build_input_case("psid_test_gfoll_inverter")
    @test isnothing(PSID._internal_impedance(only(get_components(DynamicInverter, sys))))
    res = run_frequency_case(sys, PSID.Perturbation[]; tspan = (0.0, 0.1))
    for bus in (101, 102)
        @test largest_value(last(get_frequency_series(res, bus)) .- 1.0) < 1e-14
    end
    # No device with an inertia
    @test all(isnan, last(get_coi_frequency_series(res)))
    @test all(isnan, last(get_coi_frequency_series(res, 101)))
    @test all(isnan, last(get_coi_rocof_series(res)))
end

struct UnknownMachine <: PSY.SynchronousMachineDynamics end

@testset "Only a model without an internal impedance gives a warning" begin
    followers = (
        SingleCageInductionMachine(nothing),
        SimplifiedSingleCageInductionMachine(nothing),
        ActiveConstantPowerLoad(nothing),
        PSY.DynamicExponentialLoad(nothing),
        CSVGN1(nothing),
        AggregateDistributedGenerationA(nothing),
        only(
            get_components(
                DynamicInverter,
                build_input_case("psid_test_gfoll_inverter"),
            ),
        ),
    )
    for device in followers
        impedance = PSID._internal_impedance(device)
        @test isnothing(@test_logs PSID._check_impedance(impedance, device))
    end
    renewable = ActiveRenewableControllerAB(nothing)
    @test isnothing(PSID._internal_impedance(renewable, nothing, nothing))
    @test ismissing(PSID._internal_impedance(UnknownMachine()))
    # The simulation cannot start this pair: the outer control has no current for the inner one.
    inverter = DynamicInverter(
        "unit-1",
        60.0,
        converter_low_power(),
        outer_control()...,
        current_mode_inner(),
        dc_source_lv(),
        pll(),
        filt(),
    )
    names = "unit-1, a DynamicInverter with VirtualInertia, CurrentModeControl and LCLFilter"
    text = Regex("$names, has no weight.*_internal_impedance")
    impedance = PSID._internal_impedance(inverter)
    result = @test_logs (:warn, text) PSID._check_impedance(impedance, inverter)
    @test isnothing(result)
end

@testset "Internal reactances, inertias and branches" begin
    # Example 3.1 of Kundur, with a subtransient reactance of 0.23 in the axis d
    flux_machine = FullMachine(;
        R = 0.003,
        R_f = 0.0006,
        R_1d = 0.0284,
        R_1q = 0.0062,
        L_d = 1.81,
        L_q = 1.76,
        L_ad = 1.66,
        L_aq = 1.61,
        L_f1d = 1.66,
        L_ff = 1.825,
        L_1d = 1.8313,
        L_1q = 2.3352,
    )
    for (machine, reactance) in (
        (machine_classic(), 0.2995),
        (machine_oneDoneQ(), (0.1813 + 0.25) / 2),
        (machine_simple_anderson(), (0.23 + 0.4) / 2),
        (machine_genrou(), 0.25),
        (flux_machine, (0.23 + 1.76 - 1.61^2 / 2.3352) / 2),
    )
        @test imag(PSID._internal_impedance(machine)) ≈ reactance rtol = 1e-3
    end
    @test sum(last, PSID._inertias(shaft_fivemass())) ≈
          3.01 + 0.3348 + 0.7306 + 0.8154 + 0.0452
    @test only(PSID._inertias(VirtualInertia(; Ta = 2.0, kd = 0.0, k_frequency = 0.0))) ==
          (:ω_oc, 1.0)
    # A tap of 0.9 with a phase shift, for an inductance, a line and a series capacitor
    for z in (0.1im, 0.03 + 0.1im, 0.01 - 0.1im), angle in (0.0, π / 6, -π / 6)
        tap = 0.9 * cis(angle)
        b = PSID._series_susceptance(-1 / (z * conj(tap)), -1 / (z * tap))
        @test b ≈ -imag(1 / z) / 0.9
    end
end

@testset "The rate of change needs all the steps of the solver" begin
    sys = build_event_omib()
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    @test execute!(sim, Rodas5P(); saveat = 0.01) == PSID.SIMULATION_FINALIZED
    res = read_results(sim)
    @test last(get_coi_frequency_series(res)) ≈
          last(get_frequency_series(res, EVENT_GENERATOR))
    @test_throws IS.ConflictingInputsError get_rocof_series(res, 102)
    @test_throws IS.ConflictingInputsError get_coi_rocof_series(res)
end
