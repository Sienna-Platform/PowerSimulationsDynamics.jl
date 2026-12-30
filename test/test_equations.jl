"""
Test the equations of the network and of the devices against each other: the same physics in
two reference frames, with two orders of the devices, or with two machine models.
"""

using OrdinaryDiffEqRosenbrock: Rodas5P

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/network_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))
include(joinpath(TEST_FILES_DIR, "utils/jacobian_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/regfma1_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/regfmb1_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/reec_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/bess_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/system_base.jl"))
include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

@testset "Constant frequency without a source, $model, $name" for model in
                                                                  (
        ResidualModel,
        MassMatrixModel,
    ),
    (name, unit) in (
        ("machine", equation_generator(machine_marconato())),
        ("inverter", equation_inverter),
    )

    x0 = map((ReferenceBus(), ConstantFrequency())) do frequency_reference
        sim = Simulation(
            model,
            set_exact_lines!(build_equation_case(unit)),
            mktempdir(),
            (0.0, 1.0);
            all_lines_dynamic = true,
            frequency_reference = frequency_reference,
        )
        @test sim.status == PSID.BUILT
        sim.x0_init
    end
    @test x0[1] ≈ x0[2] atol = 1e-6
end

nonzero_eigenvalues(sim) =
    filter(λ -> abs(λ) > 1e-3, get_eigenvalues(small_signal_analysis(sim)))

# A transformer adds magnetizing currents and a complex ratio to the lines. Single precision holds
# all its entries in the Ybus exactly: cos(alpha) = 1599 / 1601 and sin(alpha) = 80 / 1601.
function replace_line_with_transformer!(sys)
    line = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    remove_component!(sys, line)
    r, x = reim(1 / complex(1601 * 225 / 2^18, -1601 * 225 / 2^16))
    circuit = PSY.TransformerCircuit(;
        available = true,
        arc = PSY.get_arc(line),
        rating = 2.0,
        tap = 0.9375,
        alpha = 2 * atan(1 / 40),
        r = r,
        x = x,
        base_power = 100.0,
        base_voltage_primary = 138.0,
        base_voltage_secondary = 138.0,
        input_basis = u"CU",
    )
    transformer = TwoWindingTransformer(;
        name = "transformer",
        circuit = circuit,
        magnetizing_shunt = 0.0078125 - 0.03125im,
        shunt_location = PSY.TwoWindingTransformerShuntLocation.SPLIT,
        input_basis = u"CU",
    )
    add_component!(sys, transformer)
    return
end

@testset "Three reference frames for the same network, $model, $name" for (model, solver) in
                                                                          (
        (ResidualModel, IDA()),
        (MassMatrixModel, Rodas5P()),
    ),
    (name, unit) in (
        ("machine", equation_generator(machine_marconato())),
        ("inverter", equation_inverter),
    )

    sys = set_exact_lines!(build_equation_case(unit))
    replace_line_with_transformer!(sys)
    machine = get_component(DynamicGenerator, sys, "generator-101-1")
    frames = (ReferenceBus(), ConstantFrequency(), CenterOfInertia())
    sims = map(frames) do frequency_reference
        Simulation(
            model,
            sys,
            mktempdir(),
            (0.0, 5.0),
            ControlReferenceChange(0.1, machine, :P_ref, 1.4);
            all_branches_dynamic = true,
            frequency_reference = frequency_reference,
        )
    end

    # The frames differ only in eigenvalues at zero
    λ_turning, λ_others... = nonzero_eigenvalues.(sims)
    for λ in λ_others
        @test length(λ_turning) == length(λ)
        @test maximum(abs, λ_turning - λ) < 1e-4
    end

    runs = map(sims) do sim
        x0 = copy(sim.x0_init)
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        @test sim.x0_init == x0
        read_results(sim)
    end
    speed(run) = get_state_series(run, ("generator-101-1", :ω))
    @test maximum(abs, speed(runs[2])[2] .- 1.0) > 0.01
    @test frame_difference(runs, speed) < 1e-6
    for bus in 101:103
        @test frame_difference(runs, run -> get_voltage_magnitude_series(run, bus)) < 1e-6
    end
    for unit in ("generator-101-1", "generator-102-1")
        @test frame_difference(runs, run -> get_activepower_series(run, unit)) < 1e-6
        @test frame_difference(runs, run -> get_reactivepower_series(run, unit)) < 1e-6
    end
end

equation_csvgn1(source) = CSVGN1(;
    name = get_name(source),
    K = 20.0,
    T1 = 0.0,
    T2 = 1.0,
    T3 = 0.154833,
    T4 = 1.0,
    T5 = 0.005167,
    Rmin = 0.0,
    Vmax = 1.0,
    Vmin = 0.0,
    CBase = 50.0,
    base_power = 100.0,
    R_th = 0.01,
    X_th = 0.1,
)

# Adds a second unit, called `name`, to the bus of generator-102-1
function add_source!(sys, name; R_th = 0.01, bus = 102)
    source = Source(;
        name = name,
        available = true,
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        bus = only(get_components(x -> get_number(x) == bus, ACBus, sys)),
        R_th = R_th,
        X_th = 0.1,
        active_power_limits = (min = -10.0, max = 10.0),
        reactive_power_limits = (min = -10.0, max = 10.0),
        input_basis = u"CU",
    )
    add_component!(sys, source)
    return source
end

function add_svc!(sys, name)
    source = add_source!(sys, name)
    PSY.set_dynamic_injector!(source, equation_csvgn1(source))
    return
end

const SHARED_BUS_UNITS = (
    ("DERA without frequency control", (sys, name) -> add_dera!(sys, name; freq_flag = 0)),
    ("DERA with frequency control", (sys, name) -> add_dera!(sys, name; freq_flag = 1)),
    ("CSVGN1", add_svc!),
)

# Current of a device in system base, on top of the current `I` of the other devices
function add_device_current(wrapper, states, V::ComplexF64, I::ComplexF64)
    I_r, I_i = [real(I)], [imag(I)]
    PSID.device!(
        states,
        similar(states),
        real(V),
        imag(V),
        I_r,
        I_i,
        [1.0],
        zeros(40),
        wrapper,
        nothing,
        0.0,
    )
    return complex(I_r[1], I_i[1])
end

# The lagged angle of a DERA turns with the voltage.
turn_angle_state(wrapper, states, angle) =
    states .+ angle .* (PSY.get_states(wrapper) .== :θ_lag)

@testset "Two devices at one bus, $name" for (name, add_unit!) in SHARED_BUS_UNITS
    voltages = map(("a-unit", "z-unit")) do unit
        sys = build_equation_case()
        add_unit!(sys, unit)
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
        @test sim.status == PSID.BUILT
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        V = get_voltage_magnitude_series(read_results(sim), 102)[2]
        @test maximum(abs, V .- 1.0142) < 1e-6

        # The state away from the equilibrium gives a current to each device
        wrapper = PSID.get_dynamic_wrapper(sim.inputs, unit)
        states = 1.1 * sim.x0_init[PSID.get_ix_range(wrapper)]
        I = add_device_current(wrapper, states, 1.0 + 0.0im, 0.0im)
        @test abs(I) > 0.01
        @test add_device_current(wrapper, states, 1.0 + 0.0im, 0.7 - 0.2im) ≈
              I + 0.7 - 0.2im
        for angle in (2π / 3, -2π / 3)
            turned = turn_angle_state(wrapper, states, angle)
            a = cis(angle)
            @test add_device_current(wrapper, turned, a, 0.0im) ≈ a * I
        end
        sim.x0_init[1:6]
    end
    @test voltages[1] ≈ voltages[2] atol = 1e-6
end

@testset "Rotation of all angles by 120 degrees, $name" for (name, add_unit!) in
                                                            SHARED_BUS_UNITS
    sys = build_equation_case()
    add_unit!(sys, "a-unit")
    machine = get_component(DynamicGenerator, sys, "generator-101-1")
    runs = map((0.0, 2π / 3, -2π / 3)) do angle
        power_flow = PSID._make_power_flow_data(sys)
        PowerFlows.solve_power_flow!(power_flow)
        PowerFlows.get_bus_angles(power_flow) .+= angle
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 1.0),
            ControlReferenceChange(0.1, machine, :P_ref, 1.2);
            power_flow = power_flow,
        )
        @test sim.status == PSID.BUILT
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        read_results(sim)
    end
    for rotated in runs[2:3], bus in 101:103
        @test frame_difference(
            (runs[1], rotated),
            run -> get_voltage_magnitude_series(run, bus),
        ) < 1e-6
    end
    for rotated in runs[2:3], unit in ("generator-102-1", "a-unit"),
        series in
        (get_activepower_series, get_reactivepower_series)

        @test frame_difference((runs[1], rotated), run -> series(run, unit)) < 1e-6
    end
end

# Data without saturation, for which the rotor angle has a closed form
machine_salient_pole() = SalientPoleExponential(;
    R = 0.0,
    Td0_p = 7.4,
    Td0_pp = 0.03,
    Tq0_pp = 0.033,
    Xd = 1.8,
    Xq = 1.7,
    Xd_p = 0.3,
    Xd_pp = 0.2,
    Xl = 0.15,
    Se = (0.0, 0.0),
)

@testset "Rotor beyond 90 degrees, $(nameof(typeof(machine)))" for machine in (
    machine_genrou(),
    machine_salient_pole(),
)
    sys = build_equation_case(equation_generator(machine))
    generator = get_component(ThermalStandard, sys, "generator-102-1")
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
    op = PSID.get_operating_point(inputs)
    wrapper = PSID.get_dynamic_wrapper(inputs, "generator-102-1")
    # Underexcited, so the q axis leads the subtransient flux by more than 90 degrees
    P, Q = 0.5, -0.8
    op.voltages[102] = (1.0, 0.0)
    op.powers[(ThermalStandard, "generator-102-1")] = (P, Q)
    states = PSID.initialize_dynamic_device!(wrapper, generator, op, zeros(40))
    E = 1.0 + im * PSY.get_Xq(machine) * complex(P, -Q)
    δ = states[PSID.get_local_state_ix(wrapper, SingleMass)[1]]
    @test δ ≈ angle(E) atol = 1e-6
end

# In steady state every machine has the field voltage behind the synchronous reactances
function steady_field_voltage(machine)
    sim = Simulation(
        MassMatrixModel,
        build_equation_case(equation_generator(machine)),
        mktempdir(),
        (0.0, 1.0),
    )
    @test sim.status == PSID.BUILT
    index = PSID.get_global_index(PSID.get_dynamic_wrapper(sim.inputs, "generator-102-1"))
    return sim.x0_init[index[:Vf]]
end

@testset "Field voltage of the subtransient machines" begin
    af = machine_anderson()
    reactances = (af.R, af.Xd, af.Xq, af.Xd_p, af.Xq_p, af.Xd_pp, af.Xq_pp)
    time_constants = (af.Td0_p, af.Tq0_p, af.Td0_pp, af.Tq0_pp)
    Vf = steady_field_voltage(MarconatoMachine(reactances..., time_constants..., 0.0))
    for machine in (
        af,
        SimpleAFMachine(reactances..., time_constants...),
        SimpleMarconatoMachine(reactances..., time_constants..., 0.0),
        MarconatoMachine(reactances..., time_constants..., 0.02),
        SauerPaiMachine(reactances..., 0.05, time_constants...),
        OneDOneQMachine(reactances[1:5]..., time_constants[1:2]...),
    )
        @test steady_field_voltage(machine) ≈ Vf atol = 1e-6
    end
end

# A machine at 102 and an infinite source at 101
function build_source_case(; periodic = false)
    sys = build_equation_case()
    generator = get_component(ThermalStandard, sys, "generator-101-1")
    remove_component!(sys, get_dynamic_injector(generator))
    remove_component!(sys, generator)
    source = add_source!(sys, "source"; R_th = 0.0, bus = 101)
    if periodic
        add_component!(sys, periodic_source(source), source)
    end
    return sys
end

periodic_source(source) = PeriodicVariableSource(;
    name = get_name(source),
    R_th = PSY.get_R_th(source, u"CU"),
    X_th = PSY.get_X_th(source, u"CU"),
    internal_voltage_bias = 1.0,
    internal_voltage_frequencies = [0.0],
    internal_voltage_coefficients = [(0.0, 0.0)],
    internal_angle_bias = 0.0,
    internal_angle_frequencies = [2π],
    internal_angle_coefficients = [(0.01, 0.0)],
)

function set_reference_bus!(sys, number)
    for bus in get_components(ACBus, sys)
        get_number(bus) == 103 && continue
        type = get_number(bus) == number ? ACBusTypes.REF : ACBusTypes.PV
        PSY.set_bustype!(bus, type)
    end
    return
end

@testset "An infinite source sets the frame, periodic $periodic, dynamic lines $dynamic, $model" for periodic in
                                                                                                     (
        false,
        true,
    ),
    dynamic in (false, true),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = build_source_case(; periodic = periodic)
    # The same operating point for every reference bus
    power_flow = PSID._make_power_flow_data(sys)
    PowerFlows.solve_power_flow!(power_flow)
    machine = get_component(DynamicGenerator, sys, "generator-102-1")
    cases = ((101, ConstantFrequency()), (101, ReferenceBus()), (102, ReferenceBus()))
    runs = map(cases) do (reference, frequency_reference)
        set_reference_bus!(sys, reference)
        sim = Simulation(
            model,
            sys,
            mktempdir(),
            (0.0, 10.0),
            ControlReferenceChange(0.1, machine, :P_ref, 0.9);
            power_flow = power_flow,
            all_lines_dynamic = dynamic,
            frequency_reference = frequency_reference,
        )
        @test sim.status == PSID.BUILT
        @test execute!(sim, solver; abstol = 1e-7, reltol = 1e-7, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        read_results(sim)
    end
    speed(run) = get_state_series(run, ("generator-102-1", :ω))
    for run in runs[2:3]
        pair = (runs[1], run)
        @test abs(speed(run)[2][end] - 1.0) < 1e-3
        @test frame_difference(pair, speed) < 1e-6
        for bus in 101:103
            @test frame_difference(pair, r -> get_voltage_magnitude_series(r, bus)) < 1e-6
        end
        for series in (get_activepower_series, get_reactivepower_series)
            @test frame_difference(pair, r -> series(r, "generator-102-1")) < 1e-6
        end
    end
end

@testset "A reference bus without a frequency state gives a clear error" begin
    sys = build_equation_case()
    generator = get_component(ThermalStandard, sys, "generator-101-1")
    remove_component!(sys, get_dynamic_injector(generator))
    add_component!(sys, dera(generator, 0), generator)
    @test_throws "generator-101-1 has none" PSID.SimulationInputs(
        MassMatrixModel,
        sys,
        ReferenceBus(),
    )
end

function add_periodic_source!(sys, name)
    source = add_source!(sys, name)
    add_component!(sys, periodic_source(source), source)
    return
end

function add_dynamic_load!(sys, name, model)
    load = PowerLoad(;
        name = name,
        available = true,
        bus = only(get_components(x -> get_number(x) == 102, ACBus, sys)),
        active_power = 0.2,
        reactive_power = 0.05,
        base_power = 100.0,
        max_active_power = 1.0,
        max_reactive_power = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    add_component!(sys, model(load), load)
    return
end

exponential_dynamic_load(load) = PSY.DynamicExponentialLoad(;
    name = get_name(load),
    a = 0.5,
    b = 1.0,
    alpha = 1.5,
    beta = 2.5,
    T_p = 0.2,
    T_q = 0.1,
    base_power = 50.0,
)

no_change!(sys, name) = nothing

# Dynamic type, case, function that adds the device `name`, and name
const TRIP_CASES = (
    (
        DynamicGenerator,
        equation_generator(machine_marconato()),
        no_change!,
        "generator-102-1",
    ),
    (DynamicInverter, equation_inverter, no_change!, "generator-102-1"),
    (
        AggregateDistributedGenerationA,
        equation_inverter,
        (sys, name) -> add_dera!(sys, name; freq_flag = 0),
        "unit",
    ),
    (
        AggregateDistributedGenerationA,
        equation_inverter,
        (sys, name) -> add_dera!(sys, name; freq_flag = 1),
        "unit",
    ),
    (
        SingleCageInductionMachine,
        equation_inverter,
        (sys, name) -> add_dynamic_load!(sys, name, Ind_Motor),
        "unit",
    ),
    (
        SimplifiedSingleCageInductionMachine,
        equation_inverter,
        (sys, name) -> add_dynamic_load!(sys, name, Ind_Motor3rd),
        "unit",
    ),
    (PeriodicVariableSource, equation_inverter, add_periodic_source!, "unit"),
    (
        ActiveConstantPowerLoad,
        equation_inverter,
        (sys, name) -> add_dynamic_load!(sys, name, ActiveLoad),
        "unit",
    ),
    (
        PSY.DynamicExponentialLoad,
        equation_inverter,
        (sys, name) -> add_dynamic_load!(sys, name, exponential_dynamic_load),
        "unit",
    ),
    (CSVGN1, equation_inverter, add_svc!, "unit"),
    (DynamicInverter, gfm_for, no_change!, "generator-102-1"),
    (DynamicInverter, b1_for, no_change!, "generator-102-1"),
)

# KLU needs the same stored entries in the Jacobian for all states, also after the trip
const TRIP_SOLVERS = (
    (ResidualModel, IDA()),
    (ResidualModel, IDA(; linear_solver = :KLU)),
    (MassMatrixModel, Rodas5P()),
)

@testset "The trip cases have all the dynamic devices that the package accepts" begin
    accepted = map(package_methods(PSID.is_valid)) do method
        Base.unwrap_unionall(Base.unwrap_unionall(method.sig).parameters[2]).name.wrapper
    end
    @test Set(accepted) == Set(first.(TRIP_CASES))
end

@testset "A tripped $(nameof(first(case))) has no current, case $ix, $(nameof(typeof(solver)))" for (
        ix,
        case,
    ) in
                                                                                                    enumerate(
        TRIP_CASES,
    ),
    (model, solver) in TRIP_SOLVERS

    T, unit, add_unit!, name = case
    sys = build_equation_case(unit)
    add_unit!(sys, name)
    device = get_dynamic_injector(get_component(StaticInjection, sys, name))
    @test device isa T
    sim = Simulation(model, sys, mktempdir(), (0.0, 0.5), GeneratorTrip(0.1, device))
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, name)
    current(x) = maximum(abs, PSID._evaluate_device(wrapper, sim.inputs, x).current)
    # A CSVGN1 has no current at its equilibrium
    @test current(1.1 * sim.x0_init) > 1e-3
    @test execute!(sim, solver; abstol = 1e-7, reltol = 1e-7) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    @test current(last(results.solution.u)) == 0.0
    @test all(iszero, last(results.solution.u)[PSID.get_ix_range(wrapper)])
    for series in (get_activepower_series, get_reactivepower_series),
        options in ((;), (; unique_timestamps = false), (; dt = 0.01))

        t, power = series(results, name; options...)
        @test all(iszero, power[t .> 0.1])
        T === CSVGN1 || @test any(!iszero, power[t .< 0.1])
    end
    t, power = get_activepower_series(results, name; unique_timestamps = false)
    @test iszero(power[findlast(==(0.1), t)])
end

@testset "The currents at a bus from the results add up to zero, $name" for (name, add!) in
                                                                            (
    ("active load", (sys, name) -> add_dynamic_load!(sys, name, ActiveLoad)),
    (
        "exponential load",
        (sys, name) -> add_dynamic_load!(sys, name, exponential_dynamic_load),
    ),
    ("static compensator", add_svc!),
)
    sys = build_equation_case()
    add!(sys, "unit")
    bus = PSY.get_bus(sys, 102)
    shunt(name; options...) = FixedAdmittance(; name, bus, Y = 0.02 + 0.1im, options...)
    add_component!(sys, shunt("shunt"; available = true))
    add_component!(sys, shunt("no-shunt"; available = false))
    add_component!(
        sys,
        PSY.SwitchedAdmittance(;
            name = "no-steps",
            available = false,
            bus = bus,
            number_engaged = [2],
            number_of_steps = [2],
            Y_increase = [0.1im],
        ),
    )
    trip = BranchTrip(0.1, Line, "BUS 1-BUS 3-i_1")
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 0.5), trip)
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    series(getter, args...) = last(getter(results, args...; dt = 0.01))
    power(args...) =
        complex.(
            series(get_activepower_series, args...),
            series(get_reactivepower_series, args...),
        )
    V = series(get_voltage_magnitude_series, 102)
    into_lines = mapreduce(+, get_components(Line, sys)) do line
        arc = PSY.get_arc(line)
        side = findfirst(==(bus), (from = PSY.get_from(arc), to = PSY.get_to(arc)))
        isnothing(side) && return zeros(ComplexF64, 51)
        # The flow does not include the charging of the line.
        charging = -im * get_b(line, u"SU")[side] .* V .^ 2
        return charging +
               complex.(
            series(get_activepower_branch_flow, get_name(line), side),
            series(get_reactivepower_branch_flow, get_name(line), side),
        )
    end
    @test maximum(abs, power("unit")) > 1e-3
    @test maximum(abs, power("shunt")) > 0.09
    into_bus = power("generator-102-1") + power("unit") - power("shunt")
    @test maximum(abs, into_bus - into_lines) < 1e-6
    for name in ("no-shunt", "no-steps")
        @test all(iszero, power(name))
        @test all(iszero, series(get_real_current_series, name))
    end
end

@testset "The outputs of a tripped machine are zero" begin
    sys = build_equation_case()
    machine = get_component(DynamicGenerator, sys, "generator-102-1")
    sim =
        Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 0.5),
            GeneratorTrip(0.1, machine),
        )
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    for series in (get_mechanical_torque_series, get_field_voltage_series)
        t, output = series(results, "generator-102-1")
        @test all(>(0.1), output[t .< 0.1])
        @test all(iszero, output[t .> 0.1])
    end
end

@testset "Without initialization the set points come from the components" begin
    sys = build_equation_case()
    build(; options...) =
        Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0); options...)
    function largest_derivative(sim)
        x = sim.x0_init
        dx = similar(x)
        PSID.MassMatrixModel(sim.inputs, x, PSID.SimCache)(dx, x, nothing, 0.0)
        return maximum(abs, dx)
    end
    x0 = build().x0_init
    options = (initialize_simulation = false, initial_conditions = x0)
    # `Simulation` works on a copy, so the components keep their values
    @test largest_derivative(build(; options...)) > 1e-3
    # `Simulation!` writes the set points of the equilibrium in the components
    @test Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 1.0)).x0_init ≈ x0
    sim = build(; options...)
    @test sim.x0_init == x0
    @test largest_derivative(sim) < 1e-9
    machine = get_component(DynamicGenerator, sys, "generator-101-1")
    PSY.set_V_ref!(PSY.get_excitation_system_dynamics(machine), 1.07)
    wrapper = PSID.get_dynamic_wrapper(build(; options...).inputs, "generator-101-1")
    @test PSID.get_V_ref(wrapper) == 1.07
end

@testset "A CSVGN1 of a Source has the same voltage reference without initialization" begin
    sys = build_equation_case()
    add_svc!(sys, "svc")
    build(; options...) =
        Simulation(ResidualModel, sys, mktempdir(), (0.0, 1.0); options...)
    sim = build()
    x0 = sim.x0_init
    restarted = build(; initialize_simulation = false, initial_conditions = x0)
    @test restarted.status == PSID.BUILT
    get_reference(sim) = PSID.get_V_ref(PSID.get_dynamic_wrapper(sim.inputs, "svc"))
    @test get_reference(restarted) ≈ get_reference(sim)
end

function allocated_by_branch(states, ode, V::Vector{Float64}, I::Vector{Float64}, branch)
    current(ix) = view(I, ix)
    return @allocated PSID.mdl_branch_ode!(
        states,
        ode,
        V[1],
        V[2],
        V[3],
        V[4],
        current(1),
        current(2),
        current(3),
        current(4),
        1.01,
        branch,
    )
end

@testset "The model of a branch with magnetizing currents does not allocate" begin
    sys = build_equation_case()
    replace_line_with_transformer!(sys)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0);
        all_branches_dynamic = true,
    )
    branch =
        only(
            filter(
                b -> get_name(b) == "transformer",
                PSID.get_dynamic_branches(sim.inputs),
            ),
        )
    @test PSY.get_n_states(branch) == 6
    # The same views as in the model of the system
    states = view(sim.x0_init, PSID.get_ix_range(branch))
    ode = view(zeros(20), PSID.get_ode_ouput_range(branch))
    allocated_by_branch(states, ode, ones(4), zeros(4), branch)
    @test allocated_by_branch(states, ode, ones(4), zeros(4), branch) == 0
end

function equation_stabilizer(T, codes...)
    pss = T(nothing)
    setters = if T == IEEEST
        (PSY.set_input_code!,)
    else
        (PSY.set_input_code_1!, PSY.set_input_code_2!)
    end
    foreach((set!, code) -> set!(pss, code), setters, codes)
    PSY.set_T_freq!(pss, 0.02)
    return equation_generator(machine_marconato(); pss = pss)
end

function build_equation_dera_case(freq_flag)
    sys = build_equation_case()
    add_dera!(sys, "unit"; freq_flag = freq_flag)
    return sys
end

# After the trip of the lines of a bus, no voltage gives the constant power of the loads there.
@testset "The log names the bus where the network has no solution, $name" for (
    name,
    model,
    solver,
    options,
) in (
    ("Rodas5P", MassMatrixModel, Rodas5P(), (;)),
    ("sparse Rodas5P", MassMatrixModel, Rodas5P(), (; sparse_jacobian = true)),
    ("IDA", ResidualModel, IDA(), (;)),
    ("KLU", ResidualModel, IDA(; linear_solver = :KLU), (;)),
)
    message = "The network equations have no solution near"
    quiet = (; console_level = Logging.Error + 1, abstol = 1e-8, reltol = 1e-8)
    sys = build_event_threebus(; loads = transform_load_to_constant_power)
    open_bus(names...) = [BranchTrip(0.1, Line, "BUS $name-i_1") for name in names]
    fails(events; kwargs...) = begin
        sim = event_simulation(model, sys, events; tspan = (0.0, 0.5), options...)
        @test execute!(sim, solver; quiet..., maxiters = 3000, kwargs...) ==
              PSID.SIMULATION_FAILED
        log = event_log(sim)
        @test occursin("failed with return code $(event_solution(sim).retcode)", log)
        return log
    end
    # Without the lines of bus 101, the two machines hold the loads at 102 and 103.
    for (events, time, buses) in (
        (open_bus("1-BUS 3", "2-BUS 3"), "0.115", (103,)),
        (open_bus("1-BUS 2", "2-BUS 3"), "0.100", (102,)),
        (open_bus("1-BUS 2", "1-BUS 3"), "0.100", (102, 103)),
    )
        log = fails(events)
        @test occursin("$message $time", log)
        @test any(bus -> occursin("The bus $bus has the largest part", log), buses)
    end

    # With few saved states, the only one past the point can be too far away to show the bus.
    log = fails(open_bus("1-BUS 2", "1-BUS 3"); saveat = 0.01)
    @test occursin(message, log)
    @test !occursin("The bus 101", log)

    # The options of a run can leave no state for the check.
    options_to_save = (
        (; saveat = [0.4], save_start = false),
        (; save_start = false, save_end = false, save_everystep = false),
    )
    for kwargs in options_to_save,
        events in (open_bus("1-BUS 3", "2-BUS 3"), PSID.Perturbation[])
        # Without an event, the limit of the steps ends the run.
        maxiters = isempty(events) ? 2 : 3000
        @test !occursin("Execution failed", fails(events; kwargs..., maxiters))
    end

    # A run that stops for another reason, before, during and after a fault
    sys = build_event_threebus()
    for maxiters in (5, 100, 400)
        log = fails([BusFault(0.1, 0.2, 102; r = 1e-3)]; maxiters)
        @test occursin("MaxIters", log)
        @test !occursin(message, log)
    end
end

# Active power of DER_A with Freq_flag = 1, from Figure 2 of its public specification (WECC, June
# 2019). States: measured voltage and power order, integrator, ramp, power order, Ip
function dera_diagram!(du, x, (d, P_ref, ω, V), t)
    Vm, Pm, integral, ramp, P_ord, Ip = x
    ω_error = 1.0 - ω(t)
    ω_error = sign(ω_error) * max(abs(ω_error) - d.fdbd_pnts[2], 0.0)
    droop = min(d.D_dn * ω_error, 0.0) + max(d.D_up * ω_error, 0.0)
    e = P_ref(t) - Pm + droop
    y = d.Kpg * e + integral
    is_held = (y >= d.P_lim.max && e > 0.0) || (y <= d.P_lim.min && e < 0.0)
    y = clamp(y, d.P_lim.min, d.P_lim.max)
    du[1] = (V(t) - Vm) / d.T_rv
    # A time constant of zero is 0.1 ms here, because the integration is explicit.
    du[2] = (P_ord - Pm) / max(d.Tp, 1e-4)
    du[3] = is_held ? 0.0 : d.Kig * e
    du[4] = clamp((y - ramp) / 1e-4, d.dP_lim.min, d.dP_lim.max)
    du[5] = (ramp - P_ord) / max(d.Tpord, 1e-4)
    du[6] = (P_ord / Vm - Ip) / d.Tg
    return
end

@testset "The frequency control of DERA, $name, $(nameof(typeof(solver)))" for (
        name,
        load_step,
        P_step,
        data,
    ) in (
        ("high frequency", 1.7, 0.0, (;)),
        ("high frequency, no lags", 1.7, 0.0, (; Tp = 0.0, Tpord = 0.0)),
        ("low frequency", 2.0, 0.0, (; D_up = 20.0)),
        ("P_ref to the upper limit", 1.8, 0.3, (; P_lim = (min = 0.0, max = 0.4))),
        ("P_ref to the lower limit", 1.8, -0.15, (; P_lim = (min = 0.1, max = 1.1))),
    ),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = build_equation_case()
    add_dera!(sys, "unit"; freq_flag = 1)
    unit = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
    for (field, value) in pairs(data)
        getproperty(PSY, Symbol(:set_, field, :!))(unit, value)
    end
    load = only(get_components(StandardLoad, sys))
    P0 = 0.2
    events = [
        LoadChange(0.1, load, :P_ref_impedance, load_step),
        ControlReferenceChange(0.1, unit, :P_ref, P0 + P_step),
    ]
    sim = Simulation(model, sys, mktempdir(), (0.0, 4.0), events)
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    results, times = read_results(sim), 0.0:0.01:4.0
    solution = get_solution(results)
    index = PSID.make_global_state_map(sim.inputs)
    ω(t) = filter_output(solution, sim.inputs, "unit", unit.Trf, t)
    V(t) = hypot(solution(t; idxs = 2), solution(t; idxs = 5))
    P_ref(t) = t < 0.1 ? P0 : P0 + P_step
    names = [:Vmeas, :Pmeas, :Power_PI, :dPord, :Pord, :Ip]
    ix = [index["unit"][state] for state in names]
    x0 = [V(0.0), P0, P0, P0, P0, P0 / V(0.0)]
    @test sim.x0_init[ix] ≈ x0 atol = 1e-6
    no_limits!(x, p, t) = nothing
    p = (unit, P_ref, ω, V)
    x = hard_limit_response(dera_diagram!, no_limits!, x0, p, times; steps = 200)
    saved = reduce(hcat, [solution(t; idxs = ix, continuity = :left) for t in times])
    @test maximum(abs, x[4:6, :] - saved[4:6, :]) < 2e-3
    _, P = get_activepower_series(results, "unit"; dt = collect(times))
    @test maximum(abs, P - x[6, :] .* V.(times)) < 2e-3
    @test abs(P[end] - P0) > 0.05
end

# System, and the name of the device that measures the frequency of its bus, if any
const MEASURED_FREQUENCY_CASES = (
    ("DERA", build_equation_dera_case(1), "unit"),
    ("DERA without frequency control", build_equation_dera_case(0), nothing),
    (
        "renewable",
        build_equation_case(equation_renewable(outer_control_droop_TypeAB())),
        "generator-102-1",
    ),
    (
        "renewable without droop",
        build_equation_case(equation_renewable(outer_control_TypeAB_FreqFlag())),
        nothing,
    ),
    (
        "renewable without frequency control",
        build_equation_case(equation_renewable(outer_control_TypeAB())),
        nothing,
    ),
    ("IEEEST", build_equation_case(equation_stabilizer(IEEEST, 2)), "generator-102-1"),
    ("IEEEST with speed", build_equation_case(equation_stabilizer(IEEEST, 1)), nothing),
    ("PSS2A", build_equation_case(equation_stabilizer(PSS2A, 2, 3)), "generator-102-1"),
    ("PSS2B", build_equation_case(equation_stabilizer(PSS2B, 1, 2)), "generator-102-1"),
    ("PSS2C", build_equation_case(equation_stabilizer(PSS2C, 2, 3)), "generator-102-1"),
    ("PSS2C with speed", build_equation_case(equation_stabilizer(PSS2C, 1, 3)), nothing),
)

@testset "The devices that measure a frequency, $name" for (name, sys, unit) in
                                                           MEASURED_FREQUENCY_CASES
    injectors(frame) =
        PSID.SimulationInputs(MassMatrixModel, sys, frame).dynamic_injectors
    for frame in (ConstantFrequency(), ReferenceBus())
        logs, wrappers = Test.collect_test_logs(() -> injectors(frame))
        measuring = filter(w -> :θ_freq in PSY.get_states(w), wrappers)
        @test get_name.(measuring) == (isnothing(unit) ? [] : [unit])
        @test !any(log -> occursin("constant frequency", log.message), logs)
    end
end

# In this step a limiter becomes active that is not active at the start
@testset "A renewable plant with the sparse solver" begin
    sys = build_equation_case(equation_renewable(outer_control_TypeAB()))
    machine = get_component(DynamicGenerator, sys, "generator-101-1")
    random_state = copy(PSID.Random.default_rng())
    runs = map((IDA(), IDA(; linear_solver = :KLU))) do solver
        step = ControlReferenceChange(0.1, machine, :P_ref, 0.5)
        sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 2.0), step)
        @test execute!(sim, solver; abstol = 1e-7, reltol = 1e-7, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        read_results(sim)
    end
    @test copy(PSID.Random.default_rng()) == random_state
    @test frame_difference(runs, r -> get_voltage_magnitude_series(r, 102)) < 1e-5
    @test frame_difference(runs, r -> get_activepower_series(r, "generator-102-1")) < 1e-5
end

frame_generator(; machine = machine_marconato(), kwargs...) =
    build_equation_case(equation_generator(machine; kwargs...))

# The machine with these controls sets the frame. The other one leaves it 0.7 per unit of power.
function frame_reference(; kwargs...)
    sys = build_equation_case(;
        reference = equation_generator(machine_marconato(); kwargs...),
    )
    generator = get_component(ThermalStandard, sys, "generator-102-1")
    PSY.set_active_power_setpoint!(generator, 1.1 * u"CU")
    return sys
end

frame_inverter(; kwargs...) =
    build_equation_case(generator -> equation_inverter(generator; kwargs...))

frame_limiter(limiter) = frame_inverter(; current_limitation = limiter)

frame_grid_following(pll) = frame_inverter(;
    outer_control_gfoll()...,
    inner_control = current_mode_inner(),
    reference_frame_rotation = pll,
)

limited_pll() = b1_pll(b1_parameters())

frame_renewable(; outer = outer_control_TypeAB(), kwargs...) = frame_inverter(;
    converter = converter_regca(),
    outer...,
    inner_control = inner_ctrl_typeB(),
    reference_frame_rotation = no_pll(),
    filter = filt_current(),
    kwargs...,
)

# REPCA that holds the voltage after the impedance R_c + jX_c
function outer_control_line_drop(; kwargs...)
    active_power_control, reactive = outer_control_TypeAB()
    fields = setdiff(fieldnames(typeof(reactive)), (:states, :n_states))
    data = (; (field => getproperty(reactive, field) for field in fields)...)
    reactive_power_control = ReactiveRenewableControllerAB(;
        data...,
        Ref_Flag = true,
        VC_Flag = true,
        R_c = 0.02,
        X_c = 0.1,
        kwargs...,
    )
    return (; active_power_control, reactive_power_control)
end

function frame_psse_renewable(dyr)
    path = joinpath(TEST_FILES_DIR, "benchmarks/psse/RENA")
    sys, _ = load_case(joinpath(path, "ThreeBusRenewable.raw"), joinpath(path, dyr))
    unit = get_component(DynamicInverter, sys, "generator-103-1")
    return frame_renewable(;
        converter = PSY.get_converter(unit),
        active_power_control = PSY.get_active_power_control(unit),
        reactive_power_control = PSY.get_reactive_power_control(unit),
        inner_control = PSY.get_inner_control(unit),
        filter = PSY.get_filter(unit),
    )
end

function frame_device(add_device!, args...; kwargs...)
    sys = build_equation_case()
    add_device!(sys, "unit", args...; kwargs...)
    return sys
end

function algebraic_active_load(load)
    dynamic_load = ActiveLoad(load)
    PSY.set_is_filter_differential!(dynamic_load, false)
    return dynamic_load
end

# The limits of the PSS/E case do not hold the operating point of this machine
function frame_esst1a()
    avr = esst1a_avr()
    PSY.set_Va_lim!(avr, (min = -6.3, max = 6.3))
    return frame_generator(; machine = ac_machine(), avr = avr)
end

function stab1_with_bypass()
    pss = pss_stab1()
    PSY.set_T3!(pss, 0.0)
    return pss
end

function converter_with_source_impedance()
    converter = converter_regca()
    PSY.set_R_source!(converter, 1.0)
    PSY.set_X_source!(converter, 5.0)
    return converter
end

# The dynamic models of the test library, each with a function that builds its system
const FRAME_CASES = Pair{String, Function}[
    "BaseMachine" => () -> frame_generator(;
        machine = machine_classic(),
        avr = avr_fixed(),
    ),
    "OneDOneQMachine" => () -> frame_generator(; machine = machine_oneDoneQ()),
    "SimpleMarconatoMachine" => () -> frame_generator(;
        machine = machine_simple_marconato(),
    ),
    "MarconatoMachine" => () -> frame_generator(),
    "SauerPaiMachine" => () -> frame_generator(; machine = machine_sauerpai()),
    "AndersonFouadMachine" => () -> frame_generator(; machine = machine_anderson()),
    "SimpleAFMachine" => () -> frame_generator(; machine = machine_simple_anderson()),
    "RoundRotorExponential" => () -> frame_generator(; machine = machine_genrou()),
    "FiveMassShaft" => () -> frame_generator(; shaft = shaft_fivemass()),
    "AVRSimple" => () -> frame_generator(; avr = avr_propr()),
    "AVRTypeI" => () -> frame_generator(; avr = avr_type1()),
    "AVRTypeII" => () -> frame_generator(; avr = avr_type2()),
    "ESST1A" => frame_esst1a,
    "ST6B" => () -> frame_generator(;
        psse_controls("ST6B/ThreeBus_ST6B.dyr")...,
        machine = machine_genrou(),
    ),
    "TGTypeI" => () -> frame_generator(; tg = tg_type1()),
    "TGTypeII" => () -> frame_generator(; tg = tg_type2()),
    "TGSimple" => () -> frame_generator(; tg = tg_simple()),
    "DEGOV" => () -> frame_generator(; tg = tg_degov()),
    "IEEETurbineGov1" => () -> frame_generator(; tg = tg_ieeeg1()),
    "GeneralGovModel" => () -> frame_generator(; tg = tg_ggov1()),
    "GeneralGovModel with its acceleration limiter" => () -> frame_generator(;
        tg = tg_ggov1(; Ka = 10.0),
    ),
    "IEEEST with bus frequency" => () -> frame_generator(;
        pss = pss_input(; input_code = 2, A1 = 0.05),
    ),
    "IEEEST with electrical power" => () -> frame_generator(;
        pss = pss_input(; input_code = 3, A1 = 0.05),
    ),
    "STAB1 with a bypass" => () -> frame_generator(; pss = stab1_with_bypass()),
    "PSS2A" => () -> frame_generator(; pss = PSS2A(; DUAL_INPUT_PSS...)),
    "PSS2A with bus frequency" => () -> frame_generator(;
        pss = PSS2A(; DUAL_INPUT_PSS..., input_code_1 = 2),
    ),
    "PSS2B" => () -> frame_generator(; pss = PSS2B(; DUAL_INPUT_PSS..., PSS2B_DATA...)),
    "PSS2B with bus frequency" => () -> frame_generator(;
        pss = PSS2B(; DUAL_INPUT_PSS..., PSS2B_DATA..., input_code_1 = 2),
    ),
    "PSS2C" => () -> frame_generator(;
        pss = PSS2C(; DUAL_INPUT_PSS..., PSS2B_DATA..., PSS2C_DATA...),
    ),
    "PSS2C with bus frequency" => () -> frame_generator(;
        pss = PSS2C(;
            DUAL_INPUT_PSS...,
            PSS2B_DATA...,
            PSS2C_DATA...,
            input_code_1 = 2,
        ),
    ),
    "virtual inertia" => () -> frame_inverter(),
    "virtual inertia at the reference bus" => () -> build_equation_case(;
        reference = equation_inverter,
    ),
    "virtual inertia with ReducedOrderPLL" => () -> frame_inverter(;
        reference_frame_rotation = reduced_pll(),
    ),
    "virtual inertia without PLL" => () -> frame_inverter(;
        outer_control_nopll()...,
        reference_frame_rotation = no_pll(),
    ),
    "algebraic filter" => () -> frame_inverter(; filter = filt_algebraic()),
    "InstantaneousOutputCurrentLimiter" => () -> frame_limiter(
        InstantaneousOutputCurrentLimiter(; Id_max = 1.0, Iq_max = 1.0),
    ),
    "MagnitudeOutputCurrentLimiter" => () -> frame_limiter(
        MagnitudeOutputCurrentLimiter(; I_max = 1.0),
    ),
    "PriorityOutputCurrentLimiter" => () -> frame_limiter(
        PriorityOutputCurrentLimiter(; I_max = 1.0, phi_I = -0.4),
    ),
    "SaturationOutputCurrentLimiter" => () -> frame_limiter(
        SaturationOutputCurrentLimiter(; I_max = 1.0, kw = 0.1),
    ),
    "HybridOutputCurrentLimiter" => () -> frame_limiter(
        HybridOutputCurrentLimiter(; I_max = 1.0, rv = 0.1, lv = 0.1),
    ),
    "droop" => () -> frame_inverter(;
        outer_control_droop()...,
        reference_frame_rotation = no_pll(),
    ),
    "virtual oscillator" => () -> frame_inverter(;
        outer_voc()...,
        reference_frame_rotation = no_pll(),
        filter = filt_voc(),
    ),
    "grid following with KauraPLL" => () -> frame_grid_following(pll()),
    "grid following with ReducedOrderPLL" => () -> frame_grid_following(reduced_pll()),
    "grid following with LimitedPLL" => () -> frame_grid_following(limited_pll()),
    "swing equation of REGFM_B1 with VoltageModeControl" => () -> frame_inverter(;
        Base.structdiff(b1_controls(b1_parameters()), (; inner_control = nothing))...,
        reference_frame_rotation = limited_pll(),
    ),
    "renewable" => () -> frame_renewable(),
    "renewable with frequency control" => () -> frame_renewable(;
        outer = outer_control_TypeAB_FreqFlag(),
    ),
    "renewable with droop" => () -> frame_renewable(;
        outer = outer_control_droop_TypeAB(),
    ),
    "renewable with voltage converter" => () -> frame_renewable(;
        converter = converter_regca_voltage(),
        filter = LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.0, lg = 0.2, rg = 0.01),
    ),
    "renewable with voltage converter and capacitor" => () -> frame_renewable(;
        converter = converter_regca_voltage(),
        filter = filt(),
    ),
    "renewable with source impedance" => () -> frame_renewable(;
        converter = converter_with_source_impedance(),
    ),
    "REN_A" => () -> frame_psse_renewable("ThreeBus_REN_A_DEFAULT_FLAG.dyr"),
    "REN_A with frequency control" => () -> frame_psse_renewable(
        "ThreeBus_REN_A_FREQ_FLAG.dyr",
    ),
    "REN_A with Ref_Flag" => () -> frame_psse_renewable(
        "ThreeBus_REN_A_NOFREQFLAG_with_REF_FLAG.dyr",
    ),
    "REN_A with Ref_Flag and Q_Flag" => () -> frame_psse_renewable(
        "ThreeBus_REN_A_NOFREQFLAG_with_REF_FLAG_Q_FLAG.dyr",
    ),
    "REN_A with Ref_Flag, no V_Flag" => () -> frame_psse_renewable(
        "ThreeBus_REN_A_NOFREQFLAG_with_REF_FLAG_no_V_FLAG.dyr",
    ),
    "REPCA with line drop compensation" => () -> frame_renewable(;
        outer = outer_control_line_drop(),
    ),
    "motor with 5 states" => () -> frame_device(add_dynamic_load!, Ind_Motor),
    "motor with 3 states" => () -> frame_device(add_dynamic_load!, Ind_Motor3rd),
    "active load" => () -> frame_device(add_dynamic_load!, ActiveLoad),
    "exponential load" => () -> frame_device(
        add_dynamic_load!,
        exponential_dynamic_load,
    ),
    "active load with algebraic filter" => () -> frame_device(
        add_dynamic_load!,
        algebraic_active_load,
    ),
    "CSVGN1" => () -> frame_device(add_svc!),
    "DERA" => () -> frame_device(add_dera!; freq_flag = 0),
    "DERA with frequency control" => () -> frame_device(add_dera!; freq_flag = 1),
]

for dyr in (
    "AC1A/ThreeBus_ESAC1A.dyr",
    "AC1A/ThreeBus_ESAC1A_SAT.dyr",
    "DEGOV1/ThreeBus_DEGOV1_nodelay_flag0.dyr",
    "DEGOV1/ThreeBus_DEGOV1_nodelay_flag1.dyr",
    "GAST/ThreeBus_GAST.dyr",
    "GENROE/ThreeBus_GENROE.dyr",
    "GENROE/ThreeBus_GENROE_HIGH_SAT.dyr",
    "GENROU/ThreeBus_GENROU.dyr",
    "GENROU/ThreeBus_GENROU_HIGH_SAT.dyr",
    "GENROU/ThreeBus_GENROU_NO_SAT.dyr",
    "GENSAE/ThreeBus_GENSAE.dyr",
    "GENSAL/ThreeBus_GENSAL.dyr",
    "HYGOV/ThreeBus_HYGOV.dyr",
    "IEEEST/ThreeBus_IEEEST.dyr",
    "IEEEST/ThreeBus_IEEEST_with_filter.dyr",
    "PIDGOV/ThreeBus_PIDGOV_GateFlag.dyr",
    "PIDGOV/ThreeBus_PIDGOV_PowerFlag.dyr",
    "SCRX/ThreeBus_SCRX.dyr",
    "SCRX/ThreeBus_SCRX_withRcRfd.dyr",
    "SCRX/ThreeBus_SCRX_withSwitch.dyr",
    "SEXS/ThreeBus_SEXS.dyr",
    "SEXS/ThreeBus_SEXS_noTE.dyr",
    "ST8C/ThreeBus_ST8C.dyr",
    "TGOV1/ThreeBus_TGOV1.dyr",
    "WPIDHY/ThreeBus_WPIDHY.dyr",
)
    push!(FRAME_CASES, basename(dyr) => () -> frame_generator(; psse_controls(dyr)...))
end

for (dyr, raw, name) in (
    ("EXAC1/TVC_System.dyr", "TVC_System_32.raw", "generator-2-1"),
    ("EXST1/TVC_System.dyr", "TVC_System_32.raw", "generator-2-1"),
    ("STAB1/OMIB_SSS.dyr", "OMIB_SSS.raw", "generator-1-1"),
)
    unit() = psse_controls(dyr; raw = raw, name = name)
    push!(FRAME_CASES, dyr => () -> frame_generator(; unit()...))
end

for m in DC_MODELS
    push!(FRAME_CASES, m.name => () -> frame_generator(; avr = m.build()))
end

for (cases, name, key) in (
    (SATURATED_MACHINES, "GENTPJ", :machine),
    (SATURATED_MACHINES, "GENQEC", :machine),
    (SATURATED_MACHINES, "GENQEC, exponential", :machine),
    (REGULATOR_EXCITERS, "ESAC7C", :avr),
    (REGULATOR_EXCITERS, "ESAC7C, compound source", :avr),
    (REGULATOR_EXCITERS, "ESAC7C, field voltage source", :avr),
    (REGULATOR_EXCITERS, "ESST4C", :avr),
    (REGULATOR_EXCITERS, "REXS", :avr),
    (REGULATOR_EXCITERS, "REXS, two PI", :avr),
    (REGULATOR_EXCITERS, "REXS, compounding", :avr),
    (HYDRO_GOVERNORS, "HYG3", :tg),
    (HYDRO_GOVERNORS, "HYG3, double derivative", :tg),
    (HYDRO_GOVERNORS, "HYGOV4", :tg),
    (HYDRO_GOVERNORS, "HYGOVR", :tg),
    (("GGOV3" => () -> tg_ggov3(; Ka = 10.0),), "GGOV3", :tg),
)
    build = Dict(cases)[name]
    push!(FRAME_CASES, name => () -> frame_generator(; key => build()))
end

# Exciters that use the terminal current
for (name, avr) in (
    "ESST4B with a current" => () -> ac_esst4b(; Ki = 0.5, Xl = 0.1, thetap = 20.0),
    "EXPIC1 with a current" => () -> ac_expic1(; Ki = 0.5),
    "ST8C with a current" => ac_st8c,
    "ST8C with the terminal source" => () -> ST8C_TERMINAL_MODEL.build(),
)
    push!(FRAME_CASES, name => () -> frame_generator(; machine = ac_machine(), avr = avr()))
end

for m in (AC_MODELS..., ESST3A_MODEL)
    push!(
        FRAME_CASES,
        m.name => () -> frame_generator(; machine = ac_machine(), avr = m.build()),
    )
end

# With the reference unit, the frame turns at the virtual speed
push!(
    FRAME_CASES,
    "REGFM_B1" => () -> build_equation_case(b1_for),
    "REGFM_A1" => () -> build_equation_case(gfm_for),
    "droop of REGFM_A1 with VoltageModeControl" =>
        () -> frame_inverter(;
            NamedTuple{(:active_power_control, :reactive_power_control)}(
                gfm_controls(gfm_parameters(; P_lim = (min = 0.0, max = 5.0))),
            )...,
            reference_frame_rotation = no_pll(),
        ),
    "REGFM_B1 with the PLL in the droop" =>
        () -> build_equation_case(generator -> b1_for(generator; wFlag = true)),
    # The unit at the reference bus carries 1.0 pu before the load step.
    "REGFM_B1 at the reference bus" =>
        () -> build_equation_case(;
            reference = generator -> b1_for(generator; ImaxSS = 3.0, ImaxF = 4.5),
        ),
)

# Machines without saturation with exciters that read the field current
for (machine, avr) in (
    (machine_sauerpai, ac_exac1a),
    (machine_marconato, ac_esst4b),
    (machine_simple_anderson, ac_esac6a),
)
    push!(
        FRAME_CASES,
        "$(nameof(machine)) with $(nameof(avr))" =>
            () -> frame_generator(; machine = machine(), avr = avr()),
    )
end

# The machine of these governors sets the frame
for dyr in (
    "PIDGOV/ThreeBus_PIDGOV_GateFlag.dyr",
    "PIDGOV/ThreeBus_PIDGOV_PowerFlag.dyr",
    "WPIDHY/ThreeBus_WPIDHY.dyr",
)
    push!(
        FRAME_CASES,
        "$(basename(dyr)) at the reference bus" =>
            () -> frame_reference(; tg = psse_controls(dyr).tg),
    )
end

# The renewable controls have no frequency series
has_frequency(::DynamicInjection) = false
has_frequency(::DynamicGenerator) = true
has_frequency(::DynamicInverter) = true
has_frequency(::DynamicInverter{<:PSY.Converter, ActiveRenewableControllerAB}) = false

# The set points that `Simulation!` writes in the system of the user, as in its docstring
const SET_POINTS =
    (:P_ref, :P_mw_set, :Q_ref, :V_ref, :Pfa_ref, :Vf, :eq_p, :torque_ref, :B_shunt)
const SOURCE_SET_POINTS = (:internal_voltage, :internal_angle)

# Names of the data that is not the same in two models of a component
changed_data(::Any, ::Any, name) = Symbol[]
changed_data(a::Union{Number, Tuple, NamedTuple, AbstractArray, Dict}, b, name) =
    isequal(a, b) ? Symbol[] : [name]
changed_data(a::PSY.DynamicComponent, b, name) = changed_fields(a, b)
changed_fields(a::T, b::T) where {T} =
    mapreduce(vcat, fieldnames(T)) do name
        return changed_data(getfield(a, name), getfield(b, name), name)
    end

function test_data_of_user(sys)
    user_sys = deepcopy(sys)
    load = only(get_components(StandardLoad, user_sys))
    change = LoadChange(0.1, load, :P_ref_impedance, 1.5)
    sim = Simulation!(MassMatrixModel, user_sys, mktempdir(), (0.0, 0.2), change)
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    # The set points in the system hold the same start without initialization.
    x0 = PSID.get_initial_conditions(sim)
    restarted = Simulation(
        MassMatrixModel,
        user_sys,
        mktempdir(),
        (0.0, 0.2);
        initialize_simulation = false,
        initial_conditions = x0,
    )
    @test execute!(restarted, Rodas5P()) == PSID.SIMULATION_FINALIZED
    @test maximum(u -> maximum(abs, u - x0), get_solution(read_results(restarted)).u) < 1e-7
    for unit in get_components(StaticInjection, user_sys)
        original = get_component(typeof(unit), sys, get_name(unit))
        @test changed_fields(original, unit) ⊆ SOURCE_SET_POINTS
        device = get_dynamic_injector(unit)
        isnothing(device) && continue
        @test changed_fields(get_dynamic_injector(original), device) ⊆ SET_POINTS
    end
    return
end

# Each series of the results with the output of the model that it must give
const CURRENT_SERIES = (
    (get_real_current_series, x -> x.current[1]),
    (get_imaginary_current_series, x -> x.current[2]),
)
const MACHINE_SERIES = (
    (get_field_current_series, x -> x.inner_vars[PSID.Xad_Ifd_var]),
    (get_field_voltage_series, x -> x.inner_vars[PSID.Vf_var]),
    (get_mechanical_torque_series, x -> x.inner_vars[PSID.τm_var]),
    (get_pss_output_series, x -> x.inner_vars[PSID.V_pss_var]),
)
model_outputs(::DynamicInjection) = CURRENT_SERIES
model_outputs(::DynamicGenerator) = (CURRENT_SERIES..., MACHINE_SERIES...)

function test_series_of_model(sim)
    results, times = read_results(sim), [0.0, 0.05, 0.15, 1.0, 3.0]
    for wrapper in PSID.get_dynamic_injectors(sim.inputs)
        outputs = [
            PSID._evaluate_device(wrapper, sim.inputs, get_solution(results)(t)) for
            t in times
        ]
        for (series, output) in model_outputs(PSID.get_device(wrapper))
            saved = last(series(results, get_name(wrapper); dt = times))
            @test maximum(abs, saved - output.(outputs)) < 1e-8
        end
    end
    return
end

@testset "A renewable plant without V_ref0 holds the voltage at its start" begin
    sys = frame_psse_renewable("ThreeBus_REN_A_DEFAULT_FLAG.dyr")
    control =
        PSY.get_inner_control(get_component(DynamicInverter, sys, "generator-102-1"))
    @test iszero(PSY.get_V_ref0(control))
    bus = PSY.get_bus(sys, 102)
    function start_voltage(sim)
        wrapper = PSID.get_dynamic_wrapper(sim.inputs, "generator-102-1")
        return PSID._start_voltage(wrapper, control)
    end
    build(; options...) =
        Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 1.0); options...)
    for V in (PSY.get_voltage_setpoint(bus), 1.03)
        PSY.set_voltage_setpoint!(bus, V)
        sim = build()
        @test start_voltage(sim) ≈ V atol = 1e-6
        # The initial conditions give the voltage of a simulation without initialization
        x0 = sim.x0_init
        restarted = build(; initialize_simulation = false, initial_conditions = x0)
        @test start_voltage(restarted) ≈ V atol = 1e-6
    end
    PSY.set_V_ref0!(control, 1.01)
    @test start_voltage(build()) == 1.01
end

line_drop(V, I) = abs(V - (0.02 + 0.1im) * I)
droop(V, I) = abs(V) + 0.1 * imag(V * conj(I))
lcl_unit = (
    converter = converter_regca_voltage(),
    filter = LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.0, lg = 0.2, rg = 0.01),
)

# REPCA block diagram: a filter with the time constant T_fltr after |V - (R_c + jX_c) I|, or after
# |V| + K_c Q if VC_Flag is 0
@testset "The voltage that REPCA regulates, $name, angle $angle, $(nameof(typeof(reference)))" for (
        name,
        options,
        unit,
        compensate,
    ) in (
        ("line drop", (;), (;), line_drop),
        ("line drop with V_Flag", (; V_Flag = true), (;), line_drop),
        (
            "line drop with V_Flag and voltage converter",
            (; V_Flag = true),
            lcl_unit,
            line_drop,
        ),
        (
            "line drop with voltage converter",
            (;),
            lcl_unit,
            line_drop,
        ),
        (
            "droop",
            (; VC_Flag = false, K_c = 0.1),
            (;),
            droop,
        ),
        ("droop with an LCL filter", (; VC_Flag = false, K_c = 0.1), lcl_unit, droop),
    ),
    angle in (0.0, 2.0),
    reference in (ReferenceBus(), ConstantFrequency())

    sys = frame_renewable(; outer = outer_control_line_drop(; options...), unit...)
    power_flow = PSID._make_power_flow_data(sys)
    PowerFlows.solve_power_flow!(power_flow)
    PowerFlows.get_bus_angles(power_flow) .+= angle
    load = only(get_components(StandardLoad, sys))
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        LoadChange(0.1, load, :P_ref_impedance, 1.5);
        power_flow = power_flow,
        frequency_reference = reference,
    )
    @test sim.status == PSID.BUILT
    # The start keeps the voltage of the power flow, and the control is at rest
    V_start = complex(sim.x0_init[2], sim.x0_init[5])
    @test abs(V_start) ≈ PSY.get_voltage_setpoint(PSY.get_bus(sys, 102)) atol = 1e-6
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED

    results, name = read_results(sim), "generator-102-1"
    solution = get_solution(results)
    index = PSID.make_global_state_map(sim.inputs)[name][:V_cflt]
    times = [0.0; 0.11:0.01:1.0]
    voltage = [complex(solution(t; idxs = 2), solution(t; idxs = 5)) for t in times]
    current =
        complex.(
            last(get_real_current_series(results, name; dt = times)),
            last(get_imaginary_current_series(results, name; dt = times)),
        )
    filtered = [
        solution(t; idxs = index) + 0.02 * solution(t, Val{1}; idxs = index) for t in times
    ]
    @test maximum(abs, filtered - compensate.(voltage, current)) < 1e-5
    @test maximum(filtered) - minimum(filtered) > 1e-3
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, name)
    @test PSID.get_V_ref(wrapper) ≈ first(filtered) atol = 1e-6
end

# The integrator of a `LimitedPLL` already has the gain.
integral_gain(pll::ReferenceFrameRotation) = PSY.get_ki_pll(pll)
integral_gain(::LimitedPLL) = 1.0

@testset "$(nameof(typeof(pll))) with an RLFilter measures the voltage of the bus" for pll in
                                                                                       (
    pll(),
    ReducedOrderPLL(; frequency_lp = 66.0, kp_pll = 0.05, ki_pll = 1.0),
    limited_pll(),
)
    name = "generator-102-1"
    times = 0.0:0.01:10.0
    function run_with(reference_frame_rotation; model = MassMatrixModel, solver = Rodas5P())
        sys = frame_renewable(; reference_frame_rotation)
        load = first(get_components(PSY.StandardLoad, sys))
        change = LoadChange(
            1.0,
            load,
            :P_ref_impedance,
            1.05 * PSY.get_impedance_active_power(load, u"SU"),
        )
        sim = Simulation(model, sys, mktempdir(), (0.0, 10.0), change)
        @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-8
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        return read_results(sim)
    end
    results = run_with(pll)
    # This control does not use the frequency, so the PLL changes nothing in the network.
    V = last(get_voltage_magnitude_series(results, 102; dt = times))
    without = run_with(no_pll())
    @test V ≈ last(get_voltage_magnitude_series(without, 102; dt = times)) rtol = 1e-6
    θ = last(get_state_series(results, (name, :θ_pll); dt = times))
    angle = last(get_voltage_angle_series(results, 102; dt = times))
    @test θ[1] ≈ angle[1] atol = 1e-8
    # Speed from the integral part
    pll_speed(results) =
        1.0 .+
        integral_gain(pll) .* last(get_state_series(results, (name, :ε_pll); dt = times))
    ω = pll_speed(results)
    machine = last(get_frequency_series(results, "generator-101-1"; dt = times))
    # At the end the speed of the machine is a ramp. The PLL follows it with a constant error of
    # the angle, which is the slope over the integral gain.
    lag = (machine[end - 1] - machine[end]) / step(times) / PSY.get_ki_pll(pll)
    @test θ[end] - angle[end] ≈ lag rtol = 0.05
    @test lag > 1e-4
    @test ω[end] - PSY.get_kp_pll(pll) * lag ≈ machine[end] atol = 1e-5
    @test pll_speed(run_with(pll; model = ResidualModel, solver = IDA())) ≈ ω atol = 1e-5
end

# Log of a build, and its status
function build_log(sys, perturbations = PSID.Perturbation[]; kwargs...)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        perturbations;
        console_level = Logging.AboveMaxLevel,
        kwargs...,
    )
    return read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String),
    sim.status
end

@testset "Error for $(nameof(typeof(first(outer)))) with $(nameof(typeof(inner_control)))" for (
    outer,
    inner_control,
) in (
    (outer_control(), current_mode_inner()),
    (outer_control(), inner_ctrl_typeB()),
    (outer_control_droop(), current_mode_inner()),
    (outer_control_droop(), inner_ctrl_typeB()),
    (outer_voc(), current_mode_inner()),
    (outer_voc(), inner_ctrl_typeB()),
    (outer_control_gfoll(), inner_control()),
    (outer_control_gfoll(), inner_ctrl_typeB()),
    (outer_control_TypeAB(), inner_control()),
    (outer_control_TypeAB(), current_mode_inner()),
)
    log, status = build_log(frame_inverter(; outer..., inner_control))
    pair = "outer control $(nameof(typeof(first(outer)))) does not give the references that the inner control $(nameof(typeof(inner_control))) needs"
    @test status == PSID.BUILD_FAILED
    @test occursin("generator-102-1: the $pair", log)
end

@testset "Error for $(nameof(typeof(active))) with $(nameof(typeof(reactive))), $(nameof(typeof(converter)))" for (
    active,
    reactive,
    converter,
) in (
    (first(outer_control_TypeAB()), last(outer_control_gfoll()), converter_regca_voltage()),
    (first(outer_control_TypeAB()), last(outer_control_gfoll()), converter_high_power()),
    (first(outer_control()), last(outer_control_gfoll()), converter_high_power()),
)
    outer = (active_power_control = active, reactive_power_control = reactive)
    log, status = build_log(frame_renewable(; filter = filt(), converter, outer))
    pair = "active power control $(nameof(typeof(active))) does not work with the reactive power control $(nameof(typeof(reactive)))"
    @test status == PSID.BUILD_FAILED
    @test occursin("generator-102-1: the $pair", log)
end

@testset "RECurrentControlB needs a converter that takes its commands" begin
    unit(; kwargs...) = frame_renewable(; filter = filt(), kwargs...)
    log, status = build_log(unit(; converter = converter_high_power()))
    @test status == PSID.BUILD_FAILED
    @test occursin(
        "generator-102-1: the converter AverageConverter does not take the commands of the inner control RECurrentControlB",
        log,
    )
    converter = converter_regca_voltage()
    @test last(build_log(unit(; converter))) == PSID.BUILT
    # The reactive power loop of the PI control has the opposite sign.
    log, status = build_log(unit(; converter, outer = outer_control_gfoll()))
    @test status == PSID.BUILD_FAILED
    @test occursin("the outer control ActivePowerPI does not give the references", log)
end

@testset "$(nameof(typeof(converter))) with $(nameof(typeof(first(controls))))" for (
        converter,
        filter,
    ) in (
        (converter_regca(), filt_current()),
        (converter_regca_voltage(), filt()),
    ),
    controls in (
        (inner_control(), outer_control()),
        (current_mode_inner(), outer_control_gfoll()),
    )

    inner, outer = controls
    log, status = build_log(
        frame_inverter(; outer..., inner_control = inner, converter, filter),
    )
    pair = "converter $(nameof(typeof(converter))) does not take the commands of the inner control $(nameof(typeof(inner)))"
    @test status == PSID.BUILD_FAILED
    @test occursin("generator-102-1: the $pair", log)
end

@testset "The error of a REGCA that cannot start names the inverter" begin
    message = "Device generator-102-1: its RenewableEnergyConverterTypeA starts at"
    sys = frame_renewable(; filter = filt())
    log, status = build_log(sys)
    @test status == PSID.BUILD_FAILED
    @test occursin(message, log)
    # `atan` gives this angle for a bus at 3.3 rad.
    inverter = get_component(StaticInjection, sys, "generator-102-1")
    @test_throws message PSID._check_filter_angle(inverter, 3.3 - 2 * π, 3.3)
end

@testset "The build refuses a $(nameof(typeof(converter))) with a $(nameof(typeof(filter)))" for (
    converter,
    filter,
) in (
    (converter_high_power(), filt_current()),
    (converter_regca_voltage(), filt_current()),
    (converter_regca(), LCFilter(; lf = 0.08, rf = 0.003, cf = 0.074)),
)
    build = converter isa AverageConverter ? frame_inverter : frame_renewable
    log, status = build_log(build(; converter, filter))
    @test status == PSID.BUILD_FAILED
    pair = "$(nameof(typeof(converter))) does not have a model with the filter $(nameof(typeof(filter)))"
    @test occursin("Device generator-102-1: the converter $pair", log)
end

@testset "The build refuses a plant control without the lag T_fv" begin
    sys = frame_renewable()
    unit = get_component(DynamicInverter, sys, "generator-102-1")
    PSY.set_T_fv!(PSY.get_reactive_power_control(unit), 0.0)
    log, status = build_log(sys)
    @test status == PSID.BUILD_FAILED
    @test occursin("Device generator-102-1: T_fv = 0.0 of its plant control", log)
end

const NO_LIMITS = (min = -Inf, max = Inf)

@testset "Warning of a DERA without frequency control, $data" for (data, ignored) in (
    (
        (;),
        "`Tpord` = 0.02, `dP_lim` = (min = -0.5, max = 0.5) and `P_lim` = (min = 0.0, max = 1.1)",
    ),
    (
        (; Tpord = 0.0),
        "`dP_lim` = (min = -0.5, max = 0.5) and `P_lim` = (min = 0.0, max = 1.1)",
    ),
    ((; dP_lim = NO_LIMITS, P_lim = NO_LIMITS), "`Tpord` = 0.02"),
    ((; Tpord = 0.0, dP_lim = NO_LIMITS, P_lim = NO_LIMITS), nothing),
    ((; Freq_Flag = true), nothing),
)
    # The flag also selects the states, so it is not a change of the data.
    freq_flag = get(data, :Freq_Flag, false)
    sys = frame_device(add_dera!; freq_flag)
    device = only(get_components(PSY.AggregateDistributedGenerationA, sys))
    foreach(
        name -> setproperty!(device, name, data[name]),
        setdiff(keys(data), (:Freq_Flag,)),
    )
    log, status = build_log(sys)
    @test status == PSID.BUILT
    text = "Device unit: with `Freq_Flag = 0`, the simulation ignores "
    @test occursin(text, log) == !isnothing(ignored)
    isnothing(ignored) || @test occursin(
        "$text$ignored. They act only when `P_ref` changes, or when it is outside `P_lim`.",
        log,
    )
end

@testset "Warning of a DERA that starts without initialization, V_ref = $V_ref, dead band $dbd_pnts" for (
    V_ref,
    dbd_pnts,
    is_replaced,
) in (
    (1.05, (-0.01, 0.01), true),
    (1.05, (-99.0, 99.0), false),
    (0.0, (-0.01, 0.01), false),
)
    sys = frame_device(add_dera!; freq_flag = 1)
    device = only(get_components(PSY.AggregateDistributedGenerationA, sys))
    PSY.set_V_ref!(device, V_ref)
    PSY.set_dbd_pnts!(device, dbd_pnts)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    V = round(get_setpoints(sim)["unit"]["V_ref"]; sigdigits = 6)
    text = "Device unit: `V_ref` = 1.05 of the data is outside the dead band at the start, so the simulation uses `V_ref` = $V."
    @test !occursin(text, first(build_log(sys)))
    log, status = build_log(
        sys;
        initialize_simulation = false,
        initial_conditions = PSID.get_initial_conditions(sim),
    )
    @test status == PSID.BUILT
    @test occursin(text, log) == is_replaced
    @test occursin("outside the dead band", log) == is_replaced
end

@testset "A reference that a current limit hides at the start gives a warning and acts later" begin
    sys = frame_device(add_dera!; freq_flag = 0)
    PSY.set_bustype!(PSY.get_bus(sys, 102), PSY.ACBusTypes.PQ)
    for generator in get_components(ThermalStandard, sys)
        PSY.set_reactive_power_setpoint!(generator, 0.0 * u"CU")
    end
    unit = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
    PSY.set_PQ_Flag!(unit, true)
    PSY.set_Pf_Flag!(unit, false)
    PSY.set_dbd_pnts!(unit, (-0.02, 0.02))
    build(perturbations...) = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, perturbations),
    )
    rest = build()
    states = read_initial_conditions(rest)
    # The active current takes the whole limit until the first change.
    PSY.set_I_max!(unit, states["unit"][:Ip])
    power = ControlReferenceChange(0.1, unit, :P_ref, 0.1)
    voltage = ControlReferenceChange(0.2, unit, :V_ref, states["Vm"][102] + 0.1)
    text = "Device unit: the ControlReferenceChange at 0.2 s sets :V_ref, which has no effect at the start of the simulation."
    Q = map((build(power), build(power, voltage))) do sim
        log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test occursin(text, log) == (length(sim.perturbations) == 2)
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        return last(last(get_reactivepower_series(read_results(sim), "unit")))
    end
    @test Q[2] - Q[1] > 0.1
end

@testset "Warning of RECurrentControlB with P_ref = $P_ref" for P_ref in (-0.5, 0.5)
    sys = frame_renewable()
    unit = get_component(DynamicInverter, sys, "generator-102-1")
    log, status = build_log(sys, ControlReferenceChange(0.1, unit, :P_ref, P_ref))
    @test status == PSID.BUILT
    text = "Device generator-102-1: the ControlReferenceChange at 0.1 s sets `P_ref` = -0.5, and RECurrentControlB cannot take active power from the network. The lower limit of its active current is zero with `Ke = 0`."
    @test occursin(text, log) == (P_ref < 0.0)
end

@testset "RECurrentControlB with P priority and an active current command below zero" begin
    inner_control = inner_ctrl_typeB()
    PSY.set_PQ_Flag!(inner_control, true)
    PSY.set_I_max!(inner_control, 1.2)
    sys = frame_renewable(; inner_control)
    unit = get_component(DynamicInverter, sys, "generator-102-1")
    # The converter gives no active power in both cases, so all the current is for Q.
    powers = map((-1.0, 0.0)) do P_ref
        events = [
            ControlReferenceChange(0.1, unit, :P_ref, P_ref),
            ControlReferenceChange(0.1, unit, :Q_ref, 0.9),
        ]
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 20.0), events)
        @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        series = (get_activepower_series, get_reactivepower_series)
        return [last(last(get(results, get_name(unit)))) for get in series]
    end
    @test powers[1] ≈ powers[2] atol = 1e-4
    @test powers[2][2] > 0.4

    limits(control, Ip) =
        PSID.current_limit_logic(control, Val(true), one(Ip), Ip, zero(Ip))
    for (Ip, Iq_max) in ((-1.0, 1.2), (0.0, 1.2), (0.72, 0.96), (1.2, 0.0), (1.5, 0.0))
        @test last(limits(inner_control, Ip)) ≈ Iq_max atol = 1e-7
        # The Jacobian must stay finite when the command is at the limit.
        slope = PSID.ForwardDiff.derivative(I -> last(limits(inner_control, I)), Ip)
        @test slope ≈ (Iq_max in (0.0, 1.2) ? 0.0 : -0.75)
    end
end

@testset "The current of a REGCA follows its low voltage logic, rf = $rf" for rf in
                                                                              (0.0, 0.01)
    converter = converter_regca()
    PSY.set_Lvpl_sw!(converter, 1)
    PSY.set_Brkpt!(converter, 1.2)
    PSY.set_Lvpl1!(converter, 1.06)
    PSY.set_X_source!(converter, 10.0)
    sys = frame_renewable(; converter, filter = RLFilter(; rf, lf = 10 * rf))
    sim = run_load_step(sys, ReferenceBus(); load_step = 2.4)
    name = "generator-102-1"
    results = read_results(sim)
    Ip, V = map(s -> last(get_state_series(results, (name, s))), (:Ip, :Vmeas))
    is_limited = Ip .> PSID.get_LVPL_gain.(V, 0.4, 1.2, 1.06)
    @test !first(is_limited) && any(is_limited)
    test_series_of_model(sim)
end

@testset "A $(nameof(typeof(current_limitation))) that the inner control does not use gives a warning" for current_limitation in
                                                                                                           (
    MagnitudeOutputCurrentLimiter(; I_max = 1.0),
    PriorityOutputCurrentLimiter(; I_max = 1.0, phi_I = 0.0),
)
    limiter = nameof(typeof(current_limitation))
    grid_following = (; outer_control_gfoll()..., inner_control = current_mode_inner())
    renewable = (; outer_control_TypeAB()..., inner_control = inner_ctrl_typeB())
    for (options, has_warning) in (
        ((; current_limitation), false),
        (grid_following, false),
        ((; grid_following..., current_limitation), true),
        ((; renewable..., current_limitation), true),
    )
        warning = (:warn, Regex("generator-102-1 has a $limiter"))
        sys = frame_inverter(; options...)
        @test_logs (has_warning ? (warning,) : ())... min_level = Logging.Warn begin
            PSID._warn_ignored_models(sys)
        end
    end
end

# The current reference is the current of the converter, 0.79 per unit
@testset "The build refuses a start above $variable of a $(nameof(typeof(limiter)))" for (
    limiter,
    variable,
) in (
    (InstantaneousOutputCurrentLimiter(; Id_max = 0.5, Iq_max = 1.0), "Id"),
    (InstantaneousOutputCurrentLimiter(; Id_max = 1.0, Iq_max = 0.01), "Iq"),
    (MagnitudeOutputCurrentLimiter(; I_max = 0.78), "I"),
    (SaturationOutputCurrentLimiter(; I_max = 0.78, kw = 0.1), "I"),
    (HybridOutputCurrentLimiter(; I_max = 0.78, rv = 0.1, lv = 0.1), "I"),
)
    log, status = build_log(frame_limiter(limiter))
    @test status == PSID.BUILD_FAILED
    outside = "The operating point of generator-102-1 is outside a limit"
    @test occursin("$outside: current reference $variable = ", log)
end

@testset "A start below the limit of the current builds" begin
    status(; kwargs...) = last(build_log(frame_inverter(; kwargs...)))
    @test status(; current_limitation = MagnitudeOutputCurrentLimiter(; I_max = 0.79)) ==
          PSID.BUILT
    # This inner control does not use the limiter.
    @test status(;
        outer_control_gfoll()...,
        inner_control = current_mode_inner(),
        current_limitation = MagnitudeOutputCurrentLimiter(; I_max = 0.1),
    ) == PSID.BUILT
end

@testset "The build refuses a frequency reference in per unit, $name" for (name, build) in (
    ("inverter", frame_inverter),
    ("machine", build_equation_case),
)
    sys = build()
    get_component(DynamicInjection, sys, "generator-102-1").frequency_ref = 1.0
    log, status = build_log(sys)
    @test status == PSID.BUILD_FAILED
    @test occursin("generator-102-1 has frequency_ref = 1.0 Hz", log)
    @test occursin("or correct the frequency of the System", log)
end

@testset "The build refuses a FixedFrequency in per unit" begin
    log, status = build_log(
        frame_inverter(; reference_frame_rotation = FixedFrequency(; frequency = 1.0)),
    )
    @test status == PSID.BUILD_FAILED
    @test occursin("generator-102-1 has FixedFrequency.frequency = 1.0 Hz", log)
    @test occursin("or correct the frequency of the System", log)
end

@testset "A FixedFrequency of $frequency Hz is the nominal speed of its System" for frequency in
                                                                                    (
    50.0,
    60.0,
)
    function build(estimator_frequency)
        frame = FixedFrequency(; frequency = estimator_frequency)
        unit(generator) = equation_inverter(generator; reference_frame_rotation = frame)
        sys = build_equation_case(unit; base_frequency = frequency)
        for device in get_components(DynamicInjection, sys)
            PSY.set_frequency_ref!(device, frequency)
        end
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 0.1))
        @test sim.status == PSID.BUILT
        return sim
    end
    largest_residual(sim, x) = maximum(abs, residual_from(sim, x, 0.0))
    nominal = build(frequency)
    @test largest_residual(nominal, nominal.x0_init) < 1e-8
    # The damping gain is 400 and the time constant is 2 s.
    @test largest_residual(build(1.0001 * frequency), nominal.x0_init) ≈ 400 * 1e-4 / 2 rtol =
        1e-3
end

@testset "A model of 50 Hz in a System of 60 Hz gives one warning" begin
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse/STAB1")
    sys, _ = load_case(
        joinpath(folder, "OMIB_SSS.raw"),
        joinpath(folder, "OMIB_SSS.dyr");
        base_frequency = 60.0,
    )
    get_component(DynamicInjection, sys, "generator-1-1").frequency_ref = 50.0
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    log, status = build_log(sys)
    @test status == PSID.BUILT
    @test count("1 dynamic model has a `frequency_ref` other than", log) == 1
    @test occursin("60.0 Hz", log)
    @test occursin("generator-1-1 has 50.0 Hz", log)
    @test occursin("the reference of the model is 50.0 / 60.0 per unit", log)
    @test_logs (:warn, r"generator-1-1 has 50.0 Hz") match_mode = :any begin
        PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    end
end

@testset "One warning for all the units with another frequency" begin
    sys = build_input_case("psid_test_threebus_marconato")
    units = collect(get_components(DynamicInjection, sys))
    @test length(units) == 2
    for (frequency_ref, warnings) in (
        (60.0, ()),
        (62.9, ()),
        (57.1, ()),
        (63.1, ((:warn, r"^2 dynamic models have .* has 63.1 Hz"),)),
        (50.0, ((:warn, r"^2 dynamic models have .* has 50.0 Hz"),)),
    )
        foreach(unit -> unit.frequency_ref = frequency_ref, units)
        @test_logs warnings... min_level = Logging.Warn PSID._warn_other_frequency(sys)
    end
end

@testset "A FixedFrequency of 50 Hz in a System of 60 Hz gives one warning" begin
    sys = frame_inverter(; reference_frame_rotation = FixedFrequency(; frequency = 50.0))
    @test_logs (
        :warn,
        r"^1 dynamic model has a `FixedFrequency.frequency` other .* generator-102-1 has 50.0 Hz",
    ) min_level = Logging.Warn PSID._warn_other_frequency(sys)
end

@testset "A simulation with console_level = Logging.Error prints nothing" begin
    sys = frame_inverter(;
        outer_control_gfoll()...,
        inner_control = current_mode_inner(),
        current_limitation = MagnitudeOutputCurrentLimiter(; I_max = 1.0),
    )
    folder = mktempdir()
    printed = joinpath(folder, "printed.txt")
    status = open(printed, "w") do io
        redirect_stdio(; stdout = io, stderr = io) do
            # The global logger of the user
            Logging.with_logger(ConsoleLogger(io)) do
                build(folder = mktempdir(); options...) = Simulation(
                    MassMatrixModel,
                    sys,
                    folder,
                    (0.0, 0.1);
                    system_to_file = true,
                    options...,
                )
                console_level = Logging.Error
                sim = build(folder; console_level)
                # The second run builds the simulation again
                execute!(sim, Rodas5P())
                execute!(sim, Rodas5P())
                flush(io)
                # A level of `execute!` is also the level of this build.
                sim = redirect_stdio(build; stdout = devnull, stderr = devnull)
                execute!(sim, Rodas5P(); console_level)
                execute!(sim, Rodas5P(); console_level)
            end
        end
    end
    @test status == PSID.SIMULATION_FINALIZED
    @test read(printed, String) == ""
    log = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test occursin("generator-102-1 has a MagnitudeOutputCurrentLimiter", log)
end

@testset "The build names a Source with a $(nameof(T))" for (T, unit) in (
    (DynamicInverter, equation_inverter),
    (DynamicGenerator, equation_generator(machine_marconato())),
)
    sys = build_equation_case()
    source = add_source!(sys, "unit")
    add_component!(sys, unit(source), source)
    build() = Simulation(ResidualModel, sys, mktempdir(), (0.0, 1.0))
    @test_throws IS.ConflictingInputsError build()
    @test_throws "Source unit has a $(nameof(T))" build()
    @test_throws "Source unit has a $(nameof(T))" get_jacobian(ResidualModel, sys)
end

@testset "Two parts of a unit cannot have a state with the same name" begin
    governor = PSY.DEGOV(;
        T1 = 0.05,
        T2 = 0.5,
        T3 = 0.05,
        K = 1.0,
        T4 = 5.0,
        T5 = 0.2,
        T6 = 0.1,
        Td = 0.0,
    )
    # Three states of the exciter ST8C
    governor.states[3:5] .= (:x_a1, :x_a2, :x_a3)
    exciter = psse_controls("ST8C/ThreeBus_ST8C.dyr").avr
    sys = frame_generator(; avr = exciter, tg = governor)
    build() = Simulation(ResidualModel, sys, mktempdir(), (0.0, 1.0))
    @test_throws IS.ConflictingInputsError build()
    @test_throws "ST8C and DEGOV have states with the same name: x_a1, x_a2, x_a3" build()
end

@testset "The results do not depend on the frame, $name" for (name, build) in FRAME_CASES
    sys = build()
    devices =
        filter(!isnothing, get_dynamic_injector.(get_components(StaticInjection, sys)))
    test_data_of_user(sys)

    frames = (ReferenceBus(), ConstantFrequency(), CenterOfInertia())
    sims = map(frame -> run_load_step(sys, frame), frames)
    test_series_of_model(first(sims))
    runs = read_results.(sims)
    # A frame that turns at constant speed would hide the difference
    speed = last(get_frequency_series(runs[2], "generator-101-1"))
    @test maximum(abs, speed .- 1.0) > 1e-3
    for bus in 101:103
        @test frame_difference(runs, run -> get_voltage_magnitude_series(run, bus)) < 1e-6
    end
    for device in get_name.(filter(has_frequency, devices))
        @test frame_difference(runs, run -> get_frequency_series(run, device)) < 1e-6
    end
    for device in get_name.(devices)
        @test frame_difference(runs, run -> get_activepower_series(run, device)) < 1e-6
        @test frame_difference(runs, run -> get_reactivepower_series(run, device)) < 1e-6
    end
end

@testset "The results do not depend on the base powers, $name" for (name, build) in
                                                                   FRAME_CASES
    sys = build()
    test_same_physics(sys, with_system_base(with_unit_base(sys, 4.0), 50.0))
end

# The initialization replaces `Q_ref`, so only a start without it uses the value of the power flow
@testset "Q_ref without initialization does not depend on the base power of the unit, $name" for name in
                                                                                                 (
    "virtual inertia",
    "DERA",
)
    sys = Dict(FRAME_CASES)[name]()
    references = map((sys, with_unit_base(sys, 4.0))) do system
        options = (initialize_simulation = false,)
        sim = Simulation(MassMatrixModel, system, mktempdir(), (0.0, 1.0); options...)
        return PSID.get_Q_ref.(PSID.get_dynamic_injectors(sim.inputs))
    end
    @test all(q -> abs(q) > 1e-3, first(references))
    @test references[1] ≈ references[2]
end

# One case for each type of device that has its own current function
@testset "The series are those of the model on another base power, $name" for name in (
    "ESST4B with a current",
    "virtual inertia",
    "renewable",
    "DERA",
    "motor with 5 states",
    "motor with 3 states",
    "active load",
    "CSVGN1",
)
    sys = with_system_base(Dict(FRAME_CASES)[name](), 50.0)
    test_series_of_model(run_load_step(sys, ConstantFrequency()))
end

delayed_governor() = PSY.DEGOV(;
    T1 = 0.01,
    T2 = 0.02,
    T3 = 0.2,
    K = 40.0,
    T4 = 0.25,
    T5 = 0.009,
    T6 = 0.0384,
    Td = 0.3,
    P_ref = 0.0,
)

# The output of this stabilizer follows the torque at once
torque_stabilizer(tg) = frame_generator(;
    tg,
    pss = PSY.PSS2A(;
        DUAL_INPUT_PSS...,
        input_code_1 = 4,
        T6 = 0.0,
        M_rtf = 1,
        N_rtf = 1,
        Vst_lim = (-5.0, 5.0),
    ),
)

# A name without the number of the bus
function rename_unit!(sys, device)
    unit = get_component(StaticInjection, sys, get_name(device))
    remove_component!(sys, device)
    name = "unit $(get_number(PSY.get_bus(unit)))"
    PSY.set_name!(sys, unit, name)
    PSY.set_name!(device, name)
    add_component!(sys, device, unit)
    return
end

# Data that is zero switches off a part of a series.
function use_all_parts!(device::DynamicGenerator)
    for component in PSY.get_dynamic_components(device),
        name in (:Kc, :K_lr, :D_turb, :D_T, :D, :Dm)

        hasproperty(component, name) || continue
        iszero(getproperty(component, name)) && setproperty!(component, name, 0.1)
    end
    # The stator current acts on the field supply of an ST8C only with this limit above zero.
    for component in PSY.get_dynamic_components(device)
        hasproperty(component, :VB1_max) && setproperty!(component, :VB1_max, 3.0)
    end
    return
end

# References that the equations of a machine read
reads_speed_reference(::PSY.TurbineGovernorDynamics) = false
reads_speed_reference(
    ::Union{
        PSY.TGSimple,
        PSY.TGTypeI,
        PSY.TGTypeII,
        PSY.HydroTurbineGov,
        PSY.WPIDHY,
        PSY.PIDGOV,
        PSY.HYG3,
        PSY.HYGOV4,
        PSY.HYGOVR,
    },
) = true
reads_power_reference(::PSY.TurbineGovernorDynamics) = true
reads_power_reference(::PSY.DEGOV) = false
reads_power_reference(::PSY.PowerSystemStabilizerDynamics) = false
# Input 4 is the difference between the mechanical torque and P_ref.
reads_power_reference(pss::PSY.PSS2A) =
    4 in (PSY.get_input_code_1(pss), PSY.get_input_code_2(pss))
reads_voltage_reference(::PSY.SynchronousMachineDynamics) = true
reads_voltage_reference(::PSY.BaseMachine) = false
get_read_references(device::DynamicGenerator) = (
    V_ref = reads_voltage_reference(PSY.get_synchronous_machine_dynamics(device)),
    P_ref = reads_power_reference(PSY.get_turbine_governor_dynamics(device)) ||
            reads_power_reference(PSY.get_power_system_stabilizer_dynamics(device)),
    ω_ref = reads_speed_reference(PSY.get_turbine_governor_dynamics(device)),
)

# Each series before and after the changes must be the output of the model with the references of
# that time. All the changes are at 0.5 s.
function test_series_after_changes(sys, solver)
    run(events) = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), events)
    signals = (:V_ref => 0.01, :P_ref => 1e-3, :ω_ref => 1e-3)
    start = get_setpoints(run(PSID.Perturbation[]))
    sim = run([
        ControlReferenceChange(
            0.5,
            device,
            signal,
            start[get_name(device)][String(signal)] + step,
        ) for device in get_components(DynamicGenerator, sys) for
        (signal, step) in signals
    ])
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    for device in get_components(DynamicGenerator, sys),
        (signal, is_read) in pairs(get_read_references(device))

        text = "Device $(get_name(device)): the ControlReferenceChange at 0.5 s sets :$signal, which has no effect"
        @test occursin(text, log) == !is_read
    end
    @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    solution = get_solution(results)
    n_before = findfirst(==(0.5), solution.t)
    @test solution.t[n_before + 1] == 0.5
    test_series_of_changes(sim, results, n_before, start, signals)
    # A series holds for any states. These go over the limits, which a run does not reach.
    rng = PSID.Random.Xoshiro(1)
    for (k, u) in enumerate(solution.u)
        # The two points of the event have the same differential states.
        k == n_before + 1 && continue
        u .+= (0.01, 0.3, 3.0, 100.0)[mod1(k, 4)] .* randn(rng, length(u))
    end
    solution.u[n_before + 1] .= solution.u[n_before]
    test_series_of_changes(sim, results, n_before, start, signals)
    return
end

function test_series_of_changes(sim, results, n_before, start, signals)
    solution = get_solution(results)
    history(p, t; idxs) = solution(max(t, 0.0); idxs = idxs)
    for wrapper in PSID.get_dynamic_injectors(sim.inputs)
        name = get_name(wrapper)
        after = Dict(signal => getfield(wrapper, signal)[] for (signal, _) in signals)
        outputs = map(eachindex(solution.t)) do k
            for (signal, _) in signals
                getfield(wrapper, signal)[] =
                    k > n_before ? after[signal] : start[name][String(signal)]
            end
            x, t = solution.u[k], solution.t[k]
            return PSID._evaluate_device(wrapper, sim.inputs, x; history, t)
        end
        for (series, output) in model_outputs(PSID.get_device(wrapper)),
            unique_timestamps in (true, false)

            t, saved = series(results, name; unique_timestamps)
            # The unique times have the first point of an event.
            points =
                if unique_timestamps
                    setdiff(eachindex(solution.t), n_before + 1)
                else
                    eachindex(solution.t)
                end
            @test t == solution.t[points]
            @test all(isapprox.(saved, output.(outputs[points]); rtol = 1e-8, atol = 1e-8))
        end
        # The next call starts from the references of the end of the run.
        foreach(((signal, _),) -> getfield(wrapper, signal)[] = after[signal], signals)
    end
    return
end

@testset "The series follow the changes of the references" begin
    solvers = Dict("delayed torque" => MethodOfSteps(Rodas5P()))
    torque_cases = [
        "delayed torque" => () -> torque_stabilizer(delayed_governor()),
        "torque that follows the frequency reference" =>
            () -> torque_stabilizer(tg_type2()),
    ]
    @testset "$name" for (name, build) in [FRAME_CASES; torque_cases]
        sys = build()
        generators = collect(get_components(DynamicGenerator, sys))
        # With an inverter, the only generator has no controls.
        length(generators) < 2 && continue
        foreach(use_all_parts!, generators)
        foreach(device -> rename_unit!(sys, device), generators)
        test_series_after_changes(sys, get(solvers, name, Rodas5P()))
    end
end

@testset "The speed of a unit is zero after its trip, $name" for (name, build) in (
    ("machine", build_equation_case),
    ("virtual inertia", frame_inverter),
    ("droop", () -> frame_inverter(; outer_control_droop()...)),
    ("oscillator", () -> frame_inverter(; outer_voc()..., filter = filt_voc())),
)
    sys = build()
    device = get_component(DynamicInjection, sys, "generator-102-1")
    sim =
        Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 0.5),
            GeneratorTrip(0.1, device),
        )
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    for options in ((;), (; unique_timestamps = false), (; dt = 0.01))
        t, ω = get_frequency_series(read_results(sim), get_name(device); options...)
        @test all(iszero, ω[t .> 0.1])
        @test all(≈(1.0; atol = 0.01), ω[t .< 0.1])
    end
end

@testset "The sparse Jacobian of $name" for (name, build) in FRAME_CASES
    sys = build()
    # Both models have the same Jacobian. Only the mass matrix one takes a governor with a delay.
    model = isempty(PSID.get_system_delays(sys)) ? ResidualModel : MassMatrixModel
    sim = Simulation(
        model,
        sys,
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.AboveMaxLevel,
    )
    @test sim.status == PSID.BUILT
    test_jacobians(sim)
end

@testset "The frame cases have all the components with equations" begin
    accepted = types_with_equations(package_methods)
    # These have an infinite source, and their own test files run them in two frames.
    own_frame_cases = [
        "REGC_C and REEC_D" => () -> reec_case(reec_parameters()),
        "battery plant control" => () -> bess_case(bess_parameters()),
    ]
    for (_, build) in [FRAME_CASES; own_frame_cases],
        unit in get_components(StaticInjection, build())

        device = get_dynamic_injector(unit)
        isnothing(device) || setdiff!(accepted, component_types(typeof(device)))
    end
    # An infinite source always gives a constant frame
    @test accepted == Set([PeriodicVariableSource])
end

# This load step takes the current to the limit
@testset "The saturation limiter is the hybrid one with a resistance" begin
    saturation = SaturationOutputCurrentLimiter(; I_max = 1.0, kw = 0.1)
    hybrid = HybridOutputCurrentLimiter(; I_max = 1.0, rv = 0.1, lv = 0.0)
    run(limiter, frame) =
        read_results(run_load_step(frame_limiter(limiter), frame; load_step = 3.0))
    limited = run(saturation, ConstantFrequency())
    power(run) = get_activepower_series(run, "generator-102-1")
    difference(other) = frame_difference((limited, other), power)
    @test difference(run(nothing, ConstantFrequency())) > 1e-2
    @test difference(run(hybrid, ConstantFrequency())) < 1e-6
    @test difference(run(saturation, ReferenceBus())) < 1e-6
end

function run_equation_case(sys, perturbations...; kwargs...)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, perturbations);
        kwargs...,
    )
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

# A shunt of resistance and reactance `z` (pu) at a bus from `t_on` to `t_off`
function shunt_fault(sys, bus, z, t_on, t_off)
    ybus = PSID.PNM.Ybus(sys; include_constant_impedance_loads = false)
    faulted = copy(ybus.data)
    ix = PSID.PNM.get_bus_lookup(ybus)[bus]
    faulted[ix, ix] += 1 / z
    return NetworkSwitch(t_on, faulted), NetworkSwitch(t_off, ybus)
end

const CURRENT_MACHINES = Dict(
    "OneDOneQMachine" => machine_oneDoneQ,
    "SauerPaiMachine" => machine_sauerpai,
    "MarconatoMachine" => machine_marconato,
    "SimpleMarconatoMachine" => machine_simple_marconato,
    "AndersonFouadMachine" => machine_anderson,
    "SimpleAFMachine" => machine_simple_anderson,
    "RoundRotorExponential" => machine_genrou,
    "RoundRotorQuadratic" => () -> psse_controls("GENROU/ThreeBus_GENROU.dyr").machine,
    "SalientPoleQuadratic" => () -> psse_controls("GENSAL/ThreeBus_GENSAL.dyr").machine,
    "SalientPoleExponential" => machine_salient_pole,
)

# The machine is the only device at its bus. The fault is a shunt at this bus.
@testset "The terminal current is that of the network, $name, $(nameof(typeof(frame)))" for (
        name,
        build,
    ) in CURRENT_MACHINES,
    frame in (ReferenceBus(), ConstantFrequency())

    # The unit has another base power than the system
    unit = function (generator)
        PSY.rebase_component!(generator, 80.0)
        return equation_generator(build())(generator)
    end
    sys = build_equation_case(unit)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 0.5),
        collect(shunt_fault(sys, 102, 0.02 + 0.1im, 0.1, 0.2));
        frequency_reference = frame,
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    solution = read_results(sim).solution
    is_unit(device) = PSY.get_name(device) == "generator-102-1"
    wrapper = only(filter(is_unit, PSID.get_dynamic_injectors(sim.inputs)))
    @test PSY.get_base_power(wrapper) == 80.0
    n = PSID.get_bus_count(sim.inputs)
    bus = PSID.get_bus_ix(wrapper)
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false).data
    ix = PNM.get_bus_lookup(PNM.Ybus(sys))[102]
    currents = ComplexF64[]
    for t in (0.0, 0.05, 0.11, 0.15, 0.19, 0.21, 0.3, 0.5)
        x = solution(t)
        V = complex.(x[1:n], x[(n + 1):(2n)])
        inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
        inner_vars[PSID.VR_gen_var], inner_vars[PSID.VI_gen_var] =
            real(V[bus]), imag(V[bus])
        states = x[PSID.get_ix_range(wrapper)]
        current = PSID._terminal_current(states, inner_vars, wrapper)
        fault = 0.1 < t < 0.2 ? V[bus] / (0.02 + 0.1im) : 0.0im
        network = sum(ybus[ix, k] * V[k] for k in 1:n) + fault
        @test 80.0 / PSY.get_base_power(sys) * current ≈ network atol = 1e-6
        push!(currents, current)
    end
    # The fault changes the current
    @test abs(currents[4] - currents[1]) > 0.5
end

const SATURATED_EXCITERS = (
    EXAC1(;
        Tr = 0.0,
        Tb = 0.0,
        Tc = 0.0,
        Ka = 400.0,
        Ta = 0.02,
        Vr_lim = (-8.0, 8.0),
        Te = 0.8,
        Kf = 0.03,
        Tf = 1.0,
        Kc = 0.2,
        Kd = 0.38,
        Ke = 1.0,
        E_sat = (3.0, 4.0),
        Se = (0.03, 0.1),
    ),
    ESAC1A(;
        Tr = 0.0,
        Tb = 1.0,
        Tc = 1.0,
        Ka = 400.0,
        Ta = 0.02,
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
    ),
)

saturation_at(device, x) = PSID.saturation_function(device, x)
saturation_at(avr::EXAC1, x) = PSID.dc_exciter_saturation(avr, x) / x

@testset "No saturation below the threshold: $(nameof(typeof(device)))" for device in (
    RoundRotorQuadratic(;
        R = 0.0,
        Td0_p = 7.4,
        Td0_pp = 0.03,
        Tq0_p = 0.06,
        Tq0_pp = 0.033,
        Xd = 0.8979,
        Xq = 0.646,
        Xd_p = 0.2995,
        Xq_p = 0.646,
        Xd_pp = 0.23,
        Xl = 0.1,
        Se = (0.1, 0.8),
    ),
    SalientPoleQuadratic(;
        R = 0.0,
        Td0_p = 7.4,
        Td0_pp = 0.03,
        Tq0_pp = 0.033,
        Xd = 0.8979,
        Xq = 0.646,
        Xd_p = 0.2995,
        Xd_pp = 0.23,
        Xl = 0.1,
        Se = (0.1, 0.8),
    ),
    SATURATED_EXCITERS...,
)
    A, B = PSY.get_saturation_coeffs(device)
    @test A > 0 && B > 0
    for x in (0.2, 0.5, A)
        @test saturation_at(device, x) == 0
    end
    @test saturation_at(device, 1.2 * A) ≈ B * (0.2 * A)^2 / (1.2 * A)
    # The function and its slope have no jump at the threshold
    slope(x) = PSID.ForwardDiff.derivative(y -> saturation_at(device, y), x)
    @test slope(A) == 0
    @test saturation_at(device, A + 1e-8) < 1e-6
    @test abs(slope(A + 1e-8)) < 1e-6
end

@testset "$(nameof(typeof(avr))) below its threshold" for avr in SATURATED_EXCITERS
    linear = deepcopy(avr)
    PSY.set_Se!(linear, (0.0, 0.0))
    PSY.set_saturation_coeffs!(linear, (0.0, 0.0))
    sims = map((avr, linear)) do exciter
        return run_load_step(frame_generator(; avr = exciter), ReferenceBus())
    end
    Ve(run) = get_state_series(run, ("generator-102-1", :Ve))
    runs = read_results.(sims)
    @test maximum(last(Ve(first(runs)))) < first(PSY.get_saturation_coeffs(avr))
    @test sims[1].x0_init ≈ sims[2].x0_init atol = 1e-10
    @test frame_difference(runs, Ve) < 1e-6
end

@testset "Fault near a machine with saturation" begin
    machine = RoundRotorQuadratic(;
        R = 0.0,
        Td0_p = 8.0,
        Td0_pp = 0.03,
        Tq0_p = 0.4,
        Tq0_pp = 0.05,
        Xd = 1.8,
        Xq = 1.7,
        Xd_p = 0.3,
        Xq_p = 0.55,
        Xd_pp = 0.25,
        Xl = 0.2,
        Se = (0.1, 0.8),
    )
    sys = build_equation_case(equation_generator(machine))
    sim = run_equation_case(sys, shunt_fault(sys, 102, 0.01im, 0.1, 0.25)...)
    results, name = read_results(sim), "generator-102-1"
    times, I_fd = get_field_current_series(results, name)
    P = get_activepower_series(results, name)[2]
    Q = get_reactivepower_series(results, name)[2]
    V = get_voltage_magnitude_series(results, 102)[2]
    eq_p, ψ_kd = (get_state_series(results, (name, state))[2] for state in (:eq_p, :ψ_kd))
    δ = get_state_series(results, (name, :δ))[2]
    θ = get_voltage_angle_series(results, 102)[2]
    ix = findall(t -> 0.15 <= t <= 0.24, times)
    # The current of the d axis from the results, and the field current of the linear machine
    base_ratio =
        PSY.get_base_power(sys) /
        PSY.get_base_power(get_component(ThermalStandard, sys, name))
    current = base_ratio .* complex.(P, -Q) ./ V .* cis.(θ .- δ .+ pi / 2)
    Xd, Xd_p, Xd_pp, Xl = 1.8, 0.3, 0.25, 0.2
    γ_d2 = (Xd_p - Xd_pp) / (Xd_p - Xl)^2
    I_d = real.(current)
    linear = @. eq_p + (Xd - Xd_p) * (I_d + γ_d2 * (eq_p - ψ_kd - (Xd_p - Xl) * I_d))
    @test length(ix) > 5
    @test maximum(abs, I_fd[ix] - linear[ix]) < 1e-6
end

# A renewable plant at bus 103 and an infinite source. Returns also its power flow.
function build_plant_case()
    sys, power_flow =
        load_case(joinpath(TEST_FILES_DIR, "data_tests/ThreeBusRenewable_RENA.raw"))
    add_source_to_ref(sys)
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    plant = only(get_components(Generator, sys))
    add_component!(sys, equation_renewable(outer_control_TypeAB())(plant), plant)
    return sys, power_flow
end

const REGCA_CONVERTERS = (
    (converter_regca, filt_current()),
    (
        converter_regca_voltage,
        LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.0, lg = 0.2, rg = 0.01),
    ),
)

# A plant with rate limits of 2 pu/s for the active current, and -3 and 3 pu/s for the reactive one
function build_rate_limit_case(make_converter, converter_filter)
    sys, power_flow = build_plant_case()
    unit = only(get_components(PSY.DynamicInverter, sys))
    converter = make_converter()
    PSY.set_Rrpwr!(converter, 2.0)
    PSY.set_Iqr_lims!(converter, (min = -3.0, max = 3.0))
    limited = PSY.DynamicInverter(
        get_name(unit),
        60.0,
        converter,
        PSY.get_active_power_control(unit),
        PSY.get_reactive_power_control(unit),
        PSY.get_inner_control(unit),
        PSY.get_dc_source(unit),
        PSY.get_reference_frame_rotation(unit),
        converter_filter,
    )
    plant = only(get_components(Generator, sys))
    PSY.remove_component!(sys, unit)
    add_component!(sys, limited, plant)
    return sys, power_flow
end

# Rates of the states `Ip`, `Iq` and `Vmeas` of a REGCA at a voltage of 1 pu, and its inner variables
function regca_outputs(wrapper, x, Ip_cmd, Iq_cmd)
    device = PSID.get_device(wrapper)
    names = PSY.get_states(wrapper)
    ix = PSID.get_local_state_ix(wrapper, typeof(PSY.get_converter(wrapper)))
    states, ode = (zeros(eltype(x), length(names)) for _ in 1:2)
    states[ix] = x
    states[names .== :Vr_lag] .= 1.0
    inner_vars = zeros(eltype(x), PSID.get_inner_vars_count(device))
    inner_vars[PSID.Vr_filter_var] = inner_vars[PSID.Vr_inv_var] = 1.0
    inner_vars[PSID.Id_ic_var], inner_vars[PSID.Iq_ic_var] = Ip_cmd, Iq_cmd
    PSID.mdl_converter_ode!(states, ode, inner_vars, wrapper, nothing, 0.0)
    return ode[ix], inner_vars
end
regca_rates(args...) = first(regca_outputs(args...))

# `Rrpwr` limits a current that goes away from zero, and each of `Iqr_lims` one direction for one
# sign of the reactive power at the start (EPRI 3002027129, 2023, section 4.1; WECC memo Rev27b).
@testset "The rate limits of $(nameof(typeof(make_converter()))) are in pu/s" for (
    make_converter,
    converter_filter,
) in REGCA_CONVERTERS
    sys, power_flow = build_rate_limit_case(make_converter, converter_filter)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0); power_flow)
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    converter = PSY.get_converter(wrapper)
    T_g = PSY.get_T_g(converter)
    function rates(Ip, Iq, Ip_cmd, Iq_cmd, Q0)
        PSY.set_Q_ref!(converter, Q0)
        return regca_rates(wrapper, [Ip, Iq, 1.0], Ip_cmd, Iq_cmd)
    end
    for (Ip, Ip_cmd, rate) in (
        (0.5, 0.51, 0.01 / T_g),
        (0.5, 0.9, 2.0),
        (0.0, 0.9, 2.0),
        (0.5, 0.1, -0.4 / T_g),
        # A current that changes its sign has no limit until zero.
        (0.1, -0.9, -1.0 / T_g),
        # The limit has no jump there.
        (1e-6, -0.9, -2.0),
        (0.0, -0.9, -2.0),
        (-1e-9, -0.9, -2.0),
        (-0.5, -0.9, -2.0),
        (-0.5, -0.1, 0.4 / T_g),
    )
        @test first(rates(Ip, 0.0, Ip_cmd, 0.0, 0.1)) ≈ rate
    end
    for (Q0, Iq_cmd, rate) in (
        (0.1, 0.5, 3.0),
        (0.1, -0.5, -0.5 / T_g),
        # No document names zero, and the rounding of the power flow must not select a side.
        (0.0, 0.5, 0.5 / T_g),
        (1e-9, 0.5, 0.5 / T_g),
        (-1e-9, -0.5, -0.5 / T_g),
        (-0.1, 0.5, 0.5 / T_g),
        (-0.1, -0.5, -3.0),
    )
        @test rates(0.5, 0.0, 0.5, Iq_cmd, Q0)[2] ≈ rate
    end

    # A battery starts to charge from zero, and the solver passes the corner of the limit.
    charge!(dx, x, p, t) = dx .= regca_rates(wrapper, x, -0.5, 0.0)
    problem = PSID.SciMLBase.ODEProblem(charge!, [0.0, 0.0, 1.0], (0.0, 1.0))
    x = PSID.SciMLBase.solve(problem, Rodas5P(); abstol = 1e-8, reltol = 1e-8)
    @test PSID.SciMLBase.successful_retcode(x)
    @test first(x(0.1)) ≈ -0.2 atol = 1e-6
end

@testset "The active current of $(nameof(typeof(make_converter()))) rises at Rrpwr in a fault" for (
        make_converter,
        converter_filter,
    ) in REGCA_CONVERTERS,
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    sys, power_flow = build_rate_limit_case(make_converter, converter_filter)
    fault = shunt_fault(sys, 103, 0.05im, 0.1, 0.25)
    sim = Simulation(
        model,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, fault);
        power_flow,
    )
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    name = get_name(only(get_components(PSY.DynamicInverter, sys)))
    ts, Ip = get_state_series(read_results(sim), (name, :Ip))
    rate = diff(Ip) ./ diff(ts)
    # The control asks for the same power at a low voltage.
    @test maximum(Ip) > first(Ip) + 0.05
    # Two points at the time of an event have no rate.
    @test maximum(filter(isfinite, rate)) ≈ 2.0 atol = 1e-3
end

# A storage unit at rest that begins to charge crosses zero at the first step.
@testset "The rate limit of DERA has no jump at zero, Freq_Flag = $freq_flag" for freq_flag in
                                                                                  (0, 1)
    sys = frame_device(add_dera!; freq_flag)
    generator = get_component(ThermalStandard, sys, "unit")
    PSY.set_active_power_setpoint!(generator, 0.0 * u"CU")
    unit = get_component(PSY.AggregateDistributedGenerationA, sys, "unit")
    PSY.set_Gen_Flag!(unit, false)
    PSY.set_Pf_Flag!(unit, false)
    PSY.set_rrpwr!(unit, 2.0)
    PSY.set_P_lim!(unit, (min = -1.1, max = 1.1))
    PSY.set_Tpord!(unit, 0.0)
    PSY.set_dP_lim!(unit, (min = -Inf, max = Inf))
    charge = ControlReferenceChange(0.1, unit, :P_ref, -0.5)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), charge)
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, "unit")
    ix = PSID.get_global_index(wrapper)
    n = findfirst(==(ix[:Ip]), PSID.get_ix_range(wrapper))
    function rate(Ip, Ip_cmd)
        x = copy(sim.x0_init)
        x[ix[:Ip]] = Ip
        # The current follows `P_ref`, or the state `Pord` of the frequency control.
        P = Ip_cmd * x[ix[:Vmeas]]
        PSID.set_P_ref(wrapper, P)
        freq_flag == 1 && (x[ix[:dPord]] = x[ix[:Pord]] = P)
        return PSID._evaluate_device(wrapper, sim.inputs, x).ode[n]
    end
    T_g = PSY.get_Tg(unit)
    for (Ip, Ip_cmd, expected) in (
        (0.5, 0.9, 2.0),
        (0.0, 0.9, 2.0),
        (0.5, 0.1, -0.4 / T_g),
        (0.1, -0.9, -1.0 / T_g),
        (1e-6, -0.9, -2.0),
        (0.0, -0.9, -2.0),
        (-1e-9, -0.9, -2.0),
        (-0.5, -0.9, -2.0),
        (-0.5, -0.1, 0.4 / T_g),
    )
        @test rate(Ip, Ip_cmd) ≈ expected
    end
    PSID.set_P_ref(wrapper, 0.0)
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    _, Ip = get_state_series(read_results(sim), ("unit", :Ip))
    @test last(Ip) < -0.4
end

@testset "The power factor of DERA at zero active power, Freq_Flag = $freq_flag" for freq_flag in
                                                                                     (0, 1)
    sys = frame_device(add_dera!; freq_flag)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, "unit")
    unit = PSID.get_device(wrapper)
    static = get_component(ThermalStandard, sys, "unit")
    op = PSID.OperatingPoint(nothing, sys)
    function start(P, Q)
        op.powers[(ThermalStandard, "unit")] = (P, Q)
        return PSID.initialize_dynamic_device!(wrapper, static, op, zeros(1))
    end
    @test all(isfinite, start(0.0, 0.0))
    @test PSY.get_Pfa_ref(unit) == 0.0
    start(0.2, 0.1)
    @test tan(PSY.get_Pfa_ref(unit)) ≈ 0.5
    @test_throws "Device unit" start(0.0, 0.1)
    # The reactive power control does not use the angle.
    PSY.set_Pf_Flag!(unit, false)
    @test all(isfinite, start(0.0, 0.1))
    @test isfinite(PSY.get_Pfa_ref(unit))
end

# LVPL is the upper limit of the state that also has the rate limit (EPRI 3002027129, 2023,
# Figure 4-1), so the current follows it down and returns with `Rrpwr`.
@testset "LVPL limits the state of $(nameof(typeof(make_converter())))" for (
    make_converter,
    converter_filter,
) in REGCA_CONVERTERS
    sys, power_flow = build_rate_limit_case(make_converter, converter_filter)
    unit = only(get_components(PSY.DynamicInverter, sys))
    converter = PSY.get_converter(unit)
    PSY.set_Lvpl_sw!(converter, 1)
    limit(V) = PSID.get_LVPL_gain(
        V,
        PSY.get_Zerox(converter),
        PSY.get_Brkpt(converter),
        PSY.get_Lvpl1(converter),
    )
    build(model, faults...) =
        Simulation(model, sys, mktempdir(), (0.0, 1.0), faults...; power_flow)
    wrapper = only(PSID.get_dynamic_injectors(build(MassMatrixModel).inputs))
    T_g, V = PSY.get_T_g(converter), 0.65
    LVPL = limit(V)
    rate(Ip, Ip_cmd) = first(regca_rates(wrapper, [Ip, 0.0, V], Ip_cmd, 0.0))
    @test rate(LVPL - 0.1, 0.9) ≈ 2.0
    @test rate(LVPL, 0.9) ≈ 0.0 atol = 1e-12
    @test rate(LVPL + 0.1, 0.9) < -5.0
    @test rate(LVPL + 0.1, 0.1) <= (0.1 - LVPL - 0.1) / T_g + 1e-9
    @test rate(-0.5, -0.9) ≈ -2.0

    # With `Ip` at the limit, the limit pulls the state with its gain, and the output still moves with
    # the state. The output is a current or a voltage. The states are in one chunk each, or all in one.
    function rate_and_outputs(x)
        rates, inner_vars = regca_outputs(wrapper, x, 0.9, 0.0)
        return [rates[1], inner_vars[PSID.Ir_cnv_var], inner_vars[PSID.Vi_cnv_var]]
    end
    slope = PSY.get_Lvpl1(converter) / (PSY.get_Brkpt(converter) - PSY.get_Zerox(converter))
    for N in (1, 3)
        jacobian(Ip) =
            let x = [Ip, 0.0, V], chunk = PSID.ForwardDiff.Chunk(N)
                config = PSID.ForwardDiff.JacobianConfig(rate_and_outputs, x, chunk)
                PSID.ForwardDiff.jacobian(rate_and_outputs, x, config)
            end
        J = jacobian(LVPL)
        @test J[1, :] ≈ [-1.0, 0.0, slope] / PSID.LIMIT_RETURN_TIME
        @test J[2:3, :] == jacobian(LVPL - 0.1)[2:3, :]
        @test !iszero(J[2:3, 1]) && iszero(J[2:3, 3])
    end

    faults = collect(PSID.Perturbation, shunt_fault(sys, 103, 0.05im, 0.1, 0.4))
    for (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))
        sim = build(model, faults)
        @test execute!(sim, solver; saveat = 0.002) == PSID.SIMULATION_FINALIZED
        series(state) = get_state_series(read_results(sim), (get_name(unit), state))
        (ts, Ip), (_, Vmeas) = series(:Ip), series(:Vmeas)
        I = min.(Ip, limit.(Vmeas))
        # The limit acts in the fault.
        @test any(I .≈ limit.(Vmeas))
        rates = diff(I) ./ diff(ts)
        @test maximum(filter(isfinite, rates)) ≈ 2.0 atol = 0.02
    end
end

@testset "REGCA1 current at low voltage" begin
    points = PSY.get_Lv_pnts(converter_regca())
    gain(V) = PSID.get_LV_current_gain(V, points.min, points.max)
    @test gain(0.4) == 0
    @test gain(0.5) ≈ 0 atol = 1e-12
    @test gain(0.7) ≈ 0.5
    @test gain(0.9) ≈ 1
    @test gain(1.0) == 1
    # Equal points make a step
    for low_voltage_gain in
        (PSID.get_LV_current_gain, (V, a, b) -> PSID.get_LVPL_gain(V, a, b, 1.0))
        @test low_voltage_gain.([0.79, 0.8, 0.81], 0.8, 0.8) == [0, 1, 1]
    end

    # A plant that produces power does not take power from the network in a voltage dip
    sys, power_flow = build_plant_case()
    source = only(get_components(Source, sys))
    dip = periodic_source(source)
    PSY.set_internal_voltage_frequencies!(dip, [pi])
    PSY.set_internal_voltage_coefficients!(dip, [(-0.25, 0.0)])
    PSY.set_internal_angle_coefficients!(dip, [(0.0, 0.0)])
    add_component!(sys, dip, source)
    # Half a period: the voltage falls below the upper point and returns
    results = read_results(run_equation_case(sys; power_flow))
    V = get_voltage_magnitude_series(results, 103)[2]
    P = get_activepower_series(results, "generator-103-1")[2]
    @test V[1] > points.max
    @test points.min < minimum(V) < 0.85
    @test all(P .> 0)
    # The power has no jump where the voltage crosses the point
    @test maximum(abs, diff(P)) < 0.05

    # The same in a voltage step to 0.66 pu
    sys, power_flow = build_plant_case()
    step = shunt_fault(sys, 103, 0.15im, 0.1, 0.4)
    results = read_results(run_equation_case(sys, step...; power_flow))
    V = get_voltage_magnitude_series(results, 103)[2]
    P = get_activepower_series(results, "generator-103-1")[2]
    @test points.min < minimum(V) < 0.7
    @test all(P .> 0)
end

# One case for each exciter, from the names in `FRAME_CASES`
const EXCITER_CASES = (
    "BaseMachine",
    "AVRSimple",
    "AVRTypeI",
    "AVRTypeII",
    "ESST1A",
    "ST6B",
    "ThreeBus_ESAC1A_SAT.dyr",
    "ThreeBus_SCRX_withSwitch.dyr",
    "ThreeBus_SEXS.dyr",
    "ThreeBus_ST8C.dyr",
    "EXAC1/TVC_System.dyr",
    "EXST1/TVC_System.dyr",
    "IEEET1",
    "ESDC1A",
    "ESDC2A",
    "ESAC6A",
    "ESAC8B",
    "ESST4B",
    "EXAC1A",
    "EXAC2",
    "EXPIC1",
    "EX4VSA",
    "ESST3A",
    "ESAC7C",
    "ESST4C",
    "REXS",
)

# The signal of a PSSFixed only moves the voltage reference, so the run is the same without it
@testset "A constant stabilizer signal with an exciter" begin
    exciters = Set{Type}()
    function run_with_signal(name, V_pss, PSS_flags)
        sys = Dict(FRAME_CASES)[name]()
        device = get_component(DynamicGenerator, sys, "generator-102-1")
        avr = PSY.get_excitation_system_dynamics(device)
        push!(exciters, Base.typename(typeof(avr)).wrapper)
        PSS_flags == 2 && PSY.set_PSS_flags!(avr, 2)
        PSY.set_V_pss!(PSY.get_power_system_stabilizer_dynamics(device), V_pss)
        return run_load_step(sys, ReferenceBus())
    end
    cases = ((map(name -> (name, 1), EXCITER_CASES))..., ("ESST1A", 2))
    @testset "$name, PSS_flags = $PSS_flags" for (name, PSS_flags) in cases
        sims = map(V_pss -> run_with_signal(name, V_pss, PSS_flags), (0.0, 0.01))
        test_series_of_model(last(sims))
        runs = read_results.(sims)
        for series in (
            r -> get_voltage_magnitude_series(r, 102),
            r -> get_state_series(r, ("generator-102-1", :δ)),
            r -> get_field_current_series(r, "generator-102-1"),
        )
            @test frame_difference(runs, series) < 1e-6
        end
        signal = last(get_pss_output_series(last(runs), "generator-102-1"))
        @test all(signal .== 0.01)
    end
    accepted = mapreduce(union, package_methods(PSID.mdl_avr_ode!)) do method
        return component_types(method.sig)
    end
    @test filter(T -> T <: PSY.ExcitationSystemDynamics, accepted) == exciters
end

# Exciters that use the field current of the machine. An SCRX uses it only with `rc_rfd`.
const FIELD_CURRENT_EXCITERS = (
    "ESST1A",
    "ST6B",
    "ThreeBus_ESAC1A_SAT.dyr",
    "ThreeBus_SCRX_withRcRfd.dyr",
    "ThreeBus_ST8C.dyr",
    "EXAC1/TVC_System.dyr",
    "EXST1/TVC_System.dyr",
    "ESAC6A",
    "ESST4B",
    "EXAC1A",
    "EXAC2",
    "EXPIC1",
    "EX4VSA",
    "ESST3A",
    "ESAC7C",
    "ESST4C",
    "REXS",
)
const TERMINAL_CURRENT_EXCITERS = (
    "ESST4B with a current",
    "EXPIC1 with a current",
    "ST8C with a current",
    "ESAC7C, compound source",
    "REXS, compounding",
)

function case_exciter(name)
    unit = get_component(DynamicGenerator, Dict(FRAME_CASES)[name](), "generator-102-1")
    use_all_parts!(unit)
    return PSY.get_excitation_system_dynamics(unit)
end

@testset "The exciters that read the field current" begin
    names = setdiff(EXCITER_CASES, ("BaseMachine", "ThreeBus_SCRX_withSwitch.dyr"))
    readers = filter([names; "ThreeBus_SCRX_withRcRfd.dyr"]) do name
        block = avr_block(case_exciter(name))
        rates(x, Ifd) = avr_rates(block.wrapper, block.ix, x, block.V_ref, 1.0, Ifd)
        rng = PSID.Random.Xoshiro(1)
        # Some exciters use the current only at a limit, or only below zero.
        return any(1:50) do _
            # A state of a disabled block has the index zero, and stays at zero
            x = block.x0 .+ 10 .* randn(rng, length(block.x0)) .* (block.ix .> 0)
            return !allequal(map(Ifd -> rates(x, Ifd), (-1.0, 1.0, 4.0)))
        end
    end
    @test Set(readers) == Set(FIELD_CURRENT_EXCITERS)
end

# The Jacobian of an exciter then has the states of the machine and the voltage of the bus.
@testset "The Jacobian of $exciter with the currents of $machine" for machine in (
        "OneDOneQMachine",
        "SauerPaiMachine",
        "AndersonFouadMachine",
        "SimpleAFMachine",
        "MarconatoMachine",
        "SimpleMarconatoMachine",
    ),
    exciter in (FIELD_CURRENT_EXCITERS..., TERMINAL_CURRENT_EXCITERS...)

    # Every exciter with one machine, and every machine with one exciter
    machine == "SauerPaiMachine" || exciter == "EXPIC1 with a current" || continue
    unit = get_component(DynamicGenerator, Dict(FRAME_CASES)[machine](), "generator-102-1")
    sys = frame_generator(;
        machine = PSY.get_synchronous_machine_dynamics(unit),
        avr = case_exciter(exciter),
    )
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.AboveMaxLevel,
    )
    @test sim.status == PSID.BUILT
    test_jacobians(sim)
end

# Plant controller REPCA from its block diagram: a PI controller with a limited output, whose
# integrator holds at a limit, and a filter. States: integrator, filter
function repca_diagram!(du, x, (error, K_p, K_i, (y_min, y_max), T), t)
    e = error(t)
    y = K_p * e + K_i * x[1]
    is_held = (y >= y_max && e > 0.0) || (y <= y_min && e < 0.0)
    du[1] = is_held ? 0.0 : e
    du[2] = (clamp(y, y_min, y_max) - x[2]) / T
    return
end

@testset "The $side limits of the plant controller, $(nameof(typeof(solver)))" for (
        model,
        solver,
    ) in (
        (ResidualModel, IDA()),
        (MassMatrixModel, Rodas5P()),
    ),
    (side, direction) in (("upper", 1), ("lower", -1))

    outer = outer_control_TypeAB_FreqFlag()
    active, reactive = outer
    PSY.set_fe_lim!(active, (min = -0.3, max = 0.3))
    PSY.set_K_p!(reactive, 1.0)
    PSY.set_K_i!(reactive, 20.0)
    PSY.set_Q_lim!(reactive, (min = -0.3, max = 0.3))
    sys = build_equation_case(equation_renewable(outer))
    name = "generator-102-1"
    unit = get_component(DynamicInverter, sys, name)
    start = Simulation(model, sys, mktempdir(), (0.0, 1.0))
    wrapper = PSID.get_dynamic_wrapper(start.inputs, name)
    P_ref, Q_ref = PSID.get_P_ref(wrapper), PSID.get_Q_ref(wrapper)
    P_limit = P_ref + direction * 0.15
    P_lim = direction > 0 ? (min = 0.0, max = P_limit) : (min = P_limit, max = P_ref + 1.0)
    PSY.set_P_lim!(active, P_lim)

    # Each controller goes into its limit on this side, and then leaves it
    step = pulse(0.2, 1.0, 0.5)
    back = pulse(1.0, 2.0, -0.5)
    reference(t) = direction * (step(t) + back(t))
    events = [
        ControlReferenceChange(t, unit, signal, value + reference(t)) for
        t in (0.2, 1.0) for (signal, value) in ((:P_ref, P_ref), (:Q_ref, Q_ref))
    ]
    sim = Simulation(model, sys, mktempdir(), (0.0, 2.0), events)
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    solution = read_results(sim).solution
    index = PSID.make_global_state_map(sim.inputs)[name]
    times = 0.0:0.01:2.0
    p_error(t) = clamp(P_ref + reference(t) - solution(t; idxs = index[:p_flt]), -0.3, 0.3)
    function q_error(t)
        e = Q_ref + reference(t) - solution(t; idxs = index[:q_flt])
        return clamp(sign(e) * max(abs(e) - 0.01, 0.0), -0.1, 0.1)
    end
    for (states, limit, parameters) in (
        (
            (:ξ_P, :p_ext),
            P_limit,
            (p_error, 1.0, 0.05, PSY.get_P_lim(active), PSY.get_T_g(active)),
        ),
        (
            (:ξq_oc, :q_LL),
            direction * 0.3,
            (q_error, 1.0, 20.0, PSY.get_Q_lim(reactive), PSY.get_T_fv(reactive)),
        ),
    )
        ix = [index[state] for state in states]
        no_limits!(x, p, t) = nothing
        x0 = sim.x0_init[ix]
        hard = hard_limit_response(repca_diagram!, no_limits!, x0, parameters, times)
        x = reduce(hcat, [solution(t; idxs = ix, continuity = :left) for t in times])
        @test maximum(abs, x - hard) < 1e-4
        toward_limit = direction * x[2, :]
        @test maximum(toward_limit) ≈ direction * limit atol = 1e-4
        @test minimum(toward_limit) < direction * x0[2] - 0.1
    end
end

# At the start the saturation is zero, so the values of the Jacobian do not show its entry.
@testset "EXAC1 with Ke = 0 crosses its saturation threshold with KLU" begin
    avr = deepcopy(SATURATED_EXCITERS[1])
    PSY.set_Ke!(avr, 0.0)
    PSY.set_saturation_coeffs!(
        avr,
        PSY.calculate_saturation_coefficients((4.0, 5.0), (0.03, 0.4)),
    )
    sys = frame_generator(; avr)
    step = LoadChange(0.1, only(get_components(StandardLoad, sys)), :P_ref_impedance, 6.0)
    dense, sparse = map((IDA(), IDA(; linear_solver = :KLU))) do solver
        sim = Simulation(
            ResidualModel,
            sys,
            mktempdir(),
            (0.0, 3.0),
            step;
            console_level = Logging.AboveMaxLevel,
        )
        test_jacobians(sim)
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        return read_results(sim)
    end
    unit = "generator-102-1"
    field(run) = last(get_state_series(run, (unit, :Ve); dt = 0.0:0.01:3.0))
    @test first(field(dense)) < first(PSY.get_saturation_coeffs(avr)) <
          maximum(field(dense))
    @test maximum(abs, field(dense) .- field(sparse)) < 1e-5
end

# At the load limit, with the speed error in its deadband, both controls stay at the same fuel flow.
@testset "The Jacobian of GGOV1 between its two controls, one state for each chunk" begin
    tg = tg_ggov1(; db = 0.05)
    sim = Simulation(MassMatrixModel, frame_generator(; tg), mktempdir(), (0.0, 1.0))
    device = only(
        d for d in PSID.get_dynamic_injectors(sim.inputs) if
        haskey(PSID.get_global_index(d), :x_g6)
    )
    ix = PSID.get_global_index(device)
    x = copy(sim.x0_init)
    x[ix[:x_g5]] = PSID._load_limit(tg)
    @test x[ix[:x_g2]] == x[ix[:x_g6]]
    dual = PSID.ForwardDiff.Dual{
        typeof(PSID.ForwardDiff.Tag(PSID.system_mass_matrix!, Float64)),
        Float64,
        1,
    }
    cache = PSID.JacobianCache{dual}(PSID.system_mass_matrix!, sim.inputs)
    model = PSID.SystemModel{MassMatrixModel, PSID.NoDelays}(sim.inputs, cache)
    J = PSID.JacobianFunctionWrapper(model, x).Jv
    # The valve follows the smaller signal, so one of the two has the derivative 1 / T_act
    @test J[ix[:x_g3], ix[:x_g2]] + J[ix[:x_g3], ix[:x_g6]] ≈ 1 / PSY.get_T_act(tg)
end

# Equal limits hold a state, so its small changes on both sides have the same derivatives.
@testset "The Jacobian of a DERA with equal limits of its power" begin
    sys = frame_device(add_dera!; freq_flag = 1)
    unit = only(get_components(PSY.AggregateDistributedGenerationA, sys))
    build() = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    find_dera(sim) = only(
        d for d in PSID.get_dynamic_injectors(sim.inputs) if
        haskey(PSID.get_global_index(d), :Power_PI)
    )
    P_ref = PSID.get_P_ref(find_dera(build()))
    PSY.set_P_lim!(unit, (min = P_ref, max = P_ref))
    sim = build()
    x = sim.x0_init
    ix = PSID.get_global_index(find_dera(sim))
    @test x[ix[:Pord]] == x[ix[:dPord]] == P_ref
    J = PSID.get_jacobian(MassMatrixModel, sim.inputs, x, false).Jv
    model = PSID.MassMatrixModel(sim.inputs, x, PSID.SimCache)
    rate(x) = (dx = similar(x); model(dx, x, sim.inputs, 0.0); dx)
    for column in values(ix)
        h = 1e-7 .* (eachindex(x) .== column)
        differences = (rate(x .+ h) .- rate(x .- h)) ./ 2e-7
        for row in (:Pmeas, :Power_PI, :dPord, :Pord, :Ip)
            @test J[ix[row], column] ≈ differences[ix[row]] atol = 1e-4
        end
    end
end

# Log of the build with a `NetworkSwitch` to `ybus`
function get_switch_log(sys, ybus; dynamic_branches = String[])
    folder = mktempdir()
    switch = NetworkSwitch(0.1, ybus)
    sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0), switch; dynamic_branches)
    @test sim.status == PSID.BUILT
    return read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
end

@testset "NetworkSwitch to a matrix with a dynamic branch" begin
    # The dynamic branch has a static line in parallel
    sys = build_equation_case()
    line = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    circuit = Line(;
        name = "circuit",
        available = true,
        arc = PSY.get_arc(line),
        r = 0.02,
        x = 0.2,
        b = (from = 0.01, to = 0.01),
        rating = 5.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, circuit)
    static_sys = deepcopy(sys)
    remove_component!(static_sys, get_component(Line, static_sys, "circuit"))
    get_ybus(sys) = PNM.Ybus(sys; include_constant_impedance_loads = false)
    # The change of another line does not hide the branch
    changed = deepcopy(sys)
    PSY.set_x!(get_component(Line, changed, "BUS 2-BUS 3-i_1"), 0.5 * u"SU")
    text = "dynamic branches circuit"
    dynamic_branches = ["circuit"]
    for (ybus, is_double) in (
        (get_ybus(sys).data, true),
        (get_ybus(changed).data, true),
        (get_ybus(static_sys).data, false),
        (get_ybus(sys), false),
    )
        @test occursin(text, get_switch_log(sys, ybus; dynamic_branches)) == is_double
    end
    @test !occursin(text, get_switch_log(sys, get_ybus(sys).data))
end

@testset "NetworkSwitch to a Ybus with the constant impedance loads, $name" for (
    name,
    loads,
    change!,
) in (
    ("no change", 1, identity),
    ("two loads", 2, identity),
    (
        "changed line",
        1,
        sys -> PSY.set_x!(get_component(Line, sys, "BUS 2-BUS 3-i_1"), 0.5 * u"SU"),
    ),
    (
        "line trip",
        2,
        sys -> remove_component!(sys, get_component(Line, sys, "BUS 2-BUS 3-i_1")),
    ),
)
    sys = build_equation_case()
    if loads == 2
        load = StandardLoad(;
            name = "second",
            available = true,
            bus = PSY.get_bus(sys, 103),
            base_power = 50.0,
            impedance_active_power = 0.4,
            impedance_reactive_power = 0.1,
            input_basis = u"CU",
        )
        add_component!(sys, load)
    end
    changed = deepcopy(sys)
    change!(changed)
    for include_constant_impedance_loads in (true, false)
        ybus = PNM.Ybus(changed; include_constant_impedance_loads)
        for network in (ybus, ybus.data)
            text = "loads at bus 103, and the simulation has its own model of them, so they count twice"
            @test occursin(text, get_switch_log(sys, network)) ==
                  include_constant_impedance_loads
        end
    end
end

@testset "The warning of a NetworkSwitch names each bus with loads" begin
    sys = build_equation_case()
    load = StandardLoad(;
        name = "second",
        available = true,
        bus = PSY.get_bus(sys, 102),
        base_power = 100.0,
        impedance_active_power = 0.2,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    @test occursin("loads at buses 102, 103, and", get_switch_log(sys, PNM.Ybus(sys)))
end

@testset "Current limit at the start of a renewable plant with a reactive injection, V_ref0 = $V_ref0" for V_ref0 in
                                                                                                           (
    0.98,
    1.1,
)
    name = "generator-102-1"
    sys = build_equation_case(equation_renewable(outer_control_TypeAB()))
    inner = PSY.get_inner_control(get_component(DynamicInverter, sys, name))
    PSY.set_Q_Flag!(inner, 0)
    PSY.set_V_ref0!(inner, V_ref0)
    results = read_results(run_equation_case(sys))
    get_start(get_series, id) = first(get_series(results, id)[2])
    V = get_start(get_voltage_magnitude_series, 102)
    Ip = get_start(get_activepower_series, name) / V
    command = get_start(get_state_series, (name, :I_icv))
    # The dead band of the current control is 0.01 pu and its gain is 1.
    current = command + V_ref0 - V - copysign(0.01, V_ref0 - V)
    # The limit is between the command and the current that the converter needs.
    PSY.set_PQ_Flag!(inner, true)
    PSY.set_I_max!(inner, hypot(Ip, (abs(command) + abs(current)) / 2))
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    is_valid = abs(current) < abs(command)
    @test sim.status == (is_valid ? PSID.BUILT : PSID.BUILD_FAILED)
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test contains(log, "reactive current Iq") != is_valid
end

@testset "NetworkSwitch with loads and a fault at another bus" begin
    sys = build_equation_case()
    ybus = PNM.Ybus(sys)
    faulted = copy(ybus.data)
    ix = PNM.get_bus_lookup(ybus)[102]
    faulted[ix, ix] += 10.0
    @test occursin("they count twice", get_switch_log(sys, faulted))
end

@testset "$(nameof(event)) of a load of 50 MVA without initialization" for (event, data) in
                                                                           (
    (LoadChange, (:P_ref_impedance, 0.4)),
    (LoadTrip, ()),
)
    sys = build_equation_case()
    load = StandardLoad(;
        name = "second",
        available = true,
        bus = PSY.get_bus(sys, 103),
        base_power = 50.0,
        impedance_active_power = 0.6,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    pert = event(0.1, load, data...)
    build(; kwargs...) =
        Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), pert; kwargs...)
    first_sim = build()
    x0 = copy(first_sim.x0_init)
    sims = (first_sim, build(; initialize_simulation = false, initial_conditions = x0))
    voltages = map(sims) do sim
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        dt = collect(0.0:0.01:1.0)
        return last(get_voltage_magnitude_series(read_results(sim), 103; dt))
    end
    @test maximum(voltages[1]) - minimum(voltages[1]) > 1e-3
    @test maximum(abs, voltages[1] - voltages[2]) < 1e-6
end
