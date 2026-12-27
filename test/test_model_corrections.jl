"""
Models, start values and results against the equations of each device: the same physical system in
other bases, the sum of the currents at a bus, the limits at the start, and the warnings of a build.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/system_base.jl"))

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

@testset "The currents at a bus from the results add up to zero, $name" for (name, add!) in
                                                                            (
    ("active load", (sys, name) -> add_dynamic_load!(sys, name, ActiveLoad)),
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

frame_generator(; machine = machine_marconato(), kwargs...) =
    build_equation_case(equation_generator(machine; kwargs...))

frame_inverter(; kwargs...) =
    build_equation_case(generator -> equation_inverter(generator; kwargs...))

frame_limiter(limiter) = frame_inverter(; current_limitation = limiter)

frame_grid_following(pll) = frame_inverter(;
    outer_control_gfoll()...,
    inner_control = current_mode_inner(),
    reference_frame_rotation = pll,
)

frame_renewable(; outer = outer_control_TypeAB(), kwargs...) = frame_inverter(;
    converter = converter_regca(),
    outer...,
    inner_control = inner_ctrl_typeB(),
    reference_frame_rotation = no_pll(),
    filter = filt_current(),
    kwargs...,
)

function frame_psse_renewable(dyr)
    path = joinpath(TEST_FILES_DIR, "benchmarks/psse/RENA")
    sys = load_case(joinpath(path, "ThreeBusRenewable.raw"), joinpath(path, dyr))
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

# Each series of the results with the output of the model that it must give
const CURRENT_SERIES = (
    (get_real_current_series, x -> x.current[1]),
    (get_imaginary_current_series, x -> x.current[2]),
)
const MACHINE_SERIES = (
    (get_field_current_series, x -> x.inner_vars[PSID.Xad_Ifd_var]),
    (get_field_voltage_series, x -> x.inner_vars[PSID.Vf_var]),
    (get_mechanical_torque_series, x -> x.inner_vars[PSID.τm_var]),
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

@testset "$(nameof(typeof(pll))) with an RLFilter measures the voltage of the bus" for pll in
                                                                                       (
    pll(),
    ReducedOrderPLL(; frequency_lp = 66.0, kp_pll = 0.05, ki_pll = 1.0),
)
    name = "generator-102-1"
    times = 0.0:0.01:10.0
    function run_with(reference_frame_rotation)
        sys = frame_renewable(; reference_frame_rotation)
        load = first(get_components(PSY.StandardLoad, sys))
        change = LoadChange(
            1.0,
            load,
            :P_ref_impedance,
            1.05 * PSY.get_impedance_active_power(load, u"SU"),
        )
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 10.0), change)
        @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-8
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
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
        PSY.get_ki_pll(pll) .* last(get_state_series(results, (name, :ε_pll); dt = times))
    ω = pll_speed(results)
    machine = last(get_frequency_series(results, "generator-101-1"; dt = times))
    # At the end the speed of the machine is a ramp. The PLL follows it with a constant error of
    # the angle, which is the slope over the integral gain.
    lag = (machine[end - 1] - machine[end]) / step(times) / PSY.get_ki_pll(pll)
    @test θ[end] - angle[end] ≈ lag rtol = 0.05
    @test lag > 1e-4
    @test ω[end] - PSY.get_kp_pll(pll) * lag ≈ machine[end] atol = 1e-5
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

# The same data as `converter_regca`, for the converter that is a voltage source
const VOLTAGE_REGCA = RenewableEnergyVoltageConverterTypeA(;
    (
        field => getproperty(converter_regca(), field) for
        field in fieldnames(RenewableEnergyVoltageConverterTypeA) if
        !(field in (:ext, :states, :n_states))
    )...,
)

@testset "The build refuses a $(nameof(typeof(converter))) with a $(nameof(typeof(filter)))" for (
    converter,
    filter,
) in (
    (converter_high_power(), filt_current()),
    (VOLTAGE_REGCA, filt_current()),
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

@testset "A model of 50 Hz in a System of 60 Hz gives one warning" begin
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse/STAB1")
    sys = load_case(
        joinpath(folder, "OMIB_SSS.raw"),
        joinpath(folder, "OMIB_SSS.dyr"),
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

const BASE_CASES = Pair{String, Function}[
    "machine" => build_equation_case,
    "ST8C" => () -> frame_generator(; avr = psse_controls("ST8C/ThreeBus_ST8C.dyr").avr),
    "ST6B" => () -> frame_generator(; avr = psse_controls("ST6B/ThreeBus_ST6B.dyr").avr),
    "SCRX" => () -> frame_generator(;
        avr = psse_controls("SCRX/ThreeBus_SCRX_withRcRfd.dyr").avr,
    ),
    "virtual inertia" => frame_inverter,
    "droop" => () -> frame_inverter(; outer_control_droop()...),
    "renewable" => frame_renewable,
    "renewable with an impedance" => () -> frame_renewable(;
        filter = RLFilter(; rf = 0.01, lf = 0.1),
    ),
    "DERA" => () -> frame_device(add_dera!; freq_flag = 1),
    "motor with 5 states" => () -> frame_device(add_dynamic_load!, Ind_Motor),
    "motor with 3 states" => () -> frame_device(add_dynamic_load!, Ind_Motor3rd),
    "active load" => () -> frame_device(add_dynamic_load!, ActiveLoad),
    "CSVGN1" => () -> frame_device(add_svc!),
]

@testset "The results do not depend on the base powers, $name" for (name, build) in
                                                                   BASE_CASES
    sys = build()
    test_same_physics(sys, with_system_base(with_unit_base(sys, 4.0), 50.0))
end

# The initialization replaces `Q_ref`, so only a start without it uses the value of the power flow
@testset "Q_ref without initialization does not depend on the base power of the unit, $name" for name in
                                                                                                 (
    "virtual inertia",
    "DERA",
)
    sys = Dict(BASE_CASES)[name]()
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
    "machine",
    "ST8C",
    "SCRX",
    "virtual inertia",
    "renewable",
    "renewable with an impedance",
    "DERA",
    "motor with 5 states",
    "motor with 3 states",
    "active load",
    "CSVGN1",
)
    sys = with_system_base(Dict(BASE_CASES)[name](), 50.0)
    test_series_of_model(run_load_step(sys, ConstantFrequency()))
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
    "SalientPoleExponential" =>
        () -> psse_controls("GENSAE/ThreeBus_GENSAE.dyr").machine,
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
