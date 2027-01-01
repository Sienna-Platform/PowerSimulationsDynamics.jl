"""
Test the lag of the voltage that sets the current of a DERA and of a REGCA as a current source. Its
time constant is 1 ms, or the one in the `ext` of the device. Without the lag, the equations of the
network can have no solution after a fault.
"""

using OrdinaryDiffEqRosenbrock: Rodas5P

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/network_cases.jl"))
include(joinpath(TEST_FILES_DIR, "data_tests/test29.jl"))

regca_plant() = equation_renewable(outer_control_TypeAB())

# The unit beside the machine of bus 102, or in its place
function build_lag_case(name)
    is_alone = name == "REGCA alone"
    unit = is_alone ? regca_plant() : equation_generator(machine_marconato())
    sys = build_equation_case(unit)
    is_alone && return sys
    add_dera!(sys, "unit"; freq_flag = name == "DERA, Freq_Flag = 1" ? 1 : 0)
    if name == "REGCA"
        plant = get_component(ThermalStandard, sys, "unit")
        remove_component!(sys, get_component(DynamicInjection, sys, "unit"))
        add_component!(sys, regca_plant()(plant), plant)
    end
    return sys
end

function scale_lines!(sys, scale)
    for line in get_components(Line, sys)
        PSY.set_x!(line, scale * PSY.get_x(line, u"SU") * u"SU")
        PSY.set_r!(line, scale * PSY.get_r(line, u"SU") * u"SU")
    end
    return sys
end

function lag_fault_simulation(sys, clearing; r = 1e-3, model = MassMatrixModel)
    load = only(get_components(StandardLoad, sys))
    events =
        [LoadChange(0.05, load, :P_ref_impedance, 1.5), BusFault(0.1, clearing, 102; r)]
    return event_simulation(model, sys, events; tspan = (0.0, 0.5))
end

run_lag_case(sys, clearing; r = 1e-3, model = MassMatrixModel, solver = Rodas5P()) =
    execute!(
        lag_fault_simulation(sys, clearing; r, model),
        solver;
        abstol = 1e-8,
        reltol = 1e-8,
        maxiters = 10^6,
    )

lag_data(device) = device
lag_data(inverter::DynamicInverter) = PSY.get_converter(inverter)
set_lag_time!(device, T) =
    (PSY.get_ext(lag_data(device))["voltage_filter_time_constant"] = T)
set_lag_time!(sys::System, name, T) =
    set_lag_time!(get_component(PSY.DynamicInjection, sys, name), T)
lag_unit(name) = name == "REGCA alone" ? "generator-102-1" : "unit"

function build_lag_case(name, T)
    sys = build_lag_case(name)
    set_lag_time!(sys, lag_unit(name), T)
    return sys
end

lag_time(sim, name) = PSID.get_voltage_lag_time(PSID.get_dynamic_wrapper(sim.inputs, name))

const LAG_UNITS = ("DERA, Freq_Flag = 0", "DERA, Freq_Flag = 1", "REGCA")

@testset "The run passes the end of a fault, $name, lines x$scale" for (name, scale) in (
    (LAG_UNITS[1], 1.0),
    (LAG_UNITS[2], 1.0),
    ("REGCA", 0.5),
    ("REGCA", 1.0),
    ("REGCA alone", 0.5),
    ("REGCA alone", 1.0),
    ("REGCA alone", 2.0),
)
    @testset "$clearing s" for clearing in 0.195:0.002:0.21
        sys = scale_lines!(build_lag_case(name), scale)
        @test run_lag_case(sys, clearing) == PSID.SIMULATION_FINALIZED
    end
end

@testset "The run passes the end of a fault with 5 ms, $name" for name in
                                                                  (
    LAG_UNITS...,
    "REGCA alone",
)
    @testset "$clearing s" for clearing in 0.195:0.005:0.21
        @test run_lag_case(build_lag_case(name, 5e-3), clearing) ==
              PSID.SIMULATION_FINALIZED
    end
end

@testset "The network can have no solution without the lag, $name, $model" for name in (
        LAG_UNITS[1],
        LAG_UNITS[2],
        "REGCA alone",
    ),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    sys = scale_lines!(build_lag_case(name, 0.0), name == "REGCA alone" ? 0.5 : 1.0)
    # The solver can go past the point without a solution, and also come back.
    for tol in (1e-6, 1e-7, 1e-8)
        sim = lag_fault_simulation(sys, 0.2; model)
        @test execute!(sim, solver; abstol = tol, reltol = tol, maxiters = 10^6) ==
              PSID.SIMULATION_FAILED
        log = event_log(sim)
        @test occursin("The network equations have no solution near 0.20", log)
        @test occursin("The bus 102 has the largest part", log)
    end
end

# IDA cuts the step until the derivatives overflow, so the model gets values that are not finite.
@testset "The log gives the return code of IDA, r = $r, $tol" for (r, clearing, tol) in (
    (1e-3, 0.15, 1e-6),
    (0.2, 0.2, 1e-8),
)
    sys = scale_lines!(build_lag_case("REGCA alone", 0.0), 0.5)
    sim = lag_fault_simulation(sys, clearing; r, model = ResidualModel)
    @test execute!(sim, IDA(); abstol = tol, reltol = tol) == PSID.SIMULATION_FAILED
    log = event_log(sim)
    @test occursin("The simulation failed with return code ConvergenceFailure", log)
    @test !occursin("Execution failed", log)
end

@testset "A fault near zero voltage, $name, r = $r, $model" for name in
                                                                (
        LAG_UNITS...,
        "REGCA alone",
    ),
    r in (1e-4, 1e-6),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    @test run_lag_case(build_lag_case(name), 0.2; r, model, solver) ==
          PSID.SIMULATION_FINALIZED
end

@testset "The start is stable with dynamic lines, $name" for name in
                                                             (LAG_UNITS..., "REGCA alone")
    sys = build_lag_case(name)
    sim = event_simulation(
        MassMatrixModel,
        sys,
        PSID.Perturbation[];
        all_lines_dynamic = true,
    )
    # Without an infinite source, the angle of the frame gives an eigenvalue of zero.
    eigenvalues = filter(λ -> abs(λ) > 1e-2, get_eigenvalues(small_signal_analysis(sim)))
    @test maximum(real, eigenvalues) < 0.0
end

function lag_allocations(x, ode, wrapper)
    PSID._mdl_voltage_lag_ode!(x, ode, 1.0, 0.0, 1.0, wrapper)
    return @allocated PSID._mdl_voltage_lag_ode!(x, ode, 1.0, 0.0, 1.0, wrapper)
end

lagged_angle(::PSY.AggregateDistributedGenerationA, states) = states[:θ_lag]
lagged_angle(::DynamicInverter, states) = atan(states[:Vi_lag], states[:Vr_lag])

@testset "The equation of the lag, $name, $T s" for name in LAG_UNITS,
    T in (0.0, 1e-3, 5e-3)

    sim = event_simulation(MassMatrixModel, build_lag_case(name, T), PSID.Perturbation[])
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, "unit")
    device = PSID.get_device(wrapper)
    names = PSY.get_states(wrapper)
    x = sim.x0_init[PSID.get_ix_range(wrapper)]
    angle_of(x) = lagged_angle(device, Dict(zip(names, x)))
    bus = PSID.get_bus_ix(wrapper)
    V = complex(sim.x0_init[bus], sim.x0_init[bus + PSID.get_bus_count(sim.inputs)])
    @test angle_of(x) ≈ angle(V) atol = 1e-9
    mass = PSID.get_mass_matrix(sim.inputs)
    lag_states = name == "REGCA" ? (:Vr_lag, :Vi_lag) : (:θ_lag,)
    global_index = PSID.get_global_index(wrapper)
    @test all(s -> mass[global_index[s], global_index[s]] == T, lag_states)

    function rates(x, V, ω_sys)
        ode = zeros(length(x))
        PSID._mdl_voltage_lag_ode!(x, ode, real(V), imag(V), ω_sys, wrapper)
        return ode
    end
    @test maximum(abs, rates(x, V, 1.0)) < 1e-9
    # At 61 Hz, a voltage at rest in the frame of 61 Hz has a constant angle error, 0.36 degrees
    # with 1 ms.
    speed = 2π * 1.0
    late = copy(x)
    if name == "REGCA"
        lagged = V / (1 + im * speed * T)
        late[findfirst(==(:Vr_lag), names)] = real(lagged)
        late[findfirst(==(:Vi_lag), names)] = imag(lagged)
    else
        late[findfirst(==(:θ_lag), names)] -= speed * T
    end
    @test maximum(abs, rates(late, V, 61 / 60)) < 1e-9
    @test rad2deg(angle_of(x) - angle_of(late)) ≈ 360 * T atol = 1e-3
    @test lag_allocations(x, late, wrapper) == 0
end

@testset "A full turn of the voltage does not change the lag of a DERA" begin
    sim =
        event_simulation(MassMatrixModel, build_lag_case(LAG_UNITS[1]), PSID.Perturbation[])
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, "unit")
    rate(θ_lag) =
        let x = zeros(8), ode = zeros(8)
            x[8] = θ_lag
            PSID._mdl_voltage_lag_ode!(x, ode, -1.0, 1e-3, 1.0, wrapper)
            ode[8]
        end
    @test rate(3.0) ≈ rate(3.0 - 2π)
    @test abs(rate(-3.1)) < 0.1
end

@testset "A REGCA as a voltage source has no lag" begin
    sys = build_equation_case(
        generator -> equation_inverter(
            generator;
            converter = converter_regca_voltage(),
            outer_control_TypeAB()...,
            inner_control = inner_ctrl_typeB(),
            reference_frame_rotation = PSY.FixedFrequency(),
        ),
    )
    device = only(get_components(DynamicInverter, sys))
    @test PSID._get_states(device) == PSY.get_states(device)
    for part in (device, PSY.get_converter(device))
        PSY.get_ext(part)["voltage_filter_time_constant"] = 1e-3
        @test_logs (:warn, r"voltage_filter_time_constant. has no effect") PSID.is_valid(
            device,
        )
        empty!(PSY.get_ext(part))
    end
    @test_logs PSID.is_valid(device)
end

# The `ext` of the converter sets the time constant, not the one of the inverter.
@testset "The time constant in the `ext` of a DynamicInverter gives a warning" begin
    sys = build_lag_case("REGCA")
    device = get_component(DynamicInverter, sys, "unit")
    warning = "Set it in the `ext` of its RenewableEnergyConverterTypeA"
    build() = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    set_lag_time!(device, 5e-3)
    @test !occursin(warning, event_log(build()))
    PSY.get_ext(device)["voltage_filter_time_constant"] = 0.0
    sim = build()
    @test occursin(warning, event_log(sim))
    @test lag_time(sim, "unit") == 5e-3
end

@testset "A bad time constant is an error, $name, $value" for name in LAG_UNITS[2:3],
    value in (-1e-3, Inf, NaN, true, "1e-3", nothing)

    sys = build_lag_case(name, value)
    device = get_component(PSY.DynamicInjection, sys, "unit")
    @test_throws r"Device unit: .voltage_filter_time_constant. in the .ext." PSID._read_lag_time(
        device,
    )
    sim = event_simulation(
        MassMatrixModel,
        sys,
        PSID.Perturbation[];
        console_level = Logging.Error + 1,
    )
    @test sim.status == PSID.BUILD_FAILED
end

# The DERA `unit` with 5 ms, beside a REGCA in place of the machine of bus 102 without a lag
function build_two_lags()
    sys = build_equation_case(regca_plant())
    add_dera!(sys, "unit"; freq_flag = 1)
    set_lag_time!(sys, "unit", 5e-3)
    set_lag_time!(sys, "generator-102-1", 0)
    return sys
end

@testset "Two units have different time constants, $model" for (model, solver) in (
    (MassMatrixModel, Rodas5P()),
    (ResidualModel, IDA()),
)
    sys = build_two_lags()
    load = only(get_components(StandardLoad, sys))
    step = LoadChange(0.05, load, :P_ref_impedance, 1.5)
    build(sys) = Simulation!(model, sys, mktempdir(), (0.0, 0.5), step)
    function run!(sim)
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        x = copy(sim.results.solution(0.06))
        return x
    end
    file = joinpath(mktempdir(), "sys.json")
    PSY.to_file(sys, file)
    sim = build(sys)
    @test (lag_time(sim, "unit"), lag_time(sim, "generator-102-1")) == (5e-3, 0.0)
    before = run!(sim)

    # The entry stays in the file of the System.
    from_file = build(PSY.from_file(file))
    @test (lag_time(from_file, "unit"), lag_time(from_file, "generator-102-1")) ==
          (5e-3, 0.0)
    @test run!(from_file) ≈ before atol = 1e-6

    # A new value acts after a reset.
    set_lag_time!(sys, "unit", 0.0)
    set_lag_time!(sys, "generator-102-1", 1e-3)
    PSID.reset!(sim)
    @test (lag_time(sim, "unit"), lag_time(sim, "generator-102-1")) == (0.0, 1e-3)
    after = run!(sim)
    @test maximum(abs, after - before) > 1e-5
    @test after ≈ run!(build(sys)) atol = 1e-9
end

# With zero, the given lag states must be equal to the voltage. They are not in a run with a lag.
@testset "Given states of a run with another time constant, $name, $first_T to $second_T, $model" for (
        name,
        states,
    ) in (
        ("DERA, Freq_Flag = 1", (:θ_lag,)),
        ("REGCA", (:Vr_lag, :Vi_lag)),
    ),
    (first_T, second_T) in ((1e-3, 0.0), (0.0, 1e-3)),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    sys = build_lag_case(name, first_T)
    fault = BusFault(0.1, 0.13, 102; r = 0.05)
    run!(sim) = execute!(sim, solver; abstol = 1e-9, reltol = 1e-9, maxiters = 10^5)
    full = event_simulation(model, sys, fault; tspan = (0.0, 0.3))
    @test run!(full) == PSID.SIMULATION_FINALIZED
    x0 = event_solution(full)(0.2)
    restart(sys) = Simulation(
        model,
        sys,
        mktempdir(),
        (0.2, 0.3);
        initialize_simulation = false,
        initial_conditions = x0,
        console_level = Logging.Error + 1,
    )
    residual(sim) = match(r"The largest residual is .*, at :(\w+) of unit", event_log(sim))

    sim = restart(sys)
    @test run!(sim) == PSID.SIMULATION_FINALIZED
    @test residual(sim) === nothing
    set_lag_time!(PSID.get_system(sim), "unit", second_T)
    status = run!(sim)
    set_lag_time!(sys, "unit", second_T)
    new = restart(sys)
    @test run!(new) == status
    @test event_solution(sim).u == event_solution(new).u
    if iszero(second_T)
        @test Symbol(only(residual(sim).captures)) in states
    else
        @test status == PSID.SIMULATION_FINALIZED
        @test residual(sim) === nothing
    end
end

# The stored eigenvalues are those of the published models, without a lag.
@testset "A time constant of zero gives the published model, $name" for (
        name,
        file,
        make_unit,
        expected,
        limit,
    ) in (
        (
            "REGCA",
            "ThreeBusRenewable_RENA.raw",
            unit -> inv_generic_renewable(unit, 0),
            test29_eigvals_no_lag,
            1e-2,
        ),
        (
            "REGCA, frequency control",
            "ThreeBusRenewable_RENA.raw",
            unit -> inv_generic_renewable(unit, 1),
            test29_eigvals_fflag_no_lag,
            1e-2,
        ),
        (
            "DERA",
            "../benchmarks/psse/DERA/ThreeBusMulti.raw",
            unit -> dera(unit, 0),
            test42_eigvals_freqflag0_no_lag,
            1e-3,
        ),
        (
            "DERA, frequency control",
            "../benchmarks/psse/DERA/ThreeBusMulti.raw",
            unit -> dera(unit, 1),
            test42_eigvals_freqflag1_no_lag,
            1e-3,
        ),
    ),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    sys, artifact = load_case(joinpath(TEST_FILES_DIR, "data_tests", file))
    foreach(collect(get_components(ThermalStandard, sys))) do unit
        PSY.get_bustype(get_bus(unit)) == ACBusTypes.REF && remove_component!(sys, unit)
    end
    add_source_to_ref(sys)
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    unit = only(get_components(Generator, sys))
    device = make_unit(unit)
    set_lag_time!(device, 0.0)
    add_component!(sys, device, unit)
    line = "BUS 1-BUS $(startswith(name, "DERA") ? 2 : 3)-i_1"
    trip = BranchTrip(1.0, Line, line)
    power_flow = startswith(name, "DERA") ? nothing : artifact
    sim = Simulation(model, sys, mktempdir(), (0.0, 2.0), trip; power_flow)
    small_signal = small_signal_analysis(sim)
    @test small_signal.stable
    @test LinearAlgebra.norm(small_signal.eigenvalues - expected) < limit
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    # The lag states are the voltage of the bus, also after the trip.
    x = sim.results.solution(1.5)
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    states = Dict(s => x[ix] for (s, ix) in PSID.get_global_index(wrapper))
    bus = PSID.get_bus_ix(wrapper)
    V = complex(x[bus], x[bus + PSID.get_bus_count(sim.inputs)])
    @test lagged_angle(device, states) ≈ angle(V) atol = 1e-5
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

@testset "Trip beside a renewable unit, $frequency_reference, $model" for frequency_reference in
                                                                          (
        ReferenceBus(),
        ConstantFrequency(),
    ),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    sys = build_renewable_case()
    load = only(get_components(StandardLoad, sys))
    events = [
        LoadChange(0.1, load, :P_ref_impedance, 1.3),
        GeneratorTrip(0.3, event_device(sys, "generator-101-1")),
    ]
    options = (; tspan = (0.0, 0.8), frequency_reference)
    sim = event_simulation(model, sys, events; options...)
    @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    voltage = last(last(get_voltage_magnitude_series(read_results(sim), 102)))
    @test 0.95 < voltage < 1.15

    # Without the lag of its voltage, the current of the renewable unit falls with the voltage.
    set_lag_time!(event_device(sys, EVENT_GENERATOR), 0.0)
    sim = event_simulation(
        model,
        sys,
        events;
        options...,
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
    set_lag_time!(event_device(sys, EVENT_GENERATOR), 0.0)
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
