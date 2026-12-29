"""
Test the operating point from the power flow, the units of the network inputs, and the
warnings and errors about units that the simulation cannot use.
"""

using PowerSystems: @u_str
import PowerFlowFileParser
include(joinpath(TEST_FILES_DIR, "utils/system_base.jl"))
const PF = PowerFlows

const OMIB_VOLTAGES = Dict(101 => 1.05, 102 => 1.04)
const THREEBUS_VOLTAGES = Dict(101 => 1.02, 102 => 1.0142, 103 => 1.0059)

const POWER_SIGNALS = (:P_ref_power, :Q_ref_power)
const ZIP_SIGNALS = (
    :P_ref_power,
    :Q_ref_power,
    :P_ref_current,
    :Q_ref_current,
    :P_ref_impedance,
    :Q_ref_impedance,
)

constant_powers(wrapper) = [PSID.get_P_power(wrapper), PSID.get_Q_power(wrapper)]

zip_terms(wrapper) = [
    PSID.get_P_power(wrapper),
    PSID.get_Q_power(wrapper),
    PSID.get_P_current(wrapper),
    PSID.get_Q_current(wrapper),
    PSID.get_P_impedance(wrapper),
    PSID.get_Q_impedance(wrapper),
]

function exponential_powers(wrapper)
    loads = PSID.get_exp_params(wrapper)
    return [sum(l -> l.P_exp, loads; init = 0.0), sum(l -> l.Q_exp, loads; init = 0.0)]
end

function build_psid_case(name::String, voltages::Dict{Int, Float64})
    sys = PSB.build_system(PSB.PSIDTestSystems, name; force_build = true)
    for bus in get_components(ACBus, sys)
        PSY.set_voltage_setpoint!(bus, voltages[get_number(bus)])
    end
    return sys
end

build_omib() = build_psid_case("psid_test_omib", OMIB_VOLTAGES)
build_threebus() = build_psid_case("psid_test_threebus_marconato", THREEBUS_VOLTAGES)

omib_generator(sys) = first(get_components(ThermalStandard, sys))

function solve_test_power_flow(sys; kwargs...)
    pf = PF.ACPowerFlow{PF.NewtonRaphsonACPowerFlow}(; kwargs...)
    data = PF.PowerFlowData(pf, sys)
    PF.solve_power_flow!(data)
    return data
end

build_simulation(sys; kwargs...) =
    Simulation(ResidualModel, sys, mktempdir(), (0.0, 1.0); kwargs...)

function add_classic_unit!(sys, generator)
    # A copy, because the initialization writes to the machine and its controls.
    original = deepcopy(get_dynamic_injector(omib_generator(sys)))
    dynamic_unit = DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = PSY.get_frequency_ref(original),
        synchronous_machine_dynamics = PSY.get_synchronous_machine_dynamics(original),
        shaft = PSY.get_shaft(original),
        excitation_system_dynamics = PSY.get_excitation_system_dynamics(original),
        turbine_governor_dynamics = PSY.get_turbine_governor_dynamics(original),
        power_system_stabilizer_dynamics = PSY.get_power_system_stabilizer_dynamics(
            original,
        ),
    )
    add_component!(sys, generator)
    add_component!(sys, dynamic_unit, generator)
    return
end

function add_second_unit!(sys; active_power_setpoint, base_power, name = "second-unit")
    unit = ThermalStandard(;
        name = name,
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = PSY.get_bus(omib_generator(sys)),
        active_power_setpoint = active_power_setpoint,
        reactive_power_setpoint = nothing,
        rating = 1.0,
        active_power_limits = (min = 0.0, max = 1.0),
        reactive_power_limits = (min = -1.0, max = 1.0),
        ramp_limits = nothing,
        operation_cost = PSY.ThermalGenerationCost(nothing),
        base_power = base_power,
        input_basis = u"CU",
    )
    add_classic_unit!(sys, unit)
    return unit
end

const OPERATION_COST = (operation_cost = PSY.LoadCost(nothing),)

extra_fields(::Type{<:PSY.ElectricLoad}) = (;)
extra_fields(::Type{PowerLoad}) = (max_reactive_power = 0.2,)
extra_fields(::Type{PSY.InterruptiblePowerLoad}) =
    (max_reactive_power = 0.2, OPERATION_COST...)
extra_fields(::Type{PSY.InterruptibleStandardLoad}) = OPERATION_COST
extra_fields(::Type{PSY.ShiftablePowerLoad}) = (
    max_reactive_power = 0.2,
    active_power_limits = (min = 0.0, max = 0.6),
    load_balance_time_horizon = 1,
    OPERATION_COST...,
)
extra_fields(::Type{PSY.MotorLoad}) = (rating = 1.0,)

# The loads that the power flow holds at constant power.
function add_test_load!(
    sys,
    ::Type{T};
    name = "test-load",
) where {T <: PSY.ElectricLoad}
    load = T(;
        name = name,
        available = true,
        bus = PSY.get_bus(omib_generator(sys)),
        active_power = 0.6,
        reactive_power = 0.2,
        base_power = 50.0,
        max_active_power = 0.6,
        input_basis = u"CU",
        extra_fields(T)...,
    )
    add_component!(sys, load)
    return load
end

function add_test_load!(
    sys,
    ::Type{T};
    name = "test-load",
) where {T <: Union{StandardLoad, PSY.InterruptibleStandardLoad}}
    load = T(;
        name = name,
        available = true,
        bus = PSY.get_bus(omib_generator(sys)),
        base_power = 50.0,
        constant_active_power = 0.1,
        constant_reactive_power = 0.02,
        current_active_power = 0.2,
        current_reactive_power = 0.04,
        impedance_active_power = 0.3,
        impedance_reactive_power = 0.06,
        input_basis = u"CU",
        extra_fields(T)...,
    )
    add_component!(sys, load)
    return load
end

function add_test_load!(sys, ::Type{ExponentialLoad})
    load = ExponentialLoad(;
        name = "test-load",
        available = true,
        bus = PSY.get_bus(omib_generator(sys)),
        active_power = 0.6,
        reactive_power = 0.2,
        alpha = 1.0,
        beta = 2.0,
        base_power = 50.0,
        max_active_power = 0.6,
        max_reactive_power = 0.2,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    return load
end

function test_solved_voltages(sim; atol = 1e-6)
    @test sim.status == PSID.BUILT
    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    initial = read_initial_conditions(sim)["Vm"]
    for bus in get_components(ACBus, PSID.get_system(sim))
        @test initial[get_number(bus)] ≈ first(PSID.get_voltage(op, bus)) atol = atol
    end
    return
end

simulation_log(sim) =
    read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)

function test_load_wrapper(sys)
    inputs = PSID.SimulationInputs(ResidualModel, sys, ConstantFrequency())
    return inputs, only(PSID.get_static_loads(inputs))
end

@testset "Test power_flow values give the same initial states" begin
    sys = build_threebus()
    foreach(transform_load_to_constant_power, get_components(PSY.StandardLoad, sys))
    data = solve_test_power_flow(sys)
    artifact = joinpath(mktempdir(), "case")
    PF.write_outputs(artifact, data, sys)

    sims = [build_simulation(sys; power_flow = p) for p in (nothing, data, artifact)]
    @test all(sim.status == PSID.BUILT for sim in sims)
    @test sims[2].x0_init ≈ sims[1].x0_init atol = 1e-8 norm = v -> maximum(abs, v)
    @test sims[3].x0_init ≈ sims[1].x0_init atol = 1e-8 norm = v -> maximum(abs, v)

    # The initial voltages are the solved voltages, also after a reset.
    n_buses = length(OMIB_VOLTAGES) + 1
    solved = PF.get_bus_magnitude(data)[:, 1] .* cis.(PF.get_bus_angles(data)[:, 1])
    for sim in sims
        initial = complex.(sim.x0_init[1:n_buses], sim.x0_init[(n_buses + 1):(2n_buses)])
        @test maximum(abs, initial - solved) < 1e-8
    end
    x0 = copy(sims[2].x0_init)
    PSID.reset!(sims[2])
    @test sims[2].status == PSID.BUILT
    @test sims[2].x0_init ≈ x0 atol = 1e-8
end

@testset "Test operating point from an artifact" begin
    sys = build_threebus()
    foreach(transform_load_to_constant_power, get_components(PSY.StandardLoad, sys))
    artifact = joinpath(mktempdir(), "case")
    PF.write_outputs(artifact, solve_test_power_flow(sys), sys)
    logs, _ = Test.collect_test_logs(; min_level = Logging.Warn) do
        PSID.OperatingPoint(artifact, sys)
    end
    @test !any(occursin("differ from the new power flow", log.message) for log in logs)

    load = first(get_components(PSY.StandardLoad, sys))
    PSY.set_constant_active_power!(
        load,
        (PSY.get_constant_active_power(load, u"SU") + 0.2) * u"SU",
    )
    op =
        @test_logs (:warn, r"differ from the new power flow solution") match_mode = :any PSID.OperatingPoint(
            artifact,
            sys,
        )
    expected = PSID.OperatingPoint(nothing, sys)
    for bus in get_components(ACBus, sys)
        @test all(
            isapprox.(
                PSID.get_voltage(op, bus),
                PSID.get_voltage(expected, bus);
                atol = 1e-8,
            ),
        )
    end

    @test_throws ArgumentError build_simulation(sys; power_flow = "not-an-artifact")
end

@testset "Test artifact warning after a voltage setpoint changes" begin
    for number in (102, 103)
        sys = build_threebus()
        foreach(transform_load_to_constant_power, get_components(PSY.StandardLoad, sys))
        artifact = joinpath(mktempdir(), "case")
        PF.write_outputs(artifact, solve_test_power_flow(sys), sys)
        PSY.set_voltage_setpoint!(
            PSY.get_bus(sys, number),
            THREEBUS_VOLTAGES[number] - 0.03,
        )
        logs, _ = Test.collect_test_logs(; min_level = Logging.Warn) do
            PSID.OperatingPoint(artifact, sys)
        end
        message =
            only(l.message for l in logs if occursin("differ from the new", l.message))
        difference = parse(Float64, match(r"up to (\S+)", message)[1])
        @test difference > 0.03 - 1e-9
    end
end

@testset "Test artifact of a parsed case gives the voltage target of a Source" begin
    artifact = joinpath(mktempdir(), "case")
    raw_file = joinpath(TEST_FILES_DIR, "data_tests/OMIB.raw")
    document = PowerFlowFileParser.write_power_flow_case(artifact, raw_file)
    sys = PSB.system_from_document(document; base_power = 100.0)
    PSB.add_source_to_ref(sys)
    reference = build_omib()
    generator = omib_generator(sys)
    dynamic_unit = get_dynamic_injector(omib_generator(reference))
    remove_component!(reference, dynamic_unit)
    add_component!(sys, dynamic_unit, generator)
    ref_bus = PSY.get_bus(first(get_components(Source, sys)))
    PSY.set_voltage_setpoint!(ref_bus, nothing)

    @test build_simulation(sys; console_level = Logging.Error).status == PSID.BUILD_FAILED
    sim = build_simulation(sys; power_flow = artifact)
    @test sim.status == PSID.BUILT
    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    @test first(PSID.get_voltage(op, ref_bus)) ≈ 1.05
end

@testset "Test power flow data that the simulation cannot use" begin
    sys = build_omib()
    unsolved = PF.PowerFlowData(PF.ACPowerFlow{PF.NewtonRaphsonACPowerFlow}(), sys)
    @test_throws "did not converge" build_simulation(sys; power_flow = unsolved)
    @test_throws IS.ConflictingInputsError PSID.OperatingPoint(unsolved, sys)

    controlled = solve_test_power_flow(sys; device_control = PF.DiscreteControl())
    @test all(PF.get_converged(controlled))
    @test_throws "device control" build_simulation(sys; power_flow = controlled)
    @test_throws IS.ConflictingInputsError PSID.OperatingPoint(controlled, sys)

    dc_data = PF.PowerFlowData(PF.DCPowerFlow(), sys)
    PF.solve_power_flow!(dc_data)
    @test_throws "AC power flow" build_simulation(sys; power_flow = dc_data)
end

@testset "Test power flow data of another System with the same buses" begin
    sys = build_threebus()
    foreach(transform_load_to_constant_power, get_components(PSY.StandardLoad, sys))

    more_load = deepcopy(sys)
    load = first(get_components(PSY.StandardLoad, more_load))
    PSY.set_constant_active_power!(
        load,
        (PSY.get_constant_active_power(load, u"SU") + 0.3) * u"SU",
    )
    longer_lines = deepcopy(sys)
    for line in get_components(Line, longer_lines)
        PSY.set_x!(line, 1.3 * PSY.get_x(line, u"SU") * u"SU")
    end
    for other in (more_load, longer_lines)
        sim = build_simulation(sys; power_flow = solve_test_power_flow(other))
        @test sim.status == PSID.BUILD_FAILED
        @test occursin("does not belong to this System", simulation_log(sim))
    end
end

@testset "Test the powers of two units on one bus add up" begin
    sys = build_omib()
    unit = add_second_unit!(sys; active_power_setpoint = 0.4, base_power = 50.0)
    data = solve_test_power_flow(sys)
    op = PSID.OperatingPoint(data, sys)
    sys_base_power = PSY.get_base_power(sys)
    total = zeros(2)
    for generator in get_components(ThermalStandard, sys)
        total .+=
            PSID.get_power(op, generator) .* PSY.get_base_power(generator) ./ sys_base_power
    end
    bus_ix = PF.get_bus_lookup(data)[get_number(PSY.get_bus(unit))]
    @test total[1] ≈ PF.get_bus_active_power_injections(data)[bus_ix, 1] atol = 1e-9
    @test total[2] ≈ PF.get_bus_reactive_power_injections(data)[bus_ix, 1] atol = 1e-9
    @test abs(total[2]) > 1e-3
    @test first(PSID.get_power(op, unit)) ≈ 0.4

    # Both units start in equilibrium at the solved voltages.
    sim = build_simulation(sys)
    @test sim.status == PSID.BUILT
    for bus in get_components(ACBus, sys)
        Vm, _ = PSID.get_voltage(op, bus)
        @test read_initial_conditions(sim)["Vm"][get_number(bus)] ≈ Vm atol = 1e-8
    end
end

@testset "Test a unit on another base power than its dynamic model" begin
    sys = build_omib()
    for ratio in (0.5, 2.0)
        other = with_unit_base(sys, ratio)
        unit = omib_generator(other)
        @test PSY.get_base_power(unit) ==
              ratio * PSY.get_base_power(get_dynamic_injector(unit))
        _, sim = test_same_physics(sys, other)
        test_solved_voltages(sim)
    end
end

@testset "Test the message about a model on another base power than its unit" begin
    sys = build_omib()
    message = "another base power than their units"
    @test !occursin(message, simulation_log(build_simulation(sys)))
    log = simulation_log(build_simulation(with_unit_base(sys, 2.0)))
    @test count(message, log) == 1
    @test occursin("generator-102-1 (model 100.0 MVA, unit 200.0 MVA)", log)
end

new_unit(::Type{SynchronousCondenser}, bus, power; name = "second-unit") =
    SynchronousCondenser(;
        name = name,
        available = true,
        bus = bus,
        reactive_power_setpoint = 0.1,
        rating = 1.0,
        reactive_power_limits = (min = -1.0, max = 1.0),
        base_power = 60.0,
        active_power_losses = power,
        input_basis = u"CU",
    )

new_unit(::Type{PSY.HydroPumpTurbine}, bus, power) = PSY.HydroPumpTurbine(;
    name = "second-unit",
    available = true,
    bus = bus,
    active_power_setpoint = 0.0,
    reactive_power_setpoint = 0.1,
    rating = 1.0,
    active_power_limits = (min = 0.0, max = 1.0),
    reactive_power_limits = (min = -1.0, max = 1.0),
    active_power_limits_pump = (min = 0.0, max = 1.0),
    outflow_limits = nothing,
    powerhouse_elevation = 0.0,
    ramp_limits = nothing,
    time_limits = nothing,
    base_power = 60.0,
    status = PSY.OperationalStates.ONLINE,
    active_power_pump_setpoint = power,
    input_basis = u"CU",
)

@testset "Test a $T that takes active power starts at the power flow" for T in (
    SynchronousCondenser,
    PSY.HydroPumpTurbine,
)
    sys = build_omib()
    unit = new_unit(T, PSY.get_bus(omib_generator(sys)), 0.05)
    add_classic_unit!(sys, unit)
    get_dynamic_injector(unit).base_power = 100.0
    sim = build_simulation(sys)
    test_solved_voltages(sim)
    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    @test first(PSID.get_power(op, unit)) ≈ -0.05
    @test first(PSID.get_model_power(op, unit)) ≈ -0.03
end

# A System keeps its types in an order that can change. For one of the two names, that order is not
# the order of the names.
@testset "The states of units of different types follow the names, $name" for name in
                                                                              ("a", "z")
    sys = build_omib()
    unit = new_unit(SynchronousCondenser, PSY.get_bus(omib_generator(sys)), 0.05; name)
    add_classic_unit!(sys, unit)
    names = sort!([name, "generator-102-1"])
    @test get_name.(PSID.get_injectors_with_dynamics(sys)) == names
    sim = build_simulation(sys)
    wrappers = PSID.get_dynamic_injectors(PSID.get_simulation_inputs(sim))
    @test get_name.(wrappers) == names
    @test issorted(first.(PSID.get_ix_range.(wrappers)))
    @test execute!(sim, IDA()) == PSID.SIMULATION_FINALIZED
    file = joinpath(mktempdir(), "states.txt")
    open(
        io -> redirect_stdout(() -> show_states_initial_value(read_results(sim)), io),
        file,
        "w",
    )
    printed = read(file, String)
    @test issorted(
        first.(findfirst.(["Differential States\n$n\n" for n in names], printed)),
    )
end

@testset "Test a base power of $base_power gives an error" for base_power in
                                                               (0.0, -10.0, NaN)
    function test_error(change!)
        sys = build_omib()
        component = change!(sys)
        component.base_power = base_power
        @test_throws IS.ConflictingInputsError build_simulation(sys)
        @test_throws "need a base power above zero" build_simulation(sys)
        return
    end
    test_error(omib_generator)
    test_error(sys -> get_dynamic_injector(omib_generator(sys)))
    test_error(sys -> only(get_components(Source, sys)))
    test_error(sys -> add_test_load!(sys, PowerLoad))
    test_error(sys -> add_test_load!(sys, StandardLoad))
    test_error() do sys
        load = add_test_load!(sys, PowerLoad)
        motor = Ind_Motor(load)
        set_dynamic_injector!(load, motor)
        return motor
    end
end

@testset "Test a unit without a dynamic model gives an error" begin
    sys = build_omib()
    unit = add_second_unit!(sys; active_power_setpoint = 0.1, base_power = 100.0)
    remove_component!(sys, get_dynamic_injector(unit))
    @test_throws IS.ConflictingInputsError build_simulation(sys)
    @test_throws "these have none: ThermalStandard second-unit." build_simulation(sys)
    @test_throws "ThermalStandard second-unit" get_jacobian(ResidualModel, sys)
    # The error names all the units.
    first_unit = omib_generator(sys)
    model = get_dynamic_injector(first_unit)
    remove_component!(sys, model)
    for name in get_name.((first_unit, unit))
        @test_throws "ThermalStandard $name" build_simulation(sys)
    end
    add_component!(sys, model, first_unit)
    PSY.set_available!(unit, false)
    @test build_simulation(sys).status == PSID.BUILT
end

@testset "Test small signal and jacobian of a System" begin
    sys = build_omib()
    expected = get_eigenvalues(small_signal_analysis(build_simulation(sys)))
    @test get_eigenvalues(small_signal_analysis(ResidualModel, sys)) ≈ expected atol = 1e-6
    @test get_jacobian(ResidualModel, sys) isa PSID.JacobianFunctionWrapper
end

function add_bus_out_of_service!(sys, number)
    bus = ACBus(;
        number,
        name = "BUS $number",
        available = false,
        bustype = ACBusTypes.ISOLATED,
        voltage_limits = (min = 0.9, max = 1.1),
        base_voltage = 138.0,
        input_basis = u"CU",
    )
    add_component!(sys, bus)
    return sys
end

@testset "A bus out of service does not change the run, $model" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas4()),
)
    # The number is before those of the other buses
    runs = map((build_omib(), add_bus_out_of_service!(build_omib(), 100))) do sys
        sim = Simulation(model, sys, mktempdir(), (0.0, 1.0))
        @test sim.status == PSID.BUILT
        redirect_stdout(() -> show_states_initial_value(sim), devnull)
        @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
        eigenvalues = get_eigenvalues(small_signal_analysis(sim))
        (
            sim.x0_init,
            last(get_voltage_magnitude_series(read_results(sim), 101)),
            eigenvalues,
        )
    end
    @test runs[1] == runs[2]
end

function add_extra_source!(sys)
    source = Source(;
        name = "extra-source",
        available = true,
        bus = PSY.get_bus(sys, 102),
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        R_th = 0.0,
        X_th = 0.1,
        input_basis = u"CU",
    )
    add_component!(sys, source)
    return source
end

@testset "The simulation ignores a device at a bus out of service: $name" for (
    name,
    add!,
) in (
    "test-load" => sys -> add_test_load!(sys, StandardLoad),
    "extra-source" => add_extra_source!,
    "second-unit" =>
        sys -> add_second_unit!(sys; active_power_setpoint = 0.1, base_power = 100.0),
)
    runs = map((false, true)) do has_device
        sys = add_bus_out_of_service!(build_omib(), 100)
        if has_device
            add!(sys)
            device = get_component(PSY.StaticInjection, sys, name)
            PSY.set_bus!(device, PSY.get_bus(sys, 100))
        end
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
        @test sim.status == PSID.BUILT
        log =
            read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test has_device == occursin("buses are out of service", log)
        @test has_device == occursin(name, log)
        @test execute!(sim, Rodas4()) == PSID.SIMULATION_FINALIZED
        (sim.x0_init, last(get_voltage_magnitude_series(read_results(sim), 101)))
    end
    @test runs[1] == runs[2]
end

@testset "Test the input System does not change" begin
    sys = build_threebus()
    before = joinpath(mktempdir(), "system.json")
    after = joinpath(mktempdir(), "system.json")
    PSY.to_file(sys, before)
    sim = build_simulation(sys)
    @test sim.status == PSID.BUILT
    PSY.to_file(sys, after)
    @test read(before, String) == read(after, String)
end

@testset "Test Source on its own base power" begin
    sys = build_omib()
    x0 = build_simulation(sys).x0_init
    source = first(get_components(Source, sys))
    PSY.set_base_voltage!(source, PSY.get_base_voltage(PSY.get_bus(source)))
    PSY.rebase_component!(source, 40.0)
    sim = build_simulation(sys)
    @test sim.status == PSID.BUILT
    @test sim.x0_init ≈ x0 atol = 1e-8

    @test execute!(sim, IDA(); saveat = 0.1) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    active, reactive = PSID.get_power(op, source) .* (40.0 / PSY.get_base_power(sys))
    Vm, θ = PSID.get_voltage(op, PSY.get_bus(source))
    current = conj(complex(active, reactive) / (Vm * cis(θ)))
    _, current_r = PSID.get_source_real_current_series(results, get_name(source))
    _, current_i = PSID.get_source_imaginary_current_series(results, get_name(source))
    @test current_r[1] ≈ real(current) atol = 1e-5
    @test current_i[1] ≈ imag(current) atol = 1e-5
    generator = get_name(omib_generator(sys))
    @test_throws "$generator is not a Source" get_source_real_current_series(
        results,
        generator,
    )
    @test_throws "Device other not found" get_source_real_current_series(results, "other")
end

# Bases of the Source and of its dynamic model, in MVA.
const SOURCE_BASES = ((100.0, 100.0), (40.0, 40.0), (100.0, 40.0))

function rebase_source!(source, base_power)
    PSY.set_base_voltage!(source, PSY.get_base_voltage(PSY.get_bus(source)))
    PSY.rebase_component!(source, base_power)
    return
end

@testset "Test PeriodicVariableSource on $dynamic_base MVA, Source on $static_base MVA" for (
    static_base,
    dynamic_base,
) in SOURCE_BASES
    sys = build_omib()
    source = first(get_components(Source, sys))
    PSY.set_R_th!(source, 0.01 * u"SU")
    PSY.set_X_th!(source, 0.1 * u"SU")
    rebase_source!(source, static_base)
    pvs = PeriodicVariableSource(;
        name = get_name(source),
        R_th = 0.01 * dynamic_base / 100.0,
        X_th = 0.1 * dynamic_base / 100.0,
        base_power = dynamic_base,
    )
    set_dynamic_injector!(source, pvs)
    sim = build_simulation(sys)
    test_solved_voltages(sim)

    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    active, reactive = PSID.get_power(op, source) .* (static_base / 100.0)
    Vm, θ = PSID.get_voltage(op, PSY.get_bus(source))
    current = conj(complex(active, reactive) / (Vm * cis(θ)))
    internal_voltage = Vm * cis(θ) + complex(0.01, 0.1) * current
    states = read_initial_conditions(sim)[get_name(source)]
    @test states[:Vt] * cis(states[:θt]) ≈ internal_voltage atol = 1e-6

    @test execute!(sim, IDA(); saveat = 0.1) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    @test get_real_current_series(results, get_name(source))[2][1] ≈ real(current) atol =
        1e-5
    @test get_imaginary_current_series(results, get_name(source))[2][1] ≈ imag(current) atol =
        1e-5
end

function build_stiff_source(R_th)
    sys = build_omib()
    source = first(get_components(Source, sys))
    PSY.set_R_th!(source, R_th * u"SU")
    PSY.set_X_th!(source, 0.0 * u"SU")
    return sys, source
end

# An impedance of 1e-8 has currents with terms of 1e8, so their rounding error is above 1e-8.
@testset "Test a stiff Source, with dynamic model = $is_dynamic" for is_dynamic in
                                                                     (false, true)
    sys, source = build_stiff_source(1e-8)
    is_dynamic && set_dynamic_injector!(
        source,
        PeriodicVariableSource(; name = get_name(source), R_th = 1e-8, X_th = 0.0),
    )
    sim = build_simulation(sys; console_level = Logging.Error + 1)
    @test sim.status == PSID.BUILT
    if sim.status == PSID.BUILT
        test_solved_voltages(sim)
        @test execute!(sim, IDA(); saveat = 0.1) == PSID.SIMULATION_FINALIZED
    end
end

# The solver stops here because its steps are small, and the rounding error of the source stays in
# the residual with any sign.
@testset "Test a large residual stops the build, whatever its sign" begin
    statuses = map(range(0.5e-13, 2e-13; length = 16)) do R_th
        sys, _ = build_stiff_source(R_th)
        sim = build_simulation(sys; console_level = Logging.Error + 1)
        sim.status == PSID.BUILD_FAILED && return sim.status
        x0 = PSID.get_initial_conditions(sim)
        inputs = PSID.get_simulation_inputs(sim)
        residual = similar(x0)
        model = ResidualModel(inputs, x0, PSID.SimCache)
        model(residual, zeros(length(x0)), x0, inputs, 0.0)
        @test sum(abs, residual) <= PSID.MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE
        return sim.status
    end
    @test PSID.BUILD_FAILED in statuses
end

@testset "Test CSVGN1 on $dynamic_base MVA, Source on $static_base MVA" for (
    static_base,
    dynamic_base,
) in SOURCE_BASES

    # CSVGN1 takes the place of the unit at bus 103, so it is alone on its bus.
    sys = build_threebus()
    bus = PSY.get_bus(sys, 103)
    unit = only(get_components(g -> PSY.get_bus(g) == bus, ThermalStandard, sys))
    remove_component!(sys, get_dynamic_injector(unit))
    remove_component!(sys, unit)
    source = Source(;
        name = "svc",
        available = true,
        bus = bus,
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        reactive_power_limits = (min = -10.0, max = 10.0),
        R_th = 0.0,
        X_th = 0.1 * static_base / 100.0,
        base_power = static_base,
        input_basis = u"CU",
    )
    add_component!(sys, source)
    svc = CSVGN1(;
        name = "svc",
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
        base_power = dynamic_base,
        R_th = 0.0,
        X_th = 0.1 * dynamic_base / 100.0,
    )
    set_dynamic_injector!(source, svc)
    sim = build_simulation(sys)
    test_solved_voltages(sim)
end

@testset "Test load base power" begin
    # 30 MW on a 100 MVA system.
    for (T, reactive_power) in
        ((PowerLoad, 0.1), (StandardLoad, 0.06), (ExponentialLoad, 0.1))
        sys = build_omib()
        add_test_load!(sys, T)
        sim = build_simulation(sys)
        test_solved_voltages(sim)
        @test execute!(sim, IDA(); saveat = 0.1) == PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        _, active = get_activepower_series(results, "test-load")
        _, reactive = get_reactivepower_series(results, "test-load")
        @test abs(active[1]) ≈ 0.3 atol = 1e-6
        @test abs(reactive[1]) ≈ reactive_power atol = 1e-6
    end

    sys = build_omib()
    add_test_load!(sys, PowerLoad)
    _, wrapper = test_load_wrapper(sys)
    @test PSID.get_P_power(wrapper) ≈ 0.3
    @test PSID.get_Q_power(wrapper) ≈ 0.1

    sys = build_omib()
    add_test_load!(sys, StandardLoad)
    _, wrapper = test_load_wrapper(sys)
    @test zip_terms(wrapper) ≈ [0.05, 0.01, 0.1, 0.02, 0.15, 0.03]
    @test PSID.get_V_ref(wrapper) ≈ OMIB_VOLTAGES[102]

    sys = build_omib()
    add_test_load!(sys, ExponentialLoad)
    _, wrapper = test_load_wrapper(sys)
    @test exponential_powers(wrapper) ≈ [0.3, 0.1]
end

@testset "Test $model on a load with another base power" for model in
                                                             (
    Ind_Motor,
    Ind_Motor3rd,
    ActiveLoad,
)
    sys = build_omib()
    load = add_test_load!(sys, PowerLoad)
    dynamic_load = model(load)
    set_dynamic_injector!(load, dynamic_load)
    @test PSY.get_base_power(dynamic_load) != PSY.get_base_power(load)
    test_solved_voltages(build_simulation(sys))
end

@testset "The results do not depend on the base power of the system or of a $T" for T in (
    PowerLoad,
    StandardLoad,
    ExponentialLoad,
)
    sys = build_omib()
    load = add_test_load!(sys, T)
    sim, _ = test_same_physics(sys, with_system_base(sys, 50.0))
    PSY.rebase_component!(load, 200.0)
    @test PSID.get_initial_conditions(sim) ≈
          PSID.get_initial_conditions(build_simulation(sys)) atol = 1e-8
end

@testset "Test LoadChange and LoadTrip on a $T with its own base power" for (
    T,
    values,
    before,
    signals,
) in (
    (PowerLoad, constant_powers, [0.3, 0.1], POWER_SIGNALS),
    (PSY.InterruptiblePowerLoad, constant_powers, [0.3, 0.1], POWER_SIGNALS),
    (PSY.ShiftablePowerLoad, constant_powers, [0.3, 0.1], POWER_SIGNALS),
    (PSY.MotorLoad, constant_powers, [0.3, 0.1], POWER_SIGNALS),
    (StandardLoad, zip_terms, [0.05, 0.01, 0.1, 0.02, 0.15, 0.03], ZIP_SIGNALS),
    (
        PSY.InterruptibleStandardLoad,
        zip_terms,
        [0.05, 0.01, 0.1, 0.02, 0.15, 0.03],
        ZIP_SIGNALS,
    ),
    (ExponentialLoad, exponential_powers, [0.3, 0.1], POWER_SIGNALS),
)
    sys = build_omib()
    load = add_test_load!(sys, T)
    # 0.8 per unit on the load is 0.4 on the system, for the changed term only.
    for (ix, signal) in enumerate(signals)
        inputs, wrapper = test_load_wrapper(sys)
        affect! = PSID.get_affect(inputs, sys, LoadChange(1.0, load, signal, 0.8))
        affect!(MockIntegrator(inputs))
        @test values(wrapper) ≈ setindex!(copy(before), 0.4, ix)
    end
    # The error lists only the signals of this load.
    for signal in setdiff((:P_ref, :Q_ref, ZIP_SIGNALS...), signals)
        lists_signals(message) =
            occursin("test-load does not accept the signal $(repr(signal)).", message) &&
            issetequal(
                split(match(r"Its signals are (.*)\.", message)[1], ", "),
                repr.(signals),
            )
        @test_throws lists_signals LoadChange(1.0, load, signal, 0.8)
    end

    inputs, wrapper = test_load_wrapper(sys)
    affect! = PSID.get_affect(inputs, sys, LoadTrip(1.0, load))
    affect!(MockIntegrator(inputs))
    @test maximum(abs, values(wrapper)) < 1e-12
end

@testset "Test warning for an available unit that is not online" begin
    sys = build_omib()
    @test_logs min_level = Logging.Warn PSID._warn_offline_units(sys)
    unit = HydroDispatch(;
        name = "hydro-unit",
        available = true,
        bus = PSY.get_bus(omib_generator(sys)),
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        rating = 1.0,
        prime_mover_type = PSY.PrimeMovers.HY,
        active_power_limits = (min = 0.0, max = 1.0),
        reactive_power_limits = nothing,
        ramp_limits = nothing,
        time_limits = nothing,
        base_power = 100.0,
        input_basis = u"CU",
    )
    add_classic_unit!(sys, unit)
    sim = build_simulation(sys)
    @test count("hydro-unit is available but its status is OFFLINE", simulation_log(sim)) ==
          1
    @test_logs (:warn, r"hydro-unit is available but") match_mode = :any small_signal_analysis(
        ResidualModel,
        sys,
    )
    @test_logs (:warn, r"hydro-unit is available but") match_mode = :any get_jacobian(
        ResidualModel,
        sys,
    )

    PSY.set_status!(unit, PSY.OperationalStates.ONLINE)
    @test_logs min_level = Logging.Warn PSID._warn_offline_units(sys)
end

@testset "Test the warning about HVDC lines" begin
    sys = build_threebus()
    line = PSY.TwoTerminalGenericHVDCLine(;
        name = "dc-line",
        available = true,
        active_power_setpoint = 0.3,
        arc = PSY.get_arc(first(get_components(Line, sys))),
        rating = 1.0,
        reactive_power_limits_from = (min = -1.0, max = 1.0),
        reactive_power_limits_to = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, line)
    message = "does not have the power of dc-line"
    @test count(message, simulation_log(build_simulation(sys))) == 1
    # Without a flow, the start is the power flow.
    PSY.set_active_power_setpoint!(line, 0.0 * u"CU")
    sim = build_simulation(sys)
    @test !occursin(message, simulation_log(sim))
    test_solved_voltages(sim)
    PSY.set_active_power_setpoint!(line, 0.3 * u"CU")
    PSY.set_available!(line, false)
    @test_logs min_level = Logging.Warn PSID._warn_ignored_models(sys)
end

@testset "A unit with a status is online only at ONLINE" begin
    always_online = which(PSID._is_online, (PSY.StaticInjection,))
    for T in IS.get_all_concrete_subtypes(PSY.StaticInjection)
        parentmodule(T) === PSY || continue
        @test (which(PSID._is_online, (T,)) != always_online) == hasfield(T, :status)
    end
end

@testset "The error of a machine without a start torque names the machine" begin
    generator = omib_generator(build_omib())
    @test isnothing(PSID._check_start_torque(generator, 0.5, 0.5, 1.0))
    for τm0 in (NaN, 0.6)
        message = "Device $(get_name(generator)): the power flow gives an active power of 0.5"
        @test_throws message PSID._check_start_torque(generator, τm0, 0.5, 0.0)
        @test_throws IS.ConflictingInputsError PSID._check_start_torque(
            generator,
            τm0,
            0.5,
            0.0,
        )
    end
end

@testset "Test Ybus from branches" begin
    sys = build_threebus()
    ybus = PSID.build_ybus_from_branches(
        collect(get_components(Line, sys)),
        sort!(collect(get_components(ACBus, sys)); by = get_number);
        base_power = PSY.get_base_power(sys),
    )
    expected = PNM.Ybus(sys; include_constant_impedance_loads = false)
    @test ybus.data ≈ expected.data rtol = 1e-6
end

# ThreeBusMulti.raw with a switched shunt record on bus 103, `binit` in Mvar at 1 per unit.
function load_switched_shunt_case(binit)
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse/DEGOV1")
    header = "Begin Switched shunt data\n"
    record = "   103,1,0,1,1.05000,0.95000,     0,  100.0,'            ',  $binit, 3, 20.00\n"
    raw = joinpath(mktempdir(), "switched_shunt.raw")
    write(
        raw,
        replace(
            read(joinpath(folder, "ThreeBusMulti.raw"), String),
            header => header * record,
        ),
    )
    sys, _ = load_case(raw, joinpath(folder, "ThreeBus_DEGOV1_nodelay_flag0.dyr"))
    foreach(transform_load_to_constant_power, get_components(PSY.StandardLoad, sys))
    return sys, only(get_components(PSY.SwitchedAdmittance, sys))
end

@testset "Test a switched shunt starts at the power flow voltages" begin
    sys, shunt = load_switched_shunt_case(60.0)
    @test PSY.get_admittance_setting(shunt) ≈ 0.6
    test_solved_voltages(build_simulation(sys); atol = 1e-8)
    sim = build_simulation(sys; power_flow = solve_test_power_flow(sys))
    test_solved_voltages(sim; atol = 1e-8)

    # The shunt is a constant admittance: it equals a fixed shunt, also after a trip.
    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    trip = BranchTrip(0.1, Line, "BUS 1-BUS 2-i_1")
    function run_voltage()
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), trip)
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return last(get_voltage_magnitude_series(read_results(sim), 103))
    end
    switched = run_voltage()
    PSY.set_available!(shunt, false)
    fixed = PSY.FixedAdmittance(;
        name = "fixed-shunt",
        available = true,
        bus = PSY.get_bus(shunt),
        Y = 0.6im,
    )
    add_component!(sys, fixed)
    @test maximum(abs, switched - run_voltage()) < 1e-6
    @test maximum(abs, switched .- switched[1]) > 1e-2
end

@testset "Test the engaged blocks of a switched shunt" begin
    sys, shunt = load_switched_shunt_case(60.0)
    PSY.set_admittance_setting!(shunt, nothing)
    PSY.set_Y_increase!(shunt, [0.01 + 0.2im, -0.1im])
    PSY.set_number_of_steps!(shunt, [3, 2])
    PSY.set_number_engaged!(shunt, [2, 1])
    sim = build_simulation(sys)
    test_solved_voltages(sim; atol = 1e-8)
    wrapper = only(PSID.get_static_loads(PSID.get_simulation_inputs(sim)))
    V = PSID.get_V_ref(wrapper)
    @test PSID.get_P_impedance(wrapper) ≈ 0.02 * V^2
    @test PSID.get_Q_impedance(wrapper) ≈ -0.3 * V^2
end

@testset "Test the largest unit on the reference bus gives the frequency" begin
    function reference_unit(units)
        sys = build_omib()
        bus = PSY.get_bus(omib_generator(sys))
        source = only(get_components(Source, sys))
        remove_component!(sys, source)
        PSY.set_bustype!(PSY.get_bus(source), PSY.ACBusTypes.PQ)
        PSY.set_bustype!(bus, PSY.ACBusTypes.REF)
        for (name, base_power) in units
            add_second_unit!(
                sys;
                name = name,
                active_power_setpoint = 0.1,
                base_power = base_power,
            )
        end
        inputs = PSID.SimulationInputs(ResidualModel, sys, ReferenceBus())
        ix = PSID.get_global_vars_update_pointers(inputs)[PSID.GLOBAL_VAR_SYS_FREQ_INDEX]
        # The order of the devices does not matter.
        devices = reverse(PSID.get_dynamic_injectors(inputs))
        @test PSID.get_frequency_reference!(ReferenceBus, devices, []) == ix
        is_reference(d) = PSID.get_global_index(d)[:ω] == ix
        return get_name(only(filter(is_reference, PSID.get_dynamic_injectors(inputs))))
    end
    # The unit of the case is generator-102-1, with 100 MVA.
    @test reference_unit([("b", 50.0), ("a", 250.0), ("c", 80.0)]) == "a"
    @test reference_unit([("a", 50.0), ("b", 60.0)]) == "generator-102-1"
    # Units of equal size: the first name.
    @test reference_unit([("b", 250.0), ("a", 250.0)]) == "a"
    @test reference_unit([("a", 250.0), ("b", 250.0)]) == "a"
end

const EQUIVALENT_LOADS = (
    (PSY.InterruptiblePowerLoad, PowerLoad),
    (PSY.ShiftablePowerLoad, PowerLoad),
    (PSY.MotorLoad, PowerLoad),
    (PSY.InterruptibleStandardLoad, StandardLoad),
)

@testset "Test $T starts at the power flow voltages and acts as $U" for (T, U) in
                                                                        EQUIVALENT_LOADS
    function run_load(L, perturbation)
        sys = build_omib()
        load = add_test_load!(sys, L)
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 1.0),
            perturbation(load),
        )
        test_solved_voltages(sim; atol = 1e-8)
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        return (
            last(get_voltage_magnitude_series(results, 102)),
            last(get_activepower_series(results, "test-load")),
            last(get_reactivepower_series(results, "test-load")),
        )
    end
    for perturbation in
        (load -> LoadTrip(0.1, load), load -> LoadChange(0.1, load, :P_ref_power, 0.2))
        voltage, active, reactive = run_load(T, perturbation)
        expected = run_load(U, perturbation)
        @test voltage ≈ expected[1]
        @test active ≈ expected[2]
        @test reactive ≈ expected[3]
        @test maximum(abs, voltage .- voltage[1]) > 1e-5
    end
end

struct UnknownLoad <: PSY.ElectricLoad end
PSY.get_name(::UnknownLoad) = "unknown-load"

@testset "Test a load without a model gives an error" begin
    @test_throws "unknown-load" PSID._zip_load_terms(UnknownLoad(), 1.0)
end

@testset "Test LoadTrip and LoadChange on a switched shunt give an error" begin
    sys, shunt = load_switched_shunt_case(60.0)
    inputs, _ = test_load_wrapper(sys)
    @test_throws "does not support" PSID.get_affect(inputs, sys, LoadTrip(1.0, shunt))
    @test_throws "does not support" LoadChange(1.0, shunt, :Q_ref_power, 0.5)
end

@testset "Test LoadTrip and LoadChange of a $T with a dynamic model" for T in (
    PowerLoad,
    PSY.MotorLoad,
)
    # Two loads on one bus. The trip of the first must not change the second.
    function build_two_loads()
        sys = build_omib()
        motor, static_load =
            (
                add_test_load!(sys, L; name = n) for
                (L, n) in ((T, "motor"), (StandardLoad, "static"))
            )
        transform_load_to_constant_impedance(static_load)
        return sys, motor
    end
    function run_voltage(sys, trip)
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), trip)
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return last(get_voltage_magnitude_series(read_results(sim), 102))
    end

    sys, motor = build_two_loads()
    expected = run_voltage(sys, LoadTrip(0.1, motor))

    sys, motor = build_two_loads()
    set_dynamic_injector!(motor, Ind_Motor(motor))
    for perturbation in (LoadTrip(0.1, motor), LoadChange(0.1, motor, :P_ref_power, 0.2))
        sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 1.0), perturbation)
        @test sim.status == PSID.BUILD_FAILED
        @test occursin("motor has a dynamic model", simulation_log(sim))
        inputs, _ = test_load_wrapper(sys)
        @test_throws "GeneratorTrip" PSID.get_affect(inputs, sys, perturbation)
    end

    # A GeneratorTrip of the dynamic model leaves the same network as the trip of a static load.
    voltage = run_voltage(sys, GeneratorTrip(0.1, get_dynamic_injector(motor)))
    @test maximum(abs, voltage - expected) < 1e-6
    @test maximum(abs, voltage .- voltage[1]) > 1e-4
end

@testset "Test the power and current series of a switched shunt" begin
    sys, shunt = load_switched_shunt_case(60.0)
    PSY.set_admittance_setting!(shunt, nothing)
    PSY.set_Y_increase!(shunt, [0.01 + 0.3im])
    PSY.set_number_of_steps!(shunt, [2])
    PSY.set_number_engaged!(shunt, [2])
    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    trip = BranchTrip(0.1, Line, "BUS 1-BUS 2-i_1")
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), trip)
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    name = get_name(shunt)
    for options in ((;), (unique_timestamps = false,), (dt = 0.01,), (dt = [0.05, 0.5],))
        series(f, args...) = last(f(results, args...; options...))
        V =
            series(get_voltage_magnitude_series, 103) .*
            cis.(series(get_voltage_angle_series, 103))
        current =
            complex.(
                series(get_real_current_series, name),
                series(get_imaginary_current_series, name),
            )
        power =
            complex.(
                series(get_activepower_series, name),
                series(get_reactivepower_series, name),
            )
        # The values are what the shunt takes from the bus, as for a load.
        @test current ≈ (0.02 + 0.6im) .* V
        @test power ≈ (0.02 - 0.6im) .* abs2.(V)
    end
end

# The machine holds bus 102 at 1.04 per unit and feeds a load at bus 101 through the lines.
function build_radial_load(::Type{T}) where {T <: PSY.ElectricLoad}
    sys = build_omib()
    source = only(get_components(Source, sys))
    load_bus = PSY.get_bus(source)
    remove_component!(sys, source)
    PSY.set_bustype!(load_bus, PSY.ACBusTypes.PQ)
    PSY.set_bustype!(PSY.get_bus(omib_generator(sys)), PSY.ACBusTypes.REF)
    load = add_test_load!(sys, T)
    PSY.set_bus!(load, load_bus)
    return sys, load
end

function build_radial_impedance()
    sys, load = build_radial_load(StandardLoad)
    transform_load_to_constant_impedance(load)
    return sys, load
end

# Voltage of the load bus and complex power of the load, on the system base.
function initial_load_state(sim)
    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    load = first(get_components(PSY.ElectricLoad, PSID.get_system(sim)))
    power = complex(PSID.get_power(op, load)...) * PSY.get_base_power(load) / 100.0
    return first(PSID.get_voltage(op, PSY.get_bus(load))), power
end

# A run without events stays at the solved voltages.
function test_rest(sim)
    test_solved_voltages(sim; atol = 1e-8)
    @test execute!(sim, IDA(); abstol = 1e-9, reltol = 1e-9) == PSID.SIMULATION_FINALIZED
    x0 = sim.x0_init
    @test maximum(maximum(abs, u - x0) for u in PSID.get_solution(read_results(sim)).u) <
          1e-6
    return
end

const CONSTANT_POWER_WARNING = "The power flow holds the loads that depend on the voltage"
const SOLVED_AGAIN_WARNING = "The supplied power flow has loads that depend on the voltage"

exact_loads(sys; kwargs...) =
    build_simulation(sys; use_constant_power_loads_in_pf = false, kwargs...)

@testset "Test a constant impedance load behind a line against the solution by hand" begin
    sys, load = build_radial_impedance()
    lines = get_components(Line, sys)
    y_series = sum(1 / complex(PSY.get_r(l, u"SU"), PSY.get_x(l, u"SU")) for l in lines)
    @test all(iszero(PSY.get_b(l, u"SU").to) for l in lines)
    z = 1 / y_series
    E = OMIB_VOLTAGES[102]
    rated = 0.3 + 0.06im

    # V = E - z I, with I = conj(S) V at constant impedance and conj(S / V) at constant power,
    # which gives E^2 V^2 = |V^2 + z conj(S)|^2.
    V_impedance = E / abs(1 + z * conj(rated))
    a = real(z * conj(rated)) - E^2 / 2
    V_power = sqrt(-a + sqrt(a^2 - abs2(z * rated)))
    @test abs(V_impedance - V_power) > 1e-4

    exact = exact_loads(sys)
    V, power = initial_load_state(exact)
    @test V ≈ V_impedance atol = 1e-6
    @test power ≈ rated * V_impedance^2 atol = 1e-6
    test_rest(exact)

    default = build_simulation(sys)
    V, power = initial_load_state(default)
    @test V ≈ V_power atol = 1e-6
    @test power ≈ rated atol = 1e-9
    test_rest(default)
end

@testset "Test a $T with all its terms in both load modes" for (T, law) in (
    (StandardLoad, V -> 0.05 + 0.1V + 0.15V^2 + im * (0.01 + 0.02V + 0.03V^2)),
    (
        PSY.InterruptibleStandardLoad,
        V -> 0.05 + 0.1V + 0.15V^2 + im * (0.01 + 0.02V + 0.03V^2),
    ),
    (ExponentialLoad, V -> 0.3V + 0.1im * V^2),
)
    sys, _ = build_radial_load(T)
    for (sim, V_ref) in ((exact_loads(sys), V -> 1.0), (build_simulation(sys), identity))
        V, power = initial_load_state(sim)
        @test abs(V - 1.0) > 1e-3
        @test power ≈ law(V / V_ref(V)) atol = 1e-9
        test_rest(sim)
        results = read_results(sim)
        @test first(last(get_activepower_series(results, "test-load"))) ≈ real(power) atol =
            1e-8
        @test first(last(get_reactivepower_series(results, "test-load"))) ≈ imag(power) atol =
            1e-8
    end
end

@testset "Test an exponential load with an exponent that PowerFlows does not have" begin
    sys, load = build_radial_load(ExponentialLoad)
    PSY.set_alpha!(load, 1.5)
    sim = build_simulation(sys)
    V, power = initial_load_state(sim)
    @test power ≈ 0.3 + 0.1im
    @test occursin(CONSTANT_POWER_WARNING, simulation_log(sim))
    test_rest(sim)
    @test only(PSID.get_exp_params(only(PSID.get_static_loads(sim.inputs)))).P_coeff == 1.5
    # The System of the user keeps its exponents.
    @test build_simulation(sys).x0_init == sim.x0_init
    Simulation!(ResidualModel, sys, mktempdir(), (0.0, 1.0))
    @test (PSY.get_alpha(load), PSY.get_beta(load)) == (1.5, 2.0)

    @test_throws "test-load" exact_loads(sys)
    @test_throws "use_constant_power_loads_in_pf" exact_loads(sys)
    @test_throws IS.ConflictingInputsError exact_loads(sys)
    PSY.set_available!(load, false)
    @test exact_loads(sys).status == PSID.BUILT
end

@testset "Test the warning about constant power loads" begin
    count_warnings(sim) = count(CONSTANT_POWER_WARNING, simulation_log(sim))
    sys, load = build_radial_impedance()
    sim = build_simulation(sys)
    @test count_warnings(sim) == 1
    @test occursin("(1: test-load)", simulation_log(sim))
    @test occursin("use_constant_power_loads_in_pf = false", simulation_log(sim))
    @test count_warnings(exact_loads(sys)) == 0
    PSID.reset!(sim)
    @test count_warnings(sim) == 1
    warning = (:warn, Regex(CONSTANT_POWER_WARNING))
    @test_logs warning match_mode = :any get_jacobian(ResidualModel, sys)

    # Four loads give three names.
    for n in 1:3
        add_test_load!(sys, StandardLoad; name = "load-$n")
    end
    @test occursin(
        "(4: load-1, load-2, load-3, ...)",
        simulation_log(build_simulation(sys)),
    )

    transform_load_to_constant_power(load)
    foreach(transform_load_to_constant_power, get_components(StandardLoad, sys))
    @test count_warnings(build_simulation(sys)) == 0
    for T in (PowerLoad, PSY.MotorLoad)
        @test count_warnings(build_simulation(first(build_radial_load(T)))) == 0
    end
    sys, load = build_radial_load(ExponentialLoad)
    PSY.set_alpha!(load, 0.0)
    PSY.set_beta!(load, 0.0)
    @test count_warnings(build_simulation(sys)) == 0
    sys, _ = load_switched_shunt_case(60.0)
    @test count_warnings(build_simulation(sys)) == 0
end

@testset "Test supplied power flow data in both load modes" begin
    sys, load = build_radial_impedance()
    constant_power_sys = deepcopy(sys)
    foreach(
        transform_load_to_constant_power,
        get_components(StandardLoad, constant_power_sys),
    )
    exact_data = solve_test_power_flow(sys)
    constant_power_data = solve_test_power_flow(constant_power_sys)
    V_exact, V_constant =
        (minimum(PF.get_bus_magnitude(d)) for d in (exact_data, constant_power_data))
    @test abs(V_exact - V_constant) > 1e-4

    # The data agrees with the keyword: no new solve.
    sim = build_simulation(sys; power_flow = constant_power_data)
    @test first(initial_load_state(sim)) == V_constant
    @test !occursin(SOLVED_AGAIN_WARNING, simulation_log(sim))
    test_rest(sim)
    sim = exact_loads(sys; power_flow = exact_data)
    @test first(initial_load_state(sim)) == V_exact
    test_rest(sim)

    # The default solves the data again, and the data does not change.
    before = copy(exact_data.bus_active_power_constant_impedance_withdrawals)
    sim = build_simulation(sys; power_flow = exact_data)
    V, power = initial_load_state(sim)
    @test V ≈ V_constant atol = 1e-8
    @test power ≈ 0.3 + 0.06im
    log = simulation_log(sim)
    @test count(SOLVED_AGAIN_WARNING, log) == 1
    @test occursin("use_constant_power_loads_in_pf = false", log)
    change = parse(Float64, match(r"voltages change by up to (\S+)", log)[1])
    angles =
        PF.get_bus_angles(exact_data)[:, 1] - PF.get_bus_angles(constant_power_data)[:, 1]
    @test change ≈ max(abs(V_exact - V_constant), maximum(abs, angles)) atol = 1e-8
    @test minimum(PF.get_bus_magnitude(exact_data)) == V_exact
    @test exact_data.bus_active_power_constant_impedance_withdrawals == before
    test_rest(sim)

    # Constant power data is not a solution of the network with the exact loads.
    sim = exact_loads(sys; power_flow = constant_power_data)
    @test sim.status == PSID.BUILD_FAILED
    @test occursin("does not belong to this System", simulation_log(sim))
    @test occursin("use_constant_power_loads_in_pf = false", simulation_log(sim))

    # The residual check finds a larger difference first.
    inputs = PSID.get_simulation_inputs(exact_loads(sys))
    residual = zeros(PSID.get_variable_count(inputs))
    residual[1] = 20.0
    @test_throws "use_constant_power_loads_in_pf" PSID._check_residual(
        residual,
        inputs,
        PSID.MAX_INIT_RESIDUAL,
    )
    # The limit is for each equation, and not for their sum, which grows with the system.
    residual .= 0.9 * PSID.MAX_INIT_RESIDUAL
    @test isnothing(PSID._check_residual(residual, inputs, PSID.MAX_INIT_RESIDUAL))
    residual[1] = NaN
    @test_throws "NaN" PSID._check_residual(residual, inputs, PSID.MAX_INIT_RESIDUAL)

    # Data of another System is still an error.
    for line in get_components(Line, sys)
        PSY.set_x!(line, 1.3 * PSY.get_x(line, u"SU") * u"SU")
    end
    sim = build_simulation(sys; power_flow = exact_data)
    @test sim.status == PSID.BUILD_FAILED
    @test occursin("does not belong to this System", simulation_log(sim))
end

@testset "Test supplied data that has no solution at constant power" begin
    sys, load = build_radial_impedance()
    PSY.set_impedance_active_power!(load, 30.0 * u"SU")
    data = solve_test_power_flow(sys)
    @test first(PF.get_converged(data))
    @test exact_loads(sys; power_flow = data).status == PSID.BUILT
    sim = build_simulation(sys; power_flow = data, console_level = Logging.Error)
    @test sim.status == PSID.BUILD_FAILED
    @test occursin(
        "at constant power, and that power flow did not converge",
        simulation_log(sim),
    )
    @test occursin("use_constant_power_loads_in_pf = false", simulation_log(sim))
end

@testset "Test data with a switched shunt and loads that depend on the voltage" begin
    sys, _ = load_switched_shunt_case(60.0)
    # The shunt alone does not make a new solve.
    sim = build_simulation(sys; power_flow = solve_test_power_flow(sys))
    @test !occursin(SOLVED_AGAIN_WARNING, simulation_log(sim))

    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    data = solve_test_power_flow(sys)
    test_rest(exact_loads(sys))
    sim = exact_loads(sys; power_flow = data)
    @test sim.x0_init ≈ exact_loads(sys).x0_init atol = 1e-7
    sim = build_simulation(sys; power_flow = data)
    @test occursin(SOLVED_AGAIN_WARNING, simulation_log(sim))
    @test sim.x0_init ≈ build_simulation(sys).x0_init atol = 1e-7
end

@testset "Test data that keeps its settings in the new solve" begin
    # The unit has less reactive power than its voltage setpoint needs.
    sys = build_omib()
    add_test_load!(sys, StandardLoad)
    PSY.set_reactive_power_limits!(
        omib_generator(sys),
        (min = -0.01 * u"SU", max = 0.01 * u"SU"),
    )
    data = solve_test_power_flow(sys; check_reactive_power_limits = true)
    sim = build_simulation(sys; power_flow = data)
    test_solved_voltages(sim; atol = 1e-7)
    @test occursin(SOLVED_AGAIN_WARNING, simulation_log(sim))
    op = PSID.get_operating_point(PSID.get_simulation_inputs(sim))
    @test abs(last(PSID.get_power(op, omib_generator(PSID.get_system(sim))))) ≈ 0.01 atol =
        1e-6
end

@testset "Test an artifact in both load modes" begin
    sys, load = build_radial_impedance()
    artifact = joinpath(mktempdir(), "case")
    PF.write_outputs(artifact, solve_test_power_flow(sys), sys)
    sim = exact_loads(sys; power_flow = artifact)
    @test !occursin("differ from the new power flow", simulation_log(sim))
    @test sim.x0_init ≈ exact_loads(sys).x0_init atol = 1e-8
    sim = build_simulation(sys; power_flow = artifact)
    @test occursin("differ from the new power flow", simulation_log(sim))
    @test occursin("`use_constant_power_loads_in_pf = true` gives", simulation_log(sim))
    @test sim.x0_init ≈ build_simulation(sys).x0_init atol = 1e-8

    # A small change gives the warning too, and none does not.
    PSY.set_impedance_active_power!(load, 0.01 * u"SU")
    PSY.set_impedance_reactive_power!(load, 0.0 * u"SU")
    small = joinpath(mktempdir(), "case")
    PF.write_outputs(small, solve_test_power_flow(sys), sys)
    log = simulation_log(build_simulation(sys; power_flow = small))
    change = parse(Float64, match(r"power flow solution by up to (\S+)", log)[1])
    @test 1e-8 < change < PSID.ARTIFACT_VOLTAGE_TOLERANCE
    log = simulation_log(exact_loads(sys; power_flow = small))
    @test !occursin("differ from the new power flow", log)
end

@testset "Test a motor needs constant power loads in the power flow" begin
    for (T, model) in (
        (StandardLoad, Ind_Motor),
        (ExponentialLoad, Ind_Motor3rd),
        (PSY.MotorLoad, Ind_Motor),
    )
        sys, load = build_radial_load(T)
        set_dynamic_injector!(load, model(load))
        name = string(nameof(typeof(PSY.get_dynamic_injector(load))))
        for text in ("test-load", name, "no model of it", "use_constant_power_loads_in_pf")
            @test_throws text exact_loads(sys)
        end
        @test_throws IS.ConflictingInputsError exact_loads(sys)
        test_rest(build_simulation(sys))
        PSY.set_available!(load, false)
        @test exact_loads(sys).status == PSID.BUILT
    end

    # The warning does not recommend a keyword that the build refuses.
    sys, load = build_radial_load(StandardLoad)
    set_dynamic_injector!(load, Ind_Motor(load))
    log = simulation_log(build_simulation(sys))
    @test occursin("or its dynamic model if it has one", log)
    @test occursin("does not allow `use_constant_power_loads_in_pf = false`", log)
    @test !occursin("build the Simulation with", log)

    # Five loads without a model give the problems of three.
    for n in 1:4
        motor = add_test_load!(sys, PowerLoad; name = "motor-$n")
        set_dynamic_injector!(motor, Ind_Motor(motor))
    end
    @test_throws "motor-3" exact_loads(sys)
    @test_throws "and 2 more" exact_loads(sys)
end

@testset "Test an active load holds its power, so it needs no model in the power flow" begin
    for is_differential in (true, false), T in (PowerLoad, StandardLoad)
        sys = build_omib()
        load = add_test_load!(sys, T)
        set_dynamic_injector!(load, ActiveLoad(load))
        PSY.set_is_filter_differential!(PSY.get_dynamic_injector(load), is_differential)
        sim = exact_loads(sys)
        test_rest(sim)

        # The steady state at another voltage takes the same active power.
        wrapper = only(
            d for d in PSID.get_dynamic_injectors(sim.inputs) if get_name(d) == "test-load"
        )
        current_r, current_i = [0.0], [0.0]
        function active_power!(residual, x, V)
            current_r .= 0.0
            current_i .= 0.0
            PSID.device!(
                x, residual, V, 0.0, current_r, current_i, [1.0], [0.0], wrapper, nothing,
                0.0,
            )
            return -V * current_r[1]
        end
        x0 = sim.x0_init[PSID.get_ix_range(wrapper)]
        powers = map((0.9, 1.0, 1.1)) do V
            solution = find_root((r, x) -> active_power!(r, x, V), x0)
            @test solution.f_converged
            return active_power!(similar(x0), solution.zero, V)
        end
        @test all(P -> isapprox(P, powers[2]; rtol = 2e-3), powers)
    end
end

@testset "Test load events and load series with exact loads" begin
    # The rating is at 1.0 per unit before and after the event.
    zip_law(P_Z) = V -> 0.05 + 0.1V + P_Z * V^2
    exponential_law(P0) = V -> P0 * V
    trip(load) = LoadTrip(0.1, load)
    for (T, event, before, after) in (
        (
            StandardLoad,
            load -> LoadChange(0.1, load, :P_ref_impedance, 0.8),
            zip_law(0.15),
            zip_law(0.4),
        ),
        (StandardLoad, trip, zip_law(0.15), V -> 0.0),
        (
            ExponentialLoad,
            load -> LoadChange(0.1, load, :P_ref_power, 0.8),
            exponential_law(0.3),
            exponential_law(0.4),
        ),
        (ExponentialLoad, trip, exponential_law(0.3), V -> 0.0),
    )
        sys, load = build_radial_load(T)
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 1.0),
            event(load);
            use_constant_power_loads_in_pf = false,
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9, saveat = 0.05) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        t, active = get_activepower_series(results, "test-load")
        V = last(get_voltage_magnitude_series(results, 101))
        @test maximum(abs, V .- first(V)) > 1e-4
        first_after = findfirst(>(0.1), t)
        @test active[1:2] ≈ before.(V[1:2]) atol = 1e-8
        @test active[first_after:end] ≈ after.(V[first_after:end]) atol = 1e-8

        # The machine supplies the load and the losses of the lines.
        machine = last(get_activepower_series(results, "generator-102-1"))
        _, reactive = get_reactivepower_series(results, "test-load")
        r = real(
            1 / sum(
                1 / complex(PSY.get_r(l, u"SU"), PSY.get_x(l, u"SU")) for
                l in get_components(Line, sys)
            ),
        )
        losses = r .* (active .^ 2 .+ reactive .^ 2) ./ V .^ 2
        @test machine ≈ active .+ losses atol = 1e-6
    end
end

@testset "Name the states without a valid start" begin
    inputs = PSID.SimulationInputs(
        ResidualModel,
        build_omib(),
        ConstantFrequency(),
    )
    start = zeros(PSID.get_variable_count(inputs))
    wrapper = only(PSID.get_dynamic_injectors(inputs))
    index = PSID.get_global_index(wrapper)
    start[index[:ω]] = 1.0
    @test PSID.check_valid_values(start, inputs) == PSID.BUILD_IN_PROGRESS
    start[index[:δ]] = NaN
    message = r"Invalid initial condition values.*generator-102-1 - :δ"
    status = @test_logs (:error, message) PSID.check_valid_values(start, inputs)
    @test status == PSID.BUILD_FAILED
end

# This can only fail on macOS, where the default solver of PowerFlows does not always give the same
# last bit.
@testset "The power flow of a simulation always gives the same bits" begin
    sys = PSB.build_system(PSB.PSIDSystems, "psid_11bus_andes")
    voltages = map(1:300) do _
        data = PSID._make_power_flow_data(sys)
        PF.solve_power_flow!(data)
        return [PF.get_bus_magnitude(data); PF.get_bus_angles(data)]
    end
    @test allequal(voltages)
end

@testset "The slip of an induction motor at rest" begin
    motor = PSY.SingleCageInductionMachine(;
        name = "motor",
        R_s = 0.013,
        R_r = 0.009,
        X_ls = 0.067,
        X_lr = 0.17,
        X_m = 3.8,
        H = 1.5,
        A = 1.0,
        B = 0.0,
        base_power = 1000.0,
        torque_ref = 0.8,
        B_shunt = 0.0,
    )
    V = 0.97 * cis(0.2)
    # A motor, no load and a generator. The current of the equivalent circuit is the check.
    for P in (0.8, 0.0, -0.8)
        I = conj(complex(P, 0.1) / V)
        ωr, B_shunt, ψ_s, ψ_r, torque = PSID._get_motor_start(motor, V, I)
        slip = 1.0 - ωr
        rotor = iszero(slip) ? 0.0 : inv(0.009 / slip + 0.17im)
        I_s = V / (0.013 + 0.067im + inv(inv(3.8im) + rotor))
        @test I_s + B_shunt * im * V ≈ I
        @test abs(slip) < 0.05
        @test ψ_s ≈ -im * (V - 0.013 * I_s)
        @test torque * ωr^2 ≈ P - 0.013 * abs2(I_s)
    end
    @test_throws "motor can not take" PSID._get_motor_start(motor, V, conj(5.0 / V))
    @test PSID._integrator_start(motor, "K", 0.6, 2.0) == 0.3
    @test PSID._integrator_start(motor, "K", 1e-15, 0.0) == 0.0
    @test_throws "gain K of motor is zero" PSID._integrator_start(motor, "K", 0.6, 0.0)
end
