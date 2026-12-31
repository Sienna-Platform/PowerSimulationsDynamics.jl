"""
Test the sensitivities to the parameters of the lines, transformers and loads, and to the set points
of the power flow. The references are complete runs, each with its own power flow.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/island_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/equation_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/sensitivity_cases.jl"))

const OTHER_LINE = "BUS 2-BUS 3-i_1"
const LOAD_DATA_OF_CASE = (
    available = true,
    base_power = 50.0,
    max_active_power = 1.0,
    max_reactive_power = 1.0,
    input_basis = u"CU",
)
bus_number(sys, number) = PSY.get_bus(sys, number)
the_load(sys) = get_component(StandardLoad, sys, "load1021")
the_source(sys) = only(get_components(Source, sys))

function add_motor!(sys)
    load = PowerLoad(;
        LOAD_DATA_OF_CASE..., name = "motor", bus = bus_number(sys, 103),
        active_power = 0.2, reactive_power = 0.05,
    )
    add_component!(sys, load)
    add_component!(sys, small_motor(load), load)
    return sys
end

function add_switched_shunt!(sys, number)
    shunt = PSY.SwitchedAdmittance(;
        name = "shunt",
        available = true,
        bus = bus_number(sys, number),
        number_engaged = [1],
        number_of_steps = [2],
        Y_increase = [0.1im],
    )
    return add_component!(sys, shunt)
end

function add_second_unit!(sys)
    add_generator!(sys, "second",
        generator -> DynamicGenerator(;
            name = get_name(generator),
            frequency_ref = 60.0,
            synchronous_machine_dynamics = machine_classic(),
            shaft = shaft_damping(),
            excitation_system_dynamics = avr_none(),
            turbine_governor_dynamics = tg_none(),
            power_system_stabilizer_dynamics = pss_none(),
        ); base_power = 40.0)
    return sys
end

function replace_line_with_transformer!(sys, name)
    line = get_component(Line, sys, name)
    remove_component!(sys, line)
    circuit = PSY.TransformerCircuit(;
        available = true,
        arc = PSY.get_arc(line),
        rating = 2.0,
        tap = 0.98,
        alpha = 0.03,
        r = 0.01,
        x = 0.12,
        base_power = 80.0,
        base_voltage_primary = 138.0,
        base_voltage_secondary = 138.0,
        input_basis = u"CU",
    )
    transformer = TwoWindingTransformer(;
        name = "transformer",
        circuit,
        magnetizing_shunt = 0.0 - 0.02im,
        shunt_location = PSY.TwoWindingTransformerShuntLocation.SPLIT,
        input_basis = u"CU",
    )
    return add_component!(sys, transformer)
end

"""
The case of the device parameters with a transformer in place of a line, and with each type of load
and a switched shunt.
"""
function build_network_case(; exponents = (1.5, 2.5))
    sys = build_sensitivity_case()
    load = the_load(sys)
    for (name, value) in (
        (:constant_active_power, 0.1), (:constant_reactive_power, 0.03),
        (:current_active_power, 0.12), (:current_reactive_power, 0.04),
        (:impedance_active_power, 0.2), (:impedance_reactive_power, 0.05),
    )
        setfield!(load, name, value)
    end
    get_component(Line, sys, SENSITIVITY_LINE).b = (from = 0.04, to = 0.06)
    add_component!(
        sys,
        PowerLoad(;
            LOAD_DATA_OF_CASE..., name = "power", bus = bus_number(sys, 102),
            active_power = 0.2, reactive_power = 0.06,
        ),
    )
    add_component!(
        sys,
        PSY.ExponentialLoad(;
            LOAD_DATA_OF_CASE..., name = "exponential", bus = bus_number(sys, 103),
            active_power = 0.3, reactive_power = 0.1,
            alpha = exponents[1], beta = exponents[2],
        ),
    )
    add_switched_shunt!(sys, 103)
    replace_line_with_transformer!(sys, "BUS 1-BUS 3-i_1")
    return sys
end

const LINE_X = PowerFlowSensitivityParameter(Line, SENSITIVITY_LINE, :x)
const NETWORK_PARAMETERS = [
    [PowerFlowSensitivityParameter(Line, SENSITIVITY_LINE, name) for name in (:r, :x, :b)]
    [
        PowerFlowSensitivityParameter(TwoWindingTransformer, "transformer", name) for
        name in (:r, :x, :tap, :alpha)
    ]
]
const LOAD_PARAMETERS = [
    PowerFlowSensitivityParameter(PowerLoad, "power", :active_power),
    PowerFlowSensitivityParameter(PowerLoad, "power", :reactive_power),
    PowerFlowSensitivityParameter(PSY.ExponentialLoad, "exponential", :active_power),
    PowerFlowSensitivityParameter(PSY.ExponentialLoad, "exponential", :reactive_power),
    PowerFlowSensitivityParameter(PSY.ExponentialLoad, "exponential", :alpha),
    PowerFlowSensitivityParameter(PSY.ExponentialLoad, "exponential", :beta),
]
standard_parameters(sys) = [
    PowerFlowSensitivityParameter(the_load(sys), Symbol(kind, :_, power)) for
    kind in (:constant, :current, :impedance) for
    power in (:active_power, :reactive_power)
]
set_points(sys) = [
    [
        PowerFlowSensitivityParameter(unit, :active_power_setpoint) for
        unit in sort!(collect(get_components(Generator, sys)); by = get_name)
    ]
    [PowerFlowSensitivityParameter(ACBus, "BUS $k", :voltage_setpoint) for k in 1:3]
]
static_unit(sys, name) = only(get_components(x -> get_name(x) == name, Generator, sys))
all_parameters(sys) =
    [NETWORK_PARAMETERS; LOAD_PARAMETERS; standard_parameters(sys); set_points(sys)]

make_simulation(sys, events = PSID.Perturbation[]; kwargs...) =
    event_simulation(MassMatrixModel, sys, events; kwargs...)

@testset "Values of power flow parameters" begin
    sys = build_network_case()
    line = get_component(Line, sys, SENSITIVITY_LINE)
    @test PowerFlowSensitivityParameter(line, :x) == LINE_X
    @test get_parameter_values(sys, [LINE_X]) == [PSY.get_x(line, u"CU")]
    for p in all_parameters(sys)
        value = only(get_parameter_values(sys, [p]))
        set_parameter_values!(sys, [p], [1.1 * value])
        @test only(get_parameter_values(sys, [p])) ≈ 1.1 * value rtol = 1e-12
        set_parameter_values!(sys, [p], [value])
        @test only(get_parameter_values(sys, [p])) ≈ value rtol = 1e-12
    end
    # The parameter `b` is the sum of the two ends, and their ratio stays
    b = PowerFlowSensitivityParameter(line, :b)
    line.b = (from = 0.1, to = 0.3)
    set_parameter_values!(sys, [b], [0.8])
    @test collect(line.b) ≈ [0.2, 0.6]
    line.b = (from = 0.0, to = 0.0)
    set_parameter_values!(sys, [b], [0.8])
    @test collect(line.b) ≈ [0.4, 0.4]
    # Both kinds of parameters in one list
    H = DeviceSensitivityParameter(EVENT_GENERATOR, :shaft, :H)
    set_parameter_values!(sys, [LINE_X, H], [0.2, 4.0])
    @test get_parameter_values(sys, [H, LINE_X]) == [4.0, 0.2]

    values(args...) = get_parameter_values(sys, [PowerFlowSensitivityParameter(args...)])
    @test_throws r"rating.*:r, :x, :b" values(line, :rating)
    @test_throws r"no line.*not found" values(Line, "no line", :x)
    @test_throws r"R_th.*not found" values(the_source(sys), :R_th)
    @test_throws r"no parameters" values(PSY.SwitchedAdmittance, "shunt", :Y)
    set_voltage_setpoint!(bus_number(sys, 102), nothing)
    @test_throws r"voltage_setpoint.*no value" values(ACBus, "BUS 2", :voltage_setpoint)
    fault = sensitivity_fault()
    @test_throws r"no value in the System" get_parameter_values(
        sys, [EventTimeSensitivityParameter(fault, :time)],
    )
    # A wrong name changes nothing
    @test_throws r"not found" set_parameter_values!(
        sys, [LINE_X, PowerFlowSensitivityParameter(Line, "no line", :x)], [0.5, 0.5],
    )
    @test get_parameter_values(sys, [LINE_X]) == [0.2]
end

@testset "Slopes of the power flow, constant power loads: $constant" for constant in
                                                                         (true, false)
    build() = build_network_case(; exponents = constant ? (1.5, 2.5) : (1.0, 2.0))
    solve(sys) = PSID.OperatingPoint(nothing, sys, constant)
    sys = build()
    sim = make_simulation(sys; use_constant_power_loads_in_pf = constant)
    for p in all_parameters(sys)
        value = only(get_parameter_values(sys, [p]))
        # The power flow has only the exponents 0, 1 and 2.
        !constant && p.parameter in (:alpha, :beta) && continue
        slope = PSID._get_point_slope(
            sim, PSID._find_owner(sim.sys, p), p, PSID._get_power_flow_system(sim),
        )
        up, down = map((1, -1)) do sign
            return solve(with_parameter(build(), p, value * (1 + sign * reference_step(p))))
        end
        step = 2 * value * reference_step(p)
        for table in (:voltages, :powers)
            keys_ = collect(keys(getfield(slope, table)))
            get_values(op) = [collect(getfield(op, table)[key]) for key in keys_]
            found = reduce(vcat, get_values(slope))
            expected =
                (reduce(vcat, get_values(up)) .- reduce(vcat, get_values(down))) ./ step
            difference = largest(found .- expected)
            limit = 3e-3 * max(largest(expected), 1e-3)
            difference <= limit || @error "Slope of the power flow" p table difference limit
            @test difference <= limit
        end
    end
end

"""
Derivative of the equations at the state `x` and of the start with respect to the parameters, from the
columns and their weights.
"""
function total_derivatives(sim, parameters, x)
    phase = PSID._make_phase(PSID._copy_inputs(sim.inputs), x, 0.0, 1.0)
    f = similar(x)
    phase.f!(f, x, 0.5)
    mass = LinearAlgebra.diag(PSID.get_mass_matrix(phase.inputs))
    columns, weights = PSID._make_columns(sim, parameters)
    equations, start = zeros(length(x), length(columns)), zeros(length(x), length(columns))
    for (k, column) in enumerate(columns)
        equations[column.rows, k] =
            PSID._get_local_derivative(column, phase, x, f, mass, 0.5)
        rows, x0 = PSID._get_start(column)
        start[rows, k] = x0
    end
    return equations * weights', start * weights', phase, f, mass
end

"""
A run at rest stays at rest with another value of a parameter: `J dx0/dp + df/dp = 0`.
"""
function test_rest(sim, parameters)
    found, start, phase, _, _ = total_derivatives(sim, parameters, sim.x0_init)
    J = copy(phase.jacobian!.Jv)
    phase.jacobian!(J, sim.x0_init, phase.inputs, 0.0)
    for (k, p) in enumerate(parameters)
        residual = largest(J * start[:, k] .+ found[:, k])
        scale = max(largest(J * LinearAlgebra.Diagonal(start[:, k])), largest(found[:, k]))
        limit = 1e-5 * max(scale, 1e-3)
        residual <= limit || @error "At rest" p residual limit
        @test residual <= limit
    end
    return
end

const EQUATION_CASES = (
    "static branches" => (build_network_case, (;)),
    "loads in the power flow" => (
        () -> build_network_case(; exponents = (1.0, 2.0)),
        (; use_constant_power_loads_in_pf = false),
    ),
    "dynamic branches" => (build_network_case, (; all_branches_dynamic = true)),
    "two units at one bus" => (() -> add_second_unit!(build_network_case()), (;)),
    "a motor" => (() -> add_motor!(build_network_case()), (;)),
    "the center of inertia" =>
        (build_network_case, (; frequency_reference = CenterOfInertia())),
)

@testset "Equations and start with $name" for (name, (build, options)) in EQUATION_CASES
    make(sys) = make_simulation(sys; options...)
    sys = build()
    sim = make(sys)
    is_exact(p) =
        if haskey(options, :use_constant_power_loads_in_pf)
            p.parameter ∉ (:alpha, :beta)
        else
            true
        end
    parameters = filter(is_exact, all_parameters(sys))
    x = sim.x0_init .+ 1e-3 .* sin.(eachindex(sim.x0_init))
    found, _, _, f, mass = total_derivatives(sim, parameters, x)
    for (k, p) in enumerate(parameters)
        value = only(get_parameter_values(sys, [p]))
        step = value * reference_step(p)
        up, down = map((step, -step)) do h
            other = make(with_parameter(build(), p, value + h))
            values = similar(x)
            PSID._make_phase(other.inputs, x, 0.0, 1.0).f!(values, x, 0.5)
            return values, LinearAlgebra.diag(PSID.get_mass_matrix(other.inputs))
        end
        expected = (first(up) .- first(down)) ./ 2step
        slope = (last(up) .- last(down)) ./ 2step
        changed = findall(!iszero, slope)
        expected[changed] .-= slope[changed] .* f[changed] ./ mass[changed]
        difference = largest(found[:, k] .- expected)
        limit = 3e-3 * max(largest(expected), 1e-3)
        difference <= limit || @error "Equations" name p difference limit
        @test difference <= limit
    end
    test_rest(sim, parameters)
end

const NETWORK_TIMES = [0.0, 0.5, 1.05, 1.1, 1.3, 1.6, 2.0]
const NETWORK_CASES = (
    "a fault" => (sys -> [sensitivity_fault()], (;)),
    "a trip of the line" => (sys -> [BranchTrip(1.0, Line, SENSITIVITY_LINE)], (;)),
    "another impedance" => (
        sys -> [
            BranchImpedanceChange(1.0, Line, SENSITIVITY_LINE, 2.0),
            BranchImpedanceChange(1.2, TwoWindingTransformer, "transformer", 1.5),
        ],
        (;),
    ),
    # Loads at constant power have no solution after a fault at a bus with a capacitance.
    "dynamic branches" => (
        sys -> [LoadTrip(1.0, get_component(PowerLoad, sys, "power"))],
        (; all_branches_dynamic = true),
    ),
    "changes of the loads" => (
        sys -> [
            # The same number as before, but it no longer follows the parameter
            LoadChange(1.0, the_load(sys), :P_ref_impedance, 0.2),
            LoadTrip(1.0, get_component(PowerLoad, sys, "power")),
            LoadChange(
                1.2, get_component(PSY.ExponentialLoad, sys, "exponential"),
                :P_ref_power, 0.4,
            ),
        ],
        (;),
    ),
    "a change of the source" => (
        sys -> [SourceBusVoltageChange(1.0, the_source(sys), :V_ref, 1.05)],
        (; frequency_reference = CenterOfInertia()),
    ),
    "a relay" => (sys -> [sensitivity_fault(), speed_relay()], (;)),
    "a trip of a unit" => (
        sys -> [GeneratorTrip(1.0, event_device(sys, SENSITIVITY_INVERTER))],
        (;),
    ),
    # Buses 102 and 103 stay without the source.
    "an island" => (
        sys -> [
            BranchTrip(1.0, Line, SENSITIVITY_LINE),
            BranchTrip(1.0, TwoWindingTransformer, "transformer"),
        ],
        (;),
    ),
)

@testset "Series with $name" for (name, (events, options)) in NETWORK_CASES
    outputs = [SENSITIVITY_OUTPUTS; ControlOutput(EVENT_GENERATOR, :δ)][1:5]
    test_both_directions(
        sys -> make_simulation(sys, events(sys); options...),
        build_network_case,
        all_parameters(build_network_case()),
        outputs,
        NETWORK_TIMES;
        TIGHT...,
    )
end

@testset "Series with parallel lines" begin
    function build()
        sys = build_network_case()
        line = get_component(Line, sys, SENSITIVITY_LINE)
        second = Line(;
            name = "second",
            available = true,
            arc = PSY.get_arc(line),
            r = 0.02,
            x = 0.3,
            b = (from = 0.02, to = 0.02),
            rating = 2.0,
            angle_limits = (min = -1.0, max = 1.0),
            input_basis = u"CU",
        )
        add_component!(sys, second)
        return sys
    end
    parameters = [
        PowerFlowSensitivityParameter(Line, line, name) for
        line in (SENSITIVITY_LINE, "second") for name in (:r, :x, :b)
    ]
    # A dynamic branch cannot trip.
    trip_line(sys) = [BranchTrip(1.0, Line, "second")]
    trip_load(sys) = [LoadTrip(1.0, get_component(PowerLoad, sys, "power"))]
    for (events, options) in
        ((trip_line, (;)), (trip_load, (; all_branches_dynamic = true)))
        test_both_directions(
            sys -> make_simulation(sys, events(sys); options...),
            build,
            parameters,
            SENSITIVITY_OUTPUTS,
            NETWORK_TIMES;
            TIGHT...,
        )
    end
end

@testset "Series with the loads in the power flow" begin
    build() = build_network_case(; exponents = (1.0, 2.0))
    test_both_directions(
        sys -> make_simulation(
            sys, [sensitivity_fault()]; use_constant_power_loads_in_pf = false,
        ),
        build,
        filter(p -> p.parameter ∉ (:alpha, :beta), all_parameters(build())),
        SENSITIVITY_OUTPUTS,
        NETWORK_TIMES;
        TIGHT...,
    )
end

@testset "Current of a branch" begin
    output = ControlOutput(SENSITIVITY_LINE, :Im)
    parameters = NETWORK_PARAMETERS[1:3]
    events = [BranchImpedanceChange(1.0, Line, SENSITIVITY_LINE, 2.0)]
    times = [0.0, 0.5, 1.2, 2.0]
    make(sys) = make_simulation(sys, events)
    # The function of the output at the states of a tight run
    function run_current(p, value)
        sim = make(with_parameter(build_network_case(), p, value))
        run = PSID._make_sensitivity_run(
            sim, Rodas5P(), [output], times, 0.02, 1;
            abstol = 1e-10, reltol = 1e-10, enable_progress_bar = false,
        )
        samples = [s for ph in run.phases for list in values(ph.samples) for s in list]
        return [s.value for s in sort(samples; by = s -> s.row)]
    end
    run_current(p) = only(get_parameter_values(build_network_case(), [p]))
    options = (; saveat = times, TIGHT...)
    sensitivity = get_output_sensitivity(
        make(build_network_case()), Rodas5P(), parameters, [output]; options...,
    )
    test_series(run_current, sensitivity)
    _, gradient = get_loss_gradient(
        make(build_network_case()), Rodas5P(), parameters, [output], sum; options...,
    )
    @test gradient ≈ vec(sum(sensitivity.values; dims = 1)) rtol = 1e-6
end

@testset "Weights of the shared columns" begin
    sys = build_network_case()
    _, weights = PSID._make_columns(make_simulation(sys), all_parameters(sys))
    # Each stored weight costs time at each stage, also a zero.
    @test all(!iszero, PSID.SparseArrays.nonzeros(weights))
end

@testset "Both kinds of parameters in one list" begin
    H = DeviceSensitivityParameter(EVENT_GENERATOR, :shaft, :H)
    clearing = EventTimeSensitivityParameter(sensitivity_fault(), :clearing_time)
    fault = clearing.perturbation
    get_values(parameters) =
        get_output_sensitivity(
            make_simulation(build_network_case(), [fault]), Rodas5P(), parameters,
            SENSITIVITY_OUTPUTS; saveat = NETWORK_TIMES, TIGHT...,
        ).values
    together = get_values([H, LINE_X, clearing])
    @test together[:, :, [1, 3]] ≈ get_values([H, clearing]) rtol = 1e-10
    @test together[:, :, 2:2] ≈ get_values([LINE_X]) rtol = 1e-10
end

@testset "A parameter with the value zero" begin
    r = PowerFlowSensitivityParameter(Line, SENSITIVITY_LINE, :r)
    reactive = PowerFlowSensitivityParameter(PowerLoad, "power", :reactive_power)
    b = PowerFlowSensitivityParameter(Line, SENSITIVITY_LINE, :b)
    # Without a present value, the two ends of the line get the same charging.
    build(p, value) =
        with_parameter(with_parameter(build_network_case(), p, 0.0), p, value)
    for p in (r, reactive, b)
        make(value) = make_simulation(build(p, value), [sensitivity_fault()])
        sensitivity = get_output_sensitivity(
            make(0.0), Rodas5P(), [p], SENSITIVITY_OUTPUTS;
            saveat = NETWORK_TIMES, TIGHT...,
        )
        up, down =
            map(v -> run_series(make(v), SENSITIVITY_OUTPUTS, NETWORK_TIMES), (1e-3, -1e-3))
        expected = (up .- down) ./ 2e-3
        for j in axes(expected, 2)
            difference = largest(sensitivity.values[:, j, 1] .- expected[:, j])
            limit = 2e-3 * largest(expected[:, j])
            difference <= limit ||
                @error "At zero" p SENSITIVITY_OUTPUTS[j] difference limit
            @test difference <= limit
        end
    end
    # A dynamic line without charging has other states with it.
    sim = make_simulation(build(b, 0.0); dynamic_branches = [])
    dynamic = make_simulation(build(b, 0.0); all_lines_dynamic = true)
    @test length(first(PSID._make_columns(sim, [b]))) > 1
    @test_throws r"changes the states" PSID._make_columns(dynamic, [b])
end

@testset "Parameters without a sensitivity" begin
    make_columns(sim, args...) =
        PSID._make_columns(sim, [PowerFlowSensitivityParameter(args...)])
    sys = add_motor!(build_network_case())
    sim = make_simulation(sys)
    @test_throws r"InfBus.*power flow computes" make_columns(
        sim, the_source(sys), :active_power_setpoint,
    )
    @test_throws r"dynamic model" make_columns(sim, PowerLoad, "motor", :active_power)
    set_available!(get_component(PowerLoad, sys, "power"), false)
    out = make_simulation(sys)
    @test_throws r"not in service" make_columns(out, PowerLoad, "power", :active_power)
    set_available!(get_component(PowerLoad, sys, "power"), true)
    set_available!(get_component(Line, sys, OTHER_LINE), false)
    out = make_simulation(sys)
    @test_throws r"not in service" make_columns(out, Line, OTHER_LINE, :x)

    # The voltage of a PQ bus is not a set point.
    sys = build_network_case()
    PSY.set_bustype!(bus_number(sys, 103), PSY.ACBusTypes.PQ)
    for unit in get_components(g -> get_bus(g) == bus_number(sys, 103), Generator, sys)
        PSY.set_reactive_power_setpoint!(unit, 0.1 * u"CU")
    end
    pq = make_simulation(sys)
    @test_throws r"PQ" make_columns(pq, ACBus, "BUS 3", :voltage_setpoint)

    # The power flow of the user has another voltage set point than the System.
    sys = build_network_case(; exponents = (0.0, 0.0))
    voltage = PowerFlowSensitivityParameter(bus_number(sys, 102), :voltage_setpoint)
    other = with_parameter(deepcopy(sys), voltage, 1.03)
    data = PowerFlows.PowerFlowData(PowerFlows.ACPowerFlow(), other)
    PowerFlows.solve_power_flow!(data)
    sim = make_simulation(sys; power_flow = data)
    @test_throws r"power flow of the System" PSID._make_columns(sim, [LINE_X])

    # The new network does not name the line.
    sys = build_network_case()
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
    make() = make_simulation(sys, [NetworkSwitch(1.0, ybus)])
    options = (saveat = 0.5, enable_progress_bar = false)
    outputs = [(EVENT_GENERATOR, :ω)]
    @test_throws r"NetworkSwitch" get_output_sensitivity(
        make(), Rodas5P(), [LINE_X], outputs; options...,
    )
    load_only =
        get_output_sensitivity(make(), Rodas5P(), LOAD_PARAMETERS[1:1], outputs; options...)
    @test !iszero(load_only.values)
end

@testset "A merged branch" begin
    sys = build_network_case()
    p = PowerFlowSensitivityParameter(Line, OTHER_LINE, :x)
    line = get_component(Line, sys, OTHER_LINE)
    line.r, line.x, line.b = 0.0, 1e-5, (from = 0.0, to = 0.0)
    set_voltage_setpoint!(
        bus_number(sys, 103),
        PSY.get_voltage_setpoint(bus_number(sys, 102)),
    )
    sim = make_simulation(sys)
    @test_throws r"one bus of the network" PSID._make_columns(sim, [p])
    # The other parameters have theirs
    test_rest(sim, [LINE_X; LOAD_PARAMETERS[1:2]])
end

@testset "A unit that starts at a limit" begin
    # Only a parameter that moves the power of the unit needs its slope.
    sys = replace_controls!(build_network_case(); governor = tg_type1())
    states = PSID.make_global_state_map(make_simulation(sys).inputs)
    valve = make_simulation(sys).x0_init[states[EVENT_GENERATOR][:x_g1]]
    governor = PSY.get_turbine_governor_dynamics(event_device(sys))
    governor.valve_position_limits = (min = 0.0, max = valve)
    unit = static_unit(sys, EVENT_GENERATOR)
    power = PowerFlowSensitivityParameter(unit, :active_power_setpoint)
    sim = make_simulation(sys)
    columns, weights = PSID._make_columns(sim, [LINE_X])
    @test all(isfinite, weights)
    @test_throws Regex("$EVENT_GENERATOR.*does not start") PSID._make_columns(sim, [power])
end

@testset "A set point without a derivative" begin
    # The units of a bus share its reactive power by the size of their active power.
    sys = add_second_unit!(build_network_case())
    p = PowerFlowSensitivityParameter(static_unit(sys, "second"), :active_power_setpoint)
    @test_throws r"kink" PSID._make_columns(
        make_simulation(with_parameter(sys, p, 0.0)),
        [p],
    )
    @test !isempty(
        first(PSID._make_columns(make_simulation(with_parameter(sys, p, 0.3)), [p])),
    )

    sys = build_network_case()
    source = first(get_components(Source, sys))
    PSY.set_active_power_setpoint!(source, nothing)
    p = PowerFlowSensitivityParameter(source, :active_power_setpoint)
    @test_throws r"computes the active power" PSID._make_columns(make_simulation(sys), [p])
end
