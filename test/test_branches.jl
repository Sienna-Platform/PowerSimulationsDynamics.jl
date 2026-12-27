"""
Test the network with changes of each branch type, and the branches with current states.
"""

using PowerSystems: @u_str
include(joinpath(TEST_FILES_DIR, "utils/system_base.jl"))
const ShuntLocation = PSY.TwoWindingTransformerShuntLocation
const LINE_12 = "BUS 1-BUS 2-i_1"
const LINE_13 = "BUS 1-BUS 3-i_1"
const LINE_23 = "BUS 2-BUS 3-i_1"

function build_branch_case(; b = 0.05)
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        "psid_test_threebus_marconato";
        force_build = true,
    )
    for (number, voltage) in ((101, 1.02), (102, 1.0142), (103, 1.0059))
        PSY.set_voltage_setpoint!(PSY.get_bus(sys, number), voltage)
    end
    for line in get_components(Line, sys)
        PSY.set_b!(line, (from = b * u"SU", to = 2 * b * u"SU"))
    end
    return sys
end

function new_branch(::Type{Line}, name, arc; r = 0.02, x = 0.15)
    return Line(;
        name = name,
        available = true,
        arc = arc,
        r = r,
        x = x,
        b = (from = 0.03, to = 0.06),
        g = (from = 0.01, to = 0.02),
        rating = 2.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
end

function new_branch(
    ::Type{TwoWindingTransformer},
    name,
    arc;
    r = 0.02,
    x = 0.15,
    tap = 1.0,
    alpha = 0.0,
    shunt = 0.01 - 0.04im,
    location = ShuntLocation.PRIMARY,
)
    circuit = PSY.TransformerCircuit(;
        available = true,
        arc = arc,
        rating = 2.0,
        tap = tap,
        alpha = alpha,
        r = r,
        x = x,
        base_power = 100.0,
        base_voltage_primary = 138.0,
        base_voltage_secondary = 138.0,
        input_basis = u"CU",
    )
    return TwoWindingTransformer(;
        name = name,
        circuit = circuit,
        magnetizing_shunt = shunt,
        shunt_location = location,
        input_basis = u"CU",
    )
end

function new_branch(
    ::Type{T},
    name,
    arc;
    r = 0.02,
    x = 0.15,
) where {T <: Union{PSY.SeriesCompensator, PSY.DiscreteControlledACBranch}}
    return T(;
        name = name,
        available = true,
        arc = arc,
        r = r,
        x = x,
        rating = 2.0,
        input_basis = u"CU",
    )
end

const BRANCH_CASES = [
    (Line, (;)),
    (TwoWindingTransformer, (;)),
    (TwoWindingTransformer, (tap = 1.07,)),
    (TwoWindingTransformer, (tap = 0.95, alpha = 0.2)),
    (TwoWindingTransformer, (tap = 1.05, alpha = -0.3, location = ShuntLocation.SECONDARY)),
    (TwoWindingTransformer, (alpha = 0.1, location = ShuntLocation.SPLIT)),
    (PSY.SeriesCompensator, (;)),
    (PSY.DiscreteControlledACBranch, (;)),
]

get_test_arc(sys, name = LINE_12) = PSY.get_arc(get_component(Line, sys, name))

function add_test_branch!(sys, ::Type{T}; kwargs...) where {T}
    branch = new_branch(T, "test-branch", get_test_arc(sys); kwargs...)
    add_component!(sys, branch)
    return branch
end

function replace_test_branch!(sys, ::Type{T}; kwargs...) where {T}
    line = get_component(Line, sys, LINE_12)
    remove_component!(sys, line)
    branch = new_branch(T, "test-branch", PSY.get_arc(line); kwargs...)
    add_component!(sys, branch)
    return branch
end

get_inputs(sys) = PSID.SimulationInputs(ResidualModel, sys, ConstantFrequency())
rectangular_ybus(sys) = PSID.transform_ybus_to_rectangular(
    PNM.Ybus(sys; include_constant_impedance_loads = false).data,
)

# The Ybus is in single precision, so the tolerance is relative to the largest entry.
function test_same_ybus(ybus, expected)
    @test maximum(abs, ybus - expected) <= 1e-6 * maximum(abs, expected)
    return
end

function apply_perturbation!(inputs, sys, perturbation)
    PSID.get_affect(inputs, sys, perturbation)(MockIntegrator(inputs))
    return PSID.get_ybus(inputs)
end

build_branch_simulation(
    sys,
    args...;
    model = ResidualModel,
    tspan = (0.0, 1.0),
    kwargs...,
) =
    Simulation(
        model,
        sys,
        mktempdir(),
        tspan,
        args...;
        console_level = Logging.Error,
        kwargs...,
    )

function complex_voltages(sim)
    n = PSID.get_bus_count(PSID.get_simulation_inputs(sim))
    return complex.(sim.x0_init[1:n], sim.x0_init[(n + 1):(2n)])
end

function power_flow_voltages(sim)
    inputs = PSID.get_simulation_inputs(sim)
    voltages = zeros(ComplexF64, PSID.get_bus_count(inputs))
    for (number, (Vm, θ)) in PSID.get_operating_point(inputs).voltages
        voltages[PSID.get_lookup(inputs)[number]] = Vm * cis(θ)
    end
    return voltages
end

function test_same_start(sim, static_sim)
    @test sim.status == PSID.BUILT
    @test static_sim.status == PSID.BUILT
    @test maximum(abs, complex_voltages(sim) - power_flow_voltages(sim)) < 1e-6
    start = read_initial_conditions(sim)
    for (name, states) in read_initial_conditions(static_sim), (state, value) in states
        # The single precision Ybus of the static case moves its states by up to 1.003e-6.
        @test start[name][state] ≈ value atol = 2e-6
    end
    return
end

@testset "Test network equations with each branch type" begin
    for (T, options) in BRANCH_CASES
        sys = build_branch_case()
        replace_test_branch!(sys, T; options...)
        sim = build_branch_simulation(sys)
        @test sim.status == PSID.BUILT
        @test maximum(abs, complex_voltages(sim) - power_flow_voltages(sim)) < 1e-6
    end
end

@testset "Test BranchTrip of each branch type" begin
    for (T, options) in BRANCH_CASES
        sys = build_branch_case()
        expected = rectangular_ybus(sys)
        branch = add_test_branch!(sys, T; options...)
        inputs = get_inputs(sys)
        @test maximum(abs, PSID.get_ybus(inputs) - expected) > 1.0
        ybus = apply_perturbation!(inputs, sys, BranchTrip(0.1, T, get_name(branch)))
        test_same_ybus(ybus, expected)
    end
end

@testset "Test BranchTrip of a transformer with an impedance correction" begin
    sys = build_branch_case()
    expected = rectangular_ybus(sys)
    branch = add_test_branch!(sys, TwoWindingTransformer; tap = 1.05)
    correction = PSY.ImpedanceCorrectionData(;
        table_number = 1,
        tap_ratio_correction_curve = IS.PiecewiseLinearData([(0.9, 1.3), (1.1, 1.7)]),
        transformer_winding = PSY.WindingCategory.TR2W_WINDING,
        transformer_control_mode = PSY.ImpedanceCorrectionTransformerControlMode.TAP_RATIO,
    )
    PSY.add_supplemental_attribute!(sys, branch, correction)
    inputs = get_inputs(sys)
    ybus = apply_perturbation!(
        inputs,
        sys,
        BranchTrip(0.1, TwoWindingTransformer, get_name(branch)),
    )
    test_same_ybus(ybus, expected)
end

@testset "Test BranchImpedanceChange scales the series impedance" begin
    for (T, options) in BRANCH_CASES, multiplier in (2.0, 0.5, 1.0)
        sys = build_branch_case()
        branch = add_test_branch!(sys, T; options...)
        changed_sys = build_branch_case()
        add_test_branch!(
            changed_sys,
            T;
            options...,
            r = multiplier * 0.02,
            x = multiplier * 0.15,
        )
        inputs = get_inputs(sys)
        original = copy(PSID.get_ybus(inputs))
        change = BranchImpedanceChange(0.1, T, get_name(branch), multiplier)
        ybus = apply_perturbation!(inputs, sys, change)
        test_same_ybus(ybus, rectangular_ybus(changed_sys))
        @test (ybus == original) == isone(multiplier)
    end
end

# The branch has multiplier `m` on its series impedance, or is out of the network for `nothing`.
build_changed_case(T, options, ::Nothing) = build_branch_case()

function build_changed_case(T, options, m::Float64)
    sys = build_branch_case()
    add_test_branch!(sys, T; options..., r = m * 0.02, x = m * 0.15)
    return sys
end

test_perturbation(T, time, ::Nothing) = BranchTrip(time, T, "test-branch")
test_perturbation(T, time, m::Float64) = BranchImpedanceChange(time, T, "test-branch", m)
complex_ybus(sys) = PNM.Ybus(sys; include_constant_impedance_loads = false)

const REPEATED_CASES = [(Line, (;)), (TwoWindingTransformer, (tap = 0.95, alpha = 0.2))]

@testset "Test repeated perturbations of one branch" begin
    # The network depends only on the last perturbation.
    sequences = [
        (2.0, nothing),
        (0.5, nothing),
        (2.0, 2.0),
        (2.0, 1.0),
        (nothing, nothing),
        (nothing, 1.0),
        (nothing, 2.0),
        (nothing, 1.0, nothing),
    ]
    for (T, options) in REPEATED_CASES
        sys = build_changed_case(T, options, 1.0)
        for sequence in sequences
            inputs = get_inputs(sys)
            for m in sequence
                apply_perturbation!(inputs, sys, test_perturbation(T, 0.1, m))
            end
            expected = rectangular_ybus(build_changed_case(T, options, last(sequence)))
            test_same_ybus(PSID.get_ybus(inputs), expected)
        end

        # After a NetworkSwitch, the branch counts as it is in the System.
        inputs = get_inputs(sys)
        apply_perturbation!(inputs, sys, test_perturbation(T, 0.1, 2.0))
        apply_perturbation!(inputs, sys, NetworkSwitch(0.2, complex_ybus(sys)))
        apply_perturbation!(inputs, sys, test_perturbation(T, 0.3, nothing))
        test_same_ybus(PSID.get_ybus(inputs), rectangular_ybus(build_branch_case()))
    end
end

@testset "Test that trips leave no rounding errors in the Ybus" begin
    for (T, options) in BRANCH_CASES
        sys = build_branch_case()
        branch = add_test_branch!(sys, T; options...)
        inputs = get_inputs(sys)
        original = copy(PSID.get_ybus(inputs))
        change!(type, name, ::Nothing) =
            apply_perturbation!(inputs, sys, BranchTrip(0.1, type, name))
        change!(type, name, m) =
            apply_perturbation!(inputs, sys, BranchImpedanceChange(0.1, type, name, m))

        # One of two parallel branches goes out, and comes back in steps.
        test_same_ybus(
            change!(T, "test-branch", nothing),
            rectangular_ybus(build_branch_case()),
        )
        change!(T, "test-branch", 0.3)
        @test change!(T, "test-branch", 1.0) == original

        # Both go out, and only the line to bus 103 stays at bus 101.
        change!(Line, LINE_12, 3.0)
        change!(Line, LINE_12, nothing)
        ybus = change!(T, "test-branch", nothing)
        rest = build_branch_case()
        remove_component!(rest, get_component(Line, rest, LINE_12))
        @test ybus == rectangular_ybus(rest)
        from, to = [PSID.get_lookup(inputs)[number] for number in (101, 102)]
        @test iszero(ybus[[from, from + 3], [to, to + 3]])
        @test iszero(ybus[[to, to + 3], [from, from + 3]])

        # A bus without branches has no admittance.
        ybus = change!(Line, LINE_13, nothing)
        @test iszero(ybus[:, [from, from + 3]])
        @test iszero(ybus[[from, from + 3], :])

        # They come back in another order.
        change!(T, "test-branch", 1.0)
        change!(Line, LINE_13, 1.0)
        @test change!(Line, LINE_12, 1.0) == original

        # A new matrix for the network also loses the entries of a single branch.
        apply_perturbation!(inputs, sys, NetworkSwitch(0.2, complex_ybus(sys)))
        ybus = change!(Line, LINE_13, nothing)
        to = PSID.get_lookup(inputs)[103]
        @test iszero(ybus[[from, from + 3], [to, to + 3]])
        @test iszero(ybus[[to, to + 3], [from, from + 3]])
        @test change!(Line, LINE_13, 1.0) == original
    end
end

@testset "Test the trip of a stiff branch keeps the other admittances" begin
    # The rounding error of this admittance is as large as a shunt of 2e-4 per unit.
    sys = build_branch_case()
    add_test_branch!(sys, PSY.DiscreteControlledACBranch; r = 0.0, x = 2e-4)
    trip = BranchTrip(0.1, PSY.DiscreteControlledACBranch, "test-branch")
    ybus = apply_perturbation!(get_inputs(sys), sys, trip)
    test_same_ybus(ybus, rectangular_ybus(build_branch_case()))
end

@testset "Test simulation with repeated perturbations of one branch" begin
    # IDA fails at a trip with a lower tolerance, and its error is then about 2e-4.
    # The last bit of the initial state decides its steps, so equal runs differ as much.
    solvers =
        ((ResidualModel, IDA(), 1e-5, 1e-3), (MassMatrixModel, Rodas5P(), 1e-6, 1e-6))
    for (T, options) in REPEATED_CASES, (model, solver, tol, limit) in solvers
        sys = build_changed_case(T, options, 1.0)
        function run_voltage(sim)
            @test execute!(sim, solver; abstol = tol, reltol = tol, saveat = 0.01) ==
                  PSID.SIMULATION_FINALIZED
            return last(get_voltage_magnitude_series(read_results(sim), 102))
        end

        # The switches use a Ybus built for each step.
        steps = ((0.1, 2.0), (0.3, nothing))
        sim = build_branch_simulation(
            sys,
            [test_perturbation(T, time, m) for (time, m) in steps];
            model = model,
        )
        switches = [
            NetworkSwitch(time, complex_ybus(build_changed_case(T, options, m)))
            for (time, m) in steps
        ]
        original = copy(PSID.get_ybus(PSID.get_simulation_inputs(sim)))
        voltage = run_voltage(sim)
        switched_sim = build_branch_simulation(sys, switches; model = model)
        @test maximum(abs, voltage - run_voltage(switched_sim)) < limit
        @test maximum(abs, voltage .- voltage[1]) > 5e-3

        # A second run starts from the original network.
        @test maximum(abs, voltage - run_voltage(sim)) < limit
        PSID.reset!(sim)
        @test PSID.get_ybus(PSID.get_simulation_inputs(sim)) == original

        # Perturbations at the same time act in the given order.
        same_time = [test_perturbation(T, 0.1, m) for m in (2.0, nothing, 1.0)]
        sim = build_branch_simulation(sys, same_time; model = model)
        voltage = run_voltage(sim)
        @test maximum(abs, voltage .- voltage[1]) < 1e-5
        sim = build_branch_simulation(sys, reverse(same_time); model = model)
        run_voltage(sim)
        test_same_ybus(
            PSID.get_ybus(PSID.get_simulation_inputs(sim)),
            rectangular_ybus(build_changed_case(T, options, 2.0)),
        )
    end
end

@testset "Test trip and reclosing return to the steady state" begin
    for (T, options) in REPEATED_CASES
        sys = build_changed_case(T, options, 1.0)
        sim = build_branch_simulation(
            sys,
            [test_perturbation(T, 0.1, nothing), test_perturbation(T, 0.2, 1.0)];
            model = MassMatrixModel,
            tspan = (0.0, 100.0),
        )
        @test is_stable(small_signal_analysis(sim))
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        states = read_results(sim).solution.u
        @test maximum(u -> maximum(abs, u - states[1]), states) > 1e-2
        @test maximum(abs, states[end] - states[1]) < 1e-5
    end
end

@testset "The results do not depend on the system base power, $T $options" for (
    T,
    options,
) in
                                                                               BRANCH_CASES
    for all_branches_dynamic in unique((false, T in (Line, TwoWindingTransformer)))
        sys = build_branch_case()
        add_test_branch!(sys, T; options...)
        test_same_physics(sys, with_system_base(sys, 50.0); all_branches_dynamic)
    end
end

@testset "Test a transformer without a base power gives an error" begin
    sys = build_branch_case()
    transformer = add_test_branch!(sys, TwoWindingTransformer)
    PSY.get_circuit(transformer).base_power = 0.0
    @test_throws "TwoWindingTransformer test-branch" build_branch_simulation(sys)
end

@testset "Test a three-winding transformer with a winding out of service and no base power" begin
    sys = build_branch_case()
    buses = PSY.get_bus.((sys,), (101, 102, 103))
    star = ACBus(;
        number = 104,
        name = "star",
        available = true,
        bustype = ACBusTypes.PQ,
        voltage_limits = (min = 0.8, max = 1.2),
        base_voltage = PSY.get_base_voltage(first(buses)),
        voltage_setpoint = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, star)
    primary, secondary, tertiary = map(buses) do bus
        arc = PSY.Arc(; from = bus, to = star)
        add_component!(sys, arc)
        return PSY.get_circuit(new_branch(TwoWindingTransformer, "winding", arc))
    end
    transformer = PSY.ThreeWindingTransformer(;
        name = "test-branch",
        primary_circuit = primary,
        secondary_circuit = secondary,
        tertiary_circuit = tertiary,
        star_bus = star,
        input_basis = u"CU",
    )
    add_component!(sys, transformer)
    tertiary.base_power = 0.0
    @test_throws "ThreeWindingTransformer test-branch" build_branch_simulation(sys)
    PSY.set_available!(tertiary, false)
    sim = build_branch_simulation(sys)
    @test sim.status == PSID.BUILT
    @test maximum(abs, complex_voltages(sim) - power_flow_voltages(sim)) < 1e-6
end

@testset "Test perturbations that a branch does not support" begin
    sys = build_branch_case()
    inputs = get_inputs(sys)
    for multiplier in (0.0, -1.0, NaN, Inf)
        change = BranchImpedanceChange(0.1, Line, LINE_12, multiplier)
        @test_throws "larger than zero" PSID.get_affect(inputs, sys, change)
    end

    switch = add_test_branch!(sys, PSY.DiscreteControlledACBranch)
    PSY.set_branch_status!(switch, PSY.DiscreteControlledBranchStatus.OPEN)
    trip = BranchTrip(0.1, PSY.DiscreteControlledACBranch, "test-branch")
    @test_throws "unavailable" PSID.get_affect(get_inputs(sys), sys, trip)

    for perturbation in
        (BranchTrip(0.1, Line, LINE_12), BranchImpedanceChange(0.1, Line, LINE_12, 2.0))
        sim = build_branch_simulation(sys, perturbation; dynamic_branches = [LINE_12])
        @test sim.status == PSID.BUILD_FAILED
        @test occursin(
            "supports only static branches",
            read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String),
        )
    end
end

@testset "Test selection of dynamic branches" begin
    sys = build_branch_case()
    add_test_branch!(sys, TwoWindingTransformer)
    names(; kwargs...) = Set(
        get_name.(
            PSID.get_dynamic_branches(
                PSID.get_simulation_inputs(build_branch_simulation(sys; kwargs...)),
            ),
        ),
    )
    lines = Set([LINE_12, LINE_13, LINE_23])
    @test isempty(names())
    @test names(; dynamic_branches = [LINE_12]) == Set([LINE_12])
    @test names(; all_lines_dynamic = true) == lines
    @test names(; all_branches_dynamic = true) == union(lines, ["test-branch"])
    @test names(; all_lines_dynamic = true, dynamic_branches = ["test-branch"]) ==
          union(lines, ["test-branch"])
    # The System keeps its branches.
    @test length(get_components(Line, sys)) == 3

    @test_throws "not-a-branch" build_branch_simulation(
        sys;
        dynamic_branches = [LINE_12, "not-a-branch"],
    )
    PSY.set_available!(get_component(Line, sys, LINE_13), false)
    @test_throws LINE_13 build_branch_simulation(sys; dynamic_branches = [LINE_13])
    @test names(; all_lines_dynamic = true) == setdiff(lines, [LINE_13])

    add_component!(
        sys,
        new_branch(PSY.SeriesCompensator, "compensator", get_test_arc(sys)),
    )
    @test_throws "no dynamic model" build_branch_simulation(
        sys;
        dynamic_branches = ["compensator"],
    )
    @test_throws "no dynamic model" build_branch_simulation(
        sys;
        all_branches_dynamic = true,
    )

    add_component!(sys, new_branch(TwoWindingTransformer, LINE_12, get_test_arc(sys)))
    @test_throws "same name" build_branch_simulation(sys; dynamic_branches = [LINE_12])
    line = get_component(Line, sys, LINE_23)
    PSY.set_x!(line, 0.0 * u"SU")
    @test_throws "positive reactance" build_branch_simulation(
        sys;
        dynamic_branches = [LINE_23],
    )
end

# The two types are not in the order of the names, whichever of them is first in the System.
@testset "The states of dynamic branches of different types follow the names" begin
    sys = build_branch_case()
    for name in ("A transformer", "Z transformer")
        arc = get_test_arc(sys)
        add_component!(sys, new_branch(TwoWindingTransformer, name, arc))
    end
    branches = PSID.get_dynamic_branches(sys, String[], false, true)
    names = ["A transformer", LINE_12, LINE_13, LINE_23, "Z transformer"]
    @test get_name.(branches) == names
    dynamic_branches = reverse(names)
    sim = build_branch_simulation(sys; dynamic_branches)
    wrappers = PSID.get_dynamic_branches(PSID.get_simulation_inputs(sim))
    @test get_name.(wrappers) == names
    @test issorted(first.(PSID.get_ix_range.(wrappers)))
end

@testset "Test a dynamic branch leaves the static Ybus once" begin
    for (T, options) in BRANCH_CASES[1:6]
        sys = build_branch_case()
        expected = rectangular_ybus(sys)
        branch = add_test_branch!(sys, T; options...)
        # A second name for the same branch does not take it out twice.
        sim = build_branch_simulation(
            sys;
            dynamic_branches = ["test-branch", "test-branch"],
        )
        inputs = PSID.get_simulation_inputs(sim)
        # The line in parallel stays in the static Ybus.
        test_same_ybus(PSID.get_ybus(inputs), expected)
        PSID.reset!(sim)
        inputs = PSID.get_simulation_inputs(sim)
        test_same_ybus(PSID.get_ybus(inputs), expected)
        @test length(PSID.get_dynamic_branches(inputs)) == 1
    end

    # The line charging gives the mass of the bus voltages, and its conductance stays.
    sys = build_branch_case()
    add_test_branch!(sys, Line)
    inputs = PSID.get_simulation_inputs(
        build_branch_simulation(sys; dynamic_branches = ["test-branch"]),
    )
    shunts = Matrix(PSID.get_total_shunts(inputs))
    from, to = [PSID.get_lookup(inputs)[number] for number in (101, 102)]
    @test [shunts[from, from], shunts[to, to]] ≈ [0.01, 0.02]
    @test [shunts[from, from + 3], shunts[to, to + 3]] ≈ [0.03, 0.06]
    @test shunts[1:3, 4:6] == -shunts[4:6, 1:3]
    mass = LinearAlgebra.diag(PSID.get_mass_matrix(inputs))
    @test mass[[from, to]] ≈ [0.03, 0.06] ./ (2 * π * 60.0) rtol = 1e-6
    @test PSID.get_voltage_buses_ix(inputs) == sort([from, to])
end

@testset "Test the Ybus has zeros where only dynamic branches are" begin
    sys = build_branch_case()
    static_line = add_test_branch!(sys, Line)
    inputs = PSID.get_simulation_inputs(
        build_branch_simulation(sys; dynamic_branches = [LINE_12, LINE_13, LINE_23]),
    )
    # The static line is parallel to a dynamic one, and the bus 103 has only dynamic ones.
    expected = PSID.SparseArrays.spzeros(Float32, 6, 6)
    entries = PSID._branch_entries(static_line, PSID.get_network_reduction_data(inputs))
    PSID.ybus_update!(expected, static_line, PSID.get_lookup(inputs), entries)
    test_same_ybus(PSID.get_ybus(inputs), expected)
    @test iszero.(PSID.get_ybus(inputs)) == iszero.(expected)
end

@testset "Test dynamic branches start at the steady state of static branches" begin
    for (T, options) in BRANCH_CASES[1:6], model in (ResidualModel, MassMatrixModel)
        sys = build_branch_case()
        replace_test_branch!(sys, T; options...)
        static_sim = build_branch_simulation(sys; model = model)
        sim =
            build_branch_simulation(sys; model = model, dynamic_branches = ["test-branch"])
        test_same_start(sim, static_sim)
        all_sim = build_branch_simulation(sys; model = model, all_branches_dynamic = true)
        test_same_start(all_sim, static_sim)
    end

    # Lines without charging leave the bus voltages algebraic.
    sys = build_branch_case(; b = 0.0)
    sim = build_branch_simulation(sys; all_lines_dynamic = true)
    test_same_start(sim, build_branch_simulation(sys))
    @test isempty(PSID.get_voltage_buses_ix(PSID.get_simulation_inputs(sim)))
    @test length(get_eigenvalues(small_signal_analysis(sim))) > 0
end

@testset "Test small signal analysis for a bus where only current states meet" begin
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        "psid_test_vsm_inverter";
        force_build = true,
        frequency = 60.0,
    )
    foreach(bus -> PSY.set_voltage_setpoint!(bus, 1.0), get_components(ACBus, sys))
    @test get_eigenvalues(small_signal_analysis(build_branch_simulation(sys))) isa Vector
    sim = build_branch_simulation(sys; all_lines_dynamic = true)
    @test sim.status == PSID.BUILT
    eigenvalues = get_eigenvalues(small_signal_analysis(sim))
    @test count(λ -> isapprox(λ, -2 * π * 60; rtol = 1e-6), eigenvalues) == 2

    # The model of this load does not give the derivative of its current.
    load = StandardLoad(;
        name = "active-load",
        available = true,
        bus = PSY.get_bus(sys, 102),
        base_power = 100.0,
        impedance_active_power = 0.1,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    set_dynamic_injector!(load, ActiveLoad(load))
    sim = build_branch_simulation(sys; all_lines_dynamic = true)
    @test sim.status == PSID.BUILT
    @test_throws "Bus 102 connects only dynamic branches" small_signal_analysis(sim)
end

# Two buses with a source at each end of one branch. The machine has so much inertia that it
# is a voltage source behind its reactance.
function build_two_source_case(::Type{T}; kwargs...) where {T}
    sys = PSB.build_system(PSB.PSIDTestSystems, "psid_test_omib"; force_build = true)
    for (number, voltage) in ((101, 1.05), (102, 1.04))
        PSY.set_voltage_setpoint!(PSY.get_bus(sys, number), voltage)
    end
    line = only(get_components(Line, sys))
    arc = PSY.get_arc(line)
    remove_component!(sys, line)
    add_component!(sys, new_branch(T, "test-branch", arc; kwargs...))
    machine = only(get_components(DynamicGenerator, sys))
    PSY.set_H!(PSY.get_shaft(machine), 1e8)
    return sys
end

# Eigenvalues of the branch between two sources with impedance, from its circuit equations in
# complex form: L di/dt = v - (R + jL) i for each inductance and C dv/dt = i - jC v for each
# bus capacitance. The real model also has the conjugate eigenvalues.
function hand_eigenvalues(data, y_source, y_machine)
    ω_b = 2 * π * 60.0
    z = complex(PNM.get_equivalent_r(data), PNM.get_equivalent_x(data))
    tap = PNM.get_equivalent_tap(data) * cis(PNM.get_equivalent_shift(data))
    C1, C2 = PNM.get_equivalent_b_from(data), PNM.get_equivalent_b_to(data)
    g1, g2 = PNM.get_equivalent_g_from(data), PNM.get_equivalent_g_to(data)
    A =
        ω_b * [
            (-y_source - g1 - im * C1)/C1 (-1 / conj(tap))/C1 0
            (1 / tap)/imag(z) -z/imag(z) -1/imag(z)
            0 1/C2 (-y_machine - g2 - im * C2)/C2
        ]
    return LinearAlgebra.eigvals(A)
end

function magnetizing_eigenvalues(data, y_source, y_machine)
    ω_b = 2 * π * 60.0
    z = complex(PNM.get_equivalent_r(data), PNM.get_equivalent_x(data))
    tap = PNM.get_equivalent_tap(data) * cis(PNM.get_equivalent_shift(data))
    Lm = -1 / PNM.get_equivalent_b_from(data)
    # Algebraic bus voltages: y v = -(current that leaves the bus into the branch).
    y1 = y_source + PNM.get_equivalent_g_from(data)
    v1 = [-1 / conj(tap) / y1 -1 / y1]
    v2 = [1 / y_machine 0]
    A = ω_b * [
        (v1 / tap - v2 - [z 0]) / imag(z)
        (v1 - [0 im * Lm]) / Lm
    ]
    return LinearAlgebra.eigvals(A)
end

function test_fast_eigenvalues(sys, by_hand)
    sim = build_branch_simulation(sys; dynamic_branches = ["test-branch"])
    @test sim.status == PSID.BUILT
    source = only(get_components(Source, sys))
    y_source =
        1 / complex(PSY.get_R_th(source, u"SU"), PSY.get_X_th(source, u"SU"))
    generator = only(get_components(ThermalStandard, sys))
    machine = PSY.get_synchronous_machine_dynamics(get_dynamic_injector(generator))
    base_ratio = PSY.get_base_power(generator) / PSY.get_base_power(sys)
    y_machine = base_ratio / complex(PSY.get_R(machine), PSY.get_Xd_p(machine))
    branch = PSID.get_branch(only(PSID.get_dynamic_branches(sim.inputs)))
    expected = by_hand(PNM.equivalent_branch(branch), y_source, y_machine)
    computed = get_eigenvalues(small_signal_analysis(sim))
    for eigenvalue in vcat(expected, conj(expected))
        @test minimum(abs, computed .- eigenvalue) < 1e-5 * abs(eigenvalue)
    end
    return
end

@testset "Test fast eigenvalues of a dynamic branch against the circuit equations" begin
    test_fast_eigenvalues(build_two_source_case(Line), hand_eigenvalues)
    for (tap, alpha) in ((1.0, 0.0), (1.05, 0.0), (0.97, 0.2))
        # A capacitive shunt at both ends, and then an inductive shunt at one end.
        sys = build_two_source_case(
            TwoWindingTransformer;
            tap = tap,
            alpha = alpha,
            shunt = 0.01 + 0.04im,
            location = ShuntLocation.SPLIT,
        )
        test_fast_eigenvalues(sys, hand_eigenvalues)
        sys = build_two_source_case(TwoWindingTransformer; tap = tap, alpha = alpha)
        test_fast_eigenvalues(sys, magnetizing_eigenvalues)
    end
end

@testset "Test simulation with dynamic branches" begin
    sys = build_branch_case()
    add_test_branch!(sys, Line)
    add_component!(
        sys,
        new_branch(TwoWindingTransformer, "transformer", get_test_arc(sys, LINE_13)),
    )
    voltages = map((
        (ResidualModel, IDA(), String[]),
        (ResidualModel, IDA(), [LINE_12, LINE_23, "transformer"]),
        (MassMatrixModel, Rodas5P(), [LINE_12, LINE_23, "transformer"]),
    )) do (model, solver, names)
        sim = build_branch_simulation(
            sys,
            BranchTrip(0.1, Line, "test-branch");
            model = model,
            dynamic_branches = names,
        )
        @test execute!(sim, solver; abstol = 1e-6, reltol = 1e-6, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        show_states_initial_value(sim)
        show_states_initial_value(results)
        return last(get_voltage_magnitude_series(results, 102))
    end
    static, residual, mass_matrix = voltages
    @test maximum(abs, residual - mass_matrix) < 1e-5
    # The slow response does not depend on the line model.
    @test abs(residual[end] - static[end]) < 1e-3
    @test maximum(abs, residual .- residual[1]) > 1e-3
end

flow_series(results, name; kwargs...) = (
    current = complex.(
        last(get_real_current_branch_flow(results, name; kwargs...)),
        last(get_imaginary_current_branch_flow(results, name; kwargs...)),
    ),
    from = complex.(
        last(get_activepower_branch_flow(results, name, :from; kwargs...)),
        last(get_reactivepower_branch_flow(results, name, :from; kwargs...)),
    ),
    to = complex.(
        last(get_activepower_branch_flow(results, name, :to; kwargs...)),
        last(get_reactivepower_branch_flow(results, name, :to; kwargs...)),
    ),
)

function complex_voltage_series(results, number; kwargs...)
    _, Vm = get_voltage_magnitude_series(results, number; kwargs...)
    _, θ = get_voltage_angle_series(results, number; kwargs...)
    return Vm .* cis.(θ)
end

# Powers that enter the series element at each end, from its entries in the Ybus. The factor
# is the series admittance at each time over the one in the System.
function ybus_flows(branch, V_from, V_to, factor = 1.0)
    data = PNM.equivalent_branch(branch)
    Y11, Y12, Y21, Y22 = PNM.ybus_branch_entries(branch)
    Y11 -= complex(PNM.get_equivalent_g_from(data), PNM.get_equivalent_b_from(data))
    Y22 -= complex(PNM.get_equivalent_g_to(data), PNM.get_equivalent_b_to(data))
    I_from = factor .* (Y11 .* V_from .+ Y12 .* V_to)
    I_to = factor .* (Y21 .* V_from .+ Y22 .* V_to)
    return (current = -I_to, from = V_from .* conj.(I_from), to = V_to .* conj.(I_to))
end

function test_same_flows(flows, expected, limit)
    for field in (:current, :from, :to)
        @test maximum(abs, getfield(flows, field) - getfield(expected, field)) < limit
    end
    return
end

function run_branch_case(sys, args...; kwargs...)
    sim = build_branch_simulation(sys, args...; model = MassMatrixModel, kwargs...)
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

@testset "Test flows of a static branch against its Ybus entries" begin
    for (T, options) in BRANCH_CASES
        sys = build_branch_case()
        branch = add_test_branch!(sys, T; options...)
        results = run_branch_case(sys, BranchTrip(0.1, Line, LINE_13))
        voltages = [complex_voltage_series(results, number) for number in (101, 102)]
        flows = flow_series(results, "test-branch")
        # The Ybus is in single precision.
        test_same_flows(flows, ybus_flows(branch, voltages...), 1e-5)
        @test maximum(abs, flows.current .- flows.current[1]) > 1e-2
    end
end

@testset "Test flows of a dynamic branch against its states" begin
    for (T, options) in REPEATED_CASES
        sys = build_branch_case()
        branch = add_test_branch!(sys, T; options...)
        results = run_branch_case(
            sys,
            BranchTrip(0.1, Line, LINE_13);
            dynamic_branches = ["test-branch"],
        )
        current =
            complex.(
                last(get_state_series(results, ("test-branch", :Il_R))),
                last(get_state_series(results, ("test-branch", :Il_I))),
            )
        V_from, V_to = [complex_voltage_series(results, number) for number in (101, 102)]
        data = PNM.equivalent_branch(branch)
        tap = PNM.get_equivalent_tap(data) * cis(PNM.get_equivalent_shift(data))
        expected = (
            current = current,
            from = V_from .* conj.(current ./ conj(tap)),
            to = -V_to .* conj.(current),
        )
        flows = flow_series(results, "test-branch")
        test_same_flows(flows, expected, 1e-10)

        # At the steady state, the static formula gives the same flow; in the transient not.
        static = ybus_flows(branch, V_from, V_to)
        @test abs(flows.current[1] - static.current[1]) < 1e-5
        @test maximum(abs, flows.current - static.current) > 1e-2
    end
end

@testset "Test flows of a branch that a perturbation changes" begin
    # Multiplier of the series impedance after each time; `nothing` is a trip.
    steps = ((0.1, 2.0), (0.2, nothing), (0.3, 0.5), (0.3, 1.5))
    for (T, options) in REPEATED_CASES
        sys = build_branch_case()
        branch = add_test_branch!(sys, T; options...)
        perturbations = [test_perturbation(T, time, m) for (time, m) in steps]
        # The order of the vector does not matter for different times.
        results = run_branch_case(sys, perturbations[[2, 1, 3, 4]])
        function test_changed_flows(limit; kwargs...)
            t, _ = get_real_current_branch_flow(results, "test-branch"; kwargs...)
            # An event acts after the first of the values at its time.
            repeated = [false; t[2:end] .== t[1:(end - 1)]]
            factor = map(eachindex(t)) do i
                passed(time) = t[i] > time || (t[i] == time && repeated[i])
                return if passed(0.3)
                    1 / 1.5
                elseif passed(0.2)
                    0.0
                elseif passed(0.1)
                    0.5
                else
                    1.0
                end
            end
            voltages =
                [complex_voltage_series(results, n; kwargs...) for n in (101, 102)]
            flows = flow_series(results, "test-branch"; kwargs...)
            test_same_flows(flows, ybus_flows(branch, voltages..., factor), limit)
            @test all(iszero, flows.current[factor .== 0.0])
            @test count(iszero, factor) > 0
        end
        test_changed_flows(1e-5)
        test_changed_flows(1e-5; unique_timestamps = false)
        test_changed_flows(1e-5; dt = 0.01)
        test_changed_flows(1e-5; dt = [0.05, 0.15, 0.25, 0.35])
    end
end

@testset "Test flows after a NetworkSwitch" begin
    sys = build_branch_case()
    branch = add_test_branch!(sys, Line)
    switch = NetworkSwitch(0.2, complex_ybus(sys))
    trip = BranchTrip(0.1, Line, "test-branch")
    results = run_branch_case(sys, [trip, switch])
    t, current = get_real_current_branch_flow(results, "test-branch"; dt = 0.05)
    @test all(iszero, current[0.1 .< t .<= 0.2])
    @test all(!iszero, current[t .> 0.2])
end

@testset "Test a dynamic branch with the name of a dynamic device" begin
    sys = build_branch_case()
    name = get_name(first(get_components(DynamicGenerator, sys)))
    add_component!(sys, new_branch(Line, name, get_test_arc(sys)))
    @test build_branch_simulation(sys).status == PSID.BUILT
    @test_throws name build_branch_simulation(sys; dynamic_branches = [name])
    @test_throws "same name" build_branch_simulation(sys; all_lines_dynamic = true)
end

@testset "Test two dynamic devices of different types with the same name" begin
    sys = build_branch_case()
    generator = first(get_components(DynamicGenerator, sys))
    load = first(get_components(PSY.StandardLoad, sys))
    motor = Ind_Motor(load)
    PSY.set_name!(motor, get_name(generator))
    set_dynamic_injector!(load, motor)
    @test_throws "same name: $(get_name(generator))" build_branch_simulation(sys)
    @test_throws "same name" PSID.SimulationInputs(
        ResidualModel,
        sys,
        ConstantFrequency(),
    )
end

@testset "Test NetworkSwitch with the matrix types of the documentation" begin
    sys = build_branch_case()
    ybus = complex_ybus(sys)
    expected = NetworkSwitch(1.0, ybus).ybus_rectangular
    for matrix in (
        ybus.data,
        PNM.SparseArrays.SparseMatrixCSC{ComplexF64, Int}(ybus.data),
        Matrix{ComplexF64}(ybus.data),
        Matrix{ComplexF32}(ybus.data),
    )
        @test NetworkSwitch(1.0, matrix).ybus_rectangular == expected
    end
    @test_throws "not connected" NetworkSwitch(1.0, ComplexF64[1 0; 0 1])
end

@testset "Test a disconnected $T has no flow" for (T, disconnect!) in (
    (Line, branch -> PSY.set_available!(branch, false)),
    (
        PSY.DiscreteControlledACBranch,
        branch ->
            PSY.set_branch_status!(branch, PSY.DiscreteControlledBranchStatus.OPEN),
    ),
)
    sys = build_branch_case()
    disconnect!(add_test_branch!(sys, T))
    # The matrix of the switch does not have the branch either.
    trip = BranchTrip(0.1, Line, LINE_13)
    for perturbations in ([trip], [trip, NetworkSwitch(0.2, complex_ybus(sys))])
        results = run_branch_case(sys, perturbations)
        flows = flow_series(results, "test-branch")
        @test all(iszero, flows.current)
        @test all(iszero, flows.from)
        @test all(iszero, flows.to)
    end
end

@testset "Test a perturbation at the start of the simulation gives an error" begin
    sys = build_branch_case()
    for time in (0.0, -1.0)
        sim = build_branch_simulation(sys, BranchTrip(time, Line, LINE_12))
        @test sim.status == PSID.BUILD_FAILED
        @test occursin(
            "must be later than the start",
            read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String),
        )
    end
end

@testset "Test the current of a branch as an output, $T $(NamedTuple(kwargs))" for (
    T,
    kwargs,
) in
                                                                                   BRANCH_CASES
    sys = build_branch_case()
    branch = add_test_branch!(sys, T; kwargs...)
    change = BranchImpedanceChange(0.1, T, "test-branch", 2.0)
    sim = build_branch_simulation(sys, change; tspan = (0.0, 0.2))
    current = PSID._output_function(sim, sim.x0_init, ControlOutput("test-branch", :Im))
    @test execute!(sim, IDA(); abstol = 1e-8, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    # The branch is now as it is at the end of the run.
    expected = hypot(
        last(last(get_real_current_branch_flow(results, "test-branch"))),
        last(last(get_imaginary_current_branch_flow(results, "test-branch"))),
    )
    @test expected > 1e-2
    @test current(results.solution.u[end]) ≈ expected rtol = 1e-9
end

"""
The complete network of `sys` without the branches of `names`, as a `NetworkSwitch`. `shunt` is a
fault at bus 102, and `change!` changes the copy of the system.
"""
function switch_without(
    sys,
    time,
    names...;
    shunt = 0.0,
    is_matrix = false,
    change! = identity,
)
    other = deepcopy(sys)
    for name in names
        remove_component!(other, get_component(PSY.ACTransmission, other, name))
    end
    change!(other)
    ybus = complex_ybus(other)
    ix = ybus.lookup[1][102]
    ybus.data[ix, ix] += shunt
    return NetworkSwitch(time, is_matrix ? ybus.data : ybus)
end

"""
The factor on the series admittance of a branch after the last of `changes`, and why it is not known.
"""
function last_branch_factor(sys, name, changes; dynamic_branches = String[])
    inputs = get_inputs(sys)
    get_branch(branch_name) = get_component(PSY.ACBranch, sys, branch_name)
    state = last(
        PSID._get_branch_states(
            get_branch(name),
            changes,
            sys,
            get_branch.(dynamic_branches),
            PSID.get_lookup(inputs),
            PSID.get_network_reduction_data(inputs),
        ),
    )
    nr = PSID.get_network_reduction_data(inputs)
    y = last(PSID._series_entries(get_branch(name), nr))
    return round(PSID._get_series_admittance(state) / y; digits = 9), state.problem
end

is_test_arc(arc) = PNM.get_arc_tuple(arc) == (101, 102)

# Two different lines in service between the buses 101 and 102, and a line out of service
function build_parallel_line_with_spare(; x = 0.4)
    sys = build_branch_case()
    add_test_branch!(sys, Line)
    spare = new_branch(Line, "spare", get_test_arc(sys); x = x)
    PSY.set_available!(spare, false)
    add_component!(sys, spare)
    return sys
end

# Two equal circuits between the buses 101 and 102
function build_equal_circuits()
    sys = build_branch_case()
    replace_test_branch!(sys, Line)
    add_component!(sys, new_branch(Line, "twin", get_test_arc(sys, "test-branch")))
    return sys
end

# The branch "test-branch" of a copy of the system gets other data.
replace_data(T, options; kwargs...) = function (other)
    arc = only(get_components(is_test_arc, PSY.Arc, other))
    return add_component!(other, new_branch(T, "test-branch", arc; options..., kwargs...))
end

@testset "A NetworkSwitch that does not change the arc keeps its branches" begin
    for (T, options) in BRANCH_CASES, is_matrix in (true, false)
        sys = build_branch_case()
        add_test_branch!(sys, T; options...)
        fault = switch_without(sys, 0.1; shunt = 1e6, is_matrix)
        @test last_branch_factor(sys, "test-branch", [fault]) == (1.0, "")
        trip = BranchTrip(0.05, T, "test-branch")
        fault = switch_without(sys, 0.1, "test-branch"; shunt = 1e6, is_matrix)
        @test last_branch_factor(sys, "test-branch", [trip, fault]) == (0.0, "")
        @test last_branch_factor(sys, LINE_12, [trip, fault]) == (1.0, "")
    end
    # Also one of two equal circuits, and a branch with another impedance
    sys = build_equal_circuits()
    changes = [
        BranchTrip(0.05, Line, "twin"),
        BranchImpedanceChange(0.06, Line, "test-branch", 2.0),
    ]
    change! = replace_data(Line, (;); r = 0.04, x = 0.3)
    for is_matrix in (true, false)
        switches = [
            switch_without(sys, time, "twin", "test-branch"; shunt, is_matrix, change!)
            for
            (time, shunt) in ((0.1, 1e3), (0.15, 0.0))
        ]
        @test last_branch_factor(sys, "twin", [changes; switches]) == (0.0, "")
        factor, reason = last_branch_factor(sys, "test-branch", [changes; switches])
        @test factor ≈ 0.5 rtol = 1e-6
        @test isempty(reason)
    end
end

@testset "A NetworkSwitch gives the state of a single branch" begin
    for (T, options) in BRANCH_CASES, is_matrix in (true, false)
        sys = build_branch_case()
        replace_test_branch!(sys, T; options...)
        factor(change!) = last_branch_factor(
            sys,
            "test-branch",
            [switch_without(sys, 0.1, "test-branch"; is_matrix, change!)],
        )
        @test factor(identity) == (0.0, "")
        @test factor(replace_data(T, options)) == (1.0, "")
        value, reason = factor(replace_data(T, options; r = 0.06, x = 0.3))
        if is_matrix
            @test value == 1.0
            @test occursin("a new impedance, tap or branch", reason)
        else
            @test value ≈ complex(0.02, 0.15) / complex(0.06, 0.3) rtol = 1e-6
            @test isempty(reason)
        end
    end
end

@testset "A NetworkSwitch gives the parallel branches that stay" begin
    for (T, options) in BRANCH_CASES, is_matrix in (true, false)
        sys = build_branch_case()
        add_test_branch!(sys, T; options...)
        factor(name, changes...; kwargs...) =
            last_branch_factor(sys, name, collect(changes); kwargs...)
        without_both = switch_without(sys, 0.1, "test-branch", LINE_12; is_matrix)
        @test factor("test-branch", without_both) == (0.0, "")
        @test factor(LINE_12, without_both) == (0.0, "")
        without_test = switch_without(sys, 0.1, "test-branch"; is_matrix)
        @test factor("test-branch", without_test) == (0.0, "")
        @test factor(LINE_12, without_test) == (1.0, "")
        without_line = switch_without(sys, 0.2, LINE_12; is_matrix)
        @test factor(LINE_12, without_test, without_line) == (0.0, "")
        @test factor("test-branch", without_test, without_line) == (1.0, "")
        # A trip after the switch
        trip = BranchTrip(0.3, T, "test-branch")
        @test factor("test-branch", without_line, trip) == (0.0, "")

        # A matrix leaves out the dynamic branch.
        dynamic_branches = [LINE_12]
        is_out = is_matrix ? without_both : without_test
        is_in = is_matrix ? without_line : switch_without(sys, 0.2)
        @test factor("test-branch", is_out; dynamic_branches) == (0.0, "")
        @test factor("test-branch", is_out, is_in; dynamic_branches) == (1.0, "")
    end
end

@testset "A matrix that does not tell the branch gives a reason, and a Ybus tells it" begin
    # Two equal circuits and a third one: the state of the third one is known.
    sys = build_equal_circuits()
    third = new_branch(Line, "third", get_test_arc(sys, "twin"); x = 0.4)
    add_component!(sys, third)
    factor(name, switches...) = last_branch_factor(sys, name, collect(switches))
    matrix(names...; kwargs...) =
        switch_without(sys, 0.1, names...; is_matrix = true, kwargs...)
    for name in ("twin", "test-branch")
        value, reason = factor(name, matrix("twin"))
        @test value == 1.0
        @test occursin("cannot tell which one is out", reason)
        @test factor(name, matrix("twin"), matrix()) == (1.0, "")
    end
    @test factor("third", matrix("twin")) == (1.0, "")
    @test factor("twin", switch_without(sys, 0.1, "twin")) == (0.0, "")
    @test factor("test-branch", switch_without(sys, 0.1, "twin")) == (1.0, "")

    change!(other) = PSY.set_x!(get_component(Line, other, "third"), 0.5 * u"SU")
    value, reason = factor("third", matrix(; change!))
    @test value == 1.0
    @test occursin("a new impedance, tap or branch", reason)
    value, reason = factor("third", switch_without(sys, 0.1; change!))
    @test value ≈ complex(0.02, 0.4) / complex(0.02, 0.5) rtol = 1e-6
    @test isempty(reason)

    for k in 1:6
        line = new_branch(Line, "line-$k", get_test_arc(sys, "twin"); x = 0.4 + 0.1 * k)
        add_component!(sys, line)
    end
    value, reason = factor("line-1", matrix("line-1"))
    @test value == 1.0
    @test occursin("more than 7 parallel branches", reason)
    @test factor("line-1", switch_without(sys, 0.1, "line-1")) == (0.0, "")

    # The single precision of the matrix hides a weak line next to a stiff one.
    sys = build_branch_case()
    replace_test_branch!(sys, Line; r = 0.0, x = 1e-3)
    arc = get_test_arc(sys, "test-branch")
    add_component!(sys, new_branch(Line, "weak", arc; r = 0.0, x = 1e4))
    value, reason = factor("weak", matrix("weak"))
    @test value == 1.0
    @test occursin("below the precision", reason)
    @test factor("weak", switch_without(sys, 0.1)) == (1.0, "")
    @test factor("weak", switch_without(sys, 0.1, "weak")) == (0.0, "")
end

@testset "A NetworkSwitch next to an unavailable branch gives the only possible states" begin
    sys = build_parallel_line_with_spare()
    lines = ("test-branch", LINE_12)
    state(name, switch) = last_branch_factor(sys, name, [switch])
    close!(other) = PSY.set_available!(get_component(Line, other, "spare"), true)
    for is_matrix in (true, false),
        (out, spare, change!) in (
            ("test-branch", 0.0, identity),
            (LINE_12, 0.0, identity),
            ("test-branch", 1.0, close!),
        )

        switch = switch_without(sys, 0.1, out; is_matrix, change!)
        for name in lines
            @test state(name, switch) == (name == out ? 0.0 : 1.0, "")
        end
        @test state("spare", switch) == (spare, "")
        for name in lines
            inputs = get_inputs(sys)
            apply_perturbation!(inputs, sys, switch)
            trip = BranchTrip(0.2, Line, name)
            ybus = apply_perturbation!(inputs, sys, trip)
            expected = switch_without(sys, 0.1, unique([out, name])...; change!)
            test_same_ybus(ybus, expected.ybus_rectangular)
        end
    end
    # Two lines and the unavailable one are equal: one of the three is in.
    sys = build_parallel_line_with_spare(; x = 0.15)
    add_component!(sys, new_branch(Line, "twin", get_test_arc(sys)))
    switch = switch_without(sys, 0.1, "twin"; is_matrix = true)
    for name in ("test-branch", "twin", "spare")
        @test occursin("cannot tell which one is out", last(state(name, switch)))
    end
    @test state(LINE_12, switch) == (1.0, "")
end

@testset "The flows with a fault and its clearing by a NetworkSwitch, $model" for (
    model,
    solver,
    is_matrix,
) in (
    (ResidualModel, IDA(), true),
    (MassMatrixModel, Rodas5P(), false),
)
    sys = build_equal_circuits()
    names = ["test-branch", "twin", LINE_13, LINE_23]
    run_case(changes) = begin
        sim = build_branch_simulation(sys, changes; model = model, tspan = (0.0, 0.5))
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        return sim
    end
    trip = BranchTrip(0.1, Line, "twin")
    # The event sees that the current stops.
    stop = StateEvent(
        ControlOutput("test-branch", :Im),
        t -> BranchImpedanceChange(t, Line, LINE_13, 1.0);
        below = 1e-6,
    )
    switched = run_case([
        trip,
        switch_without(sys, 0.2, "twin"; shunt = 100.0, is_matrix = true),
        switch_without(sys, 0.25, "twin", "test-branch"; is_matrix),
        stop,
    ])
    expected = run_case([
        trip,
        BusFault(0.2, 0.25, 102; r = 0.01),
        BranchTrip(0.25, Line, "test-branch"),
    ])
    @test last(only(PSID.get_state_event_times(read_results(switched)))) == 0.25
    ts = [0.05, 0.15, 0.22, 0.24, 0.3, 0.5]
    for name in names
        flow, reference =
            @test_logs min_level = Logging.Warn map((switched, expected)) do sim
                res = read_results(sim)
                return last(get_activepower_branch_flow(res, name, :from; dt = ts))
            end
        @test flow ≈ reference atol = 1e-5
        x = last(read_results(switched).solution.u)
        current = PSID._output_function(switched, x, ControlOutput(name, :Im))(x)
        @test current ≈ hypot(
            last(last(get_real_current_branch_flow(read_results(switched), name))),
            last(last(get_imaginary_current_branch_flow(read_results(switched), name))),
        ) atol = 1e-12
    end
    flow(name) = last(
        get_activepower_branch_flow(read_results(switched), name, :from; dt = ts),
    )
    @test iszero.(flow("twin")) == (ts .> 0.1)
    @test iszero.(flow("test-branch")) == (ts .> 0.25)

    # Without the trip, the matrix does not tell which one of the circuits is out.
    unknown = run_case([switch_without(sys, 0.2, "twin"; is_matrix = true)])
    res = read_results(unknown)
    message = r"NetworkSwitch at 0.2 s .*twin.*cannot tell which one is out.*BranchTrip"
    @test_logs (:warn, message) get_activepower_branch_flow(res, "twin", :from)
    x = last(res.solution.u)
    current = PSID._output_function(unknown, x, ControlOutput("twin", :Im))
    @test_logs (:warn, message) current(x)
    @test_logs current(x)
end

@testset "A trip or an impedance change after a NetworkSwitch starts from the new network" begin
    for (T, options) in BRANCH_CASES, is_matrix in (true, false)
        sys = build_branch_case()
        replace_test_branch!(sys, T; options...)
        network(change!) = switch_without(sys, 0.1, "test-branch"; is_matrix, change!)
        expected(change!) = network(change!).ybus_rectangular
        weaker = replace_data(T, options; r = 0.04, x = 0.3)
        stronger = replace_data(T, options; r = 0.01, x = 0.075)
        # A matrix does not tell a new impedance.
        switches! = (identity, replace_data(T, options), weaker)
        for change! in switches![1:(is_matrix ? 2 : 3)]
            inputs = get_inputs(sys)
            apply_perturbation!(inputs, sys, network(change!))
            for (m, result) in (
                (nothing, identity),
                (nothing, identity),
                (2.0, weaker),
                (nothing, identity),
                (1.0, replace_data(T, options)),
            )
                ybus = apply_perturbation!(inputs, sys, test_perturbation(T, 0.2, m))
                test_same_ybus(ybus, expected(result))
            end
            inputs = get_inputs(sys)
            apply_perturbation!(inputs, sys, network(change!))
            ybus = apply_perturbation!(inputs, sys, test_perturbation(T, 0.2, 0.5))
            test_same_ybus(ybus, expected(stronger))
        end
    end
end

@testset "A NetworkSwitch keeps the earlier trips for the next change" begin
    # Without the trip, a matrix does not tell which one of two equal circuits is out.
    sys = build_equal_circuits()
    for is_matrix in (true, false)
        inputs = get_inputs(sys)
        expected(names...) = switch_without(sys, 0.1, names...).ybus_rectangular
        apply_perturbation!(inputs, sys, BranchTrip(0.1, Line, "twin"))
        for shunt in (100.0, 0.0)
            switch = switch_without(sys, 0.2, "twin"; shunt, is_matrix)
            apply_perturbation!(inputs, sys, switch)
        end
        ybus = apply_perturbation!(inputs, sys, BranchTrip(0.3, Line, "twin"))
        test_same_ybus(ybus, expected("twin"))
        close = BranchImpedanceChange(0.4, Line, "twin", 1.0)
        test_same_ybus(apply_perturbation!(inputs, sys, close), expected())
        ybus = apply_perturbation!(inputs, sys, BranchTrip(0.5, Line, "test-branch"))
        test_same_ybus(ybus, expected("test-branch"))
    end
end

@testset "A Ybus tells the entries of a branch with another tap or shunt" begin
    sys = build_branch_case()
    replace_test_branch!(sys, TwoWindingTransformer; alpha = 0.1)
    expected = switch_without(sys, 0.1, "test-branch").ybus_rectangular
    trip = BranchTrip(0.2, TwoWindingTransformer, "test-branch")
    for data in ((alpha = 0.2,), (alpha = 0.1, shunt = 0.02 - 0.4im))
        change! = replace_data(TwoWindingTransformer, (;); data...)
        inputs = get_inputs(sys)
        apply_perturbation!(
            inputs,
            sys,
            switch_without(sys, 0.1, "test-branch"; change!),
        )
        test_same_ybus(apply_perturbation!(inputs, sys, trip), expected)
    end
end

@testset "A change of a branch with an unknown state is an error" begin
    sys = build_equal_circuits()
    switch = switch_without(sys, 0.1, "twin"; is_matrix = true)
    message =
        r"ConflictingInputsError.*NetworkSwitch at 0.1 s .*twin.*cannot tell which one is out.*PowerNetworkMatrices"
    has_logged_error(sim) = occursin(
        message,
        read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String),
    )
    for change in (
        BranchTrip(0.2, Line, "twin"),
        BranchImpedanceChange(0.2, Line, "twin", 2.0),
    )
        # The build finds it for planned perturbations.
        sim = build_branch_simulation(sys, [change, switch])
        @test sim.status == PSID.BUILD_FAILED
        @test has_logged_error(sim)

        inputs = get_inputs(sys)
        apply_perturbation!(inputs, sys, switch)
        ybus = copy(PSID.get_ybus(inputs))
        @test_throws message apply_perturbation!(inputs, sys, change)
        @test PSID.get_ybus(inputs) == ybus
    end
    # The other branches, and the same switch as a Ybus, have no error.
    for changes in (
        [switch, BranchTrip(0.2, Line, LINE_13)],
        [switch_without(sys, 0.1, "twin"), BranchTrip(0.2, Line, "twin")],
        [BranchTrip(0.1, Line, "twin"), switch],
    )
        @test build_branch_simulation(sys, changes).status == PSID.BUILT
    end
    # The time of an action is not known, so only the run finds it.
    event = StateEvent(
        ControlOutput(LINE_13, :Im),
        t -> BranchTrip(t, Line, "twin");
        below = 1e-6,
    )
    changes = [switch, BranchTrip(0.2, Line, LINE_13), event]
    sim = build_branch_simulation(sys, changes; model = MassMatrixModel)
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FAILED
    @test has_logged_error(sim)
    @test last(get_voltage_magnitude_series(read_results(sim), 102)[1]) == 0.2
end

"""
Current out of a bus into the `side` of a branch at the end of the run, with the shunts there
"""
function end_current(res, name, side)
    get_last(series) = last(last(series))
    branch = PSID._get_ac_branch(res, name)
    history = PSID._get_branch_history(res, branch)
    # A switch does not change a dynamic branch.
    is_dynamic = haskey(PSID.get_global_index(res), name)
    _, state = is_dynamic ? first(history) : last(history)
    get_end = side === :from ? PSY.get_from : PSY.get_to
    number = get_number(get_end(PSY.get_arc(branch)))
    V =
        get_last(get_voltage_magnitude_series(res, number)) *
        cis(get_last(get_voltage_angle_series(res, number)))
    I = complex(
        get_last(get_real_current_branch_flow(res, name)),
        get_last(get_imaginary_current_branch_flow(res, name)),
    )
    y = PSID._get_series_admittance(state)
    Y11, _, _, Y22 = state.entries
    side === :from && return I / conj(state.tap) + (Y11 - y / abs2(state.tap)) * V
    return (Y22 - y) * V - I
end

"""
Sum of the currents out of a bus at the end of the run: units, loads and all the branches of `sys`
"""
function bus_balance(res, sys, number)
    get_last(series) = last(last(series))
    total = 0.0im
    for device in get_components(PSY.StaticInjection, sys)
        get_number(get_bus(device)) == number || continue
        current = complex(
            get_last(get_real_current_series(res, get_name(device))),
            get_last(get_imaginary_current_series(res, get_name(device))),
        )
        total += isnothing(get_dynamic_injector(device)) ? current : -current
    end
    for branch in get_components(PSY.ACTransmission, sys), side in (:from, :to)
        get_end = side === :from ? PSY.get_from : PSY.get_to
        get_number(get_end(PSY.get_arc(branch))) == number || continue
        total += end_current(res, get_name(branch), side)
    end
    return total
end

const TEST_TRANSFORMER = (tap = 1.02, alpha = 0.05)

function build_single_transformer()
    sys = build_branch_case()
    replace_test_branch!(sys, TwoWindingTransformer; TEST_TRANSFORMER...)
    return sys
end

function build_parallel_line(disconnect! = identity, T = Line)
    sys = build_branch_case()
    disconnect!(add_test_branch!(sys, T))
    return sys
end

open_line!(line) = PSY.set_available!(line, false)
open_switch!(switch) =
    PSY.set_branch_status!(switch, PSY.DiscreteControlledBranchStatus.OPEN)
get_test_branch(sys) = get_component(PSY.ACTransmission, sys, "test-branch")

function reverse_test_branch!(sys; r = 0.026, x = 0.195)
    arc = PSY.get_arc(get_test_branch(sys))
    remove_component!(sys, get_test_branch(sys))
    reversed = PSY.Arc(; from = PSY.get_to(arc), to = PSY.get_from(arc))
    add_component!(sys, reversed)
    data = (r = r, x = x, tap = 0.97, alpha = -0.04)
    add_component!(sys, new_branch(TwoWindingTransformer, "test-branch", reversed; data...))
    return
end

function halve_line_reactance!(sys)
    line = get_component(Line, sys, LINE_12)
    PSY.set_x!(line, 0.5 * PSY.get_x(line, u"SU") * u"SU")
    return
end

# Each case has the system, the change of the copy that gives the new Ybus, the names that the copy
# does not have, and whether a plain matrix tells the state of the branch.
const SWITCH_CASES = [
    ("no change", build_single_transformer, identity, String[], true)
    ("out", build_single_transformer, identity, ["test-branch"], true)
    [
        (
            "transformer with $data",
            build_single_transformer,
            replace_data(TwoWindingTransformer, TEST_TRANSFORMER; data...),
            ["test-branch"],
            false,
        ) for data in (
            (r = 0.026, x = 0.195),
            (tap = 1.07,),
            (tap = 1.02625,),
            (alpha = 0.1,),
            (tap = 1.07, alpha = 0.1, r = 0.026, x = 0.195, shunt = 0.02 - 0.3im),
        )
    ]
    ("reversed", build_single_transformer, reverse_test_branch!, String[], false)
    ("one of two lines out", build_parallel_line, identity, [LINE_12], true)
    (
        "one line out next to an unavailable line",
        build_parallel_line_with_spare,
        identity,
        [LINE_12],
        true,
    )
    ("two lines out", build_parallel_line, identity, [LINE_12, "test-branch"], true)
    (
        "new impedance next to a line",
        build_parallel_line,
        replace_data(Line, (;); r = 0.04, x = 0.3),
        ["test-branch"],
        false,
    )
    (
        "new impedance of the other line",
        build_parallel_line,
        halve_line_reactance!,
        String[],
        false,
    )
    (
        "a line closes",
        () -> build_parallel_line(open_line!),
        sys -> PSY.set_available!(get_test_branch(sys), true),
        String[],
        true,
    )
    (
        "a switch closes",
        () -> build_parallel_line(open_switch!, PSY.DiscreteControlledACBranch),
        sys -> PSY.set_branch_status!(
            get_test_branch(sys),
            PSY.DiscreteControlledBranchStatus.CLOSED,
        ),
        String[],
        true,
    )
]

function change_charging!(sys)
    b = (from = 0.3 * u"SU", to = 0.3 * u"SU")
    return PSY.set_b!(get_component(Line, sys, LINE_12), b)
end

@testset "The currents at each bus add up to zero after a NetworkSwitch, $model" for (
    model,
    solver,
) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    function run_switch(sys, switch; kwargs...)
        sim = build_branch_simulation(
            sys,
            switch;
            model = model,
            tspan = (0.0, 0.2),
            kwargs...,
        )
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        return read_results(sim)
    end
    get_balances(res, sys) = maximum(abs, [bus_balance(res, sys, n) for n in (102, 103)])
    get_flow(res, name) = last(last(get_activepower_branch_flow(res, name, :from)))
    for (label, build, change!, names, is_told) in SWITCH_CASES
        @testset "$label" begin
            sys = build()
            switch(is_matrix) = switch_without(sys, 0.1, names...; is_matrix, change!)
            res = run_switch(sys, switch(false))
            @test_logs min_level = Logging.Warn get_flow(res, "test-branch")
            @test get_balances(res, sys) < 1e-5
            other = run_switch(sys, switch(true))
            if is_told
                flow = @test_logs min_level = Logging.Warn get_flow(other, "test-branch")
                @test flow ≈ get_flow(res, "test-branch") atol = 1e-5
                @test get_balances(other, sys) < 1e-5
            else
                message = r"NetworkSwitch at 0.1 s .*test-branch.*state is not known"
                @test_logs (:warn, message) get_flow(other, "test-branch")
            end
        end
    end

    @testset "impedance change after a new tap" begin
        sys = build_single_transformer()
        change! = replace_data(TwoWindingTransformer, TEST_TRANSFORMER; tap = 1.07)
        changes = [
            switch_without(sys, 0.1, "test-branch"; change!),
            BranchImpedanceChange(0.15, TwoWindingTransformer, "test-branch", 2.0),
        ]
        res = run_switch(sys, changes)
        @test get_balances(res, sys) < 1e-5
        factor, reason = last_branch_factor(sys, "test-branch", changes)
        @test factor ≈ 0.5 rtol = 1e-6
        @test isempty(reason)
    end

    @testset "next to a dynamic line" begin
        sys = build_parallel_line()
        dynamic_branches = [LINE_12]
        change! = replace_data(Line, (;); r = 0.04, x = 0.3)
        for switch in (
            switch_without(sys, 0.1, "test-branch"),
            switch_without(sys, 0.1, "test-branch"; change!),
            switch_without(sys, 0.1, "test-branch", LINE_12; is_matrix = true),
        )
            res = run_switch(sys, switch; dynamic_branches)
            @test_logs min_level = Logging.Warn get_flow(res, "test-branch")
            @test get_balances(res, sys) < 1e-3
        end
    end

    @testset "new charging" begin
        sys = build_branch_case()
        get_switch(is_matrix) =
            switch_without(sys, 0.1; is_matrix, change! = change_charging!)
        res = run_switch(sys, get_switch(false))
        @test get_balances(res, sys) < 1e-5
        res = run_switch(sys, get_switch(true))
        @test_logs min_level = Logging.Warn get_flow(res, LINE_12)
    end
end

@testset "A NetworkSwitch cannot change the $name of a dynamic line" for (name, change!) in
                                                                         (
    ("charging", change_charging!),
    ("reactance", halve_line_reactance!),
)
    sys = build_parallel_line()
    switch = switch_without(sys, 0.1; change!)
    sim = build_branch_simulation(
        sys,
        switch;
        dynamic_branches = [LINE_12],
        console_level = Logging.Error + 1,
    )
    @test sim.status == PSID.BUILD_FAILED
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test contains(log, "must contain the dynamic branch $LINE_12 as it is")
end

@testset "A BranchImpedanceChange after a NetworkSwitch keeps the tap, the shift and the shunts" begin
    data = (tap = 1.07, alpha = 0.1, shunt = 0.02 - 0.3im)
    scale!(T, options) =
        m -> function (sys)
            remove_component!(sys, get_test_branch(sys))
            return replace_data(T, options; r = 0.02 * m, x = 0.15 * m)(sys)
        end
    reverse!(m) = sys -> reverse_test_branch!(sys; r = 0.02 * m, x = 0.15 * m)
    charge!(m) = function (sys)
        scale!(Line, (;))(m)(sys)
        b = (from = 0.3 * u"SU", to = 0.3 * u"SU")
        return PSY.set_b!(get_test_branch(sys), b)
    end
    build_line() = (sys = build_branch_case(); replace_test_branch!(sys, Line); sys)
    for (build, T, change!) in (
        (
            build_single_transformer,
            TwoWindingTransformer,
            scale!(TwoWindingTransformer, data),
        ),
        (build_single_transformer, TwoWindingTransformer, reverse!),
        (build_line, Line, charge!),
    )
        sys = build()
        # The network of the switch, with the impedance of the branch times `m`
        network(m) = switch_without(sys, 0.1; change! = change!(m))
        inputs = get_inputs(sys)
        apply_perturbation!(inputs, sys, network(1.0))
        out = switch_without(sys, 0.1, "test-branch")
        for m in (1.0, 2.0, 0.5, nothing, 1.0, nothing, 2.0)
            ybus = apply_perturbation!(inputs, sys, test_perturbation(T, 0.2, m))
            expected = isnothing(m) ? out : network(m)
            test_same_ybus(ybus, expected.ybus_rectangular)
        end
        # A branch that is out in the new network closes with the data of the `System`.
        apply_perturbation!(inputs, sys, out)
        ybus = apply_perturbation!(inputs, sys, test_perturbation(T, 0.3, 1.0))
        test_same_ybus(ybus, switch_without(sys, 0.1).ybus_rectangular)
    end
end

# Each case has the system, the multiplier of "test-branch", and the line that the switch takes out.
# The matrix then has the same entries as another set of lines with the data of the `System`.
const SAME_MATRIX_CASES = [
    (() -> build_parallel_line_with_spare(; x = 0.15), 0.5, LINE_12);
    (build_equal_circuits, 0.5, "twin")
    (
        function ()
            sys = build_branch_case()
            replace_test_branch!(sys, Line)
            line = new_branch(
                Line,
                "other",
                get_test_arc(sys, "test-branch");
                r = 0.04,
                x = 0.3,
            )
            add_component!(sys, line)
            return sys
        end,
        2.0,
        "other",
    )
]

@testset "A matrix after a BranchImpedanceChange does not give a wrong set of branches" begin
    message =
        r"NetworkSwitch at 0.2 s .*not known: a branch there had other data than in the `System`"
    for (build, m, out) in SAME_MATRIX_CASES
        sys = build()
        change = BranchImpedanceChange(0.1, Line, "test-branch", m)
        # The network after the change
        change! = replace_data(Line, (;); r = 0.02 * m, x = 0.15 * m)
        get_switch(names...; time = 0.2, kwargs...) =
            switch_without(sys, time, "test-branch", names...; change!, kwargs...)
        trip(name) = BranchTrip(0.3, Line, name)
        function start(switches...)
            inputs = get_inputs(sys)
            foreach(p -> apply_perturbation!(inputs, sys, p), (change, switches...))
            return inputs
        end

        inputs = start(get_switch(out))
        ybus = apply_perturbation!(inputs, sys, trip("test-branch"))
        expected = switch_without(sys, 0.3, "test-branch", out)
        test_same_ybus(ybus, expected.ybus_rectangular)

        # Also after one more matrix, which would agree with the `System` again
        matrix = get_switch(out; is_matrix = true)
        for later in ((), (switch_without(sys, 0.25; is_matrix = true),))
            for name in ("test-branch", out)
                inputs = start(matrix, later...)
                @test_throws message apply_perturbation!(inputs, sys, trip(name))
            end
        end

        # The matrices of a fault and its clearing by another line keep the entries.
        fault = get_switch(; shunt = 100.0, is_matrix = true)
        clearing = get_switch(LINE_13; time = 0.25, is_matrix = true)
        for (name, expected) in (
            (out, get_switch(LINE_13, out)),
            ("test-branch", switch_without(sys, 0.3, "test-branch", LINE_13)),
        )
            ybus = apply_perturbation!(start(fault, clearing), sys, trip(name))
            test_same_ybus(ybus, expected.ybus_rectangular)
        end

        # All the lines out is only one state.
        nothing_in = switch_without(sys, 0.2, "test-branch", out; is_matrix = true)
        @test last_branch_factor(sys, "test-branch", [change, nothing_in]) == (0.0, "")

        for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
            results = map((get_switch(out), matrix)) do switch
                sim = build_branch_simulation(
                    sys,
                    [change, switch];
                    model = model,
                    tspan = (0.0, 0.3),
                )
                @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
                      PSID.SIMULATION_FINALIZED
                return read_results(sim)
            end
            @test maximum(abs, [bus_balance(first(results), sys, n) for n in (102, 103)]) <
                  1e-5
            for name in ("test-branch", out)
                @test_logs (:warn, message) get_activepower_branch_flow(
                    last(results),
                    name,
                    :from,
                )
            end
        end
    end
end

@testset "The frequency after a change that follows a NetworkSwitch" begin
    ts = collect(0.02:0.04:0.5)
    frequency(sys, changes) =
        last(get_frequency_series(run_branch_case(sys, changes), 102; dt = ts))
    test_same_frequency(sys, changes, expected) =
        @test frequency(sys, changes) ≈ frequency(sys, expected) atol = 1e-7

    sys = build_single_transformer()
    new_tap(time; data...) = switch_without(
        sys,
        time,
        "test-branch";
        change! = replace_data(
            TwoWindingTransformer,
            TEST_TRANSFORMER;
            tap = 1.3,
            data...,
        ),
    )
    test_same_frequency(
        sys,
        [
            new_tap(0.1),
            BranchImpedanceChange(0.2, TwoWindingTransformer, "test-branch", 2.0),
        ],
        [new_tap(0.1), new_tap(0.2; r = 0.04, x = 0.3)],
    )

    # A branch without reactance, which gets one in the last case
    sys = build_branch_case()
    add_test_branch!(sys, Line; r = 0.2, x = 0.0)
    trip = BranchTrip(0.2, Line, "test-branch")
    for is_matrix in (true, false)
        test_same_frequency(sys, [switch_without(sys, 0.1; is_matrix), trip], [trip])
    end
    change! = replace_data(Line, (;))
    switch = switch_without(sys, 0.1, "test-branch"; change!)
    test_same_frequency(
        sys,
        [switch, trip],
        [switch, switch_without(sys, 0.2, "test-branch")],
    )
end

@testset "The current as an output of a branch that a NetworkSwitch connects" begin
    sys = build_parallel_line(open_line!)
    change!(other) = PSY.set_available!(get_test_branch(other), true)
    output = ControlOutput("test-branch", :Im)
    trip = StateEvent(output, t -> BranchTrip(t, Line, LINE_13); above = 1e-3)
    for is_matrix in (true, false)
        switch = switch_without(sys, 0.1; is_matrix, change!)
        sim = build_branch_simulation(sys, [switch, trip]; model = MassMatrixModel)
        @test sim.status == PSID.BUILT
        x = sim.x0_init
        @test iszero(PSID._output_function(sim, x, output)(x))
        @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
        res = read_results(sim)
        @test last(only(PSID.get_state_event_times(res))) == 0.1
        x = last(res.solution.u)
        current = PSID._output_function(sim, x, output)(x)
        @test current ≈ abs(last(flow_series(res, "test-branch").current)) atol = 1e-12
        @test current > 1e-3
    end
    # Without a switch, nothing can connect the line.
    event = StateEvent(output, t -> BranchTrip(t, Line, LINE_13); below = 0.1)
    sim = build_branch_simulation(sys, event; model = MassMatrixModel)
    @test sim.status == PSID.BUILD_FAILED
    @test occursin(
        "test-branch has no current",
        read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String),
    )
end

@testset "A run with a change after a NetworkSwitch, $model" for (
    model,
    solver,
    is_matrix,
) in (
    (ResidualModel, IDA(), true),
    (MassMatrixModel, Rodas5P(), false),
)
    sys = build_branch_case()
    add_test_branch!(sys, Line)
    trip(time) = BranchTrip(time, Line, "test-branch")
    change(time) = BranchImpedanceChange(time, Line, "test-branch", 2.0)
    out = switch_without(sys, 0.1, "test-branch"; is_matrix)
    ts = collect(0.02:0.04:0.5)
    run_case(changes) = begin
        sim = build_branch_simulation(sys, changes; model = model, tspan = (0.0, 0.5))
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        return read_results(sim)
    end
    for (switched, expected) in (
        ([out, trip(0.2)], [trip(0.1)]),
        ([out, change(0.2)], [trip(0.1), change(0.2)]),
        ([out, trip(0.2), change(0.3)], [trip(0.1), change(0.3)]),
    )
        res, reference = run_case(switched), run_case(expected)
        for get_series in (
            r -> get_voltage_magnitude_series(r, 102; dt = ts),
            r -> get_activepower_branch_flow(r, "test-branch", :from; dt = ts),
            r -> get_activepower_branch_flow(r, LINE_12, :from; dt = ts),
            r -> get_frequency_series(r, "generator-102-1"; dt = ts),
            r -> get_frequency_series(r, 101; dt = ts),
        )
            @test last(get_series(res)) ≈ last(get_series(reference)) atol = 1e-5
        end
    end
end
