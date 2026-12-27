"""
Test the voltage of buses without capacitance, such as the one between a step-up transformer and
a machine, against the same unit with the impedance of the transformer inside.
"""

include(joinpath(TEST_FILES_DIR, "utils", "fault_cases.jl"))

const STEP_UP = (r = 0.003, x = 0.1)
# The same impedance on the base of the unit
const UNIT_STEP_UP = values(STEP_UP) .* (UNIT_BASE_POWER / 100.0)
const TIGHT = (abstol = 1e-9, reltol = 1e-9, maxiters = 10_000_000)
const TERMINAL_FAULT = BusFault(0.02, 0.06, 2; r = 0.05)
# The method adds two of these for each bus.
const METHOD_EIGENVALUE = -2 * π * 60

build_bus_case(model, sys, events = PSID.Perturbation[]; tspan = (0.0, 0.15), kwargs...) =
    fault_simulation(
        model,
        sys,
        events;
        tspan = tspan,
        all_lines_dynamic = false,
        all_branches_dynamic = true,
        kwargs...,
    )

function run_bus_case(
    model,
    solver,
    sys,
    events;
    solver_kwargs = TIGHT,
    start = nothing,
    kwargs...,
)
    sim = build_bus_case(model, sys, events; kwargs...)
    @test sim.status == PSID.BUILT
    isnothing(start) || copy_start!(sim, start)
    @test execute!(sim, solver; solver_kwargs...) == PSID.SIMULATION_FINALIZED
    return sim
end

initial_state(sim, (name, state)) =
    sim.x0_init[PSID.make_global_state_map(sim.inputs)[name][state]]
function initial_voltage(sim, bus)
    ix = PSID.get_lookup(sim.inputs)[bus]
    return complex(sim.x0_init[ix], sim.x0_init[ix + PSID.get_bus_count(sim.inputs)])
end

"""
The case with the unit at bus 2, with the power that enters bus 2 from the transformer in `sim`.
"""
function build_merged_case(sim, unit)
    current =
        complex(
            initial_state(sim, ("step-up", :Il_R)),
            initial_state(sim, ("step-up", :Il_I)),
        )
    active_power, reactive_power = reim(initial_voltage(sim, 2) * conj(current))
    return build_unit_case(unit; active_power, reactive_power)
end

"""
Start `sim` from the operating point of `other`, which their power flows give with errors of about
1e-7 because of the single precision of their network.
"""
function copy_start!(sim, other)
    a, b = sim.inputs, other.inputs
    x, y = sim.x0_init, other.x0_init
    states = PSID.make_global_state_map(b)
    for (name, indexes) in PSID.make_global_state_map(a), (state, ix) in indexes
        # The bus voltages come below.
        startswith(name, "V_") || (x[ix] = y[states[name][state]])
    end
    for (number, ix) in PSID.get_lookup(a)
        from = PSID.get_lookup(b)[number]
        x[ix] = y[from]
        x[ix + PSID.get_bus_count(a)] = y[from + PSID.get_bus_count(b)]
    end
    for wrapper in PSID.get_dynamic_injectors(a)
        from = PSID.get_dynamic_wrapper(b, get_name(wrapper))
        for reference in (:V_ref, :ω_ref, :P_ref, :Q_ref)
            getproperty(wrapper, reference)[] = getproperty(from, reference)[]
        end
        copy_stator_fluxes!(x, y, wrapper, from)
    end
    for load in PSID.get_static_loads(a)
        from = only(l for l in PSID.get_static_loads(b) if get_name(l) == get_name(load))
        PSID.set_V_ref!(load, PSID.get_V_ref(from))
    end
    f = similar(x)
    MassMatrixModel(a, x, PSID.SimCache)(f, x, a, 0.0)
    # The operating point of one model is also that of the other, but for the rounding.
    @test maximum(abs, f) < 1e-5
    return
end

copy_stator_fluxes!(x, y, ::PSID.DynamicWrapper, ::PSID.DynamicWrapper) = nothing

# The merged machine has the same currents, and the flux of the transformer in its stator.
function copy_stator_fluxes!(
    x,
    y,
    wrapper::PSID.DynamicWrapper{<:DynamicGenerator{<:SauerPaiMachine}},
    from::PSID.DynamicWrapper,
)
    machine = PSY.get_synchronous_machine_dynamics(wrapper)
    original = PSY.get_synchronous_machine_dynamics(from)
    states = y[PSID.get_ix_range(from)][PSID.get_local_state_ix(from, original)]
    i_d, i_q, _ = PSID._stator_currents(original, states, nothing)
    x_added = PSY.get_Xd_pp(machine) - PSY.get_Xd_pp(original)
    x[PSID.get_global_index(wrapper)[:ψd]] = states[2] - x_added * i_d
    x[PSID.get_global_index(wrapper)[:ψq]] = states[1] - x_added * i_q
    return
end

function largest_difference(a, b, names; ts = 0.0:1e-4:0.15)
    states = maximum(
        abs(state_at(a, name, t) - state_at(b, name, t)) for name in names, t in ts
    )
    voltage = maximum(abs(voltage_at(a, 2, t) - voltage_at(b, 2, t)) for t in ts)
    return max(states, voltage)
end

const LINE_STATES = [("line", :Il_R), ("line", :Il_I)]
# The stator fluxes are not here, because the merged machine has those of the transformer too.
const MACHINE_STATES = [
    LINE_STATES
    [(UNIT_NAME, state) for state in (:eq_p, :ed_p, :ψd_pp, :ψq_pp, :δ, :ω)]
]
const INVERTER_STATES = [
    LINE_STATES
    [
        (UNIT_NAME, state) for state in
        (:θ_oc, :ir_cnv, :ii_cnv, :vr_filter, :vi_filter, :ir_filter, :ii_filter)
    ]
]

const MERGED_UNITS = (
    (
        "SauerPaiMachine",
        fixed_generator(machine_sauerpai()),
        fixed_generator(machine_sauerpai_with(UNIT_STEP_UP...)),
        MACHINE_STATES,
    ),
    (
        "LCLFilter",
        case_inverter(),
        case_inverter(; filter = filter_with(UNIT_STEP_UP...)),
        INVERTER_STATES,
    ),
)

@testset "Transformer at a $name against the merged unit" for (
    name,
    unit,
    merged,
    states,
) in
                                                              MERGED_UNITS
    sys = add_step_up_transformer!(build_unit_case(unit), 3; STEP_UP...)
    sim = build_bus_case(MassMatrixModel, sys)
    merged_sys = build_merged_case(sim, merged)

    @testset "eigenvalues" begin
        actual = get_eigenvalues(small_signal_analysis(sim))
        expected =
            get_eigenvalues(
                small_signal_analysis(build_bus_case(MassMatrixModel, merged_sys)),
            )
        by = z -> (round(real(z); digits = 3), imag(z))
        @test length(actual) == length(expected) + 2
        @test sort(actual; by) ≈
              sort([expected; METHOD_EIGENVALUE; METHOD_EIGENVALUE]; by) rtol = 1e-5
    end

    for (model, solver) in FAULT_SOLVERS
        a = run_bus_case(model, solver, sys, TERMINAL_FAULT)
        b = run_bus_case(model, solver, merged_sys, TERMINAL_FAULT; start = a)
        @test largest_difference(a, b, states) < 1e-6
        # The fault moves the terminal, so the comparison is not of two resting models.
        moves = [abs(voltage_at(a, 3, t) - initial_voltage(a, 3)) for t in 0.02:1e-4:0.06]
        @test maximum(moves) > 0.1
    end
end

@testset "Transformer at a unit with the default tolerances, $name" for (name, unit) in
                                                                        MERGED_UNITS
    sys = add_step_up_transformer!(build_unit_case(unit), 3; STEP_UP...)
    reference = run_bus_case(MassMatrixModel, Rodas5P(), sys, TERMINAL_FAULT)
    current_states = [("step-up", :Il_R), ("step-up", :Il_I)]
    peak =
        maximum(abs(state_at(reference, s, t)) for s in current_states, t in 0.0:1e-4:0.15)
    for (model, solver) in FAULT_SOLVERS
        sim = run_bus_case(model, solver, sys, TERMINAL_FAULT; solver_kwargs = (;))
        @test largest_difference(sim, reference, current_states) < 0.02 * peak
    end
end

@testset "Transformer with the machine at the reference bus of a system without a source" begin
    # The frame turns at the speed of the machine at bus 101, which changes with the fault.
    build(machine) = build_three_bus_case(fixed_generator(machine))
    fault = BusFault(0.02, 0.06, 102; r = 0.05)
    sys = build(machine_sauerpai())
    generator = get_component(ThermalStandard, sys, UNIT_NAME)
    PSY.set_reactive_power_setpoint!(generator, 0.1 * u"SU")
    add_step_up_transformer!(sys, 104; STEP_UP...)
    a = run_bus_case(MassMatrixModel, Rodas5P(), sys, fault)

    current =
        complex(initial_state(a, ("step-up", :Il_R)), initial_state(a, ("step-up", :Il_I)))
    power = initial_voltage(a, 102) * conj(current)
    base_ratio = PSY.get_base_power(generator) / PSY.get_base_power(sys)
    merged_sys = build(machine_sauerpai_with((values(STEP_UP) .* base_ratio)...))
    generator = get_component(ThermalStandard, merged_sys, UNIT_NAME)
    PSY.set_bustype!(PSY.get_bus(generator), ACBusTypes.PQ)
    PSY.set_active_power_setpoint!(generator, real(power) * u"SU")
    PSY.set_reactive_power_setpoint!(generator, imag(power) * u"SU")
    b = run_bus_case(MassMatrixModel, Rodas5P(), merged_sys, fault; start = a)

    names = [(UNIT_NAME, s) for s in (:eq_p, :ed_p, :ψd_pp, :ψq_pp, :δ, :ω)]
    ts = 0.0:1e-4:0.15
    @test maximum(abs(state_at(a, n, t) - state_at(b, n, t)) for n in names, t in ts) < 1e-6
    @test maximum(abs(voltage_at(a, 102, t) - voltage_at(b, 102, t)) for t in ts) < 1e-6
    speed(t) = state_at(a, ("generator-101-1", :ω), t)
    @test maximum(abs(speed(t) - 1.0) for t in ts) > 1e-3
end

largest_motion(sim) =
    maximum(u -> maximum(abs, u - sim.x0_init), read_results(sim).solution.u)

@testset "Balance of the currents at the operating point and in a fault, $label" for (
    label,
    options,
) in (
    ("magnetizing branch", (magnetizing_shunt = -0.05im,)),
    (
        "magnetizing branch at the other end",
        (magnetizing_shunt = -0.05im, is_reversed = true),
    ),
    (
        "magnetizing branch at both ends",
        (
            magnetizing_shunt = -0.05im,
            shunt_location = PSY.TwoWindingTransformerShuntLocation.SPLIT,
        ),
    ),
    ("tap", (tap = 1.05,)),
    ("tap at the other end", (tap = 1.05, is_reversed = true)),
    ("phase shift", (alpha = π / 6,)),
    ("all", (tap = 1.05, alpha = -π / 6, magnetizing_shunt = -0.05im)),
)
    for (name, unit) in (
        ("Sauer-Pai", fixed_generator(machine_sauerpai())),
        ("Marconato", case_generator(machine_marconato())),
        ("Anderson-Fouad", case_generator(machine_anderson())),
        ("inverter", case_inverter()),
    )
        sys = add_step_up_transformer!(build_unit_case(unit), 3; options...)
        for (model, solver) in FAULT_SOLVERS
            sim = run_bus_case(model, solver, sys, PSID.Perturbation[])
            @test largest_motion(sim) < 1e-7
            sim = run_bus_case(model, solver, sys, TERMINAL_FAULT)
            @test largest_motion(sim) > 0.1
            @test largest_imbalance(sim) < 1e-7
        end
    end
end

@testset "Two transformers in series" begin
    unit = fixed_generator(machine_sauerpai())
    one = add_step_up_transformer!(build_unit_case(unit), 3; STEP_UP...)
    half = (r = STEP_UP.r / 2, x = STEP_UP.x / 2)
    two = add_step_up_transformer!(build_unit_case(unit), 4; half...)
    add_step_up_transformer!(two, 3; name = "second", half...)
    for (model, solver) in FAULT_SOLVERS
        a = run_bus_case(model, solver, two, TERMINAL_FAULT)
        b = run_bus_case(model, solver, one, TERMINAL_FAULT; start = a)
        names = [MACHINE_STATES; ("step-up", :Il_R); ("step-up", :Il_I)]
        @test largest_difference(a, b, names) < 1e-6
        ts = 0.0:1e-4:0.15
        @test maximum(abs(voltage_at(a, 3, t) - voltage_at(b, 3, t)) for t in ts) < 1e-5
        middle(t) = (voltage_at(a, 2, t) + voltage_at(a, 3, t)) / 2
        @test maximum(abs(middle(t) - voltage_at(a, 4, t)) for t in ts) < 1e-8
    end
end

@testset "An imbalance of the currents decays, $model" for (model, solver) in FAULT_SOLVERS
    unit = fixed_generator(machine_sauerpai())
    sys = add_step_up_transformer!(build_unit_case(unit), 3; STEP_UP...)
    ix = PSID.make_global_state_map(build_bus_case(model, sys).inputs)["step-up"][:Il_R]
    sim = run_bus_case(model, solver, sys, PSID.PerturbState(0.02, ix, 1e-3))
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, UNIT_NAME)
    function imbalance(t)
        i = complex(
            state_at(sim, ("step-up", :Il_R), t),
            state_at(sim, ("step-up", :Il_I), t),
        )
        x = read_results(sim).solution(t)
        return abs(complex(PSID._evaluate_device(wrapper, sim.inputs, x).current...) - i)
    end
    for t in (0.021, 0.024, 0.03)
        @test imbalance(t) ≈ 1e-3 * exp(METHOD_EIGENVALUE * (t - 0.02)) atol = 1e-7
    end
end

build_machine_case(; kwargs...) = add_step_up_transformer!(
    build_unit_case(fixed_generator(machine_sauerpai())),
    3;
    STEP_UP...,
    kwargs...,
)

function add_static_line!(sys)
    add_component!(
        sys,
        Line(;
            name = "static-line",
            available = true,
            arc = Arc(; from = PSY.get_bus(sys, 2), to = PSY.get_bus(sys, 3)),
            r = 0.01,
            x = 0.2,
            b = (from = 0.0, to = 0.0),
            rating = 5.0,
            angle_limits = (min = -1.0, max = 1.0),
            input_basis = u"CU",
        ),
    )
    return
end

function test_failed_build(sys, event, texts; kwargs...)
    for model in (MassMatrixModel, ResidualModel)
        sim = build_bus_case(model, sys, event; kwargs...)
        @test sim.status == PSID.BUILD_FAILED
        log = fault_log(sim)
        @test all(text -> occursin(text, log), texts)
    end
    return
end

function test_failed_run(sys, events, texts; kwargs...)
    for (model, solver) in FAULT_SOLVERS
        sim = build_bus_case(model, sys, events; kwargs...)
        @test sim.status == PSID.BUILT
        status = execute!(sim, solver; console_level = Logging.Error + 1)
        @test status == PSID.SIMULATION_FAILED
        log = fault_log(sim)
        @test all(text -> occursin(text, log), texts)
    end
    return
end

@testset "Perturbations that a bus without capacitance does not accept" begin
    sys = build_machine_case()
    load = add_case_load!(sys, 3; name = "empty-load", active_power = 0.0)
    unit = only(get_components(DynamicGenerator, sys))
    for (event, name) in (
        (GeneratorTrip(0.02, unit), "GeneratorTrip"),
        (BranchTrip(0.02, TwoWindingTransformer, "step-up"), "BranchTrip"),
        (
            BranchImpedanceChange(0.02, TwoWindingTransformer, "step-up", 2.0),
            "BranchImpedanceChange",
        ),
        (BusFault(0.02, 0.06, 3; r = 0.05), "BusFault"),
        (LoadChange(0.02, load, :P_ref_impedance, 0.1), "LoadChange"),
        (NetworkSwitch(0.02, complex([1.0 -1 0; -1 2 -1; 0 -1 1])), "NetworkSwitch"),
    )
        test_failed_build(sys, event, ("$name cannot act at the bus 3", "no capacitance"))
    end
    # A new network without entries at the bus is possible.
    laplacian = complex([1.0 -1 1e-20; -1 1 0; 1e-20 0 0])
    @test build_bus_case(MassMatrixModel, sys, NetworkSwitch(0.02, laplacian)).status ==
          PSID.BUILT
end

# The step of Newton diverges here, and the trust region finds the solution. The operating point is
# unstable, so the event comes before a run can leave it.
@testset "A bus without capacitance loses most of its load, $power" for power in
                                                                        (0.03, 0.01, 0.003)
    voltages = map((
        (ResidualModel, IDA(), (;)),
        (MassMatrixModel, Rodas5P(), (;)),
        (MassMatrixModel, Rodas5P(), (; sparse_jacobian = true)),
    )) do (model, solver, options)
        sys = build_machine_case()
        load = add_case_load!(sys, 3)
        transform_load_to_constant_power(load)
        change = LoadChange(1e-5, load, :P_ref_power, power)
        sim = run_bus_case(model, solver, sys, change; solver_kwargs = (;), options...)
        solution = read_results(sim).solution
        ix = PSID.get_lookup(sim.inputs)[3]
        state = solution.u[findlast(==(1e-5), solution.t)]
        voltage = hypot(state[ix], state[ix + PSID.get_bus_count(sim.inputs)])
        return voltage / abs(initial_voltage(sim, 3))
    end
    # The current of the branch does not jump, so the voltage falls with the power.
    @test all(isapprox(power / 0.1; rtol = 1e-5), voltages)
end

# The voltage rises as the conductance falls, to 2031 per unit, which is a solution.
@testset "A voltage above the limit gives the bus and the limit" begin
    sys = build_machine_case()
    load = add_case_load!(sys, 3)
    change = LoadChange(0.02, load, :P_ref_impedance, 5e-5)
    texts = (
        "the limit of 1000.0 per unit",
        "The voltage of the bus 3 goes to 203",
        "Give the bus a capacitance",
    )
    foreach(
        sparse_jacobian -> test_failed_run(sys, change, texts; sparse_jacobian),
        (false, true),
    )
end

@testset "A bus without capacitance loses its last conductance" begin
    sys = build_machine_case()
    loads = [add_case_load!(sys, 3; name = "load-$n") for n in 1:2]
    sim = build_bus_case(MassMatrixModel, sys)
    @test isempty(PSID.get_differentiated_buses(sim.inputs))
    texts = ("bus 3", "last conductance")
    trips = [LoadTrip(0.02, loads[1]), LoadTrip(0.03, loads[2])]
    test_failed_run(sys, trips, texts)
    change = LoadChange(0.03, loads[2], :P_ref_impedance, 0.0)
    test_failed_run(sys, [trips[1], change], texts)
    for (model, solver) in FAULT_SOLVERS
        run_bus_case(model, solver, sys, trips[1:1])
    end

    # The static branch at the bus holds its voltage until it trips.
    sys = build_machine_case()
    add_static_line!(sys)
    test_failed_run(
        sys,
        BranchTrip(0.02, Line, "static-line"),
        texts;
        all_branches_dynamic = false,
        dynamic_branches = ["line", "step-up"],
    )

    # A new network replaces the static elements. The small entries only connect the buses.
    network(g) = NetworkSwitch(0.02, complex([1e-20 1e-20 0; 1e-20 1e-20 1e-20; 0 1e-20 g]))
    sys = build_machine_case()
    load = add_case_load!(sys, 3)
    trip = LoadTrip(0.03, load)
    test_failed_run(sys, [network(0.0), trip], texts)
    for (model, solver) in FAULT_SOLVERS
        run_bus_case(model, solver, sys, [network(0.1), trip])
    end

    # The trip leaves rounding errors in the new network, also after a change to 0.01 of the
    # impedance. A small conductance is not a rounding error.
    sys = build_machine_case()
    add_static_line!(sys)
    options = (all_branches_dynamic = false, dynamic_branches = ["line", "step-up"])
    y = 1 / complex(0.01, 0.2)
    same_network(g) = NetworkSwitch(0.02, [1e-20 1e-20 0; 1e-20 y -y; 0 -y y+g])
    change = BranchImpedanceChange(0.025, Line, "static-line", 0.01)
    trip = BranchTrip(0.03, Line, "static-line")
    test_failed_run(sys, [same_network(0.0), trip], texts; options...)
    test_failed_run(sys, [same_network(0.0), change, trip], texts; options...)
    for (model, solver) in FAULT_SOLVERS
        run_bus_case(model, solver, sys, [same_network(1e-3), trip]; options...)
    end
end

add_test_shunt!(sys) = add_component!(
    sys,
    FixedAdmittance(; name = "shunt", available = true, bus = PSY.get_bus(sys, 1), Y = 0.5),
)

@testset "NetworkSwitch with the Ybus of PowerNetworkMatrices" begin
    options = (all_branches_dynamic = false, dynamic_branches = ["line", "step-up"])
    network(sys) = PSID.PNM.Ybus(sys; include_constant_impedance_loads = false)
    # The Ybus is the complete network. The bus 3 has a static branch, and then a load or nothing.
    static_line_case = build_machine_case()
    add_static_line!(static_line_case)
    load_case = build_machine_case()
    add_case_load!(load_case, 3)
    cases = ((static_line_case, options), (load_case, (;)), (build_machine_case(), (;)))
    for (sys, case_options) in cases, (model, solver) in FAULT_SOLVERS
        switch = NetworkSwitch(0.02, network(sys))
        complete = copy(switch.ybus_rectangular)
        sim = build_bus_case(model, sys, switch; case_options...)
        @test execute!(sim, solver; TIGHT...) == PSID.SIMULATION_FINALIZED
        for bus in 1:3, t in (0.0201, 0.05, 0.15)
            @test abs(voltage_at(sim, bus, t) - voltage_at(sim, bus, 0.0)) < 1e-5
        end
        @test switch.ybus_rectangular == complete
    end

    # The new network does not have the dynamic branch as it is in the simulation.
    for (T, name, change!) in (
        (TwoWindingTransformer, "step-up", branch -> PSY.set_available!(branch, false)),
        (Line, "line", branch -> PSY.set_x!(branch, 2 * PSY.get_x(branch, u"SU") * u"SU")),
    )
        changed = deepcopy(static_line_case)
        change!(get_component(T, changed, name))
        switch = NetworkSwitch(0.02, network(changed))
        test_failed_build(static_line_case, switch, ("dynamic branch $name",); options...)
    end

    # The data of the user can change after the Ybus, and after the switch.
    sys = deepcopy(static_line_case)
    line = get_component(Line, sys, "line")
    x = PSY.get_x(line, u"SU")
    function with_other_line(f)
        PSY.set_x!(line, 2 * x * u"SU")
        result = f()
        PSY.set_x!(line, x * u"SU")
        return result
    end
    switches = (
        NetworkSwitch(0.02, with_other_line(() -> network(sys))),
        with_other_line(() -> NetworkSwitch(0.02, network(sys))),
    )
    for switch in switches
        test_failed_build(sys, switch, ("dynamic branch line",); options...)
    end

    # The buses of another system
    changed = deepcopy(static_line_case)
    bus = PSY.get_bus(changed, 3)
    PSY.set_bus_number!(changed, bus, 30)
    static_network = (all_branches_dynamic = false,)
    switch = NetworkSwitch(0.02, network(changed))
    test_failed_build(static_line_case, switch, ("other bus numbers",); static_network...)

    # By default, the Ybus has the constant impedance loads.
    warning = "include_constant_impedance_loads"
    for case_options in (static_network, (;)), change! in (identity, add_test_shunt!)
        for (ybus, has_loads) in ((PSID.PNM.Ybus, true), (network, false))
            changed = deepcopy(load_case)
            change!(changed)
            switch = NetworkSwitch(0.02, ybus(changed))
            sim = build_bus_case(MassMatrixModel, load_case, switch; case_options...)
            @test sim.status == PSID.BUILT
            @test occursin(warning, fault_log(sim)) == has_loads
        end
    end

    # One warning, also if the action of a StateEvent makes the switch at each call.
    ybus = PSID.PNM.Ybus(load_case)
    fault = BusFault(0.02, 0.03, 3; r = 0.01)
    event =
        StateEvent(ControlOutput("BUS 3", :Vm), t -> NetworkSwitch(t, ybus); below = 0.5)
    events = [fault, event]
    sim = run_bus_case(MassMatrixModel, Rodas5P(), load_case, events; static_network...)
    @test length(get_state_event_times(read_results(sim))) == 1
    @test count("they count twice", fault_log(sim)) == 1
    @test occursin("other switches can have this error", fault_log(sim))

    # The rounding errors of a subtraction in single precision are not a branch at the bus.
    sys = build_machine_case()
    ybus = network(sys)
    data = PSID.PNM.get_network_reduction_data(ybus)
    static = Matrix(ybus.data)
    for (name, T) in (("line", Line), ("step-up", TwoWindingTransformer))
        branch = get_component(T, sys, name)
        from, to = PSID.PNM.get_arc_tuple(branch)
        entries = PSID._branch_entries(branch, data)
        static[[from, to], [from, to]] .-=
            ComplexF32[entries[1] entries[2]; entries[3] entries[4]]
    end
    static[3, 3] += 2.9f-7im
    static[abs.(static) .== 0] .= 1.0f-20
    @test build_bus_case(MassMatrixModel, sys, NetworkSwitch(0.02, static)).status ==
          PSID.BUILT
    static[3, 3] += 1.0f-3
    @test build_bus_case(MassMatrixModel, sys, NetworkSwitch(0.02, static)).status ==
          PSID.BUILD_FAILED
end

@testset "The devices that stay at a bus do not give its voltage" begin
    # The filter current of this load is a state, so it does not contain the voltage.
    sys = build_machine_case()
    active_load = add_case_load!(sys, 3; name = "active", active_power = 0.3)
    set_dynamic_injector!(active_load, ActiveLoad(active_load))
    resistance = add_case_load!(sys, 3; name = "resistance")
    texts = ("bus 3", "ActiveConstantPowerLoad active", "no capacitance")
    test_failed_run(sys, LoadTrip(0.02, resistance), texts)
    # The trip of the other load leaves the resistance, which gives the voltage.
    trip = GeneratorTrip(0.02, PSY.get_dynamic_injector(active_load))
    for (model, solver) in FAULT_SOLVERS
        run_bus_case(model, solver, sys, trip)
    end

    # This converter is a current source that follows the angle of the voltage.
    sys = add_step_up_transformer!(
        build_unit_case(case_renewable(converter_regca(), filt_current())),
        3;
        STEP_UP...,
    )
    load = add_case_load!(sys, 3)
    test_failed_run(sys, LoadTrip(0.02, load), ("bus 3", UNIT_NAME, "no capacitance"))

    # A constant current has the angle of the voltage, but not its magnitude.
    sys = build_machine_case()
    load = add_case_load!(sys, 3; current_active_power = 0.2)
    change = LoadChange(0.02, load, :P_ref_impedance, 0.0)
    test_failed_run(sys, change, ("bus 3", "BUS 3", "no capacitance"))

    # A DynamicExponentialLoad too, if the transient exponent of each power is 1.
    cases = (
        (1.0, 1.0, (; active_power = 0.3), false),
        (1.5, 1.5, (; active_power = 0.3), true),
        (1.5, 1.0, (; active_power = 0.0, reactive_power = 0.3), false),
    )
    for (alpha, beta, power, gives_voltage) in cases
        sys = build_machine_case()
        load = add_case_load!(sys, 3; name = "slow", power...)
        slow = PSY.DynamicExponentialLoad(;
            name = "slow",
            a = 2.0,
            b = 1.0,
            alpha,
            beta,
            T_p = 0.1,
            T_q = 0.1,
            base_power = PSY.get_base_power(load),
        )
        set_dynamic_injector!(load, slow)
        trip = LoadTrip(0.02, add_case_load!(sys, 3; name = "resistance"))
        if gives_voltage
            run_bus_case(MassMatrixModel, last(FAULT_SOLVERS[1]), sys, trip)
        else
            texts = ("bus 3", "DynamicExponentialLoad slow", "no capacitance")
            test_failed_run(sys, trip, texts)
        end
    end

    # Without flux states, the stator current contains the voltage.
    sys = add_step_up_transformer!(
        build_unit_case(case_generator(machine_oneDoneQ())),
        3;
        STEP_UP...,
    )
    trip = GeneratorTrip(0.02, only(get_components(DynamicGenerator, sys)))
    test_failed_run(sys, trip, ("bus 3", "no capacitance"))
end

@testset "A state event at a bus without capacitance" begin
    fault = BusFault(0.02, 0.06, 2; r = 0.05)
    when_low(action) =
        StateEvent(ControlOutput("BUS 2", :Vm), action; below = 0.8, delay = 0.01)
    sys = build_machine_case()
    unit = only(get_components(DynamicGenerator, sys))
    texts = ("GeneratorTrip cannot act at the bus 3", "no capacitance")
    test_failed_build(sys, [fault, when_low(t -> GeneratorTrip(t, unit))], texts)
    # The build calls this action only at the start and the end, so the error comes in the run.
    late(t) = 0.0 < t < 0.15 ? [GeneratorTrip(t, unit)] : PSID.Perturbation[]
    test_failed_run(sys, [fault, when_low(late)], texts)

    load = add_case_load!(sys, 3)
    trip = when_low(t -> LoadTrip(t, load))
    test_failed_run(sys, [fault, trip], ("bus 3", "no capacitance"))
end

@testset "Buses that keep the balance of currents" begin
    is_algebraic(sim) = !PSID.get_DAE_vector(sim.inputs)[PSID.get_lookup(sim.inputs)[3]]
    # A small conductance next to a small impedance is not a rounding error.
    sys = add_step_up_transformer!(
        build_unit_case(fixed_generator(machine_sauerpai())),
        3;
        r = 1e-5,
        x = 1e-3,
    )
    add_component!(
        sys,
        FixedAdmittance(;
            name = "shunt",
            available = true,
            bus = PSY.get_bus(sys, 3),
            Y = 1e-3,
        ),
    )
    sim = build_bus_case(MassMatrixModel, sys)
    ix = PSID.get_lookup(sim.inputs)[3]
    @test PSID.get_ybus(sim.inputs)[ix, ix] ≈ 1e-3 atol = 2 * 1e3 * eps(Float32)
    @test isempty(PSID.get_differentiated_buses(sim.inputs))
    # A conductance in the magnetizing shunt, a load, a stator without flux states
    units = (
        (fixed_generator(machine_sauerpai()), (magnetizing_shunt = 0.01 + 0.0im,)),
        (case_generator(machine_oneDoneQ()), (;)),
    )
    for (unit, options) in units
        sys = add_step_up_transformer!(build_unit_case(unit), 3; options...)
        sim = build_bus_case(MassMatrixModel, sys)
        @test is_algebraic(sim)
        @test isempty(PSID.get_differentiated_buses(sim.inputs))
    end
    # The charging of a line at the bus gives a capacitance.
    sys = build_machine_case(; magnetizing_shunt = 0.01im)
    sim = build_bus_case(MassMatrixModel, sys)
    @test !is_algebraic(sim)
    @test isempty(PSID.get_differentiated_buses(sim.inputs))
end

@testset "The equation of the bus has each current once" begin
    sys = build_machine_case()
    add_step_up_transformer!(sys, 4; name = "second", magnetizing_shunt = -0.05im)
    for model in (MassMatrixModel, ResidualModel)
        inputs = build_bus_case(model, sys).inputs
        buses = PSID.get_differentiated_buses(inputs)
        lookup = PSID.get_lookup(inputs)
        @test sort([bus.bus_ix for bus in buses]) == sort([lookup[3], lookup[4]])
        middle = only(filter(bus -> bus.bus_ix == lookup[3], buses))
        @test sort(get_name.(middle.branches)) == ["second", "step-up"]
        @test isempty(middle.injectors)
        terminal = only(filter(bus -> bus.bus_ix == lookup[4], buses))
        @test get_name.(terminal.branches) == ["second"]
        @test get_name.(terminal.injectors) == [UNIT_NAME]
        @test iszero(PSID.get_ybus(inputs))
    end
end

# The current of these machines is a linear map of their states, so it gives the derivative.
@testset "Stator currents are linear in the states, $(nameof(typeof(machine)))" for machine in
                                                                                    (
    machine_sauerpai(),
    machine_marconato(),
    machine_anderson(),
)
    a, b = collect(1.0:6.0), [0.3, -1.0, 2.0, 0.7, -0.2, 0.9]
    currents(x) = collect(PSID._stator_currents(machine, x, nothing)[1:2])
    @test currents(2.0 .* a .- 3.0 .* b) ≈ 2.0 .* currents(a) .- 3.0 .* currents(b)
    # The voltage is not an input: `nothing` would give an error.
end

allocated_by_balances(balance, inputs, cache) = @allocated PSID._differentiate_balances!(
    balance,
    inputs,
    cache,
    1.0,
    Float64,
    Float64,
)

@testset "No allocation without buses of this kind" begin
    sim = build_bus_case(
        MassMatrixModel,
        build_unit_case(fixed_generator(machine_sauerpai())),
    )
    cache = PSID.SimCache(PSID.system_mass_matrix!, sim.inputs)
    balance = zeros(2 * PSID.get_bus_count(sim.inputs))
    allocated_by_balances(balance, sim.inputs, cache)
    @test iszero(allocated_by_balances(balance, sim.inputs, cache))
end
