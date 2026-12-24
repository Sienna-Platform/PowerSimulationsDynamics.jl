"""
Test small systems against results that do not come from the simulation: phasor equations,
the power flow, or the same system built in another way.
"""

# Three buses in a ring of lines, a machine at 101 and 102, and a constant impedance load at 103.
function build_equation_case(machine = machine_marconato())
    sys = System(joinpath(TEST_FILES_DIR, "data_tests/ThreeBusMultiLoad.raw"))
    for generator in collect(get_components(ThermalStandard, sys))
        dynamic_generator = DynamicGenerator(;
            name = get_name(generator),
            ω_ref = 1.0,
            machine = machine,
            shaft = shaft_damping(),
            avr = AVRSimple(1.0),
            prime_mover = tg_none(),
            pss = pss_none(),
        )
        add_component!(sys, dynamic_generator, generator)
    end
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    return sys
end

function run_equation_case(sys, perturbations...)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, perturbations),
    )
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

@testset "Field voltage of $(nameof(typeof(machine)))" for machine in (
    machine_anderson(),
    machine_simple_anderson(),
)
    results = read_results(run_equation_case(build_equation_case(machine)))
    for (name, bus) in (("generator-101-1", 101), ("generator-102-1", 102))
        V = get_voltage_magnitude_series(results, bus)[2][1]
        P = get_activepower_series(results, name)[2][1]
        Q = get_reactivepower_series(results, name)[2][1]
        # The q axis has the direction of V + j Xq I, and Vf = v_q + Xd i_d (R = 0)
        I = complex(P, -Q) / V
        q_axis = cis(angle(V + im * PSY.get_Xq(machine) * I))
        expected = real(V * conj(q_axis)) - PSY.get_Xd(machine) * imag(I * conj(q_axis))
        Vf = get_field_voltage_series(results, name)[2]
        @test maximum(abs, Vf .- expected) < 1e-6
    end
end

# The machine at the reference bus becomes an infinite source, which can cover a lost current
function replace_reference_machine!(sys)
    generator = get_component(ThermalStandard, sys, "generator-101-1")
    remove_component!(sys, get_dynamic_injector(generator))
    remove_component!(sys, generator)
    add_source_to_ref(sys, 0.1)
    return
end

# Without a perturbation the voltages stay at the solution of a separate power flow
function test_power_flow_voltages(sim, sys)
    results = read_results(sim)
    power_flow_sys = deepcopy(sys)
    foreach(
        transform_load_to_constant_power,
        get_components(StandardLoad, power_flow_sys),
    )
    @test solve_and_store_power_flow!(ACPowerFlow(), power_flow_sys)
    for bus in get_components(ACBus, power_flow_sys)
        V = get_voltage_magnitude_series(results, get_number(bus))[2]
        θ = get_voltage_angle_series(results, get_number(bus))[2]
        @test maximum(abs, V .- get_magnitude(bus)) < 1e-6
        @test maximum(abs, θ .- get_angle(bus)) < 1e-6
    end
    return
end

function add_dera!(sys, name; freq_flag)
    generator = ThermalStandard(nothing)
    set_name!(generator, name)
    set_available!(generator, true)
    set_status!(generator, true)
    set_bus!(generator, get_component(ACBus, sys, "BUS 2"))
    add_component!(sys, generator)
    set_base_power!(generator, 100.0)
    set_rating!(generator, 1.0)
    set_active_power_limits!(generator, (min = 0.0, max = 1.0))
    set_reactive_power_limits!(generator, (min = -1.0, max = 1.0))
    set_active_power!(generator, 0.2)
    add_component!(sys, dera(generator, freq_flag), generator)
    return
end

function add_svc!(sys, name)
    source = Source(;
        name = name,
        available = true,
        active_power = 0.0,
        reactive_power = 0.2,
        bus = get_component(ACBus, sys, "BUS 3"),
        R_th = 0.0,
        X_th = 0.0,
        active_power_limits = (min = -10.0, max = 10.0),
        reactive_power_limits = (min = -10.0, max = 10.0),
    )
    add_component!(sys, source)
    svc = CSVGN1(;
        name = name,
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
    )
    set_dynamic_injector!(source, svc)
    return
end

# Current of a device in system base, on top of the current `I` of the other devices at the bus
function add_device_current(wrapper, states, I)
    I_r, I_i = [real(I)], [imag(I)]
    PSID.device!(
        states,
        similar(states),
        1.0,
        0.0,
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

@testset "Two $unit at one bus" for (unit, add_unit!) in (
    ("DERA without frequency control", (sys, name) -> add_dera!(sys, name; freq_flag = 0)),
    ("DERA with frequency control", (sys, name) -> add_dera!(sys, name; freq_flag = 1)),
    ("CSVGN1", add_svc!),
)
    sys = build_equation_case()
    replace_reference_machine!(sys)
    add_unit!(sys, "a-unit")
    add_unit!(sys, "z-unit")
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)

    # The current of the device adds to the current that is already at the bus
    wrapper = PSID.get_dynamic_wrapper(PSID.get_simulation_inputs(sim), "a-unit")
    states = 1.1 * sim.x0_init[PSID.get_ix_range(wrapper)]
    I = add_device_current(wrapper, states, 0.0im)
    @test abs(I) > 0.01
    @test add_device_current(wrapper, states, 0.7 - 0.2im) ≈ I + 0.7 - 0.2im
end

@testset "Phase shifting transformer" begin
    sys = build_equation_case()
    replace_reference_machine!(sys)
    line = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    remove_component!(sys, line)
    transformer = PhaseShiftingTransformer(;
        name = "transformer",
        available = true,
        active_power_flow = 0.0,
        reactive_power_flow = 0.0,
        arc = get_arc(line),
        r = 0.01,
        x = 0.12,
        primary_shunt = 0.0,
        tap = 0.95,
        α = 0.2,
        rating = 2.0,
        base_power = 100.0,
    )
    add_component!(sys, transformer)
    # A switch to the same network changes nothing
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
    test_power_flow_voltages(run_equation_case(sys, NetworkSwitch(0.5, ybus)), sys)
end
