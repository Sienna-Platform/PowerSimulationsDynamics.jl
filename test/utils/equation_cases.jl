# Systems and runs for the tests of the equations

equation_generator(
    machine;
    shaft = shaft_damping(),
    avr = AVRSimple(1.0),
    tg = tg_none(),
    pss = pss_none(),
) =
    generator -> DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = 60.0,
        synchronous_machine_dynamics = machine,
        shaft = shaft,
        excitation_system_dynamics = avr,
        turbine_governor_dynamics = tg,
        power_system_stabilizer_dynamics = pss,
    )

equation_inverter(generator; kwargs...) = DynamicInverter(;
    name = get_name(generator),
    frequency_ref = 60.0,
    converter = converter_high_power(),
    outer_control()...,
    inner_control = inner_control(),
    dc_source = dc_source_lv(),
    reference_frame_rotation = pll(),
    filter = filt(),
    kwargs...,
)

# Three buses in a ring of lines with charging: `reference` at 101, a machine without a governor,
# `unit` at 102 and a resistive load at 103. No source holds the frequency.
function build_equation_case(
    unit = equation_generator(machine_marconato());
    reference = equation_generator(machine_marconato()),
    base_frequency = 60.0,
)
    raw = joinpath(TEST_FILES_DIR, "data_tests", "ThreeBusMultiLoad.raw")
    sys, _ = load_case(raw; base_frequency)
    units = Dict(101 => reference, 102 => unit)
    for generator in collect(get_components(Generator, sys))
        add_component!(sys, units[get_number(get_bus(generator))](generator), generator)
    end
    load = only(get_components(StandardLoad, sys))
    transform_load_to_constant_impedance(load)
    PSY.set_impedance_reactive_power!(load, 0.0 * u"CU")
    return sys
end

# Largest difference between the first run and the others in quantities that do not depend on the frame
function frame_difference(runs, series)
    values = map(run -> series(run)[2], runs)
    return maximum(value -> maximum(abs, value - values[1]), values[2:end])
end

# One more unit at `bus`, with the dynamic model `unit(generator)`
function add_generator!(sys, name, unit; bus = 102, base_power = 100.0)
    generator = ThermalStandard(;
        name = name,
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = PSY.get_bus(sys, bus),
        active_power_setpoint = 0.2,
        reactive_power_setpoint = 0.0,
        rating = 1.0,
        active_power_limits = (min = 0.0, max = 1.0),
        reactive_power_limits = (min = -1.0, max = 1.0),
        ramp_limits = nothing,
        operation_cost = ThermalGenerationCost(nothing),
        base_power,
        input_basis = u"CU",
    )
    add_component!(sys, generator)
    add_component!(sys, unit(generator), generator)
    return
end

add_dera!(sys, name; freq_flag) =
    add_generator!(sys, name, generator -> dera(generator, freq_flag))

equation_renewable(outer_control) =
    generator -> DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        converter = converter_regca(),
        outer_control...,
        inner_control = inner_ctrl_typeB(),
        dc_source = dc_source_lv(),
        reference_frame_rotation = PSY.FixedFrequency(),
        filter = filt_current(),
    )

function run_load_step(sys, frequency_reference; load_step = 1.5)
    load = only(get_components(StandardLoad, sys))
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 3.0),
        LoadChange(0.1, load, :P_ref_impedance, load_step);
        frequency_reference = frequency_reference,
    )
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

function outer_control_droop_TypeAB(droop = 20.0)
    outer = outer_control_TypeAB_FreqFlag()
    PSY.set_D_dn!(outer.active_power_control, droop)
    PSY.set_D_up!(outer.active_power_control, droop)
    PSY.set_fdbd_pnts!(outer.active_power_control, (0.0, 0.0))
    return outer
end

# Output of the filter from the saved states and the voltage of bus 102
function filter_output(solution, inputs, name, T, t; side = :left)
    x = solution(t; continuity = side)
    ix = PSID.get_lookup(inputs)[102]
    V = complex(x[ix], x[ix + PSID.get_bus_count(inputs)])
    ψ = x[PSID.make_global_state_map(inputs)[name][:θ_freq]]
    return 1.0 + angle(V * cis(-ψ)) / (T * 2π * 60.0)
end
