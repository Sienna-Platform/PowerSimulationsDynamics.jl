# Small systems for the tests of dynamic branches and units

case_generator(machine) =
    generator -> DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = 60.0,
        synchronous_machine_dynamics = machine,
        shaft = shaft_damping(),
        excitation_system_dynamics = AVRSimple(1.0),
        turbine_governor_dynamics = tg_none(),
        power_system_stabilizer_dynamics = pss_none(),
    )

# Generic renewable plant, with the voltage converter behind an LCL filter or the current one
case_renewable(converter, filter) =
    generator -> DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        converter = converter,
        outer_control_TypeAB()...,
        inner_control = inner_ctrl_typeB(),
        dc_source = dc_source_lv(),
        reference_frame_rotation = no_pll(),
        filter = filter,
    )

converter_regca_voltage() = PSY.RenewableEnergyVoltageConverterTypeA(
    0.02,
    10.0,
    0.9,
    0.4,
    1.22,
    1.2,
    (min = 0.5, max = 0.9),
    -1.3,
    0.2,
    0.0,
    (min = -100.0, max = 100.0),
    0.0,
    0,
)

"""
Three buses in a ring of lines with charging: a Marconato machine at 101, `unit` at 102 and a
resistive load at 103.
"""
function build_three_bus_case(unit = case_generator(machine_marconato()))
    sys = load_case(joinpath(TEST_FILES_DIR, "data_tests", "ThreeBusMultiLoad.raw"))
    units = Dict(101 => case_generator(machine_marconato()), 102 => unit)
    for generator in collect(get_components(Generator, sys))
        dynamic_unit = units[get_number(get_bus(generator))](generator)
        add_component!(sys, dynamic_unit, generator)
    end
    load = only(get_components(StandardLoad, sys))
    transform_load_to_constant_impedance(load)
    PSY.set_impedance_reactive_power!(load, 0.0 * u"CU")
    return sys
end

add_pi_line!(sys, name, arc, r, x, b) = add_component!(
    sys,
    Line(;
        name,
        available = true,
        arc,
        r,
        x,
        b = (from = b[1], to = b[2]),
        rating = 50.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    ),
)

"""
Replace `line` by "first half" and "second half", each with the data `(r, x, (b_from, b_to))`, and
the new bus 3 between them.
"""
function split_line!(sys, line, first_half, second_half)
    arc = PSY.get_arc(line)
    bus = ACBus(;
        number = 3,
        name = "BUS middle",
        available = true,
        bustype = ACBusTypes.PQ,
        voltage_limits = (min = 0.8, max = 1.2),
        base_voltage = PSY.get_base_voltage(PSY.get_to(arc)),
        voltage_setpoint = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, bus)
    PSY.remove_component!(sys, line)
    ends = ((PSY.get_from(arc), bus), (bus, PSY.get_to(arc)))
    for (name, (from, to), data) in
        zip(("first half", "second half"), ends, (first_half, second_half))
        add_pi_line!(sys, name, Arc(; from, to), data...)
    end
    return bus
end

"""
A source at bus 1, a line with the shunt `b` of `load` at both ends, and a load of 1 per unit at
bus 2, which is a resistance. `R_th` is small, so the source is ideal.
"""
function build_radial_case(; line, load, R_th = 1e-7)
    sys = System(100.0; frequency = 60.0)
    buses = map(((1, ACBusTypes.REF), (2, ACBusTypes.PQ))) do (number, bustype)
        bus = ACBus(;
            number = number,
            name = "BUS $number",
            available = true,
            bustype = bustype,
            voltage_limits = (min = 0.8, max = 1.2),
            base_voltage = 230.0,
            voltage_setpoint = 1.0,
            input_basis = u"CU",
        )
        add_component!(sys, bus)
        return bus
    end
    add_component!(
        sys,
        Line(;
            name = "line",
            available = true,
            arc = Arc(; from = buses[1], to = buses[2]),
            r = line.r,
            x = line.x,
            b = (from = load.b, to = load.b),
            rating = 5.0,
            angle_limits = (min = -1.0, max = 1.0),
            input_basis = u"CU",
        ),
    )
    source = Source(;
        name = "source",
        available = true,
        active_power_setpoint = 1.0,
        reactive_power_setpoint = 0.0,
        bus = buses[1],
        R_th = R_th,
        X_th = 0.0,
        active_power_limits = (min = -10.0, max = 10.0),
        reactive_power_limits = (min = -10.0, max = 10.0),
        input_basis = u"CU",
    )
    add_component!(sys, source)
    add_component!(
        sys,
        PeriodicVariableSource(; name = "source", R_th = R_th, X_th = 0.0),
        source,
    )
    add_component!(
        sys,
        StandardLoad(;
            name = "load",
            available = true,
            bus = buses[2],
            base_power = 100.0,
            impedance_active_power = 1.0,
            input_basis = u"CU",
        ),
    )
    return sys
end
