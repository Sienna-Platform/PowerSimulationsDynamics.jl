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

case_inverter(;
    converter = converter_high_power(),
    filter = filt(),
    limiter = nothing,
) =
    generator -> DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        converter = converter,
        outer_control()...,
        inner_control = inner_control(),
        dc_source = dc_source_lv(),
        reference_frame_rotation = pll(),
        filter = filter,
        current_limitation = limiter,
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
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "ThreeBusMultiLoad.raw"))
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

const UNIT_LINE = (r = 0.01, x = 0.1)
const UNIT_SHUNT = (b = 0.05,)
const UNIT_NAME = "generator-102-1"
# Not the base of the system, so the tests also check the conversion
const UNIT_BASE_POWER = 200.0

"""
The radial case with the model `unit` in a generator at bus 2, next to the load. The power is in
per unit on the system base.
"""
function build_unit_case(unit; active_power = 0.5, reactive_power = 0.1)
    sys = build_radial_case(; line = UNIT_LINE, load = UNIT_SHUNT)
    generator = ThermalStandard(;
        name = UNIT_NAME,
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = PSY.get_bus(sys, 2),
        active_power_setpoint = active_power * 100.0 / UNIT_BASE_POWER,
        reactive_power_setpoint = reactive_power * 100.0 / UNIT_BASE_POWER,
        rating = 2.0,
        active_power_limits = (min = 0.0, max = 2.0),
        reactive_power_limits = (min = -2.0, max = 2.0),
        ramp_limits = nothing,
        operation_cost = PSY.ThermalGenerationCost(nothing),
        base_power = UNIT_BASE_POWER,
        input_basis = u"CU",
    )
    add_component!(sys, generator)
    add_component!(sys, unit(generator), generator)
    return sys
end

"""
Move the unit to a new bus `number` without load or line charging, behind a transformer to its
old bus. The arc goes from the new bus to the old one, or the other way if `is_reversed`.
"""
function add_step_up_transformer!(
    sys,
    number;
    name = "step-up",
    r = 0.003,
    x = 0.1,
    tap = 1.0,
    alpha = 0.0,
    magnetizing_shunt = 0.0 + 0.0im,
    shunt_location = PSY.TwoWindingTransformerShuntLocation.PRIMARY,
    is_reversed = false,
)
    generator = get_component(ThermalStandard, sys, UNIT_NAME)
    high_side = PSY.get_bus(generator)
    base_voltage = PSY.get_base_voltage(high_side)
    terminal = ACBus(;
        number = number,
        name = "BUS $number",
        available = true,
        bustype = ACBusTypes.PQ,
        voltage_limits = (min = 0.8, max = 1.2),
        base_voltage = base_voltage,
        voltage_setpoint = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, terminal)
    PSY.set_bustype!(high_side, ACBusTypes.PQ)
    PSY.set_bus!(generator, terminal)
    arc = is_reversed ? (high_side, terminal) : (terminal, high_side)
    circuit = PSY.TransformerCircuit(;
        available = true,
        arc = Arc(; from = arc[1], to = arc[2]),
        rating = 5.0,
        tap = tap,
        alpha = alpha,
        r = r,
        x = x,
        base_power = 100.0,
        base_voltage_primary = base_voltage,
        base_voltage_secondary = base_voltage,
        input_basis = u"CU",
    )
    transformer = TwoWindingTransformer(;
        name = name,
        circuit = circuit,
        magnetizing_shunt = magnetizing_shunt,
        shunt_location = shunt_location,
        input_basis = u"CU",
    )
    add_component!(sys, transformer)
    return sys
end

# Machine and filter with an impedance inside, in per unit on the base of the unit
machine_sauerpai_with(r, x) = SauerPaiMachine(
    0.002 + r,
    1.79 + x,
    1.71 + x,
    0.169 + x,
    0.228 + x,
    0.135 + x,
    0.2 + x,
    0.13 + x,
    4.3,
    0.85,
    0.032,
    0.05,
)
filter_with(r, x) =
    LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.074, lg = 0.2 + x, rg = 0.01 + r)

fixed_generator(machine) =
    generator -> DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = 60.0,
        synchronous_machine_dynamics = machine,
        shaft = shaft_damping(),
        excitation_system_dynamics = avr_fixed(),
        turbine_governor_dynamics = tg_none(),
        power_system_stabilizer_dynamics = pss_none(),
    )

"""
Constant impedance load at a bus, in per unit.
"""
function add_case_load!(
    sys,
    bus_number;
    name = "bus-load",
    active_power = 0.1,
    reactive_power = 0.0,
    current_active_power = 0.0,
)
    load = StandardLoad(;
        name = name,
        available = true,
        bus = PSY.get_bus(sys, bus_number),
        base_power = 100.0,
        impedance_active_power = active_power,
        impedance_reactive_power = reactive_power,
        current_active_power = current_active_power,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    return load
end

"""
Give the lines an admittance of 2 - 8im per unit. Single precision holds it and its sums exactly,
so the power flow and the dynamic branches have the same network.
"""
function set_exact_lines!(sys)
    r, x = reim(1 / complex(2.0, -8.0))
    for line in get_components(Line, sys)
        PSY.set_r!(line, r * u"SU")
        PSY.set_x!(line, x * u"SU")
        PSY.set_b!(line, (from = 0.03125 * u"SU", to = 0.03125 * u"SU"))
    end
    return sys
end
