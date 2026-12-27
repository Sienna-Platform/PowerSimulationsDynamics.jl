# Kundur's system of 11 buses, cut into islands. The two areas join at bus 8.

const FIRST_AREA = [1, 2, 5, 6, 7]
const SECOND_AREA = [3, 4, 8, 9, 10, 11]
const SPLIT_TIME = 0.5

unit_at(sys, number) =
    only(get_components(g -> get_number(get_bus(g)) == number, ThermalStandard, sys))
get_ends(branch) = get_number.((get_from(get_arc(branch)), get_to(get_arc(branch))))
branches_between(sys, a, b) = collect(
    get_components(l -> get_ends(l) in ((a, b), (b, a)), ACBranch, sys),
)

# Trips of all the branches between each pair of buses, and the connection of them again
open_ties(sys, time, pairs...) = [
    BranchTrip(time, typeof(l), get_name(l)) for (a, b) in pairs for
    l in branches_between(sys, a, b)
]
close_ties(sys, time, pairs...) = [
    BranchImpedanceChange(time, typeof(l), get_name(l), 1.0) for (a, b) in pairs for
    l in branches_between(sys, a, b)
]

# `units` has the dynamic model, as a function of the unit, for the buses with another model.
function build_two_areas(; units = Dict(), loads = transform_load_to_constant_impedance)
    sys, _ = load_case(
        joinpath(TEST_FILES_DIR, "data_tests", "11BUS_KUNDUR.raw"),
        joinpath(TEST_FILES_DIR, "data_tests", "11BUS_KUNDUR_B.dyr"),
    )
    foreach(loads, get_components(StandardLoad, sys))
    for (number, model) in units
        generator = unit_at(sys, number)
        remove_component!(sys, get_dynamic_injector(generator))
        add_component!(sys, model(generator), generator)
    end
    return sys
end

function add_island_load!(sys, name, number, P, Q = 0.0; kind = :impedance)
    terms = (
        Symbol(kind, :_active_power) => P,
        Symbol(kind, :_reactive_power) => Q,
        Symbol(:max_, kind, :_active_power) => abs(P),
        Symbol(:max_, kind, :_reactive_power) => abs(Q),
    )
    bus = PSY.get_bus(sys, number)
    load = StandardLoad(;
        name,
        available = true,
        bus,
        base_power = 100.0,
        terms...,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    return load
end

function add_exponential_load!(sys, name, number, P, exponents)
    load = ExponentialLoad(;
        name,
        available = true,
        bus = PSY.get_bus(sys, number),
        active_power = P,
        reactive_power = P / 4,
        alpha = first(exponents),
        beta = last(exponents),
        base_power = 100.0,
        max_active_power = 1.0,
        max_reactive_power = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    return load
end

function add_modeled_load!(sys, name, number, P, model)
    load = PowerLoad(;
        name,
        available = true,
        bus = PSY.get_bus(sys, number),
        active_power = P,
        reactive_power = 0.0,
        base_power = 100.0,
        max_active_power = 1.0,
        max_reactive_power = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    set_dynamic_injector!(load, model(load))
    return load
end

const SMALL_MOTOR = (;
    R_s = 0.013,
    R_r = 0.009,
    X_ls = 0.067,
    X_lr = 0.17,
    X_m = 3.8,
    H = 0.5,
    A = 1.0,
    B = 0.0,
    torque_ref = 1.0,
    B_shunt = 0.0,
    base_power = 10.0,
)
small_motor(load) = PSY.SingleCageInductionMachine(; name = get_name(load), SMALL_MOTOR...)
small_motor_3rd(load) =
    PSY.SimplifiedSingleCageInductionMachine(; name = get_name(load), SMALL_MOTOR...)

recovery_load(load) = PSY.DynamicExponentialLoad(;
    name = get_name(load),
    a = 0.5,
    b = 1.0,
    alpha = 1.5,
    beta = 2.5,
    T_p = 0.2,
    T_q = 0.1,
    base_power = 50.0,
)

# The buses `numbers` in a row behind bus 9. The trip of the first line leaves them without a source.
function build_radial_buses(numbers = (12, 13); charging = 0.0)
    sys = build_two_areas()
    for (from, to) in zip((9, numbers...), numbers)
        bus = ACBus(;
            number = to,
            name = "BUS $to",
            available = true,
            bustype = ACBusTypes.PQ,
            voltage_setpoint = 1.0,
            voltage_limits = (min = 0.9, max = 1.1),
            base_voltage = 230.0,
            input_basis = u"CU",
        )
        add_component!(sys, bus)
        arc = PSY.Arc(; from = PSY.get_bus(sys, from), to = bus)
        add_component!(sys, arc)
        line = Line(;
            name = "radial-$to",
            available = true,
            arc,
            r = 0.001,
            x = 0.01,
            b = (from = charging, to = charging),
            rating = 10.0,
            angle_limits = (min = -1.0, max = 1.0),
            input_basis = u"CU",
        )
        add_component!(sys, line)
    end
    return sys
end

droop_inverter(generator) = equation_inverter(
    generator;
    outer_control_droop()...,
    reference_frame_rotation = no_pll(),
)
following_inverter(generator) = equation_inverter(
    generator;
    converter = converter_high_power(),
    outer_control_gfoll()...,
    inner_control = current_mode_inner(),
    dc_source = dc_source_hv(),
    reference_frame_rotation = reduced_pll(),
    filter = filt_gfoll(),
)

function run_islands(
    sys,
    events;
    model = MassMatrixModel,
    solver = Rodas5P(),
    tol = 1e-7,
    status = PSID.SIMULATION_FINALIZED,
    kwargs...,
)
    sim = event_simulation(
        model,
        sys,
        events;
        tspan = (0.0, 1.5),
        frequency_reference = ConstantFrequency(),
        kwargs...,
    )
    @test sim.status == PSID.BUILT
    options = (; abstol = tol, reltol = tol, maxiters = 100_000)
    @test execute!(sim, solver; options..., console_level = Logging.Error + 1) == status
    return sim
end

# The buses `keep` of `sys` as a System of their own. A constant power load takes the place of each cut
# branch at the start, and it trips at `time`.
function build_area_alone(sys, keep, time; reference = nothing)
    sim = event_simulation(
        MassMatrixModel,
        sys,
        PSID.Perturbation[];
        frequency_reference = ConstantFrequency(),
    )
    x, inputs = PSID.get_initial_conditions(sim), PSID.get_simulation_inputs(sim)
    lookup, n = PSID.get_lookup(inputs), PSID.get_bus_count(inputs)
    V(number) = complex(x[lookup[number]], x[lookup[number] + n])
    flows = Dict{Int, ComplexF64}()
    for branch in get_components(PSY.get_available, ACBranch, sys)
        a, b = get_ends(branch)
        (a in keep) == (b in keep) && continue
        Y11, Y12, Y21, Y22 =
            PSID._branch_entries(branch, PSID.get_network_reduction_data(inputs))
        inside, y_own, y_mutual = a in keep ? (a, Y11, Y12) : (b, Y22, Y21)
        outside = a in keep ? b : a
        flow = V(inside) * conj(y_own * V(inside) + y_mutual * V(outside))
        flows[inside] = get(flows, inside, 0.0im) + flow
    end
    alone = deepcopy(sys)
    remove!(T, is_out) =
        foreach(c -> remove_component!(alone, c), collect(get_components(is_out, T, alone)))
    remove!(ACBranch, l -> !all(in(keep), get_ends(l)))
    remove!(
        PSY.Arc,
        arc -> !all(in(keep), get_number.((get_from(arc), get_to(arc)))),
    )
    is_outside(device) = !(get_number(get_bus(device)) in keep)
    for unit in collect(get_components(is_outside, StaticInjection, alone))
        isnothing(get_dynamic_injector(unit)) ||
            remove_component!(alone, get_dynamic_injector(unit))
        remove_component!(alone, unit)
    end
    remove!(ACBus, bus -> !(get_number(bus) in keep))
    isnothing(reference) ||
        set_bustype!(PSY.get_bus(alone, reference), ACBusTypes.REF)
    trips = [
        LoadTrip(
            time,
            add_island_load!(alone, "tie-$b", b, real(S), imag(S); kind = :constant),
        ) for (b, S) in flows
    ]
    return alone, trips
end

# Largest differences of the voltages, speeds and powers after the split
function area_difference(sim, alone, buses, units)
    times = collect(range(SPLIT_TIME + 0.01, 1.5; length = 100))
    results = read_results.((sim, alone))
    function difference(series, names)
        return maximum(names) do name
            a, b = [last(series(res, name; dt = times)) for res in results]
            return maximum(abs, a - b)
        end
    end
    return (
        V = difference(get_voltage_magnitude_series, buses),
        ω = difference(get_frequency_series, units),
        P = difference(get_activepower_series, units),
    )
end
