# Systems and simulations for the tests of the models

const INPUT_CASES = Dict(
    "psid_test_omib" => Dict(101 => 1.05, 102 => 1.04),
    "psid_test_droop_inverter" => Dict(101 => 1.05, 102 => 1.04),
    "psid_test_gfoll_inverter" => Dict(101 => 1.05, 102 => 1.04),
    "psid_test_threebus_marconato" => Dict(101 => 1.02, 102 => 1.0142, 103 => 1.0059),
    "psid_test_threebus_machine_vsm" => Dict(101 => 1.02, 102 => 1.0142, 103 => 1.0059),
)

function build_input_case(name::String, voltages = INPUT_CASES[name])
    # The raw files of some cases have 50 Hz in their header.
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        name;
        force_build = true,
        frequency = 60.0,
    )
    for bus in get_components(ACBus, sys)
        PSY.set_voltage_setpoint!(bus, voltages[get_number(bus)])
    end
    return sys
end

# The single machine case with other controls
function build_controls_case(;
    machine = machine_oneDoneQ(),
    avr = avr_type1(),
    pss = pss_none(),
    tg = tg_none(),
)
    sys = build_input_case("psid_test_omib")
    generator = only(get_components(ThermalStandard, sys))
    unit = get_dynamic_injector(generator)
    remove_component!(sys, unit)
    new_unit = DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = PSY.get_frequency_ref(unit),
        synchronous_machine_dynamics = machine,
        shaft = shaft_damping(),
        excitation_system_dynamics = avr,
        turbine_governor_dynamics = tg,
        power_system_stabilizer_dynamics = pss,
    )
    add_component!(sys, new_unit, generator)
    return sys
end

pss_input(; input_code, A1 = 0.0, A2 = 0.0, A3 = 0.0, A4 = 0.0, A5 = 0.0) = PSY.IEEEST(;
    input_code = input_code,
    remote_bus_control = 0,
    A1 = A1,
    A2 = A2,
    A3 = A3,
    A4 = A4,
    A5 = A5,
    A6 = 0.0,
    T1 = 0.1,
    T2 = 0.02,
    T3 = 0.1,
    T4 = 0.02,
    T5 = 1.65,
    T6 = 1.65,
    Ks = 3.0,
    Ls_lim = (-0.1, 0.1),
    Vcu = 0.0,
    Vcl = 0.0,
)

# Input 1 is the speed and input 2 the electric power
const DUAL_INPUT_PSS = (
    input_code_1 = 1,
    remote_bus_control_1 = 0,
    input_code_2 = 3,
    remote_bus_control_2 = 0,
    M_rtf = 5,
    N_rtf = 1,
    Tw1 = 1.5,
    Tw2 = 1.5,
    T6 = 0.0,
    Tw3 = 1.5,
    Tw4 = 0.0,
    T7 = 1.5,
    Ks2 = 0.1875,
    Ks3 = 1.0,
    T8 = 0.5,
    T9 = 0.1,
    Ks1 = 2.0,
    T1 = 0.59451,
    T2 = 0.0447,
    T3 = 0.59451,
    T4 = 0.0447,
    Vst_lim = (-0.1, 0.1),
)
const PSS2B_DATA = (T10 = 1.0, T11 = 1.0, Vs1_lim = (-2.0, 2.0), Vs2_lim = (-2.0, 2.0))
const PSS2C_DATA =
    (T12 = 1.0, T13 = 1.0, PSS_Hysteresis_param = (0.1, 0.2), Xcomp = 1.0, Tcomp = 1.0)

input_simulation(
    sys,
    perturbations = PSID.Perturbation[];
    model = ResidualModel,
    tspan = (0.0, 2.0),
    kwargs...,
) = Simulation(model, sys, mktempdir(), tspan, perturbations; kwargs...)

# Components of a generator of the PSS/E benchmarks
function psse_controls(dyr; raw = "ThreeBusMulti.raw", name = "generator-102-1")
    path = joinpath(TEST_FILES_DIR, "benchmarks/psse", dyr)
    sys = load_case(joinpath(dirname(path), raw), path)
    unit = get_component(DynamicGenerator, sys, name)
    return (
        machine = PSY.get_synchronous_machine_dynamics(unit),
        shaft = PSY.get_shaft(unit),
        avr = PSY.get_excitation_system_dynamics(unit),
        tg = PSY.get_turbine_governor_dynamics(unit),
        pss = PSY.get_power_system_stabilizer_dynamics(unit),
    )
end

function build_dera_case(freq_flag; kwargs...)
    sys = load_case(joinpath(TEST_FILES_DIR, "benchmarks/psse/DERA/ThreeBusMulti.raw"))
    for g in collect(get_components(ThermalStandard, sys))
        PSY.get_bustype(PSY.get_bus(g)) == ACBusTypes.REF && remove_component!(sys, g)
    end
    add_source_to_ref(sys)
    for g in collect(get_components(ThermalStandard, sys))
        device = dera(g, freq_flag)
        for (name, value) in kwargs
            setproperty!(device, name, value)
        end
        add_component!(sys, device, g)
    end
    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    return sys
end

# Residual from a cache where the inner variables have the value `start`
function residual_from(sim, x, start)
    model = ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)
    fill!(model.cache.inner_vars, start)
    residual = similar(x)
    model(residual, zero(x), x, nothing, 0.0)
    return residual
end

# Rates, inner variables and current of one device at the states `x` of the simulation
function evaluate_device(sim, wrapper, x)
    model = ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)
    model(similar(x), zero(x), x, nothing, 0.0)
    range = PSID.get_ix_range(wrapper)
    bus = PSID.get_bus_ix(wrapper)
    ode = zeros(length(range))
    inner_vars = zeros(length(PSID.get_inner_vars_index(wrapper)))
    I_R, I_I = zeros(1), zeros(1)
    PSID.device!(
        x[range],
        ode,
        x[bus],
        x[bus + PSID.get_bus_count(sim.inputs)],
        I_R,
        I_I,
        PSID.get_global_vars(model.cache, eltype(x)),
        inner_vars,
        wrapper,
        nothing,
        0.0,
    )
    return (; ode, inner_vars, current = [I_R; I_I])
end

# Central differences of the model, with a new cache for each evaluation
function difference_jacobian(sim, x; h = 1e-6)
    columns = map(eachindex(x)) do ix
        step = [k == ix ? h : 0.0 for k in eachindex(x)]
        (residual_from(sim, x + step, 0.0) .- residual_from(sim, x - step, 0.0)) ./ 2h
    end
    return reduce(hcat, columns)
end
