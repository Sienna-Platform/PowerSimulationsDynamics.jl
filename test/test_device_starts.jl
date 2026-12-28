"""
Start each model with data that has no zeros, and compare the start with the equations of the model.
The data of the usual cases have zeros, such as the resistance of a machine, which hide an error.
"""

using Random
include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))

const MACHINE_DATA = Dict{Symbol, Any}(
    :R => 0.01,
    :Xd => 1.8,
    :Xq => 1.7,
    :Xd_p => 0.3,
    :Xq_p => 0.55,
    :Xd_pp => 0.25,
    :Xq_pp => 0.27,
    :Xl => 0.15,
    :X_pp => 0.25,
    :eq_p => 1.2,
    :Td0_p => 8.0,
    :Tq0_p => 0.4,
    :Td0_pp => 0.03,
    :Tq0_pp => 0.05,
    :T_AA => 0.02,
    :Se => (0.1, 0.4),
    :Kis => 0.1,
    :Kw => 0.1,
)

const COMPONENT_DATA = Dict{Symbol, Any}(
    :AT => 3.0,
    :E_sat => (3.0, 4.0),
    :Se => (0.1, 0.3),
    :saturation_coeffs => PSY.get_avr_saturation((3.0, 4.0), (0.1, 0.3)),
    :K_c1 => 0.2,
    :gate_openings => (0.0, 0.5, 1.0),
    :power_gate_openings => (0.0, 0.6, 1.2),
)

# Flags, limits that nothing reaches, and a source that is strong enough for its rectifier
const OWN_DATA = Dict(
    PSY.ESAC7C => (
        SW1_Flag = 1,
        SW2_Flag = 1,
        VFE_max = 1e3,
        VE_min = 0.0,
        Kp = 8.0,
        Kc1 = 0.2,
        VB_max = 1e3,
    ),
    PSY.ESST4C => (SW1_Flag = 1, Kp = 8.0, VB_max = 1e3, VG_max = 1e3),
)

# Numbers between 0.5 and 1.5, limits that nothing reaches, and the other fields of `T(nothing)`
get_value(::Float64, generator) = 0.5 + rand(generator)
get_value(::NamedTuple{(:min, :max)}, generator) = (min = -1e3, max = 1e3)
get_value(::Tuple{Float64, Float64}, generator) = (-1e3, 1e3)
get_value(value, generator) = value

get_keywords(T) = Base.kwarg_decl(first(methods(T, ())))

function build_component(T, generator)
    empty = T(nothing)
    names = filter(in(fieldnames(typeof(empty))), get_keywords(T))
    return T(;
        (
            k => get(() -> get_value(getfield(empty, k), generator), COMPONENT_DATA, k) for
            k in names
        )...,
        get(OWN_DATA, T, (;))...,
    )
end

build_machine(T) =
    T(; (k => MACHINE_DATA[k] for k in get_keywords(T) if haskey(MACHINE_DATA, k))...)

# Largest residual of the equations at the start, before the refinement
function get_start_residual(sys)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.Error + 1,
        file_level = Logging.Info,
    )
    log = event_log(sim)
    text = match(r"Residual from initial guess: max = (\S+) at", log)
    return isnothing(text) ? Inf : abs(parse(Float64, only(text)))
end

@testset "The start of the machine $T" for T in (
    PSY.BaseMachine,
    PSY.OneDOneQMachine,
    PSY.SauerPaiMachine,
    PSY.MarconatoMachine,
    PSY.SimpleMarconatoMachine,
    PSY.AndersonFouadMachine,
    PSY.SimpleAFMachine,
    PSY.RoundRotorQuadratic,
    PSY.RoundRotorExponential,
    PSY.SalientPoleQuadratic,
    PSY.SalientPoleExponential,
    PSY.GENTPJ,
    PSY.GENQEC,
)
    sys = build_controls_case(; machine = build_machine(T), avr = avr_fixed())
    @test get_start_residual(sys) < 1e-9
end

@testset "The start of the exciter $T" for T in (
    PSY.AVRSimple,
    PSY.AVRTypeI,
    PSY.AVRTypeII,
    PSY.ESAC1A,
    PSY.EXAC1,
    PSY.SEXS,
    PSY.SCRX,
    PSY.EXST1,
    PSY.ESST1A,
    PSY.ST6B,
    PSY.ST8C,
    PSY.ESAC7C,
    PSY.ESST4C,
    PSY.REXS,
)
    generator = Xoshiro(1)
    for _ in 1:3
        sys = build_controls_case(; avr = build_component(T, generator))
        @test get_start_residual(sys) < 1e-9
    end
end

@testset "The start of the governor $T" for T in (
    PSY.TGSimple,
    PSY.TGTypeI,
    PSY.TGTypeII,
    PSY.GasTG,
    PSY.DEGOV,
    PSY.DEGOV1,
    PSY.SteamTurbineGov1,
    PSY.HydroTurbineGov,
    PSY.PIDGOV,
    PSY.WPIDHY,
    PSY.HYG3,
    PSY.HYGOV4,
    PSY.HYGOVR,
)
    generator = Xoshiro(1)
    for _ in 1:3
        sys = build_controls_case(; tg = build_component(T, generator))
        @test get_start_residual(sys) < 1e-9
    end
end

@testset "The start of the inverter with $T" for (name, voltages, T, key) in (
    ("psid_test_droop_inverter", STABLE_DROOP, PSY.VoltageModeControl, :inner_control),
    ("psid_test_droop_inverter", STABLE_DROOP, PSY.LCLFilter, :filter),
    ("psid_test_droop_inverter", STABLE_DROOP, PSY.KauraPLL, :reference_frame_rotation),
    (
        "psid_test_droop_inverter",
        STABLE_DROOP,
        PSY.ReducedOrderPLL,
        :reference_frame_rotation,
    ),
    (
        "psid_test_gfoll_inverter",
        INPUT_CASES["psid_test_gfoll_inverter"],
        PSY.CurrentModeControl,
        :inner_control,
    ),
)
    sys = build_input_case(name, voltages)
    unit = only(
        get_components(x -> !isnothing(get_dynamic_injector(x)), StaticInjection, sys),
    )
    old = get_dynamic_injector(unit)
    remove_component!(sys, old)
    new = DynamicInverter(;
        name = get_name(old),
        frequency_ref = PSY.get_frequency_ref(old),
        converter = PSY.get_converter(old),
        active_power_control = PSY.get_active_power_control(old),
        reactive_power_control = PSY.get_reactive_power_control(old),
        inner_control = PSY.get_inner_control(old),
        dc_source = PSY.get_dc_source(old),
        reference_frame_rotation = PSY.get_reference_frame_rotation(old),
        filter = PSY.get_filter(old),
        key => build_component(T, Xoshiro(1)),
    )
    add_component!(sys, new, unit)
    @test get_start_residual(sys) < 1e-9
end
