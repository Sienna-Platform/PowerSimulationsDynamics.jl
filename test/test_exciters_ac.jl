"""
Exciters that read the field current. These tests check the equations against the block diagrams.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))

build_ac_case(avr) = build_controls_case(; machine = ac_machine(), avr = avr)

tvc_avr(name) =
    psse_controls(
        "$name/TVC_System.dyr";
        raw = "TVC_System_32.raw",
        name = "generator-2-1",
    ).avr

# The field current limiter acts at the operating point
const ESAC6A_LIMITER = (VFE_lim = 1.0, Va_lim = (min = -8.0, max = 12.0))
const ESAC6A_NO_LAGS =
    (Tr = 0.0, Ta = 0.0, Tk = 0.0, Tb = 0.0, Tc = 0.0, Th = 0.0, Tj = 0.0)

# Proportional regulators
const ESST4B_PROPORTIONAL = (K_pr = 20.0, K_ir = 0.0, K_im = 0.0, Kg = 0.1)

const EXAC_NO_LAGS = (Tr = 0.0, Tb = 0.0, Tc = 0.0, Ta = 0.0)

# Only the regulator and the source voltage, as in much public data. One saturation point is zero,
# and an exciter without a time constant does not use it.
const EXPIC1_STATIC =
    (Ta_2 = 0.0, Ta_3 = 0.0, Kf = 0.0, Tf_2 = 0.0, Te = 0.0, Ke = 0.0, Se = (0.0, 0.3))
# The regulator gives the field voltage without a source
const EXPIC1_NO_SOURCE =
    (Kp = 0.0, Va_lim = (min = -4.0, max = 4.0), Vr_lim = (min = -5.0, max = 5.0))

const EX4VSA_NO_LAGS = (Ta = 0.0, Tb = 0.0, Te = 0.0)

const AC_VARIANTS = (
    (ESAC6A_MODEL, (;)),
    (ESAC6A_MODEL, (Tr = 0.0,)),
    (ESAC6A_MODEL, (Ta = 0.0, Tk = 0.0)),
    (ESAC6A_MODEL, (Tb = 0.0, Tc = 0.0)),
    (ESAC6A_MODEL, ESAC6A_LIMITER),
    (ESAC6A_MODEL, (; ESAC6A_LIMITER..., Th = 0.0, Tj = 0.0)),
    (ESAC6A_MODEL, (; ESAC6A_LIMITER..., ESAC6A_NO_LAGS...)),
    # The second and the third range of the rectifier
    (ESAC6A_MODEL, (Kc = 0.8,)),
    (ESAC6A_MODEL, (Kc = 2.5, Se = (0.0, 0.0))),
    (ESAC8B_MODEL, (;)),
    (ESAC8B_MODEL, (Tr = 0.0,)),
    (ESAC8B_MODEL, (Ta = 0.0,)),
    (ESAC8B_MODEL, (Kd = 0.0, Td = 0.0)),
    (ESAC8B_MODEL, (Ki = 0.0,)),
    (ESAC8B_MODEL, (Kp = 0.0, Kd = 0.0)),
    (ESAC8B_MODEL, (Tr = 0.0, Ta = 0.0, Kd = 0.0, Td = 0.0, Ki = 0.0, Ka = 2.0)),
    (ESST4B_MODEL, (;)),
    (ESST4B_MODEL, (Tr = 0.0, Ta = 0.0)),
    (ESST4B_MODEL, ESST4B_PROPORTIONAL),
    (ESST4B_MODEL, (; ESST4B_PROPORTIONAL..., Tr = 0.0, Ta = 0.0)),
    (ESST4B_MODEL, (K_pr = 0.0, K_pm = 0.0)),
    # The source voltage at its limit, and in the second and the third range of the rectifier
    (ESST4B_MODEL, (VB_max = 3.0,)),
    (ESST4B_MODEL, (Kc = 1.8,)),
    (ESST4B_MODEL, (Kc = 2.5, Vm_lim = (min = -2.0, max = 2.0))),
    (EXAC1A_MODEL, (;)),
    (EXAC1A_MODEL, (Tr = 0.0,)),
    (EXAC1A_MODEL, (Tb = 0.0, Tc = 0.0)),
    (EXAC1A_MODEL, (Ta = 0.0,)),
    (EXAC1A_MODEL, EXAC_NO_LAGS),
    (EXAC1A_MODEL, (Kf = 0.0,)),
    # The second and the third range of the rectifier
    (EXAC1A_MODEL, (Kc = 0.8,)),
    (EXAC1A_MODEL, (Kc = 2.5, Se = (0.0, 0.0))),
    (EXAC2_MODEL, (;)),
    (EXAC2_MODEL, (Tr = 0.0,)),
    (EXAC2_MODEL, (Tb = 0.0, Tc = 0.0)),
    (EXAC2_MODEL, (Ta = 0.0,)),
    (EXAC2_MODEL, EXAC_NO_LAGS),
    (EXAC2_MODEL, (Kh = 0.0,)),
    (EXAC2_MODEL, (Kf = 0.0,)),
    (EXAC2_MODEL, (Kc = 0.8,)),
    (EXAC2_MODEL, (Kc = 2.5, Se = (0.0, 0.0))),
    (EXPIC1_MODEL, (;)),
    (EXPIC1_MODEL, (Tr = 0.0,)),
    (EXPIC1_MODEL, (Ta = 0.0,)),
    (EXPIC1_MODEL, (Ta_2 = 0.0, Ta_3 = 0.0)),
    # The two lags of the filter, and those of the rate feedback, can change places
    (EXPIC1_MODEL, (Ta_2 = 0.0, Ta_4 = 0.05)),
    (EXPIC1_MODEL, (Tf_1 = 0.0,)),
    (EXPIC1_MODEL, (Tf_2 = 0.0,)),
    (EXPIC1_MODEL, (Te = 0.0,)),
    (EXPIC1_MODEL, EXPIC1_STATIC),
    (EXPIC1_MODEL, (; EXPIC1_STATIC..., Tr = 0.0)),
    (EXPIC1_MODEL, EXPIC1_NO_SOURCE),
    # The second and the third range of the rectifier
    (EXPIC1_MODEL, (Kc = 1.5,)),
    (
        EXPIC1_MODEL,
        (Kc = 2.0, Va_lim = (min = -4.0, max = 4.0), Vr_lim = (min = -3.0, max = 3.0)),
    ),
    (EX4VSA_MODEL, (;)),
    (EX4VSA_MODEL, (Ta = 0.0, Tb = 0.0)),
    (EX4VSA_MODEL, (Te = 0.0,)),
    (EX4VSA_MODEL, EX4VSA_NO_LAGS),
)

# In the network the field current is lower than in the block alone, so the third range of the
# rectifier needs a larger Kc
const AC_TRANSFER_VARIANTS =
    (AC_VARIANTS..., (ESST4B_MODEL, (Kc = 4.0,)), (EXPIC1_MODEL, (Kc = 3.3,)))

# Source voltage of the rectifier at the operating point `x` of the diagram, zero without one
rectifier_source(::PSY.ExcitationSystemDynamics, x, u) = 0.0
rectifier_source(::PSY.ESAC6A, x, u) = x[5]
rectifier_source(::Union{PSY.EXAC1A, PSY.EXAC2}, x, u) = x[4]
rectifier_source(avr::Union{PSY.ESST4B, PSY.EXPIC1}, x, u) = abs(compound_source(avr, u))

# Ranges of the rectifier that the transfer functions reach
const TRANSFER_RANGES = Dict{String, Set{Int}}()

@testset "Test the start of $(m.name) with $changes" for (m, changes) in AC_VARIANTS
    for model in (ResidualModel, MassMatrixModel)
        avr = m.build(; changes...)
        sim = input_simulation(build_ac_case(avr); model = model)
        @test sim.status == PSID.BUILT
        residual = residual_from(input_simulation(build_ac_case(avr)), sim.x0_init, 0.0)
        @test maximum(abs, residual) < 1e-9
    end
    avr = m.build(; changes...)
    block = avr_block(avr)
    x0, V_ref = m.start(avr, DC_VT0, DC_EFD0, AVR_IFD0)
    u = (V_ref = V_ref, Vt = DC_VT0, Ifd = AVR_IFD0)
    @test block.V_ref ≈ V_ref
    @test block.x0 ≈ m.states(x0, avr, u)
    rates, Vf = avr_rates(block.wrapper, block.ix, block.x0, V_ref, DC_VT0, AVR_IFD0)
    @test maximum(abs, rates) < 1e-9
    @test Vf ≈ DC_EFD0
end

@testset "Test the errors at the start of ESAC6A" begin
    for name in (:Ka, :Te)
        @test_throws "$name > 0" avr_block(ac_esac6a(; name => 0.0))
    end
    for (lead, lag) in ((:Tk, :Ta), (:Tc, :Tb), (:Tj, :Th))
        @test_throws "with $lag = 0" avr_block(ac_esac6a(; lag => 0.0))
    end
    for Se in ((0.0, 0.3), (0.05, 0.0))
        @test_throws "A single zero is not supported" avr_block(ac_esac6a(; Se = Se))
    end
    low = (min = -1.0, max = 1.0)
    outside = "The operating point of $DC_UNIT is outside a limit"
    @test_throws "$outside: amplifier output Va = 2" avr_block(ac_esac6a(; Va_lim = low))
    @test_throws "$outside: regulator output Vr = 2" avr_block(ac_esac6a(; Vr_lim = low))
    @test_throws "$outside: field voltage Vf = -0.1" avr_block(ac_esac6a(); Vf0 = -0.1)
end

@testset "Test the errors at the start of ESAC8B" begin
    for name in (:Ka, :Te)
        @test_throws "$name > 0" avr_block(ac_esac8b(; name => 0.0))
    end
    @test_throws "Ki or Kp > 0" avr_block(ac_esac8b(; Ki = 0.0, Kp = 0.0))
    @test_throws "Kd = 5.0 with Td = 0" avr_block(ac_esac8b(; Td = 0.0))
    @test_throws "A single zero is not supported" avr_block(ac_esac8b(; Se = (0.0, 0.3)))
    outside = "The operating point of $DC_UNIT is outside a limit"
    low = (min = -1.0, max = 1.0)
    @test_throws "$outside: regulator output Vr = 1" avr_block(ac_esac8b(; Vr_lim = low))
    @test_throws "$outside: field voltage Efd = -0.1" avr_block(ac_esac8b(); Vf0 = -0.1)
end

@testset "Test the errors of ESST4B" begin
    @test_throws "K_ir or K_pr > 0" avr_block(ac_esst4b(; K_ir = 0.0, K_pr = 0.0))
    @test_throws "K_im or K_pm > 0" avr_block(ac_esst4b(; K_im = 0.0, K_pm = 0.0))
    outside = "The operating point of $DC_UNIT is outside a limit"
    low = (min = -0.1, max = 0.1)
    @test_throws "$outside: inner regulator output Vm = 0.3" avr_block(
        ac_esst4b(; Vm_lim = low),
    )
    @test_throws "$outside: regulator output Vr = 0.8" avr_block(ac_esst4b(; Vr_lim = low))
    # The field current blocks the rectifier
    no_voltage = "The rectifier of the ESST4B of $DC_UNIT gives no voltage at the start"
    @test_throws "$no_voltage: the field current blocks it, with Kc = 9.0, field current = $AVR_IFD0 and source voltage = 5.1" avr_block(
        ac_esst4b(; Kc = 9.0),
    )
    # Without a source voltage, the field current is not the cause.
    @test_throws "needs Kp or Ki > 0, got 0.0" avr_block(ac_esst4b(; Kp = 0.0))
    @test_throws "needs VB_max > 0, got 0.0" avr_block(ac_esst4b(; VB_max = 0.0))
    @test_throws "needs VB_max > 0, got -1.0" avr_block(ac_esst4b(; VB_max = -1.0))
end

@testset "Test the errors at the start of EXAC1" begin
    for name in (:Ka, :Te, :Tf)
        avr = tvc_avr("EXAC1")
        setproperty!(avr, name, 0.0)
        @test_throws "$name > 0" avr_block(avr)
    end
    avr = tvc_avr("EXAC1")
    PSY.set_Tb!(avr, 0.0)
    PSY.set_Tc!(avr, 0.3)
    @test_throws "Tc = 0.3 with Tb = 0" avr_block(avr)
    PSY.set_Tc!(avr, 0.0)
    @test avr_block(avr).x0[1] ≈ DC_VT0
    # The third range of the rectifier
    avr = tvc_avr("EXAC1")
    PSY.set_Kc!(avr, 2.0)
    PSY.set_Vr_lim!(avr, (min = -50.0, max = 50.0))
    block = avr_block(avr)
    rates, Vf = avr_rates(
        block.wrapper,
        block.ix,
        block.x0,
        block.V_ref,
        DC_VT0,
        AVR_IFD0,
    )
    @test maximum(abs, rates) < 1e-9
    @test Vf ≈ DC_EFD0
end

@testset "Test the errors at the start of EXAC1A" begin
    for name in (:Ka, :Te, :Tf)
        @test_throws "$name > 0" avr_block(ac_exac1a(; name => 0.0))
    end
    @test_throws "Tc = 0.3 with Tb = 0" avr_block(ac_exac1a(; Tb = 0.0))
    @test_throws "A single zero is not supported" avr_block(ac_exac1a(; Se = (0.0, 0.3)))
    outside = "The operating point of $DC_UNIT is outside a limit"
    low = (min = -1.0, max = 1.0)
    @test_throws "$outside: amplifier output Va = 2" avr_block(ac_exac1a(; Va_lim = low))
    @test_throws "$outside: regulator output Vr = 2" avr_block(ac_exac1a(; Vr_lim = low))
    @test_throws "$outside: field voltage Vf = -0.1" avr_block(ac_exac1a(); Vf0 = -0.1)
end

@testset "Test the errors at the start of EXAC2" begin
    for name in (:Ka, :Kb, :Te, :Tf)
        @test_throws "$name > 0" avr_block(ac_exac2(; name => 0.0))
    end
    @test_throws "Tc = 0.3 with Tb = 0" avr_block(ac_exac2(; Tb = 0.0))
    @test_throws "A single zero is not supported" avr_block(ac_exac2(; Se = (0.0, 0.3)))
    outside = "The operating point of $DC_UNIT is outside a limit"
    low = (min = -1.0, max = 1.0)
    @test_throws "$outside: amplifier output Va = 1.3" avr_block(ac_exac2(; Va_lim = low))
    @test_throws "$outside: regulator output Vr = 2" avr_block(ac_exac2(; Vr_lim = low))
    @test_throws "$outside: field voltage Vf = -0.1" avr_block(ac_exac2(); Vf0 = -0.1)
    # The field current limiter is active at the start
    @test_throws "$outside: field current limiter input Va - Vh = 0.2" avr_block(
        ac_exac2(; V_lr = 2.0),
    )
end

@testset "Test the errors of EXPIC1" begin
    @test_throws "Ka > 0" avr_block(ac_expic1(; Ka = 0.0))
    @test_throws "Ta_3 = 0.02 with Ta_2 and Ta_4 = 0" avr_block(ac_expic1(; Ta_2 = 0.0))
    @test_throws "Kf = 0.05 with Tf_1 and Tf_2 = 0" avr_block(
        ac_expic1(; Tf_1 = 0.0, Tf_2 = 0.0),
    )
    @test_throws "A single zero is not supported" avr_block(ac_expic1(; Se = (0.0, 0.3)))
    outside = "The operating point of $DC_UNIT is outside a limit"
    low = (min = -0.1, max = 0.1)
    @test_throws "$outside: exciter input E0 = 1" avr_block(ac_expic1(; Efd_lim = low))
    @test_throws "$outside: regulator output Vr = 0.4" avr_block(ac_expic1(; Vr_lim = low))
    @test_throws "$outside: amplifier output Va = 0.4" avr_block(ac_expic1(; Va_lim = low))
    # The field current blocks the rectifier
    no_voltage = "The rectifier of the EXPIC1 of $DC_UNIT gives no voltage at the start"
    @test_throws "$no_voltage: the field current blocks it, with Kc = 9.0, field current = $AVR_IFD0 and source voltage = 4.08" avr_block(
        ac_expic1(; Kc = 9.0),
    )
    sys = build_ac_case(ac_expic1(; Ta_4 = 0.03))
    @test_throws Regex("Device $DC_UNIT: EXPIC1 has .*Ta_4 = 0.03") PSID.SimulationInputs(
        ResidualModel,
        sys,
        ConstantFrequency(),
    )
end

@testset "Test ESST4B without a terminal voltage" begin
    block = avr_block(ac_esst4b())
    rates, Vf = avr_rates(block.wrapper, block.ix, block.x0, block.V_ref, 0.0, AVR_IFD0)
    @test iszero(Vf)
    @test all(isfinite, rates)
end

@testset "Test the transfer function of $(m.name) with $changes" for (m, changes) in
                                                                     AC_TRANSFER_VARIANTS
    avr = m.build(; changes...)
    sys = build_ac_case(avr)
    bus = get_name(only(get_components(b -> get_number(b) == 102, ACBus, sys)))
    sim = input_simulation(sys)
    lin = linearize(
        sim;
        inputs = [ControlInput(DC_UNIT, :V_ref)],
        outputs = [
            ControlOutput(DC_UNIT, :Vf),
            ControlOutput(bus, :Vm),
            ControlOutput(DC_UNIT, :eq_p),
        ],
    )
    Vf0, Vt0 = lin.operating_point.y
    # The field current equals the field voltage at the start
    x, V_ref = m.start(avr, Vt0, Vf0, Vf0)
    u = (V_ref = V_ref, Vt = Vt0, Ifd = Vf0)
    VE = rectifier_source(avr, x, u)
    if VE > 0.0
        load_range = searchsortedlast([0.0, 0.433, 0.75, 1.0], avr.Kc * u.Ifd / VE)
        push!(get!(Set{Int}, TRANSFER_RANGES, m.name), load_range)
    end
    Td0_p = PSY.get_Td0_p(ac_machine())
    ω = exp10.(range(-2, 3; length = 40))
    H = frequency_response(lin, ω)
    for (k, ω_k) in enumerate(ω)
        s = im * ω_k
        dVf, dVt, deq_p = H[:, 1, k]
        # The network closes the loop through the terminal voltage and the field current, which
        # comes from the equation of the field winding, Td0' eq_p' = Vf - Ifd
        dIfd = dVf - s * Td0_p * deq_p
        G = m.transfer(s, avr, x, u)
        @test dVf ≈ G.V_ref + G.Vt * dVt + G.Ifd * dIfd rtol = 1e-6
    end
end

@testset "The transfer functions reach three ranges of the rectifier, $name" for name in (
    "ESAC6A",
    "ESST4B",
    "EXAC1A",
    "EXAC2",
    "EXPIC1",
)
    @test TRANSFER_RANGES[name] == Set(1:3)
end

const AC_UP = (edges = [0.0, 0.1, 1.1, 10.0], inputs = (dV_ref = pulse(0.1, 1.1, 0.3),))
const AC_DOWN = (edges = [0.0, 0.1, 1.1, 10.0], inputs = (dV_ref = pulse(0.1, 1.1, -0.3),))
const AC_WINDUP = (
    edges = [0.0, 0.1, 1.1, 2.3, 10.0],
    inputs = (dV_ref = t -> pulse(0.1, 1.1, 0.3)(t) + pulse(1.1, 2.3, -0.3)(t),),
)

const AC_VT_DIP = (edges = [0.0, 0.1, 0.4, 10.0], inputs = (dVt = pulse(0.1, 0.4, -0.6),))
const AC_IFD_RISE = (edges = [0.0, 0.1, 2.1, 10.0], inputs = (dIfd = pulse(0.1, 2.1, 8.0),))
const AC_VT_RISE = (edges = [0.0, 0.1, 0.4, 10.0], inputs = (dVt = pulse(0.1, 0.4, 0.2),))
# The terminal voltage falls to 1e-3 per unit, and the field current blocks the rectifier
const AC_FAULT = (
    edges = [0.0, 0.1, 0.25, 10.0],
    inputs = (dVt = pulse(0.1, 0.25, 1e-3 - DC_VT0),),
)
# A shorter fall of the reference, for the integral parts of ESST4B
const AC_SHORT_DOWN =
    (edges = [0.0, 0.1, 0.4, 10.0], inputs = (dV_ref = pulse(0.1, 0.4, -0.3),))

# Model, changes of the data, inputs, and the limits that the signals of the diagram reach
const AC_LIMITER_CASES = (
    (ESAC6A_MODEL, (;), AC_UP, (VA = 8.0, VR = 6.0 * DC_VT0)),
    (ESAC6A_MODEL, (;), AC_DOWN, (VA = -8.0, VR = -6.0 * DC_VT0, VE = 0.0)),
    # Only the limits of the amplifier act
    (ESAC6A_MODEL, (Va_lim = (min = -3.0, max = 3.0),), AC_UP, (VA = 3.0,)),
    (ESAC6A_MODEL, (Tb = 0.0, Tc = 0.0), AC_UP, (VA = 8.0,)),
    (ESAC6A_MODEL, (; ESAC6A_LIMITER..., VH_max = 1.5), AC_UP, (VH = 1.5,)),
    (ESAC6A_MODEL, ESAC6A_LIMITER, AC_DOWN, (VH = 0.0,)),
    # The regulator limits follow the terminal voltage
    (ESAC6A_MODEL, (;), AC_VT_DIP, (VR = 6.0 * (DC_VT0 - 0.6),)),
    # The field current takes the rectifier through its ranges to zero
    (ESAC6A_MODEL, (Kc = 0.8,), AC_IFD_RISE, (Vf = 0.0,)),
    (ESAC8B_MODEL, (;), AC_UP, (VR = 8.0,)),
    (ESAC8B_MODEL, (;), AC_DOWN, (VR = -1.0, Vf = 0.0)),
    # The regulator has no state
    (ESAC8B_MODEL, (Ta = 0.0,), AC_UP, (VR = 8.0,)),
    # The integrator winds up, so the regulator leaves its limit late
    (ESAC8B_MODEL, (Kp = 2.0, Ki = 30.0), AC_WINDUP, (VR = 8.0,)),
    (ESST4B_MODEL, (;), AC_UP, (VM = 1.0,)),
    (ESST4B_MODEL, (Vm_lim = (min = -0.1, max = 1.0),), AC_SHORT_DOWN, (VM = -0.1,)),
    (ESST4B_MODEL, (Vr_lim = (min = -1.5, max = 1.5),), AC_UP, (VR = 1.5,)),
    (ESST4B_MODEL, (Vr_lim = (min = -0.5, max = 3.0),), AC_SHORT_DOWN, (VR = -0.5,)),
    # Only the integral parts reach the limits
    (
        ESST4B_MODEL,
        (K_pr = 0.0, K_pm = 0.0, Vr_lim = (min = -1.0, max = 1.0)),
        AC_WINDUP,
        (VR = 1.0,),
    ),
    (ESST4B_MODEL, ESST4B_PROPORTIONAL, AC_UP, (VM = 1.0, VR = 3.0)),
    (ESST4B_MODEL, (VB_max = 5.5,), AC_VT_RISE, (VB = 5.5,)),
    (ESST4B_MODEL, (;), AC_FAULT, (VB = 0.0,)),
    (EXAC1A_MODEL, (;), AC_UP, (VA = 8.0,)),
    (EXAC1A_MODEL, (;), AC_DOWN, (VA = -8.0, VE = 0.0)),
    (EXAC1A_MODEL, (;), AC_VT_DIP, (VA = 8.0,)),
    (EXAC1A_MODEL, (Vr_lim = (min = -3.0, max = 5.0),), AC_UP, (VA = 8.0, VR = 5.0)),
    (EXAC1A_MODEL, (Vr_lim = (min = -3.0, max = 5.0),), AC_DOWN, (VA = -8.0, VR = -3.0)),
    # The amplifier has no state
    (EXAC1A_MODEL, (Ta = 0.0,), AC_UP, (VA = 8.0,)),
    (EXAC1A_MODEL, (Kc = 0.8,), AC_IFD_RISE, (Vf = 0.0,)),
    (EXAC2_MODEL, (;), AC_UP, (VA = 12.0, VR = 20.0)),
    (EXAC2_MODEL, (;), AC_DOWN, (VA = -12.0, VR = -20.0, VE = 0.0)),
    # The field current limiter holds the exciter below the limit of the regulator
    (EXAC2_MODEL, (V_lr = 5.0,), AC_UP, (gate = 0.0,)),
    (EXAC2_MODEL, (Ta = 0.0, Va_lim = (min = -5.0, max = 5.0)), AC_UP, (VA = 5.0,)),
    (EXAC2_MODEL, (Kc = 0.8,), AC_IFD_RISE, (Vf = 0.0,)),
    (EXPIC1_MODEL, (;), AC_UP, (VA = 2.0, VR = 1.5)),
    (EXPIC1_MODEL, (;), AC_DOWN, (VA = -2.0, VR = -1.5)),
    (EXPIC1_MODEL, (Efd_lim = (min = -4.0, max = 4.0),), AC_UP, (E0 = 4.0,)),
    (EXPIC1_MODEL, (Efd_lim = (min = -4.0, max = 4.0),), AC_DOWN, (E0 = -4.0,)),
    # Only the integral part reaches the limits
    (EXPIC1_MODEL, (Ta = 0.0, Va_lim = (min = -1.0, max = 1.0)), AC_WINDUP, (VA = 1.0,)),
    # The rate feedback closes a loop without a state
    (EXPIC1_MODEL, (Tf_2 = 0.0,), AC_UP, (VA = 2.0, VR = 1.5)),
    (EXPIC1_MODEL, EXPIC1_STATIC, AC_UP, (VA = 2.0, VR = 1.5)),
    (EXPIC1_MODEL, EXPIC1_NO_SOURCE, AC_UP, (VA = 4.0,)),
    (EXPIC1_MODEL, (;), AC_FAULT, (VB = 0.0,)),
    (EX4VSA_MODEL, (Ta = 0.0, Tb = 0.0), AC_UP, (Vf = 5.0,)),
    (EX4VSA_MODEL, (Ta = 0.0, Tb = 0.0), AC_DOWN, (Vf = 0.0,)),
    # The field current limiter acts, and lets go after the field current falls
    (
        EX4VSA_MODEL,
        (Ta = 0.0, Tb = 0.0),
        AC_IFD_RISE,
        (limiting = 1.0, timer = 0.5, Vf = 0.0),
    ),
    (
        EX4VSA_MODEL,
        (Spar = 0.0, Oel_lim = (min = -0.5, max = 0.3)),
        AC_IFD_RISE,
        (limiting = 1.0, timer = 0.3),
    ),
)

@testset "Test the limiters of $(m.name) with $changes, $(keys(limits))" for (
    m,
    changes,
    case,
    limits,
) in AC_LIMITER_CASES
    avr = m.build(; changes...)
    block = avr_block(avr)
    times, x, Vf = avr_block_response(block, case.edges; case.inputs...)
    inputs = ac_block_inputs(block; case.inputs...)
    # EXPIC1 without this lag gives many more samples, and needs fewer steps for each.
    steps = changes == (Tf_2 = 0.0,) ? 1000 : 5000
    states, signals = ac_diagram_response(m, avr, inputs, times; steps = steps)
    # Each signal reaches its limit and leaves it
    for (name, limit) in pairs(limits)
        signal = getfield.(signals, name)
        @test any(≈(limit; atol = 1e-9), signal)
        @test abs(signal[end] - limit) > 0.05
    end
    @test maximum(abs, Vf .- getfield.(signals, :Vf)) < 1e-3
    scale = maximum(abs, states; dims = 2) .+ 1.0
    @test maximum(abs.(x .- states) ./ scale) < 1e-3
end

const AC_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

# Model, changes of the data, step of V_ref between 1 s and 2 s, and the limits it reaches
const AC_NETWORK_CASES = (
    (ESAC6A_MODEL, (;), 0.3, (VA = 8.0,)),
    (ESAC6A_MODEL, (;), -0.3, (VA = -8.0, VE = 0.0)),
    (ESAC6A_MODEL, ESAC6A_NO_LAGS, 0.3, (VA = 8.0,)),
    (ESAC6A_MODEL, (VFE_lim = 3.0, VH_max = 2.0), 0.3, (VH = 2.0,)),
    (ESAC8B_MODEL, (;), 0.3, (VR = 8.0,)),
    (ESAC8B_MODEL, (;), -0.3, (VR = -1.0, Vf = 0.0)),
    (ESAC8B_MODEL, (Tr = 0.0, Ta = 0.0), 0.3, (VR = 8.0,)),
    (ESST4B_MODEL, (;), 0.3, (VM = 1.0,)),
    (ESST4B_MODEL, (Vm_lim = (min = 0.1, max = 1.0),), -0.05, (VM = 0.1,)),
    (ESST4B_MODEL, (Ta = 0.0, Vr_lim = (min = -1.0, max = 1.5)), 0.3, (VR = 1.5,)),
    (ESST4B_MODEL, ESST4B_PROPORTIONAL, 0.3, (VM = 1.0,)),
    (EXAC1A_MODEL, (;), 0.3, (VA = 8.0,)),
    (EXAC1A_MODEL, (;), -0.3, (VA = -8.0, VE = 0.0)),
    (EXAC1A_MODEL, (Vr_lim = (min = -3.0, max = 5.0),), 0.3, (VR = 5.0,)),
    (EXAC1A_MODEL, (Vr_lim = (min = -3.0, max = 5.0),), -0.3, (VR = -3.0,)),
    (EXAC1A_MODEL, EXAC_NO_LAGS, 0.3, (VA = 8.0,)),
    (EXAC2_MODEL, (;), 0.3, (VR = 20.0,)),
    (EXAC2_MODEL, (;), -0.3, (VA = -12.0, VR = -20.0, VE = 0.0)),
    (EXAC2_MODEL, (V_lr = 5.0,), 0.3, (gate = 0.0,)),
    (EXAC2_MODEL, EXAC_NO_LAGS, 0.3, (VA = 12.0,)),
    (EXPIC1_MODEL, (;), 0.3, (VA = 2.0, VR = 1.5)),
    (EXPIC1_MODEL, (Va_lim = (min = 0.2, max = 1.0),), -0.05, (VA = 0.2,)),
    (EXPIC1_MODEL, (Vr_lim = (min = 0.1, max = 1.5),), -0.05, (VR = 0.1,)),
    (EXPIC1_MODEL, (Efd_lim = (min = 0.8, max = 4.0),), 0.3, (E0 = 4.0,)),
    (EXPIC1_MODEL, (Efd_lim = (min = 0.4, max = 4.0),), -0.05, (E0 = 0.4,)),
    (EXPIC1_MODEL, EXPIC1_STATIC, 0.3, (VR = 1.5,)),
    (EX4VSA_MODEL, (Ta = 0.0, Tb = 0.0), 0.3, (Vf = 5.0,)),
    (EX4VSA_MODEL, (Ta = 0.0, Tb = 0.0), -0.1, (Vf = 0.0,)),
    (EX4VSA_MODEL, (Oel_lim = (min = -0.3, max = 0.2),), 0.3, (limiting = 1.0,)),
    (
        EX4VSA_MODEL,
        (; EX4VSA_NO_LAGS..., Oel_lim = (min = -0.3, max = 0.2)),
        0.3,
        (limiting = 1.0, timer = 0.2),
    ),
)

# The limiters are the same for both models, so one solver is enough here.
@testset "Test the limiters of $(m.name) in a network, $changes, $step, $(nameof(typeof(solver)))" for (
        m,
        changes,
        step,
        limits,
    ) in AC_NETWORK_CASES,
    (model, solver) in ((ResidualModel, IDA()),)

    avr = m.build(; changes...)
    sys = build_ac_case(avr)
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    start = input_simulation(sys)
    V_ref = PSID.get_V_ref(only(PSID.get_dynamic_injectors(start.inputs)))
    steps = [
        ControlReferenceChange(1.0, unit, :V_ref, V_ref + step),
        ControlReferenceChange(2.0, unit, :V_ref, V_ref),
    ]
    sim = input_simulation(sys, steps; model = model, tspan = (0.0, 5.0))
    # The default options of the solvers
    @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
    times = collect(range(0.0, 5.0; length = 501))
    _, Vf = get_field_voltage_series(read_results(sim), DC_UNIT; dt = times)
    inputs = ac_network_inputs(sim, t -> V_ref + pulse(1.0, 2.0, step)(t))
    _, signals = ac_diagram_response(m, avr, inputs, times; Vf0 = Vf[1], steps = 1000)
    for (name, limit) in pairs(limits)
        signal = getfield.(signals, name)
        @test any(≈(limit; atol = 1e-6), signal)
        @test abs(signal[end] - limit) > 0.05
    end
    @test maximum(abs, Vf .- getfield.(signals, :Vf)) < 2e-3
end

@testset "Test $(m.name) in a line trip" for m in AC_MODELS
    avr = m.build()
    sim = input_simulation(
        build_ac_case(avr),
        BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1");
        model = MassMatrixModel,
        tspan = (0.0, 5.0),
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    times = collect(0.0:0.05:5.0)
    _, Vf = get_field_voltage_series(read_results(sim), DC_UNIT; dt = times)
    start = ac_network_inputs(sim, Returns(0.0))(0.0)
    x0, V_ref = m.start(avr, start.Vt, Vf[1], start.Ifd)
    inputs = ac_network_inputs(sim, Returns(V_ref))
    diagram = solve(
        ODEProblem(ac_diagram!, x0, (0.0, 5.0), (m, avr, inputs)),
        Rodas5P();
        abstol = 1e-10,
        reltol = 1e-10,
        tstops = [1.0],
        saveat = times,
    )
    # The field current jumps at the trip, and the field voltage with it
    for (k, t) in enumerate(times)
        t == 1.0 && continue
        @test Vf[k] ≈ m.signals(diagram(t), avr, inputs(t)).Vf atol = 1e-6
    end
    @test maximum(abs, Vf .- Vf[1]) > 0.05
end

three_bus_avr(dyr) = psse_controls(dyr).avr

const FIELD_CURRENT_AVRS = Dict(
    "ESAC6A" => ac_esac6a,
    "ESAC6A without its field current gains" => () -> ac_esac6a(; Kc = 0.0, Kd = 0.0),
    "ESAC8B" => ac_esac8b,
    "ESST4B" => ac_esst4b,
    "ESST4B without its rectifier load" => () -> ac_esst4b(; Kc = 0.0),
    "EXAC1A" => ac_exac1a,
    "EXAC1A without its field current gains" => () -> ac_exac1a(; Kc = 0.0, Kd = 0.0),
    "EXAC2" => ac_exac2,
    "EXAC2 without its field current gains" => () -> ac_exac2(; Kc = 0.0, Kd = 0.0),
    "EXPIC1" => ac_expic1,
    "EXPIC1 without its rectifier load" => () -> ac_expic1(; Kc = 0.0),
    "EXPIC1 without its source" => () -> ac_expic1(; Kp = 0.0),
    "EXPIC1 with a current source" => () -> ac_expic1(; Kp = 0.0, Ki = 4.0),
    "IEEET1" => dc_ieeet1,
    "SEXS" => () -> three_bus_avr("SEXS/ThreeBus_SEXS.dyr"),
    "ESAC1A" => () -> three_bus_avr("AC1A/ThreeBus_ESAC1A.dyr"),
    "EXAC1" => () -> tvc_avr("EXAC1"),
    "EXST1" => () -> tvc_avr("EXST1"),
    "ESST1A" => esst1a_avr,
    "ST6B" => () -> three_bus_avr("ST6B/ThreeBus_ST6B.dyr"),
    "ST8C" => () -> three_bus_avr("ST8C/ThreeBus_ST8C.dyr"),
    "ST8C with a current source" => ac_st8c,
    "ST8C with the terminal source" => () -> ST8C_TERMINAL_MODEL.build(),
    "SCRX" => () -> three_bus_avr("SCRX/ThreeBus_SCRX.dyr"),
    "SCRX with a crowbar" => () -> three_bus_avr("SCRX/ThreeBus_SCRX_withRcRfd.dyr"),
)

@testset "Test that $name reads no old field current" for (name, build) in
                                                          FIELD_CURRENT_AVRS
    for build_case in (avr -> build_controls_case(; avr), build_ac_case)
        inputs = PSID.SimulationInputs(
            ResidualModel,
            build_case(build()),
            ConstantFrequency(),
        )
        x = 1.0 .+ 0.1 .* sin.(1:PSID.get_variable_count(inputs))
        case = (; inputs, x0_init = x)
        @test residual_from(case, x, NaN) == residual_from(case, x, 0.0)
    end
end

# The operating point of these tests is below the lower limit of the data
function wide_esst1a()
    avr = esst1a_avr()
    PSY.set_Va_lim!(avr, (min = -6.3, max = 6.3))
    return avr
end

# Exciters with their lead-lag blocks, as pairs of the lead and the lag
const LEAD_LAG_AVRS = (
    "EXST1" => (() -> tvc_avr("EXST1"), [(:Tc, :Tb)]),
    "ESST1A" => (wide_esst1a, [(:Tc, :Tb), (:Tc1, :Tb1)]),
)

@testset "$name without its lead-lag blocks" for (name, (build, blocks)) in LEAD_LAG_AVRS
    # Equal time constants make a gain of 1, like a block without time constants.
    runs = map((0.0, 0.5)) do T
        avr = build()
        foreach(parameter -> setproperty!(avr, parameter, T), Iterators.flatten(blocks))
        sys = build_ac_case(avr)
        unit = only(get_components(DynamicGenerator, sys))
        step = ControlReferenceChange(0.1, unit, :V_ref, 1.05)
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 2.0), step)
        @test sim.status == PSID.BUILT
        @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-8
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        times = collect(0.0:0.01:2.0)
        last(get_field_voltage_series(read_results(sim), get_name(unit); dt = times))
    end
    @test maximum(abs, runs[1] - runs[2]) < 1e-5
    @test maximum(runs[1]) - minimum(runs[1]) > 1e-2
    for (lead, lag) in blocks
        avr = build()
        setproperty!(avr, lag, 0.0)
        T_lead = getproperty(avr, lead)
        @test_throws "has $lead = $T_lead with $lag = 0" avr_block(avr)
    end
end

@testset "A lead of ESAC1A needs its lag" begin
    avr = three_bus_avr("AC1A/ThreeBus_ESAC1A.dyr")
    PSY.set_Tb!(avr, 0.0)
    PSY.set_Tc!(avr, 1.0)
    @test_throws "AVR of generator-102-1 has Tc = 1.0 with Tb = 0" avr_block(avr)
end

@testset "ESAC1A with Tr = 0 and Tb = 0, $(nameof(typeof(solver)))" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    name = "generator-102-1"
    # Equal time constants make a gain of 1, like a block without time constants.
    runs = map((0.0, 0.5)) do T
        sys = build_ac_case(three_bus_avr("AC1A/ThreeBus_ESAC1A.dyr"))
        unit = get_component(DynamicGenerator, sys, name)
        avr = PSY.get_excitation_system_dynamics(unit)
        PSY.set_Tr!(avr, 0.0)
        PSY.set_Tb!(avr, T)
        PSY.set_Tc!(avr, T)
        step = ControlReferenceChange(0.1, unit, :V_ref, 1.1)
        sim = Simulation(model, sys, mktempdir(), (0.0, 2.0), step)
        @test sim.status == PSID.BUILT
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        read_results(sim)
    end
    times = collect(0.0:0.01:2.0)
    for state in (:Vm, :Vr2, :Ve, :Vr3)
        x, y = (last(get_state_series(run, (name, state); dt = times)) for run in runs)
        @test maximum(abs, x - y) < 1e-5
    end
    _, Vm = get_state_series(first(runs), (name, :Vm); dt = times)
    _, V = get_voltage_magnitude_series(first(runs), 102; dt = times)
    @test Vm ≈ V atol = 1e-6
    @test maximum(V) - minimum(V) > 1e-2
end

# Time when a state that is linear between the saved points passes zero, after `t_start`
function zero_crossing(times, x, t_start = 0.0)
    k = findfirst(
        k -> times[k] >= t_start && x[k] * x[k + 1] <= 0.0 && x[k] != x[k + 1],
        1:(length(x) - 1),
    )
    return times[k] - x[k] * (times[k + 1] - times[k]) / (x[k + 1] - x[k])
end

function run_ex4vsa(avr, model, solver, perturbations; tspan = (0.0, 20.0), kwargs...)
    sys = build_ac_case(avr)
    wrapper = only(PSID.get_dynamic_injectors(input_simulation(sys).inputs))
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    V_ref = PSID.get_V_ref(wrapper)
    timer_ix = PSID.get_global_index(wrapper)[:oel]
    changes = perturbations(unit, V_ref, timer_ix)
    sim = input_simulation(sys, changes; model = model, tspan = tspan)
    @test execute!(sim, solver; kwargs...) == PSID.SIMULATION_FINALIZED
    return sim, V_ref
end
ex4vsa_state(sim, name) = get_state_series(read_results(sim), (DC_UNIT, name))

# Field current that the limiter gives: K2 (Ifd - Iflim) = Vf / G, and Vf = Ifd in steady state
limited_field_current(avr) = avr.Iflim / (1 - 1 / (avr.K2 * avr.G))

@testset "Test the errors and warnings of EX4VSA" begin
    @test_throws "G > 0" avr_block(ac_ex4vsa(; G = 0.0))
    @test_throws "Ta = 0.5 with Tb = 0" avr_block(ac_ex4vsa(; Tb = 0.0))
    @test_throws "outside a limit: field voltage Vex = 1.6" avr_block(
        ac_ex4vsa(; E_lim = (min = 0.0, max = 1.0)),
    )
    inputs(avr; kwargs...) = PSID.SimulationInputs(
        ResidualModel,
        build_controls_case(; avr = avr, kwargs...),
        ConstantFrequency(),
    )
    machine = ac_machine()
    for (changes, message) in (
        (d = 0.1,) => "d = 0.1, and it must be negative",
        (d = 0.0,) => "d = 0.0, and it must be negative",
        (K2 = 1.0,) => "K2 = 1.0, and it must be negative",
        (K2 = 0.0,) => "K2 = 0.0, and it must be negative",
        (f = 0.0, Spar = 0.0) => "f = 0.0 and Spar = 0.0",
        (f = -0.1,) => "f = -0.1 and Spar = 1.0",
        (Spar = -1.0,) => "f = 0.5 and Spar = -1.0",
        (Oel_lim = (min = 0.0, max = 0.5),) =>
            r"Oel_lim = \(0.0, 0.5\).*Oel_min < 0 < Oel_max",
        (Oel_lim = (min = -2.0, max = 0.0),) => r"Oel_lim = \(-2.0, 0.0\)",
    )
        @test_throws message inputs(ac_ex4vsa(; changes...); machine = machine)
    end
    # The delay of 2 s / (0.5 + 1.0 * (1.647 - 1.0))
    @test_logs (:warn, r"The start is not steady: .* the limiter acts after 1.743 s") match_mode =
        :any avr_block(ac_ex4vsa(; Iflim = 1.0))
    @test_logs (:warn, r"EX4VSA has K1 = 2.0, and the model does not use it") match_mode =
        :any inputs(ac_ex4vsa(; K1 = 2.0); machine = machine)
end

@testset "Test EX4VSA from a field current above its limit, Spar = $Spar, $(nameof(typeof(solver)))" for Spar in
                                                                                                         (
        0.0,
        2.0,
    ),
    (model, solver) in AC_SOLVERS

    avr = ac_ex4vsa(; Iflim = 1.0, Spar = Spar)
    normal = input_simulation(build_ac_case(ac_ex4vsa()); model = model)
    sim = input_simulation(build_ac_case(avr); model = model, tspan = (0.0, 20.0))
    # The build keeps the operating point
    @test sim.status == PSID.BUILT
    @test sim.x0_init ≈ normal.x0_init
    @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
    _, Vf = get_field_voltage_series(read_results(sim), DC_UNIT)
    times, timer = ex4vsa_state(sim, :oel)
    # The states do not move before the limiter acts, so the delay has a closed form
    delay = 2.0 / (0.5 + Spar * (Vf[1] - 1.0))
    @test zero_crossing(times, timer) ≈ delay atol = 1e-9
    @test all(≈(Vf[1]; atol = 1e-6), Vf[times .< delay])
    @test Vf[end] ≈ limited_field_current(avr) atol = 1e-6
end

@testset "Test a line trip at the time of a takeover of EX4VSA" begin
    # The timer runs from -2 with the rate 0.5, so it is zero at 4 s
    avr = ac_ex4vsa(; Iflim = 1.0, Spar = 0.0, E_lim = (min = -50.0, max = 50.0))
    sim, V_ref = run_ex4vsa(
        avr,
        MassMatrixModel,
        Rodas5P(),
        (_, _, _) -> [BranchTrip(4.0, Line, "BUS 1-BUS 2-i_1")];
        tspan = (0.0, 8.0),
        abstol = 1e-10,
        reltol = 1e-10,
    )
    @test zero_crossing(ex4vsa_state(sim, :oel)...) ≈ 4.0 atol = 1e-9
    inputs = ac_network_inputs(sim, Returns(V_ref))
    # The trip acts too
    @test abs(inputs(4.0).Vt - inputs(4.0 - 1e-6).Vt) > 1e-3
    times = collect(0.0:0.05:8.0)
    _, Vf = get_field_voltage_series(read_results(sim), DC_UNIT; dt = times)
    x0, _ = ex4vsa_start(avr, inputs(0.0).Vt, Vf[1], inputs(0.0).Ifd)
    diagram = solve(
        ODEProblem(ac_diagram!, x0, (0.0, 8.0), (EX4VSA_MODEL, avr, inputs)),
        Rodas5P();
        abstol = 1e-10,
        reltol = 1e-10,
        tstops = [4.0],
        saveat = times,
        maxiters = 10^6,
    )
    @test maximum(abs, Vf .- getindex.(diagram.(times), 2)) < 1e-6
    @test maximum(abs, Vf .- Vf[1]) > 0.05
end

@testset "Test the limiter of EX4VSA after a voltage step, $changes, $(nameof(typeof(solver)))" for changes in
                                                                                                    (
        (Spar = 0.0,),
        (Spar = 2.0,),
        (; EX4VSA_NO_LAGS..., Spar = 2.0),
    ),
    (model, solver) in AC_SOLVERS

    avr = ac_ex4vsa(; changes...)
    sim, _ = run_ex4vsa(
        avr,
        model,
        solver,
        (unit, V_ref, _) -> [
            ControlReferenceChange(1.0, unit, :V_ref, V_ref + 0.05),
            ControlReferenceChange(30.0, unit, :V_ref, V_ref),
        ];
        tspan = (0.0, 60.0),
        abstol = 1e-8,
        reltol = 1e-8,
    )
    inputs = ac_network_inputs(sim, Returns(0.0))
    overcurrent(t) = inputs(t).Ifd - avr.Iflim
    times, timer = ex4vsa_state(sim, :oel)
    # The timer starts when the field current passes the limit, and the limiter acts when the
    # integral of the rate is 2
    t_limit = times[findfirst(>(-2.0 + 1e-9), timer) - 1]
    @test overcurrent(t_limit) ≈ 0.0 atol = 1e-6
    t_on = zero_crossing(times, timer, t_limit)
    grid = range(t_limit, t_on; length = 20001)
    rate = avr.f .+ avr.Spar .* overcurrent.(grid)
    @test step(grid) * (sum(rate) - (rate[1] + rate[end]) / 2) ≈ 2.0 atol = 1e-5
    iszero(avr.Spar) && @test t_on - t_limit ≈ 4.0 atol = 1e-7
    # The limiter holds the field current in the band below the limit, where the timer waits
    @test inputs(29.9).Ifd ≈ limited_field_current(avr) atol = 1e-4
    # The field current falls, the timer runs down from its value to zero, and the voltage
    # regulator is back
    k_down = findlast(k -> timer[k] > max(0.0, timer[k - 1] - 1e-9), 2:length(timer)) + 1
    t_down = times[k_down]
    @test overcurrent(t_down) ≈ avr.d atol = 1e-6
    @test zero_crossing(times, timer, t_down) ≈ t_down + timer[k_down] atol = 1e-7
    @test inputs(60.0).Vt ≈ inputs(0.0).Vt atol = 1e-3
end

@testset "Test EX4VSA against its diagram through a takeover" begin
    avr = ac_ex4vsa(; Oel_lim = (min = -1.0, max = 0.5))
    sim, V_ref = run_ex4vsa(
        avr,
        MassMatrixModel,
        Rodas5P(),
        (unit, V_ref, _) -> [
            ControlReferenceChange(1.0, unit, :V_ref, V_ref + 0.05),
            ControlReferenceChange(8.0, unit, :V_ref, V_ref),
        ];
        tspan = (0.0, 12.0),
        abstol = 1e-10,
        reltol = 1e-10,
    )
    inputs = ac_network_inputs(sim, t -> V_ref + pulse(1.0, 8.0, 0.05)(t))
    times = collect(0.0:0.05:12.0)
    _, Vf = get_field_voltage_series(read_results(sim), DC_UNIT; dt = times)
    start = inputs(0.0)
    x0, _ = ex4vsa_start(avr, start.Vt, Vf[1], start.Ifd)
    diagram = solve(
        ODEProblem(ac_diagram!, x0, (0.0, 12.0), (EX4VSA_MODEL, avr, inputs)),
        # An implicit method can take steps of almost zero while the timer is at its limit
        Tsit5();
        abstol = 1e-10,
        reltol = 1e-10,
        tstops = [1.0, 8.0],
        saveat = times,
        maxiters = 10^6,
    )
    @test SciMLBase.successful_retcode(diagram)
    @test maximum(abs, Vf .- getindex.(diagram.(times), 2)) < 1e-6
    limiting = [ex4vsa_signals(diagram(t), avr, inputs(t)).limiting for t in times]
    @test extrema(limiting) == (0.0, 1.0)
    @test limiting[end] == 0.0
end

# Without a takeover, a change of the timer itself does the same
@testset "Test a jump of the timer of EX4VSA, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in
                                                                             AC_SOLVERS
    avr = ac_ex4vsa()
    sim, _ = run_ex4vsa(
        avr,
        model,
        solver,
        (unit, V_ref, timer_ix) -> [
            ControlReferenceChange(1.0, unit, :V_ref, V_ref + 0.05),
            PerturbState(6.0, timer_ix, 2.2),
        ],
    )
    times, timer = ex4vsa_state(sim, :oel)
    @test all(<(0.0), timer[times .< 6.0])
    inputs = ac_network_inputs(sim, Returns(0.0))
    @test inputs(5.9).Ifd > avr.Iflim
    @test inputs(20.0).Ifd ≈ limited_field_current(avr) atol = 1e-6
end

@testset "Test the transfer function of the limiter of EX4VSA, $changes" for changes in (
    (;),
    EX4VSA_NO_LAGS,
)
    avr = ac_ex4vsa(; changes...)
    (; wrapper, ix, mass) = avr_block(avr)
    # The field current is in the band below its limit
    u0 = (V_ref = 1.2, Vt = 1.0, Ifd = 1.76)
    Vf0 = avr.G * avr.K2 * (u0.Ifd - avr.Iflim)
    x_diagram = [Vf0 / avr.G, Vf0, 0.2]
    x0 = ex4vsa_states(x_diagram, avr, u0)
    rates(x, u) = first(avr_rates(wrapper, ix, x, u[1], u[2], u[3]))
    @test maximum(abs, rates(x0, collect(u0))) < 1e-9
    A = PSID.ForwardDiff.jacobian(x -> rates(x, collect(u0)), x0)
    B = reduce(
        hcat,
        map(1:3) do k
            h = 1e-6 * (1:3 .== k)
            (rates(x0, collect(u0) .+ h) .- rates(x0, collect(u0) .- h)) ./ 2e-6
        end,
    )
    for ω in exp10.(range(-2, 3; length = 20))
        s = im * ω
        G = (s * LinearAlgebra.Diagonal(mass) - A) \ B
        expected = ex4vsa_transfer(s, avr, x_diagram, u0)
        @test G[2, :] ≈ [expected.V_ref, expected.Vt, expected.Ifd] rtol = 1e-6
    end
end
