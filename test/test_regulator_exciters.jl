"""
Exciters ESAC7C, ESST4C and REXS.
"""

include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

const AVR_UNIT = "generator-102-1"

integral_gain(avr::Union{ESAC7C, ESST4C}) = PSY.get_K_ir(avr)
integral_gain(avr::REXS) = PSY.get_K_vi(avr)

@testset "$name starts at rest and holds the voltage, $model" for (name, build) in
                                                                  REGULATOR_EXCITERS,
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas4()))

    avr = build()
    sim = threebus_simulation(threebus_case("HYGOV"; exciter = _ -> avr); model)
    @test sim.status == PSID.BUILT
    @test start_residual(sim) < 1e-9
    @test is_stable(small_signal_analysis(sim))
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-7, saveat = 0.05) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    _, V = get_voltage_magnitude_series(results, 102)
    # With an integral part, the voltage comes back to its first value
    @test abs(V[end] - V[1]) < (iszero(integral_gain(avr)) ? 2e-2 : 2e-3)
    _, Vf = get_field_voltage_series(results, AVR_UNIT)
    _, Ifd = get_field_current_series(results, AVR_UNIT)
    @test isapprox(Vf[1], Ifd[1]; atol = 1e-8)
    @test isapprox(Vf[end], Ifd[end]; atol = 2e-2)
end

# Rotor angle and field voltage after a line trip
function trip_response(avr)
    sim = threebus_simulation(threebus_case("HYGOV"; exciter = _ -> avr))
    @test execute!(sim, IDA(); abstol = 1e-9, reltol = 1e-8, saveat = 0.05) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    return last(get_state_series(results, (AVR_UNIT, :δ))),
    last(get_field_voltage_series(results, AVR_UNIT))
end

function test_same_response(new, old, tolerance)
    for (a, b) in zip(trip_response(new), trip_response(old))
        @test LinearAlgebra.norm(a - b, Inf) < tolerance
    end
end

@testset "ESST4C without its new blocks agrees with ESST4B" begin
    old = ESST4B(;
        REGULATOR_DATA..., Ta = 0.02, K_pm = 1.0, K_im = 0.0, Vm_lim = WIDE_LIMITS,
        Kg = 0.0,
        Kp = 6.0, Ki = 0.5, VB_max = 8.0, Kc = 0.1, Xl = 0.05, thetap = 10.0,
    )
    new = avr_esst4c(; Va_lim = WIDE_LIMITS, Ki = 0.5, Xl = 0.05, thetap = 10.0)
    test_same_response(new, old, 1e-4)
end

@testset "REXS with one regulator agrees with ESAC7C" begin
    new = avr_rexs(;
        K_vp = 20.0, K_vi = 10.0, Ta = 0.0, Kh = 1.0, Kf = 0.0, Vr_lim = WIDE_LIMITS,
    )
    old = avr_esac7c(; K_ia = 0.0, Kc = 0.1, Kd = 0.4, Kl = 1e6, VFE_max = 1e6)
    test_same_response(new, old, 1e-3)
end

@testset "ESAC7C without its inner feedback agrees with ESAC8B" begin
    # The amplifier of ESAC8B has a lag, so its time constant is small here
    old = ESAC8B(;
        Tr = 0.01, Kp = 20.0, Ki = 10.0, Kd = 1.0, Td = 0.05, Ka = 5.0, Ta = 1e-5,
        Vr_lim = WIDE_LIMITS, ROTATING_DATA...,
    )
    new = avr_esac7c(;
        K_dr = 1.0, T_dr = 0.05, K_ia = 0.0, K_f2 = 0.0, Kc = 0.0, Kd = 0.0, Kl = 1e6,
        Va_lim = WIDE_LIMITS, VFE_max = 1e6, VE_min = -100.0,
    )
    test_same_response(new, old, 2e-3)
end

# Wrapper of a unit with this exciter, its states and inner variables at the start
function exciter_block(avr)
    sim = threebus_simulation(threebus_case("HYGOV"; exciter = _ -> avr))
    @test sim.status == PSID.BUILT
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, AVR_UNIT)
    states = sim.x0_init[PSID.get_ix_range(wrapper)]
    V = get_voltage_phasor(sim, 102)
    inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.VR_gen_var], inner_vars[PSID.VI_gen_var] = reim(V)
    I = PSID._terminal_current(states, inner_vars, wrapper)
    return wrapper, states, inner_vars, V, I
end

function get_voltage_phasor(sim, bus)
    ix = PSID.get_lookup(sim.inputs)[bus]
    return complex(sim.x0_init[ix], sim.x0_init[ix + PSID.get_bus_count(sim.inputs)])
end

@testset "Supply of the field current regulator of ESAC7C" begin
    supply(avr, V_FE, Efd, (wrapper, states, inner_vars)) =
        PSID._regulator_supply(avr, V_FE, Efd, states, inner_vars, wrapper)
    data = (Kp = 5.0, Ki = 0.5, Xl = 0.05, thetap = 10.0, Kc1 = 0.2)
    block = exciter_block(avr_esac7c())
    V, I = block[4:5]
    V_E =
        abs(5.0 * cis(deg2rad(10.0)) * V + im * (0.5 + 5.0 * cis(deg2rad(10.0)) * 0.05) * I)
    V_FE = 3.0
    @test 0.2 * V_FE / V_E < 0.433
    V_B = V_E - 0.577 * 0.2 * V_FE
    @test supply(avr_esac7c(; data...), V_FE, 2.0, block) ≈ V_B
    @test supply(avr_esac7c(; data..., VB_max = 4.0), V_FE, 2.0, block) == 4.0
    @test supply(avr_esac7c(; data..., SW1_Flag = 2), V_FE, 2.0, block) ≈
          5.0 - 0.577 * 0.2 * V_FE
    @test supply(avr_esac7c(; data..., SW2_Flag = 2, Kr = 1.5), V_FE, 2.0, block) == 3.0
    @test supply(avr_esac7c(), V_FE, 2.0, block) == 1.0
end

@testset "Limits and compounding of REXS" begin
    limits = (min = -2.0, max = 4.0)
    scaled(avr) = PSID._scale_limits(avr, limits, 0.9, 2.0, 0.3)
    @test scaled(avr_rexs()) == (-2.0, 4.0)
    @test collect(scaled(avr_rexs(; F_1imf = 0.5))) ≈ 0.95 .* [-2.0, 4.0]
    # Ke = 1.0, Kd = 0.4, and the saturation factor is 0.3 / 2.0
    @test collect(scaled(avr_rexs(; F_1imf = 0.5, limit_flag = 1))) ≈
          0.95 * (1.0 + 0.4 + 0.15) .* [-2.0, 4.0]

    wrapper, states, inner_vars, _, I = exciter_block(avr_rexs())
    signal(avr) = PSID._current_compounding(avr, states, inner_vars, wrapper)
    @test signal(avr_rexs()) == 0.0
    @test signal(avr_rexs(; Xc = 0.2, VC_max = 10.0)) ≈ 0.2 * abs(I)
    @test signal(avr_rexs(; Xc = 0.2, VC_max = 0.01)) == 0.01
end

@testset "The field current of the exciter limits its voltage" begin
    avr = avr_esac7c(; Kd = 0.0)
    V_FE, Sx = PSID._exciter_field_current(avr, 4.0, 1.0)
    @test V_FE ≈ 4.0 * 1.0 + Sx
    # The data gives the factor 0.2 at 4.0, and the model uses its product with the voltage
    @test Sx ≈ 4.0 * 0.2
    # Above the limit, the voltage goes down also with the largest regulator output
    avr = avr_esac7c(; VFE_max = V_FE - 0.5, Kd = 0.0)
    inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.Xad_Ifd_var] = 1.0
    states = (1.0, 0.0, 0.0, 20.0, 4.0, V_FE)
    rates, _ = PSID._exciter_rates(avr, states, 1.0, 1.0, nothing, inner_vars, nothing)
    @test rates[4] < 0.0
end

@testset "Data that the exciters refuse: $message" for (avr, message) in (
    (avr_esac7c(; SW1_Flag = 3), "SW1_Flag = 3"),
    (avr_esac7c(; SW2_Flag = 2, Kr = 0.0), "supply of the field current regulator"),
    (avr_esst4c(; K_pm = 0.0), "K_pm or K_im above zero"),
    (avr_rexs(; feedback_flag = 5), "feedback_flag = 5"),
    (avr_rexs(; Se = (0.0, 0.2)), "saturation points"),
)
    sim = Simulation(
        ResidualModel,
        threebus_case("HYGOV"; exciter = _ -> avr),
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.AboveMaxLevel,
    )
    @test sim.status == PSID.BUILD_FAILED
    @test occursin(message, event_log(sim))
end
