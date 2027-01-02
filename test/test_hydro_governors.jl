"""
Governors HYG3, HYGOV4 and HYGOVR, which have the same gate servo and turbine.
"""

include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

const HYDRO_UNIT = "generator-102-1"

@testset "HYG3 with the data of a HYGOV agrees with PSS/E" begin
    function to_hyg3(tg)
        r, Tr = PSY.get_R_SMALL(tg), PSY.get_Tr(tg)
        return tg_hyg3(;
            Kg = 1.0 / PSY.get_Tg(tg),
            Tp = 0.0,
            V_lim = (min = -1.0, max = 1.0),
            G_lim = PSY.get_gate_position_limits(tg),
            Tw = PSY.get_Tw(tg),
            At = PSY.get_At(tg),
            q_nl = PSY.get_q_nl(tg),
            D_turb = PSY.get_D_T(tg),
            gate_curve = IS.XY_COORDS[],
            R_gate = PSY.get_R_BIG(tg),
            Td = PSY.get_Tf(tg),
            K1 = 0.0,
            K2 = 1.0 / r,
            Ki = 1.0 / (r * Tr),
        )
    end
    sim = threebus_simulation(threebus_case("HYGOV"; governor = to_hyg3))
    @test execute!(sim, IDA(); dtmax = 0.005, saveat = 0.005) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    M = get_csv_data(joinpath(TEST_FILES_DIR, "benchmarks/psse/HYGOV/HYGOV_RESULTS.csv"))
    δ = last(get_state_series(results, (HYDRO_UNIT, :δ)))
    ω = last(get_state_series(results, (HYDRO_UNIT, :ω)))
    @test LinearAlgebra.norm(δ - deg2rad.(M[:, 3]), Inf) < 1e-2
    @test LinearAlgebra.norm(ω - M[:, 4] .- 1.0, Inf) < 1e-3
end

@testset "$name moves the gate by its droop" for (name, build) in HYDRO_GOVERNORS
    # The unit starts near its maximum power, so the step goes down
    step = -0.004
    sys = threebus_case("HYGOV"; governor = _ -> build())
    sim = threebus_simulation(sys)
    @test sim.status == PSID.BUILT
    @test start_residual(sim) < 1e-9
    @test is_stable(small_signal_analysis(sim))
    # The start of the simulation above gives the reference to the governor
    device = get_component(DynamicGenerator, sys, HYDRO_UNIT)
    P_ref = PSY.get_P_ref(PSY.get_turbine_governor_dynamics(device))
    event = ControlReferenceChange(1.0, device, :P_ref, P_ref + step)
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas4()))
        sim = threebus_simulation(sys; tspan = (0.0, 800.0), model, event)
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-7, saveat = 0.5) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        _, gate = get_state_series(results, (HYDRO_UNIT, :x_gate))
        _, τ = get_mechanical_torque_series(results, HYDRO_UNIT)
        _, P = get_activepower_series(results, HYDRO_UNIT)
        droop = name == "HYG3, electrical droop" ? P[end] - P[1] : gate[end] - gate[1]
        @test isapprox(droop, step / 0.05; rtol = 1e-2)
        # The machine has no resistance
        @test isapprox(τ[1], P[1]; atol = 1e-6)
        @test isapprox(τ[end], P[end]; atol = 1e-4)
    end
end

@testset "The gate of HYGOV4 meets its two droops" begin
    # A change of the gate meets both droops, and only the permanent one after a time
    input, rates = PSID._hydro_control(tg_hygov4(), (0.5,), 0.6, 0.03, 0.001, 0.0)
    @test input ≈ 0.03 - 0.001 - 0.05 * 0.6 - 0.4 * 0.1
    @test rates[1] ≈ 0.1
end

@testset "Curve of the gate" begin
    curve = PSID._complete_gate_curve(tg_hyg3(), "g")
    @test Tuple.(curve) == [(0.0, 0.0), (0.1, 0.0), (0.5, 0.6), (0.9, 0.95), (1.0, 1.0)]
    points = PSY.get_gate_curve(tg_hyg3())
    for gate in (0.2, 0.5, 0.7, 0.95, 1.1)
        power = PSID._get_gate_power(points, gate)
        @test power == PSID._get_gate_power(curve, gate)
        @test PSID._get_gate(curve, power) ≈ gate atol = 1e-12
    end
    @test PSID._get_gate_power(points, 0.05) == 0.0
    @test PSID._get_gate_power(points, 0.7) ≈ 0.775
    @test PSID._get_gate_power(IS.XY_COORDS[], 0.3) ≈ 0.3
    # On a flat last segment, the gate is the first one with the power.
    flat = PSID._complete_gate_curve(tg_hyg3(; gate_curve = [(x = 0.8, y = 1.0)]), "g")
    for power in (1.0, nextfloat(1.0))
        @test PSID._get_gate(flat, power) == 0.8
    end
    @test PSID._get_gate_power([(x = 1.2, y = 0.9)], 0.6) ≈ 0.45
    @test @allocated(PSID._get_gate_power(points, 0.7)) == 0
end

@testset "The hydro governors refuse data: $message" for (governor, message) in (
    tg_hyg3(; gate_curve = [(x = 0.5, y = 0.6), (x = 0.4, y = 0.7)]) => "increasing gates",
    tg_hygovr(; Tw = 0.0) => "Tw > 0",
    tg_hyg3(; Tf = 0.0) => "Tf > 0",
    tg_hygov4(; Tg = 0.0) => "Tg > 0",
)
    sim = Simulation(
        ResidualModel,
        threebus_case("HYGOV"; governor = _ -> governor),
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.AboveMaxLevel,
    )
    @test sim.status == PSID.BUILD_FAILED
    @test occursin(message, event_log(sim))
end
