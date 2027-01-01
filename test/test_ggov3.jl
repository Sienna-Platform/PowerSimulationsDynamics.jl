"""
Governor GGOV3, which is GGOV1 with more blocks.
"""

include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

const GOV_UNIT = "generator-102-1"
const GOV_DATA = (T_rate = 0.0, Ld_ref = 1.1, Ka = 10.0, Dm = 0.0)

function governor_run(governor; solver = IDA(), model = ResidualModel, tspan = (0.0, 20.0))
    sys = threebus_case("HYGOV"; governor = _ -> governor)
    sim = threebus_simulation(sys; model, tspan)
    @test sim.status == PSID.BUILT
    @test start_residual(sim) < 1e-9
    @test is_stable(small_signal_analysis(sim))
    @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-8, saveat = 0.05) ==
          PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

@testset "GGOV3 without its new blocks agrees with GGOV1, $name" for (name, data) in (
    "power droop" => (; fuel_flag = 0),
    "speed in the fuel flow" => (; Dm = -1.0),
    "valve droop and damping" => (; Rselect = -1, Dm = 0.5, T_rate = 120.0, db = 2e-4),
)
    old = governor_run(tg_ggov1(; GOV_DATA..., data...))
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas4()))
        new = governor_run(tg_ggov3(; GOV_DATA..., data...); model, solver)
        for value in (
            r -> get_mechanical_torque_series(r, GOV_UNIT),
            r -> get_state_series(r, (GOV_UNIT, :ω)),
            r -> get_state_series(r, (GOV_UNIT, :δ)),
        )
            @test LinearAlgebra.norm(last(value(new)) - last(value(old)), Inf) < 2e-4
        end
    end
end

@testset "Filter for the speed of GGOV3" begin
    filter = tg_ggov3(;
        speed_band = (min = -0.001, max = 0.002),
        band_gain = 0.5,
        speed_lim = (min = -0.01, max = 0.02),
    )
    see(Δω) = PSID._filtered_speed(filter, Δω)
    @test see(0.0) == 0.0
    @test see(0.001) ≈ 0.0005
    @test see(0.004) ≈ 0.001 + 0.002
    @test see(-0.003) ≈ -0.0005 - 0.002
    @test see(1.0) ≈ 0.02
    @test see(-1.0) ≈ -0.01
    # Two limits of zero are no limits
    @test PSID._filtered_speed(tg_ggov3(), 1.0) == 1.0
end

@testset "The supervisory control of GGOV3 brings the power back, $model" for (
    model,
    solver,
) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas4()),
)
    governor = tg_ggov3(;
        GOV_DATA...,
        speed_band = (min = -2e-4, max = 2e-4),
        Tcd = 5.0,
        Tbd = 15.0,
        Ki_mw = 0.01,
    )
    results = governor_run(governor; model, solver, tspan = (0.0, 200.0))
    τ = last(get_mechanical_torque_series(results, GOV_UNIT))
    P = last(get_activepower_series(results, GOV_UNIT))
    @test isapprox(τ[1], P[1]; atol = 1e-6)
    @test isapprox(P[end], P[1]; atol = 2e-3)
end

@testset "GGOV3 refuses data: $message" for (data, message) in (
    (T_eng = 0.04,) => "T_eng = 0",
    (speed_band = (min = 1e-4, max = 2e-4),) => "speed_band around zero",
    (Tcd = 1.0,) => "Tbd > 0",
)
    sys = threebus_case("HYGOV"; governor = _ -> tg_ggov3(; GOV_DATA..., data...))
    sim = Simulation(
        ResidualModel,
        sys,
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.AboveMaxLevel,
    )
    @test sim.status == PSID.BUILD_FAILED
    @test occursin(message, event_log(sim))
end
