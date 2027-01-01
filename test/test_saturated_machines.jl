"""
Machines GENTPJ and GENQEC, which have saturated inductances.
"""

include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

const NO_SAT_DYR = "ThreeBus_GENROU_NO_SAT.dyr"

@testset "GENQEC without saturation agrees with GENROU of PSS/E" begin
    function to_genqec(m)
        fields = (:R, :Xl, :Td0_p, :Td0_pp, :Tq0_p, :Tq0_pp, :Xd, :Xq, :Xd_p, :Xq_p, :Xd_pp)
        data = (; (x => getproperty(PSY, Symbol(:get_, x))(m) for x in fields)...)
        return GENQEC(; data..., Xq_pp = data.Xd_pp, Se = (0.0, 0.0))
    end
    sim =
        threebus_simulation(threebus_case("GENROU"; dyr = NO_SAT_DYR, machine = to_genqec))
    @test execute!(sim, IDA(); dtmax = 0.005, saveat = 0.005) == PSID.SIMULATION_FINALIZED
    M = get_csv_data(
        joinpath(TEST_FILES_DIR, "benchmarks/psse/GENROU/TEST_GENROU_NO_SAT.csv"),
    )
    _, δ = get_state_series(read_results(sim), ("generator-102-1", :δ))
    @test LinearAlgebra.norm(rad2deg.(δ) - M[:, 2], Inf) < 1.0
end

@testset "$name starts at rest and settles, $model" for (name, build) in SATURATED_MACHINES,
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas4()))

    sys = threebus_case("GENROU"; dyr = NO_SAT_DYR, machine = _ -> build())
    sim = threebus_simulation(sys; model)
    @test sim.status == PSID.BUILT
    @test start_residual(sim) < 1e-9
    @test is_stable(small_signal_analysis(sim))
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    _, δ = get_state_series(results, ("generator-102-1", :δ))
    @test abs(δ[end] - δ[end - 100]) < 5e-2
    _, Ifd = get_field_current_series(results, "generator-102-1")
    _, Vf = get_field_voltage_series(results, "generator-102-1")
    @test isapprox(Ifd[1], Vf[1]; atol = 1e-8)
    _, P = get_activepower_series(results, "generator-102-1")
    @test isapprox(P[1], P[50]; atol = 1e-6)
end

# Saturation function of OpenIPSL (BSD-3)
function openipsl_saturation(u, S1, S2)
    a = sqrt(S1 / (S2 * 1.2))
    A = 1.2 + 0.2 / (a - 1)
    return u <= A ? 0.0 : S2 * 1.2 * (a - 1)^2 / 0.04 * (u - A)^2 / u
end

@testset "GENTPJ has the equations of OpenIPSL" begin
    d = ROUND_ROTOR_DATA
    machine = GENTPJ(; d..., Kis = 0.03)
    # Any fluxes: the states of the machine do not have to be at rest
    eq_p, ed_p, eq_pp, ed_pp, Sat = states = (1.1, 0.3, 0.95, 0.45, 0.12)
    V_dq = (0.35, 0.92)
    id, iq, τ = PSID._stator_currents(machine, states, V_dq)
    dsat, qsat = 1 + Sat, 1 + d.Xq / d.Xd * Sat
    # The flux of OpenIPSL in the q axis has the opposite sign
    ψd = eq_pp - ((d.Xd_pp - d.Xl) / dsat + d.Xl) * id
    ψq = -ed_pp - ((d.Xq_pp - d.Xl) / qsat + d.Xl) * iq
    @test V_dq[1] ≈ -ψq - d.R * id atol = 1e-12
    @test V_dq[2] ≈ ψd - d.R * iq atol = 1e-12
    @test τ ≈ ψd * iq - ψq * id atol = 1e-12
    Eq1 = (-eq_pp * (d.Xd - d.Xd_p) + eq_p * (d.Xd - d.Xd_pp)) / (d.Xd_p - d.Xd_pp)
    Ed1 = (-ed_pp * (d.Xq - d.Xq_p) + ed_p * (d.Xq - d.Xq_pp)) / (d.Xq_p - d.Xq_pp)
    @test PSID._machine_field_current(machine, states, id) ≈ dsat * Eq1 atol = 1e-12
    dampers = PSID._damper_derivatives(machine, states, id, iq)
    @test dampers[1] ≈ -qsat * Ed1 atol = 1e-12
    @test dampers[2] ≈ -dsat * (eq_pp - eq_p) - id * (d.Xd_p - d.Xd_pp) atol = 1e-12
    @test dampers[3] ≈ qsat * (ed_p - ed_pp) + iq * (d.Xq_p - d.Xq_pp) atol = 1e-12
    flux = hypot(V_dq[2] + iq * d.R + id * d.Xl, V_dq[1] + id * d.R - iq * d.Xl)
    @test PSID._saturation(machine, PSID._saturating_flux(machine, V_dq, id, iq)) ≈
          openipsl_saturation(flux + 0.03 * hypot(id, iq), d.Se...) atol = 1e-9
end

# Q. Wang, "GENQEC Generator Dynamic Model Specification", equation 4
@testset "The field current of GENQEC agrees with its specification" begin
    d = ROUND_ROTOR_DATA
    machine = GENQEC(; d..., Kw = 0.1)
    Sat, i_d, i_q, V_q = 0.2, 0.5, 0.7, 0.9
    eq_p = V_q + d.R * i_q + (d.Xl + (d.Xd_p - d.Xl) / (1 + Sat)) * i_d
    states = (eq_p, 0.0, eq_p - (d.Xd_p - d.Xl) / (1 + Sat) * i_d, 0.0, Sat)
    current = (1 + Sat) * (V_q + d.R * i_q) + d.Xd * i_d + Sat * d.Xl * i_d
    @test PSID._machine_field_current(machine, states, i_d) ≈ current / (1 - 0.1 * i_d) atol =
        1e-12
end

@testset "Reactances in the wrong order stop the build" begin
    bad = GENTPJ(; ROUND_ROTOR_DATA..., Xd_pp = 0.3)
    @test_throws IS.ConflictingInputsError PSID._check_machine_parameters("g", bad)
end
