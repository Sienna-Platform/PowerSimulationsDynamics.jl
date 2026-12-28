"""
Compensation of the exciter with the current of the generator.
"""

include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

const UNIT = "generator-102-1"

# The signal of a stabilizer goes to the output of this regulator, and the compensation to its input
avr_output_signal() = ESST1A(;
    UEL_flags = 1,
    PSS_flags = 2,
    Tr = 0.01,
    Vi_lim = (-5.0, 5.0),
    Tc = 1.0,
    Tb = 10.0,
    Tc1 = 0.0,
    Tb1 = 0.0,
    Ka = 100.0,
    Ta = 0.02,
    Va_lim = (min = -20.0, max = 20.0),
    Vr_lim = (min = -20.0, max = 20.0),
    Kc = 0.0,
    Kf = 0.0,
    Tf = 0.1,
    K_lr = 0.0,
    I_lr = 0.0,
)
avr_integral() = avr_esst4c(; K_pr = 5.0, K_ir = 3.0, Ta = 0.01)

# Case, exciter, and the voltage error that the exciter needs at rest
no_error(_) = 0.0
const COMPENSATED_CASES = (
    ("HYGOV", _ -> avr_integral(), no_error),
    ("ST6B", identity, no_error),
    (
        "HYGOV",
        _ -> avr_output_signal(),
        results -> last(get_state_series(results, (UNIT, :Va)))[end] / 100.0,
    ),
)

# Voltage of the bus, and voltage that the exciter controls minus its reference and the error at rest
function compensated_run(model, solver, (case, exciter, get_error), R_comp, X_comp)
    sys = threebus_case(case; exciter, R_comp, X_comp)
    sim = threebus_simulation(sys; model, tspan = (0.0, 40.0))
    @test sim.status == PSID.BUILT
    @test start_residual(sim) < 1e-8
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.1) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    V = last(get_voltage_magnitude_series(results, 102))
    unit = get_component(DynamicGenerator, sys, UNIT)
    base = PSY.get_base_power(unit) / PSY.get_base_power(sys)
    P = last(get_activepower_series(results, UNIT))[end] / base
    Q = last(get_reactivepower_series(results, UNIT))[end] / base
    V_c = abs(V[end] - complex(R_comp, X_comp) * (P - im * Q) / V[end])
    V_ref = PSY.get_V_ref(PSY.get_excitation_system_dynamics(unit))
    # At rest the field voltage is the field current, so the series has the compensation too
    @test last(get_field_voltage_series(results, UNIT))[end] ≈
          last(get_field_current_series(results, UNIT))[end] atol = 1e-2
    return V, V_ref - V_c - get_error(results)
end

@testset "The exciter controls the compensated voltage, $model, $(case[1]) $k" for (
        model,
        solver,
    ) in (
        (ResidualModel, IDA()),
        (MassMatrixModel, Rodas4()),
    ),
    (k, case) in enumerate(COMPENSATED_CASES)

    V_0, error = compensated_run(model, solver, case, 0.0, 0.0)
    @test abs(error) < 1e-4
    for (R_comp, X_comp) in ((0.0, -0.05), (0.01, 0.04))
        V, error = compensated_run(model, solver, case, R_comp, X_comp)
        @test abs(error) < 1e-4
        @test abs(V[end] - V_0[end]) > 1e-3
    end
end

@testset "The set points in the system hold the start with compensation, $model" for model in
                                                                                     (
    ResidualModel,
    MassMatrixModel,
)
    sys = threebus_case("HYGOV"; exciter = _ -> avr_integral(), X_comp = -0.05)
    sim = threebus_simulation(sys; model)
    restarted = Simulation(
        model,
        sys,
        mktempdir(),
        (0.0, 1.0);
        initialize_simulation = false,
        initial_conditions = PSID.get_initial_conditions(sim),
    )
    @test restarted.status == PSID.BUILT
    @test start_residual(restarted) < 1e-8
end

@testset "A fixed field voltage does not change with the compensation" begin
    sys = threebus_case("HYGOV"; exciter = _ -> AVRFixed(0.0), X_comp = -0.05)
    sim = threebus_simulation(sys)
    @test sim.status == PSID.BUILT
    @test start_residual(sim) < 1e-8
end

@testset "The sparse Jacobian has the compensation" begin
    sys = threebus_case("HYGOV"; exciter = _ -> avr_integral(), X_comp = -0.05)
    sim = threebus_simulation(sys; model = MassMatrixModel)
    runs = map((false, true)) do sparse
        Matrix(PSID.get_jacobian(MassMatrixModel, sim.inputs, sim.x0_init, sparse).Jv)
    end
    @test runs[1] ≈ runs[2]
end
