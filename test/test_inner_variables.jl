"""
Test that each device computes its inner variables before a block reads them, so an evaluation of
the model depends only on the states and not on the evaluation before it.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))

const TORQUE_MACHINES = Dict(
    "OneDOneQMachine" => machine_oneDoneQ,
    "SauerPaiMachine" => machine_sauerpai,
    "MarconatoMachine" => machine_marconato,
    "SimpleMarconatoMachine" => machine_simple_marconato,
    "AndersonFouadMachine" => machine_anderson,
    "SimpleAFMachine" => machine_simple_anderson,
    "RoundRotorExponential" => machine_genrou,
    "RoundRotorQuadratic" => () -> psse_controls("GENROU/ThreeBus_GENROU.dyr").machine,
    "SalientPoleQuadratic" => () -> psse_controls("GENSAL/ThreeBus_GENSAL.dyr").machine,
    "SalientPoleExponential" =>
        () -> psse_controls("GENSAE/ThreeBus_GENSAE.dyr").machine,
)

# Controls that read the electric torque
const TORQUE_CONTROLS = Dict(
    "DEGOV1" =>
        () -> (
            tg = psse_controls("DEGOV1/ThreeBus_DEGOV1_nodelay_flag1.dyr").tg,
        ),
    "PIDGOV" =>
        () -> (
            tg = psse_controls("PIDGOV/ThreeBus_PIDGOV_PowerFlag.dyr").tg,
        ),
    "WPIDHY" =>
        () -> (
            tg = psse_controls("WPIDHY/ThreeBus_WPIDHY.dyr").tg,
        ),
    "IEEEST" => () -> (pss = pss_input(; input_code = 3, A1 = 0.05, A3 = 0.05),),
    "PSS2A" => () -> (pss = PSY.PSS2A(; DUAL_INPUT_PSS...),),
    "PSS2B" => () -> (pss = PSY.PSS2B(; DUAL_INPUT_PSS..., PSS2B_DATA...),),
    "PSS2C" =>
        () -> (pss = PSY.PSS2C(; DUAL_INPUT_PSS..., PSS2B_DATA..., PSS2C_DATA...),),
)

@testset "Test the electric torque of $machine with $control" for (control, data) in
                                                                  TORQUE_CONTROLS,
    (machine, build) in TORQUE_MACHINES

    # Every control with one machine, and every machine with one control
    machine == "SauerPaiMachine" || control == "PIDGOV" || continue
    sim = input_simulation(build_controls_case(; machine = build(), data()...))
    @test sim.status == PSID.BUILT
    # Away from the operating point, which is a breakpoint of the gate curve of PIDGOV
    x = sim.x0_init .+ 1e-3
    @test residual_from(sim, x, NaN) == residual_from(sim, x, 0.0)
    @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-8
    jacobian = PSID.get_jacobian(ResidualModel, sim.inputs, x, false)
    jacobian(jacobian.Jv, x, sim.inputs, 0.0)
    @test maximum(abs, jacobian.Jv .- difference_jacobian(sim, x)) < 1e-4
end

@testset "Test that the controls read the torque of $machine" for (machine, build) in
                                                                  TORQUE_MACHINES
    sim = input_simulation(
        build_controls_case(; machine = build(), TORQUE_CONTROLS["PIDGOV"]()...),
    )
    x = sim.x0_init .+ 1e-2
    model = ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)
    model(similar(x), zero(x), x, nothing, 0.0)
    unit = only(PSID.get_dynamic_injectors(sim.inputs))
    inner_vars = model.cache.inner_vars[PSID.get_inner_vars_index(unit)]
    controls = Int.([PSID.τe_var, PSID.Pe_var])
    values = inner_vars[controls]
    inner_vars[controls] .= NaN
    states = x[PSID.get_ix_range(unit)]
    PSID._update_inner_vars!(states, similar(states), 1.0, inner_vars, unit)
    @test inner_vars[controls] ≈ values rtol = 1e-12
end

@testset "Test the electric torque of the classic machine" begin
    # The classic machine has no field winding, so it has no AVR and no stabilizer
    for governor in ("DEGOV1", "PIDGOV", "WPIDHY")
        sys = build_controls_case(;
            machine = machine_classic(),
            avr = avr_none(),
            TORQUE_CONTROLS[governor]()...,
        )
        sim = input_simulation(sys)
        @test sim.status == PSID.BUILT
        x = sim.x0_init .+ 1e-3
        @test residual_from(sim, x, NaN) == residual_from(sim, x, 0.0)
    end
end

@testset "Test that the inverters read no old inner variables" begin
    for name in keys(INPUT_CASES)
        sim = input_simulation(build_input_case(name))
        x = sim.x0_init .+ 1e-3
        @test residual_from(sim, x, NaN) == residual_from(sim, x, 0.0)
    end
end
