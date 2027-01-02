"""
Stabilizers with two inputs, and STAB1 with the same blocks. These tests check the equations against
the block diagrams.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))

# The last stages differ from one, so each of them has an effect
const DUAL_INPUT_MODELS = Dict(
    "PSS2A" => (; changes...) -> PSS2A(; DUAL_INPUT_PSS..., changes...),
    "PSS2B" =>
        (; changes...) -> PSS2B(;
            DUAL_INPUT_PSS...,
            PSS2B_DATA...,
            T10 = 0.3,
            T11 = 0.05,
            changes...,
        ),
    "PSS2C" =>
        (; changes...) -> PSS2C(;
            DUAL_INPUT_PSS...,
            PSS2B_DATA...,
            PSS2C_DATA...,
            T10 = 0.3,
            T11 = 0.05,
            T12 = 0.2,
            T13 = 0.04,
            changes...,
        ),
)

# Each change bypasses one block or adds it, and gives the states of the blocks without effect
const DUAL_INPUT_VARIANTS = (
    ((;), [3, 5]),
    ((T7 = 0.0,), [3, 5, 6]),
    ((T6 = 0.1, Tw4 = 2.0), Int[]),
    ((Tw2 = 0.0, T6 = 0.1), [2, 5]),
    ((M_rtf = 0, N_rtf = 0), [3, 5, 7, 8, 9, 10, 11]),
    ((Tw2 = 0.0, T7 = 0.0, M_rtf = 0, N_rtf = 0), [2, 3, 5, 6, 7, 8, 9, 10, 11]),
    ((T7 = 0.0, M_rtf = 2, N_rtf = 4), [3, 5, 6]),
    ((T1 = 0.0, T2 = 0.0), [3, 5, 15]),
    ((T3 = 0.0, T4 = 0.0), [3, 5, 16]),
    # Without its filter, the model does not use T8 and T9
    ((M_rtf = 0, N_rtf = 1, T9 = 0.0), [3, 5, 7, 8, 9, 10, 11]),
    ((M_rtf = 5, N_rtf = 0, T9 = 0.0), [3, 5, 7, 8, 9, 10, 11]),
)

# Fields of the lead-lag blocks of each stabilizer
const LEAD_LAGS = Dict(
    "PSS2A" => ((:T1, :T2), (:T3, :T4)),
    "PSS2B" => ((:T1, :T2), (:T3, :T4), (:T10, :T11)),
    "PSS2C" => ((:T1, :T2), (:T3, :T4), (:T10, :T11), (:T12, :T13)),
)

last_stages(s, ::PSS2A) = 1.0
last_stages(s, pss::PSS2B) = (1 + s * pss.T10) / (1 + s * pss.T11)
last_stages(s, pss::PSS2C) =
    (1 + s * pss.T10) / (1 + s * pss.T11) * (1 + s * pss.T12) / (1 + s * pss.T13)

# Transfer functions of the diagram from the two inputs to the output
function dual_input_transfer(s, pss)
    washout(T) = iszero(T) ? 1.0 : s * T / (1 + s * T)
    filter = iszero(pss.M_rtf) ? 1.0 : (1 + s * pss.T8) / (1 + s * pss.T9)^pss.M_rtf
    filter = filter^pss.N_rtf
    gain =
        pss.Ks1 * (1 + s * pss.T1) / (1 + s * pss.T2) * (1 + s * pss.T3) /
        (1 + s * pss.T4) * last_stages(s, pss)
    first_input = washout(pss.Tw1) * washout(pss.Tw2) / (1 + s * pss.T6)
    second_input = washout(pss.Tw3) * washout(pss.Tw4) * pss.Ks2 / (1 + s * pss.T7)
    return [gain * filter * first_input, gain * (pss.Ks3 * filter - 1) * second_input]
end

# Rates of the states `x` and output, for the speed deviation and the electric power in `u`
function dual_input_rates(wrapper, x, u)
    pss = PSY.get_power_system_stabilizer_dynamics(wrapper)
    ix = PSID.get_local_state_ix(wrapper, typeof(pss))
    n = length(PSID.get_ix_range(wrapper))
    T = promote_type(eltype(x), eltype(u))
    device_states, output = zeros(T, n), zeros(T, n)
    inner_vars = zeros(T, PSID.GEN_INNER_VARS_SIZE)
    device_states[ix] = x
    device_states[only(PSID.get_input_port_ix(wrapper, typeof(pss)))] = 1.0 + u[1]
    inner_vars[PSID.Pe_var] = u[2]
    PSID.mdl_pss_ode!(device_states, output, inner_vars, one(T), wrapper, nothing, 0.0)
    return [output[ix]; inner_vars[PSID.V_pss_var]]
end

@testset "Test the transfer functions of $name with $changes" for (name, build) in
                                                                  DUAL_INPUT_MODELS,
    (changes, unused) in DUAL_INPUT_VARIANTS

    pss = build(; changes...)
    sim = input_simulation(build_controls_case(; pss = pss))
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    ix = PSID.get_local_state_ix(wrapper, typeof(pss))
    x0 = sim.x0_init[PSID.get_ix_range(wrapper)][ix]
    # The first state of each input is minus its value at the start
    u0 = [-x0[1], -x0[4]]
    @test u0[2] > 0.2
    @test maximum(abs, dual_input_rates(wrapper, x0, u0)) < 1e-9

    n = length(x0)
    J = PSID.ForwardDiff.jacobian([x0; u0]) do z
        dual_input_rates(wrapper, z[1:n], z[(n + 1):end])
    end
    A, B = J[1:n, 1:n], J[1:n, (n + 1):end]
    C, D = J[n + 1, 1:n], J[n + 1, (n + 1):end]
    for ω in exp10.(range(-2, 3; length = 40))
        s = im * ω
        G = vec(transpose(C) * ((s * LinearAlgebra.I - A) \ B)) + D
        # At low frequencies the washouts cancel large terms
        @test G ≈ dual_input_transfer(s, pss) rtol = 1e-9 atol = 1e-10
    end
    # The state of a bypassed block does not move, and has no effect on the others
    @test all(<(1e-9), abs.(x0[unused]))
    @test iszero(J[unused, :])
    @test iszero(J[:, unused])
end

@testset "Test the errors and the warning for the data of $name" for (name, build) in
                                                                     DUAL_INPUT_MODELS
    inputs(; changes...) = PSID.SimulationInputs(
        ResidualModel,
        build_controls_case(; pss = build(; changes...)),
        ConstantFrequency(),
    )
    device = "Device generator-102-1: $name has"
    for (lead, lag) in LEAD_LAGS[name]
        T_lead = getproperty(build(), lead)
        @test T_lead > 0.0
        @test_throws "$device $lag = 0 with $lead = $T_lead" inputs(; lag => 0.0)
    end
    message = "$device M_rtf = 0, which bypasses the ramp tracking filter. The model does not use N_rtf = 1 and T8 = 0.5."
    bypass = (M_rtf = 0, N_rtf = 1, T8 = 0.5)
    @test_logs (:warn, message) match_mode = :any inputs(; bypass...)
    for changes in ((T8 = 0.0,), (N_rtf = 0,))
        logs, _ = Test.collect_test_logs(() -> inputs(; bypass..., changes...))
        @test !any(log -> occursin("ramp tracking filter", string(log.message)), logs)
    end
    sim = input_simulation(build_controls_case(; pss = build(; T9 = 0.0)))
    @test sim.status == PSID.BUILD_FAILED
end

@testset "All the lead-lag blocks of $name can be bypassed" for (name, build) in
                                                                DUAL_INPUT_MODELS
    zero_constants = Dict(k => 0.0 for pair in LEAD_LAGS[name] for k in pair)
    pss = build(; zero_constants...)
    sim = input_simulation(build_controls_case(; pss = pss); tspan = (0.0, 1.0))
    @test sim.status == PSID.BUILT
    @test execute!(sim, IDA()) == PSID.SIMULATION_FINALIZED
    # The states without effect of the diagram: the lead-lag blocks, T6 and Tw4
    x = last(read_results(sim).solution.u)
    ix = PSID.get_global_index(only(PSID.get_dynamic_injectors(sim.inputs)))
    @test all(k -> abs(x[ix[Symbol("x_p", k)]]) < 1e-9, 15:(14 + length(LEAD_LAGS[name])))
end

# Transfer function of the diagram of STAB1. A lag of zero makes its lead zero too.
function stab1_transfer(s, pss)
    lead_lag(ratio, T) = (1 + s * ratio * T) / (1 + s * T)
    return pss.KT * s * pss.T / (1 + s * pss.T) * lead_lag(pss.T1T3, pss.T3) *
           lead_lag(pss.T2T4, pss.T4)
end

@testset "Test the transfer function of STAB1 without the lags $unused" for (
    T3,
    T4,
    unused,
) in
                                                                            (
    (0.0447, 0.03, Int[]),
    (0.0, 0.03, [2]),
    (0.0447, 0.0, [3]),
    (0.0, 0.0, [2, 3]),
)
    pss = pss_stab1()
    PSY.set_T3!(pss, T3)
    PSY.set_T4!(pss, T4)
    sys = build_controls_case(; pss = pss)
    unit = get_component(DynamicGenerator, sys, "generator-102-1")
    change = ControlReferenceChange(0.1, unit, :P_ref, 0.75)
    sim = input_simulation(sys, change; tspan = (0.0, 1.0))
    @test sim.status == PSID.BUILT
    @test execute!(sim, IDA()) == PSID.SIMULATION_FINALIZED
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    J = PSID.ForwardDiff.jacobian(z -> dual_input_rates(wrapper, z[1:3], z[4:5]), zeros(5))
    for ω in exp10.(range(-2, 3; length = 40))
        G = transpose(J[4, 1:3]) * ((im * ω * LinearAlgebra.I - J[1:3, 1:3]) \ J[1:3, 4])
        @test G + J[4, 4] ≈ stab1_transfer(im * ω, pss) rtol = 1e-9 atol = 1e-10
    end
    @test iszero(J[unused, :])
    @test iszero(J[:, unused])
end

@testset "Test the error of STAB1 without a washout" begin
    pss = pss_stab1()
    PSY.set_T!(pss, 0.0)
    @test_throws "Device generator-102-1: STAB1 has T = 0.0" PSID.SimulationInputs(
        ResidualModel,
        build_controls_case(; pss = pss),
        ConstantFrequency(),
    )
end

@testset "$name measures the power at the terminals" for (name, build) in (
    "IEEEST" => () -> pss_input(; input_code = 3),
    DUAL_INPUT_MODELS...,
)
    # The armature loss and the speed make the torque different from the power
    machine = machine_genrou()
    PSY.set_R!(machine, 0.02)
    sim = input_simulation(build_controls_case(; machine, pss = build()))
    unit = only(PSID.get_dynamic_injectors(sim.inputs))
    pss = PSY.get_power_system_stabilizer_dynamics(unit)
    range, bus = PSID.get_ix_range(unit), PSID.get_bus_ix(unit)
    x = copy(sim.x0_init)
    x[range[only(PSID.get_input_port_ix(unit, typeof(pss)))]] = 1.05
    (; inner_vars, current) = PSID._evaluate_device(unit, sim.inputs, x)
    V = x[[bus, bus + PSID.get_bus_count(sim.inputs)]]
    P = V' * current * PSID.get_system_base_power(unit) / PSY.get_base_power(unit)
    @test PSID.get_pss_input_signal(Val(3), x[range], inner_vars, 1.0, unit) ≈ P atol =
        1e-10
    name == "IEEEST" && continue
    # The washout of the second input is at rest when its state is minus the power
    row = PSID.get_local_state_ix(unit, typeof(pss))[4]
    x[range[row]] = -P
    @test PSID._evaluate_device(unit, sim.inputs, x).ode[row] ≈ 0.0 atol = 1e-10
end
