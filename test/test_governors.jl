"""
Turbine governors IEEEG1 and GGOV1. These tests check the equations against the block diagrams.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))

const TG_UNIT = "generator-102-1"
# Mechanical power of the unit at the start, on the base power of the machine
const TG_POWER = 0.6

# The governor of the unit alone, with the speed and the electric power as inputs
function tg_block(tg)
    sys = build_controls_case(; tg = tg)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
    wrapper = only(PSID.get_dynamic_injectors(inputs))
    # The state of the acceleration limiter comes after the states of the data
    ix = [
        PSID.get_local_state_ix(wrapper, typeof(tg))
        findall(==(:x_g10), PSY.get_states(wrapper))
    ]
    inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.τm_var] = TG_POWER
    inner_vars[PSID.Pe_var] = TG_POWER
    states = zeros(length(PSID.get_ix_range(wrapper)))
    static = only(get_components(ThermalStandard, sys))
    op = PSID.get_operating_point(inputs)
    PSID.initialize_tg!(states, static, op, wrapper, inner_vars)
    mass = LinearAlgebra.diag(PSID.get_mass_matrix(inputs))
    return (
        wrapper = wrapper,
        ix = ix,
        x0 = local_values(states, ix),
        mass = local_mass(mass[PSID.get_ix_range(wrapper)], ix),
        P_ref = PSID.get_P_ref(wrapper),
    )
end

# Rates of the block and its mechanical power, for the inputs at the time `t`
function tg_rates(block, u, inputs, t)
    PSID.set_P_ref(block.wrapper, inputs.P_ref(t))
    n = length(PSID.get_ix_range(block.wrapper))
    device_states, output = zeros(eltype(u), n), zeros(eltype(u), n)
    PSID.LocalStates(device_states, block.ix) .= u
    index = findfirst(==(:ω), PSY.get_states(block.wrapper))
    device_states[index] = inputs.ω(t)
    inner_vars = zeros(eltype(u), PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.Pe_var] = inputs.P_e(t)
    PSID.mdl_tg_ode!(device_states, output, inner_vars, 1.0, block.wrapper, nothing, t)
    return local_values(output, block.ix), inner_vars[PSID.τm_var] * inputs.ω(t)
end

block_inputs(block; dP_ref = Returns(0.0), dω = Returns(0.0), dP_e = Returns(0.0)) = (
    P_ref = t -> block.P_ref + dP_ref(t),
    ω = t -> 1.0 + dω(t),
    P_e = t -> TG_POWER + dP_e(t),
)

# Times, states and mechanical power. A sample at a change of the inputs is the one before it
function tg_block_response(block, inputs, edges; saveat = 0.05)
    rates!(du, u, t) = (du .= first(tg_rates(block, u, inputs, t)); return)
    times, x = block_response(rates!, block, edges; saveat = saveat)
    power =
        [last(tg_rates(block, x[:, k], inputs, t - 1e-9)) for (k, t) in enumerate(times)]
    return times, x, power
end

# Valve and mechanical power of the diagram with hard limits, for the same inputs
function tg_diagram_response(m, tg, inputs, times; P0 = TG_POWER, steps = 1000)
    x0, _ = m.start(tg, P0)
    # The inputs keep their value between two times
    held = map(input -> (t -> input(t + 1e-9)), inputs)
    p = (tg, held)
    x = hard_limit_response(m.diagram!, m.limits!, x0, p, times; steps = steps)
    power = [
        m.power(x[:, k], (tg, inputs), max(t - 1e-9, 0.0)) for (k, t) in enumerate(times)
    ]
    return x[last(m.valve), :], power
end

tg_state(tg, name) = findfirst(==(name), PSY.get_states(tg))

const NO_LAGS = (T1 = 0.0, T2 = 0.0, T4 = 0.0, T5 = 0.0, T6 = 0.0, T7 = 0.0)
const GGOV1_NO_LAGS = (
    Tpelec = 0.0,
    Kd_gov = 0.0,
    Td_gov = 0.0,
    Tb = 0.0,
    Tc = 0.0,
    Tf_load = 0.0,
    Tsa = 0.0,
    Tsb = 0.0,
)
const TG_VARIANTS = (
    (IEEEG1_MODEL, (;)),
    # The fractions of the turbine do not add to one
    (IEEEG1_MODEL, (K7 = 0.1,)),
    (IEEEG1_MODEL, (T1 = 0.0, T2 = 0.0)),
    (IEEEG1_MODEL, (T4 = 0.0,)),
    (IEEEG1_MODEL, (T5 = 0.0, T6 = 0.0)),
    (IEEEG1_MODEL, NO_LAGS),
    [
        (GGOV1_MODEL, (Rselect = Rselect, fuel_flag = fuel_flag)) for
        Rselect in (1, -1, 0), fuel_flag in (0, 1)
    ]...,
    # The turbine rating is not the base of the machine
    (GGOV1_MODEL, (T_rate = 80.0, Dm = 0.5)),
    (GGOV1_MODEL, (T_rate = 0.0, Dm = -0.5)),
    (GGOV1_MODEL, (Kp_gov = 0.0, Kp_load = 0.0)),
    (GGOV1_MODEL, GGOV1_NO_LAGS),
    (GGOV1_MODEL, (Ka = 10.0,)),
    (GGOV1_MODEL, (Ka = 10.0, Rselect = -1, T_rate = 80.0)),
)

@testset "Test the start of $(m.name) with $changes" for (m, changes) in TG_VARIANTS
    tg = m.build(; changes...)
    states, P_ref = m.start(tg, TG_POWER)
    for model in (ResidualModel, MassMatrixModel)
        sys = build_controls_case(; tg = tg)
        sim = input_simulation(sys; model = model)
        @test sim.status == PSID.BUILT
        residual = residual_from(
            input_simulation(build_controls_case(; tg = tg)),
            sim.x0_init,
            0.0,
        )
        @test maximum(abs, residual) < 1e-9
    end
    block = tg_block(tg)
    @test block.P_ref ≈ P_ref
    @test block.x0[tg_state(tg, first(m.valve))] ≈ states[last(m.valve)]
    @test last(tg_rates(block, block.x0, block_inputs(block), 0.0)) ≈ TG_POWER
end

@testset "Test the data that IEEEG1 refuses" begin
    refused = (
        (T3 = 0.0,) => "needs T3 > 0",
        (T1 = 0.0,) => "with T1 = 0",
        (U_c = 0.3,) => "U_c <= 0 <= U0",
        (U0 = -0.3,) => "U_c <= 0 <= U0",
        (K1 = 0.0, K3 = 0.0, K5 = 0.0, K7 = 0.0) => "K1 + K3 + K5 + K7 > 0",
        (K2 = 0.1,) => "second unit",
        (K4 = 0.1,) => "second unit",
        (K6 = 0.1,) => "second unit",
        (K8 = 0.1,) => "second unit",
        (
            valve_position_limits = (min = 0.0, max = 0.5),
        ) => "outside a limit: valve position x_g2",
        (
            valve_position_limits = (min = 0.7, max = 1.0),
        ) => "outside a limit: valve position x_g2",
    )
    for (changes, message) in refused
        @test_throws message tg_block(tg_ieeeg1(; changes...))
    end
end

@testset "Test the data that GGOV1 refuses" begin
    refused = (
        (Rselect = -2,) => "needs Rselect = 1, -1 or 0",
        (Rselect = 2,) => "needs Rselect = 1, -1 or 0",
        (fuel_flag = 2,) => "needs fuel_flag = 0 or 1",
        (Ki_mw = 0.1,) => "needs Ki_mw = 0",
        (T_act = 0.0,) => "needs T_act > 0",
        (K_turb = 0.0,) => "needs K_turb > 0",
        (Ta = 0.0,) => "needs Ta > 0",
        (db = -0.1,) => "needs db >= 0",
        (T_eng = -0.1,) => "needs T_eng >= 0",
        (Ka = -1.0,) => "needs Ka >= 0",
        (Ka = 10.0, A_set = -0.1) => "needs A_set >= 0",
        (
            speed_error_signal = (min = 0.01, max = 0.05),
        ) => "needs speed_error_signal limits around zero",
        (R_close = 0.1,) => "needs R_close <= 0 <= R_open",
        (Tb = 0.0,) => "needs Tb > 0 when Tc is not zero",
        (Tsb = 0.0,) => "needs Tsb > 0 when Tsa is not zero",
        (Td_gov = 0.0,) => "needs Td_gov > 0 when Kd_gov is not zero",
        (
            valve_position_limits = (min = 0.15, max = 0.5),
        ) => "outside a limit: valve position x_g3",
        (
            valve_position_limits = (min = 0.7, max = 1.0),
        ) => "outside a limit: valve position x_g3",
        # The load limiter opens the valve only to 1.0
        (
            K_turb = 0.7,
            valve_position_limits = (min = 0.15, max = 1.5),
        ) => "outside a limit: valve position x_g3",
        (Ld_ref = 0.5,) => "outside a limit: mechanical power",
    )
    for (changes, message) in refused
        @test_throws message tg_block(tg_ggov1(; changes...))
    end
    # Without a gain nothing reads the setpoint of the acceleration limiter
    @test tg_block(tg_ggov1(; Ka = 0.0, A_set = -0.1)).P_ref ≈ 0.024
    # Without gains there is no load limiter
    @test tg_block(tg_ggov1(; Ld_ref = 0.5, Kp_load = 0.0, Ki_load = 0.0)).P_ref ≈ 0.024
end

@testset "Test the transfer functions of $(m.name) with $changes" for (m, changes) in
                                                                      TG_VARIANTS
    tg = m.build(; changes...)
    sys = build_controls_case(; tg = tg)
    lin = linearize(
        input_simulation(sys);
        inputs = [ControlInput(TG_UNIT, :P_ref)],
        outputs = [
            ControlOutput(TG_UNIT, :τm),
            ControlOutput(TG_UNIT, :ω),
            ControlOutput(TG_UNIT, :P),
        ],
    )
    P0 = lin.operating_point.y[1]
    ω = exp10.(range(-2, 3; length = 40))
    H = frequency_response(lin, ω)
    for (k, ω_k) in enumerate(ω)
        G = m.transfer(im * ω_k, tg, P0)
        dτ, dω, dP_e = H[:, 1, k]
        # The network closes the loop through the speed and the electric power
        expected = G.P_ref + G.ω * dω + G.P_e * dP_e
        @test dτ + P0 * dω ≈ expected rtol = 1e-6
    end
end

# A valve that reaches its limits soon, and a load limit above them
const GGOV1_FAST = (T_act = 0.1, R_open = 0.5, R_close = -0.5, Ld_ref = 1.5)

# Model, name, changes of the data, inputs, and the limit that the valve reaches
const TG_LIMITER_CASES = (
    (IEEEG1_MODEL, "opening", (;), (dω = pulse(0.5, 6.0, -0.03),), 1.0),
    (IEEEG1_MODEL, "closing", (;), (dω = pulse(0.5, 6.0, 0.04),), 0.0),
    (IEEEG1_MODEL, "reference", (;), (dP_ref = pulse(0.5, 6.0, 0.6),), 1.0),
    # The valve is the only state
    (IEEEG1_MODEL, "opening without lags", NO_LAGS, (dω = pulse(0.5, 6.0, -0.03),), 1.0),
    (GGOV1_MODEL, "opening", GGOV1_FAST, (dP_ref = pulse(0.5, 6.0, 0.05),), 1.0),
    (GGOV1_MODEL, "closing", GGOV1_FAST, (dP_ref = pulse(0.5, 6.0, -0.05),), 0.15),
    # A step of the reference beyond the limits of the speed error
    (GGOV1_MODEL, "speed error", GGOV1_FAST, (dP_ref = pulse(0.5, 6.0, 0.5),), 1.0),
    (GGOV1_MODEL, "low speed error", GGOV1_FAST, (dP_ref = pulse(0.5, 6.0, -0.5),), 0.15),
    (GGOV1_MODEL, "speed", GGOV1_FAST, (dω = pulse(0.5, 6.0, 0.05),), 0.15),
    (
        GGOV1_MODEL,
        "integral control",
        (; GGOV1_FAST..., Rselect = -1, Kp_gov = 0.0, Kd_gov = 0.0, Ki_gov = 20.0),
        (dP_ref = pulse(0.5, 6.0, 0.05),),
        1.0,
    ),
    (
        GGOV1_MODEL,
        "integral control, closing",
        (; GGOV1_FAST..., Rselect = -1, Kp_gov = 0.0, Kd_gov = 0.0, Ki_gov = 20.0),
        (dP_ref = pulse(0.5, 6.0, -0.05),),
        0.15,
    ),
    # A low speed raises the exhaust temperature, so the load limiter closes the valve
    (
        GGOV1_MODEL,
        "integral load limiter, closing",
        (;
            GGOV1_FAST...,
            Ld_ref = 0.8,
            Dm = -4.0,
            Kp_load = 0.0,
            Ki_load = 5.0,
            valve_position_limits = (min = 0.3, max = 1.0),
        ),
        (dω = pulse(0.5, 6.0, -0.3),),
        0.3,
    ),
)

@testset "Test the limiters of $(m.name), $name" for (m, name, changes, inputs, limit) in
                                                     TG_LIMITER_CASES
    tg = m.build(; changes...)
    block = tg_block(tg)
    signals = block_inputs(block; inputs...)
    times, x, power = tg_block_response(block, signals, [0.0, 0.5, 6.0, 15.0])
    valve = x[tg_state(tg, first(m.valve)), :]
    # The valve moves at its largest rate, stays at its limit and leaves it
    @test maximum(abs, diff(valve)) / 0.05 ≈ m.rate(tg) atol = 1e-4
    @test all(≈(limit; atol = 1e-5), valve[4.0 .< times .<= 6.0])
    @test abs(valve[end] - limit) > 0.05
    hard_valve, hard_power = tg_diagram_response(m, tg, signals, times)
    @test maximum(abs, valve .- hard_valve) < 1e-3
    @test maximum(abs, power .- hard_power) < 1e-3
end

@testset "Test the load limiter of GGOV1 with $changes" for changes in (
    (;),
    (Dm = -0.5, T_rate = 90.0),
    (Kp_load = 0.0,),
)
    tg = tg_ggov1(; Ld_ref = 0.8, changes...)
    block = tg_block(tg)
    # The speed step shows the sign of the exponent of Dm < 0
    inputs = block_inputs(
        block;
        dP_ref = t -> 1.0 <= t < 80.0 ? 0.03 : t < 1.0 ? 0.0 : -0.02,
        dω = pulse(1.0, 80.0, -0.02),
    )
    times, x, power =
        tg_block_response(block, inputs, [0.0, 1.0, 80.0, 100.0]; saveat = 0.1)
    hard_valve, hard_power = tg_diagram_response(GGOV1_MODEL, tg, inputs, times)
    valve = x[tg_state(tg, :x_g3), :]
    @test maximum(abs, valve .- hard_valve) < 1e-3
    @test maximum(abs, power .- hard_power) < 1e-3
    # The limiter brings the exhaust temperature to its limit, and lets the valve close again
    limit = 0.8 / 1.5 + 0.2
    held = findlast(<(80.0), times)
    @test x[tg_state(tg, :x_g5), held] ≈ limit atol = 2e-3
    @test valve[end] < valve[held] - 0.02
end

@testset "Test the dead band of GGOV1" begin
    tg = tg_ggov1(; db = 0.002, Ld_ref = 1.5)
    block = tg_block(tg)
    small = block_inputs(block; dω = pulse(1.0, 20.0, -0.0019), dP_e = Returns(0.0))
    # The valve does not move inside the dead band. The fuel still follows the speed
    _, x, _ = tg_block_response(block, small, [0.0, 1.0, 20.0])
    valve = x[tg_state(tg, :x_g3), :]
    @test maximum(abs, valve .- valve[1]) < 1e-9
    large = block_inputs(block; dω = pulse(1.0, 10.0, -0.005))
    times, x, power = tg_block_response(block, large, [0.0, 1.0, 10.0, 20.0])
    hard_valve, hard_power = tg_diagram_response(GGOV1_MODEL, tg, large, times)
    @test maximum(abs, x[tg_state(tg, :x_g3), :] .- hard_valve) < 1e-3
    @test maximum(abs, power .- hard_power) < 1e-3

    # The linear model names the dead band that hides the reference
    sim = input_simulation(build_controls_case(; tg = tg))
    lin =
        @test_logs (:warn, r":P_ref .* inside its dead band \(-0.002, 0.002\)") match_mode =
            :any linearize(
            sim;
            inputs = [ControlInput(TG_UNIT, :P_ref)],
            outputs = [ControlOutput(TG_UNIT, :τm)],
        )
    @test iszero(lin.B)
end

# Valve and mechanical power of the unit in the results
tg_series(m, results, times) = (
    last(get_state_series(results, (TG_UNIT, first(m.valve)); dt = times)),
    last(get_mechanical_torque_series(results, TG_UNIT; dt = times)) .*
    last(get_state_series(results, (TG_UNIT, :ω); dt = times)),
)

# The simulated speed and electric power, as inputs of the diagram
function tg_network_inputs(sim, P_ref)
    solution = read_results(sim).solution
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    index = PSID.get_global_index(wrapper)
    bus = PSID.get_bus_ix(wrapper)
    bus_ix = [bus, bus + PSID.get_bus_count(sim.inputs)]
    machine = PSY.get_synchronous_machine_dynamics(wrapper.device)
    state(t) = solution(t; continuity = :right)
    return (
        P_ref = P_ref,
        ω = t -> state(t)[index[:ω]],
        P_e = t -> one_d_one_q_power(state(t), index, bus_ix, machine),
    )
end

# Model, name, changes of the data, steps of the reference at 1 s and at 5 s, and the limit
const TG_NETWORK_CASES = (
    (IEEEG1_MODEL, "opening", (;), 0.6, 1.0),
    (IEEEG1_MODEL, "closing", (;), -0.9, 0.0),
    (IEEEG1_MODEL, "opening without lags", NO_LAGS, 0.6, 1.0),
    (GGOV1_MODEL, "opening", GGOV1_FAST, 0.2, 1.0),
    (GGOV1_MODEL, "closing", GGOV1_FAST, -0.2, 0.15),
    (GGOV1_MODEL, "opening without lags", (; GGOV1_NO_LAGS..., GGOV1_FAST...), 0.2, 1.0),
)

@testset "Test the limiters of $(m.name) in a network, $name, $(nameof(typeof(solver)))" for (
        m,
        name,
        changes,
        step,
        limit,
    ) in TG_NETWORK_CASES,
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    tg = m.build(; changes...)
    sys = build_controls_case(; tg = tg)
    unit = get_component(DynamicGenerator, sys, TG_UNIT)
    start = input_simulation(sys)
    P_ref = PSID.get_P_ref(only(PSID.get_dynamic_injectors(start.inputs)))
    steps = [
        ControlReferenceChange(1.0, unit, :P_ref, P_ref + step),
        ControlReferenceChange(5.0, unit, :P_ref, P_ref),
    ]
    sim = input_simulation(sys, steps; model = model, tspan = (0.0, 10.0))
    # The default options of the solvers
    @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
    times = collect(range(0.0, 10.0; length = 1001))
    valve, power = tg_series(m, read_results(sim), times)
    @test maximum(abs, diff(valve)) / 0.01 ≈ m.rate(tg) atol = 1e-2
    @test all(≈(limit; atol = 1e-3), valve[4.5 .< times .< 5.0])
    @test abs(valve[end] - limit) > 0.05
    inputs = tg_network_inputs(sim, t -> P_ref + pulse(1.0, 5.0, step)(t))
    hard_valve, hard_power =
        tg_diagram_response(m, tg, inputs, times; P0 = power[1], steps = 50)
    @test maximum(abs, valve .- hard_valve) < 2e-3
    @test maximum(abs, power .- hard_power) < 2e-3
end

# The trip leaves the unit without load, so the valve closes to its limit
@testset "Test $(m.name) in a line trip" for m in (IEEEG1_MODEL, GGOV1_MODEL)
    tg = m.build()
    sim = input_simulation(
        build_controls_case(; tg = tg),
        BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1");
        model = MassMatrixModel,
        tspan = (0.0, 10.0),
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED
    times = collect(range(0.0, 10.0; length = 1001))
    valve, power = tg_series(m, read_results(sim), times)
    _, P_ref = m.start(tg, power[1])
    inputs = tg_network_inputs(sim, Returns(P_ref))
    hard_valve, hard_power =
        tg_diagram_response(m, tg, inputs, times; P0 = power[1], steps = 50)
    @test minimum(valve) ≈ first(m.valve_limits(tg)) atol = 1e-3
    @test maximum(abs, valve .- hard_valve) < 2e-3
    @test maximum(abs, power .- hard_power) < 2e-3
end

@testset "Test $(m.name) in a step of the line impedance" for m in
                                                              (IEEEG1_MODEL, GGOV1_MODEL)
    tg = m.build()
    sim = input_simulation(
        build_controls_case(; tg = tg),
        BranchImpedanceChange(1.0, Line, "BUS 1-BUS 2-i_1", 3.0);
        model = MassMatrixModel,
        tspan = (0.0, 10.0),
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    times = collect(0.0:0.05:10.0)
    valve, power = tg_series(m, read_results(sim), times)
    x, P_ref = m.start(tg, power[1])
    p = (tg, tg_network_inputs(sim, Returns(P_ref)))
    diagram = solve(
        ODEProblem(m.diagram!, x, (0.0, 10.0), p),
        Rodas5P();
        abstol = 1e-10,
        reltol = 1e-10,
        tstops = [1.0],
        saveat = times,
    )
    @test maximum(abs, valve .- diagram[last(m.valve), :]) < 1e-6
    @test maximum(
        abs,
        power .- [m.power(diagram.u[k], p, t) for (k, t) in enumerate(times)],
    ) <
          1e-6
    @test maximum(abs, power .- power[1]) > 1e-3
end

@testset "Test GGOV1 with the transport delay" begin
    T_eng = 0.3
    tg = tg_ggov1(; T_eng = T_eng, T_rate = 80.0)
    sys = build_controls_case(; tg = tg)
    # A delay needs the mass matrix model
    @test input_simulation(sys).status == PSID.BUILD_FAILED
    sim = input_simulation(
        sys,
        BranchImpedanceChange(1.0, Line, "BUS 1-BUS 2-i_1", 3.0);
        model = MassMatrixModel,
        tspan = (0.0, 10.0),
    )
    @test execute!(sim, MethodOfSteps(Rodas5P()); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    times = collect(0.0:0.05:10.0)
    _, power = tg_series(GGOV1_MODEL, results, times)
    index = results.global_index[TG_UNIT]
    # Fuel power of the simulation, on the base of the machine, through the lead-lag alone
    function turbine(t)
        x = results.solution(max(t - T_eng, 0.0))
        return tg.K_turb * (x[index[:x_g3]] * x[index[:ω]] - tg.Wf_nl) / 1.25
    end
    lagged = solve(
        ODEProblem((x, p, t) -> (turbine(t) - x) / tg.Tb, power[1], (0.0, 10.0)),
        Rodas5P();
        abstol = 1e-9,
        reltol = 1e-9,
        tstops = [1.0, 1.0 + T_eng],
        saveat = times,
    )
    expected = lead_lag_output.(turbine.(times), lagged.u, tg.Tc, tg.Tb)
    @test maximum(abs, power .- expected) < 1e-5
    @test maximum(abs, power .- power[1]) > 1e-3
end

# Data of benchmarks/psse/DEGOV1
tg_degov1(; Td) = DEGOV1(;
    droop_flag = 1,
    T1 = 0.1905,
    T2 = 0.0476,
    T3 = 0.018,
    K = 1.0,
    T4 = 5.1,
    T5 = 0.322,
    T6 = 0.0,
    Td = Td,
    T_lim = (-99.99, 99.99),
    R = 0.07,
    Te = 0.05,
)

@testset "Test the torque series of $(nameof(typeof(tg))) with a delay of $delay" for (
    tg,
    delay,
) in (
    (tg_degov(; Td = 0.0), 0.0),
    (tg_degov(; Td = 0.3), 0.3),
    (tg_degov1(; Td = 0.3), 0.3),
    (tg_ggov1(; T_eng = 0.3), 0.3),
)
    sim = input_simulation(
        build_controls_case(; tg = tg),
        BranchImpedanceChange(1.0, Line, "BUS 1-BUS 2-i_1", 3.0);
        model = MassMatrixModel,
        tspan = (0.0, 4.0),
    )
    solver = iszero(delay) ? Rodas5P() : MethodOfSteps(Rodas5P())
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    solution = results.solution
    h(p, t; idxs) = solution(max(t, 0.0); idxs = idxs)
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    range = PSID.get_ix_range(wrapper)
    # The torque that the model of the governor gives to the shaft
    function model_torque(t)
        inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
        PSID.mdl_tg_ode!(
            solution(t)[range],
            zeros(length(range)),
            inner_vars,
            1.0,
            wrapper,
            h,
            t,
        )
        return inner_vars[PSID.τm_var]
    end
    times = collect(0.0:0.05:4.0)
    _, torque = get_mechanical_torque_series(results, TG_UNIT; dt = times)
    @test maximum(abs, torque .- model_torque.(times)) < 1e-8
    @test maximum(abs, torque .- torque[1]) > 1e-3
end

# An event at a multiple of the delay, events one delay apart, and a fault that lasts one delay.
# The sum of the times is not always the next time: 0.7 + 0.1 < 0.8
const TG_DELAY_EVENTS = (
    (0.1, "event at 1.0", [(1.0, 2.0)]),
    (0.3, "event at 0.9", [(0.9, 2.0)]),
    (0.1, "events at 1.0 and 1.1", [(1.0, 2.0), (1.1, 0.5)]),
    (0.1, "events at 0.7 and 0.8", [(0.7, 2.0), (0.8, 0.5)]),
    (0.1, "fault from 1.0 to 1.1", BusFault(1.0, 1.1, 102; r = 0.05)),
    (0.1, "fault from 0.7 to 0.8", BusFault(0.7, 0.8, 102; r = 0.05)),
)
delay_events(fault::BusFault) = fault
delay_events(steps::Vector) =
    [BranchImpedanceChange(t, Line, "BUS 1-BUS 2-i_1", factor) for (t, factor) in steps]

@testset "Test $name with a delay of $delay, $label" for (name, build) in (
        ("GGOV1", T -> tg_ggov1(; T_eng = T)),
        ("DEGOV", T -> tg_degov(; Td = T)),
    ),
    (delay, label, events) in TG_DELAY_EVENTS

    times = collect(0.0:0.05:4.0)
    # At 1e-8 the error of the solver is below 6e-7 in all cases.
    options =
        ((abstol = 1e-8, reltol = 1e-8), (abstol = 1e-10, reltol = 1e-10, dtmax = 0.02))
    runs = map(options) do options
        sim = input_simulation(
            build_controls_case(; tg = build(delay)),
            delay_events(events);
            model = MassMatrixModel,
            tspan = (0.0, 4.0),
        )
        @test execute!(sim, MethodOfSteps(Rodas5P()); options...) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        return last(get_state_series(results, (TG_UNIT, :ω); dt = times)),
        last(get_mechanical_torque_series(results, TG_UNIT; dt = times))
    end
    for (run, tight) in zip(runs...)
        @test maximum(abs, run .- tight) < 1e-5
        @test maximum(abs, tight .- tight[1]) > 5e-4
    end
end

@testset "Test the load limiter of GGOV1 in a network, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in (
    (MassMatrixModel, Rodas5P()),
    (ResidualModel, IDA()),
)
    tg = tg_ggov1(; Ld_ref = 0.6)
    sys = build_controls_case(; tg = tg)
    unit = get_component(DynamicGenerator, sys, TG_UNIT)
    start = input_simulation(sys)
    P_ref = PSID.get_P_ref(only(PSID.get_dynamic_injectors(start.inputs)))
    reference(t) = P_ref + (1.0 <= t < 50.0 ? 0.03 : t < 1.0 ? 0.0 : -0.01)
    steps = [ControlReferenceChange(t, unit, :P_ref, reference(t)) for t in (1.0, 50.0)]
    sim = input_simulation(sys, steps; model = model, tspan = (0.0, 60.0))
    @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
    times = collect(range(0.0, 60.0; length = 6001))
    results = read_results(sim)
    valve, power = tg_series(GGOV1_MODEL, results, times)
    hard_valve, hard_power = tg_diagram_response(
        GGOV1_MODEL,
        tg,
        tg_network_inputs(sim, reference),
        times;
        P0 = power[1],
        steps = 20,
    )
    @test maximum(abs, valve .- hard_valve) < 2e-3
    @test maximum(abs, power .- hard_power) < 2e-3
    # The limiter holds the exhaust temperature, and then lets the valve close
    temperature = last(get_state_series(results, (TG_UNIT, :x_g5); dt = [49.9]))
    @test only(temperature) ≈ 0.6 / 1.5 + 0.2 atol = 2e-3
    @test valve[end] < valve[4990] - 0.02
end

const ACCELERATION_LIMITER = (Ka = 10.0, A_set = 0.01, R_open = 1.0, R_close = -1.0)

# Name, changes of the data, step of the reference between the two times, and an effect of the
# limiter on the power that the case exceeds
const ACCELERATION_CASES = (
    ("step", (;), (1.0, 8.0) => 0.02, 0.1),
    ("other base and droop", (T_rate = 80.0, Rselect = -1), (1.0, 8.0) => 0.02, 0.1),
    ("load limiter", (Ld_ref = 0.65,), (1.0, 12.0) => 0.03, 0.02),
    # The speed control asks for much less than the smallest valve position, and then for more
    (
        "signal below the valve limits",
        (valve_position_limits = (min = 0.5, max = 0.7), A_set = 0.005),
        (1.0, 3.0) => -0.04,
        0.05,
    ),
)

@testset "Test the acceleration limiter of GGOV1, $name" for (
    name,
    changes,
    ((t_on, t_off), step),
    effect,
) in ACCELERATION_CASES
    tg = tg_ggov1(; ACCELERATION_LIMITER..., changes...)
    block = tg_block(tg)
    inputs = block_inputs(block; dP_ref = pulse(t_on, t_off, step))
    times, _, power = tg_block_response(block, inputs, [0.0, t_on, t_off, 15.0])
    _, exact = tg_diagram_response(GGOV1_MODEL, tg, inputs, times)
    free = tg_ggov1(; ACCELERATION_LIMITER..., changes..., Ka = 0.0)
    _, no_limiter = tg_diagram_response(GGOV1_MODEL, free, inputs, times)
    @test maximum(abs, exact .- no_limiter) > effect
    @test maximum(abs, power .- exact) < 1e-3
end

@testset "Test the acceleration limiter of GGOV1 in a network, $name, $(nameof(typeof(solver)))" for (
        name,
        event,
        changes,
        effect,
    ) in (
        ("step of the reference", :step, (;), 0.1),
        ("line trip", :trip, (db = 0.05,), 0.1),
        ("fault", :fault, (;), 0.02),
    ),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    times = collect(range(0.0, 10.0; length = 1001))
    function run(tg)
        sys = build_controls_case(; tg = tg)
        P_ref =
            PSID.get_P_ref(only(PSID.get_dynamic_injectors(input_simulation(sys).inputs)))
        unit = get_component(DynamicGenerator, sys, TG_UNIT)
        events = (
            step = ControlReferenceChange(1.0, unit, :P_ref, P_ref + 0.02),
            trip = BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1"),
            fault = BusFault(1.0, 1.1, 102; r = 0.05),
        )
        sim = input_simulation(sys, events[event]; model = model, tspan = (0.0, 10.0))
        # The default options of the solvers
        @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
        reference(t) = P_ref + (event == :step && t > 1.0 ? 0.02 : 0.0)
        return last(tg_series(GGOV1_MODEL, read_results(sim), times)),
        tg_network_inputs(sim, reference)
    end
    tg = tg_ggov1(; ACCELERATION_LIMITER..., changes...)
    power, inputs = run(tg)
    _, exact =
        tg_diagram_response(GGOV1_MODEL, tg, inputs, times; P0 = power[1], steps = 50)
    free, _ = run(tg_ggov1(; ACCELERATION_LIMITER..., changes..., Ka = 0.0))
    @test maximum(abs, power .- free) > effect
    # The lag of 1 ms delays the limiter, 0.0025 per unit in the fault
    @test maximum(abs, power .- exact) < 3e-3
end

# The limiter adds one mode and does not act at rest
@testset "Test the linear model of GGOV1 with its acceleration limiter" begin
    function analyze(; changes...)
        sim = input_simulation(build_controls_case(; tg = tg_ggov1(; changes...)))
        names = keys(PSID.get_global_index(only(PSID.get_dynamic_injectors(sim.inputs))))
        @test (:x_g10 in names) ==
              (get(changes, :A_set, 0.01) > 0.0 < get(changes, :Ka, 0.0))
        return sort(
            get_eigenvalues(small_signal_analysis(sim));
            by = v -> (real(v), imag(v)),
        )
    end
    free = analyze()
    @test analyze(; Ka = 10.0, A_set = 0.0) == free
    limited = analyze(; Ka = 10.0)
    added = argmin(abs.(limited .+ 1000.0))
    @test limited[added] ≈ -1000.0
    @test deleteat!(limited, added) ≈ free
    sim = input_simulation(build_controls_case(; tg = tg_ggov1(; Ka = 10.0)))
    @test_logs min_level = Logging.Warn PSID._warn_active_limits(sim.inputs, sim.x0_init)
    @test_logs min_level = Logging.Warn small_signal_analysis(sim)
    # The lag of the fuel signal is not a lag of the voltage
    @test isempty(PSID._name_devices_without_lag(sim.inputs))
    # The Jacobian of a run has the limiter, and the small-signal analysis says that it does not
    x = copy(sim.x0_init)
    ix = PSID.get_global_index(only(PSID.get_dynamic_injectors(sim.inputs)))
    x[ix[:x_g10]] -= 0.01
    # The calls of the mass matrix solvers and of IDA
    for call in ((x, sim.inputs, 0.0), (zero(x), x, sim.inputs, 0.0, 0.0))
        J = zeros(length(x), length(x))
        sim.problem.f.jac(J, call...)
        @test J[ix[:x_g3], ix[:x_g10]] ≈ 2.0
        @test maximum(abs, J .- difference_jacobian(sim, x)) < 1e-4
    end
    warnings = (
        (:warn, r"not an equilibrium"),
        (:warn, r"acceleration limiter of generator-102-1 acts"),
    )
    @test_logs warnings... small_signal_analysis(sim; operating_point = x)
    # States saved without the limiter have one value less
    pop!(sim.x0_init)
    n = length(x)
    @test_throws "$(n - 1) values, and the model has $n" PSID._initialize_state_space(sim)
end
