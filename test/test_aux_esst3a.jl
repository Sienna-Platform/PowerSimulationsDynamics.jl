"""
Test ESST3A, a static exciter with a compound source, with its auxiliary struct. The expected
values come from the block diagram, written without the blocks of the package.
"""

include(joinpath(TEST_FILES_DIR, "aux_models", "ESST3A.jl"))
include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))

# The unit alone has no current of its own
const ST3_NO_CURRENT = (Ki = 0.0, Xl = 0.0)
const ST3_NO_LAGS = (Tr = 0.0, Tb = 0.0, Tc = 0.0, Ta = 0.0)

@testset "Test the start of ESST3A with other machines" begin
    for machine in (machine_oneDoneQ(), machine_sauerpai(), machine_marconato())
        avr = ac_esst3a(; Kc = 0.1, Ki = 2.0, Xl = 0.2)
        sim = input_simulation(build_rebased_case(avr; machine = machine))
        @test sim.status == PSID.BUILT
        @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-9
        wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
        static = only(get_components(ThermalStandard, PSID.get_system(sim)))
        V, θ = PSID.get_voltage(PSID.get_operating_point(sim.inputs), PSY.get_bus(static))
        P, Q = PSID.get_power(PSID.get_operating_point(sim.inputs), static)
        device = PSID._evaluate_device(wrapper, sim.inputs, sim.x0_init)
        Vf0 = device.inner_vars[PSID.Vf_var]
        # The field current equals the field voltage at the start
        x, V_ref = esst3a_start(avr, V, Vf0, Vf0; P, Q)
        @test PSID.get_V_ref(wrapper) ≈ V_ref
        @test sim.x0_init[PSID.get_global_index(wrapper)[:Vm]] ≈ x[4]
    end
end

@testset "Test the errors at the start of ESST3A" begin
    for name in (:Ka, :Km, :Tm)
        @test_throws "$name > 0" avr_block(ac_esst3a(; name => 0.0))
    end
    @test_throws "Tc = 0.3 with Tb = 0" avr_block(ac_esst3a(; Tb = 0.0))
    outside = "The operating point of $DC_UNIT is outside a limit"
    low = (min = -0.05, max = 0.05)
    data(; changes...) = ac_esst3a(; ST3_NO_CURRENT..., changes...)
    @test_throws "$outside: voltage error Vi = 0.08" avr_block(data(; Vi_lim = low))
    @test_throws "$outside: regulator output Vr = 1.6" avr_block(data(; Vr_lim = low))
    @test_throws "$outside: inner regulator output Vm = 0.3" avr_block(data(; Vm_lim = low))
    no_voltage = "The rectifier of the ESST3A of $DC_UNIT gives no voltage at the start"
    @test_throws "$no_voltage: the field current blocks it, with Kc = 9.0, field current = $AVR_IFD0" avr_block(
        data(; Kc = 9.0),
    )
    @test_throws "$no_voltage: its source voltage is 0.0, with Kp = 0.0 and Ki = 0.0." avr_block(
        data(; Kp = 0.0),
    )
    @test_throws "$no_voltage: its limit is VB_max = 0.0." avr_block(data(; VB_max = 0.0))
end

@testset "Test ESST3A without a terminal voltage" begin
    block = avr_block(ac_esst3a(; ST3_NO_CURRENT...))
    rates, Vf = avr_rates(block.wrapper, block.ix, block.x0, block.V_ref, 0.0, AVR_IFD0)
    @test iszero(Vf)
    @test all(isfinite, rates)
end

const ST3_STEP = (edges = [0.0, 0.1, 1.1, 10.0], up = pulse(0.1, 1.1, 0.3))
const ST3_UP = (edges = ST3_STEP.edges, inputs = (dV_ref = ST3_STEP.up,))
const ST3_DOWN = (edges = ST3_STEP.edges, inputs = (dV_ref = t -> -ST3_STEP.up(t),))
const ST3_VT_RISE = (edges = [0.0, 0.1, 0.4, 10.0], inputs = (dVt = pulse(0.1, 0.4, 0.2),))
const ST3_IFD_RISE =
    (edges = [0.0, 0.1, 2.1, 10.0], inputs = (dIfd = pulse(0.1, 2.1, 8.0),))
# The terminal voltage falls to 1e-3 per unit, and the field current blocks the rectifier
const ST3_FAULT = (
    edges = [0.0, 0.1, 0.25, 10.0],
    inputs = (dVt = pulse(0.1, 0.25, 1e-3 - DC_VT0),),
)

# Changes of the data, inputs, and the limits that the signals of the diagram reach
const ST3_LIMITER_CASES = (
    ((;), ST3_UP, (VI = 0.2, VA = 3.0, VG = 2.2, VM = 1.0)),
    ((;), ST3_DOWN, (VI = -0.2, VA = -1.5, VM = 0.0)),
    ((Ta = 0.0,), ST3_UP, (VI = 0.2, VA = 3.0)),
    ((VB_max = 5.2,), ST3_VT_RISE, (VB = 5.2,)),
    # The field current takes the rectifier through its ranges to zero
    ((Kc = 0.8,), ST3_IFD_RISE, (VB = 0.0,)),
    ((;), ST3_FAULT, (VB = 0.0,)),
)

# Each signal reaches its limit and leaves it
function test_reached_limits(signals, limits, atol)
    for (name, limit) in pairs(limits)
        signal = getfield.(signals, name)
        @test any(≈(limit; atol = atol), signal)
        @test abs(signal[end] - limit) > 0.05
    end
end

@testset "Test the limiters of ESST3A with $changes, $(keys(limits))" for (
    changes,
    case,
    limits,
) in ST3_LIMITER_CASES
    avr = ac_esst3a(; ST3_NO_CURRENT..., changes...)
    block = avr_block(avr)
    times, x, Vf = avr_block_response(block, case.edges; case.inputs...)
    inputs = ac_block_inputs(block; case.inputs...)
    states, signals = ac_diagram_response(ESST3A_MODEL, avr, inputs, times)
    test_reached_limits(signals, limits, 1e-9)
    @test maximum(abs, Vf .- getfield.(signals, :Vf)) < 1e-3
    scale = maximum(abs, states; dims = 2) .+ 1.0
    @test maximum(abs.(x .- states) ./ scale) < 1e-3
end

# Start of the diagram at the operating point of a simulation
function esst3a_network_start(avr, sim, Vf0)
    (; Vt, Ifd, P, Q) = ac_network_inputs(sim, Returns(0.0))(0.0)
    return esst3a_start(avr, Vt, Vf0, Ifd; P, Q)
end

@testset "Test the limiters of ESST3A in a network, $changes, $step, $(nameof(typeof(solver)))" for (
        changes,
        step,
        limits,
    ) in (
        ((;), 0.3, (VI = 0.2, VA = 3.0, VM = 1.0)),
        ((;), -0.3, (VI = -0.2, VA = -1.5, VM = 0.0)),
        (ST3_NO_LAGS, 0.3, (VI = 0.2, VA = 3.0, VM = 1.0)),
        ((Ki = 4.0, Xl = 0.4), 0.3, (VB = 6.0,)),
    ),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    avr = ac_esst3a(; changes...)
    sys = build_rebased_case(avr)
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
    x0, _ = esst3a_network_start(avr, sim, Vf[1])
    p = (ESST3A_MODEL, avr, inputs)
    x = hard_limit_response(ac_diagram!, esst3a_limits!, x0, p, times; steps = 1000)
    signals = map(eachindex(times)) do k
        return esst3a_signals(x[:, k], avr, inputs(max(times[k] - 1e-9, 0.0)))
    end
    test_reached_limits(signals, limits, 1e-6)
    @test maximum(abs, Vf .- getfield.(signals, :Vf)) < 2e-3
end
