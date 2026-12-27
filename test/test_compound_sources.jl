"""
The sources of the exciter ST8C, which use the voltage and the current of the terminal. The expected
values come from the block diagram, written without the blocks of the package.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))

const COMPOUND_VARIANTS = (
    (ST8C_MODEL, (;)),
    (ST8C_MODEL, (K_i2 = 0.0,)),
    (ST8C_MODEL, (Tr = 0.0, T_a = 0.0, T_f = 0.0)),
    (ST8C_MODEL, (K_i2 = 2.0, VB2_max = 0.6)),
    # The source voltage gives more than the field needs, so the regulator output is negative
    (ST8C_MODEL, (K_i2 = 5.0,)),
    (ST8C_MODEL, (K_c2 = 0.25,)),
    (ST8C_MODEL, (K_c2 = 0.4,)),
    (ST8C_TERMINAL_MODEL, (;)),
    (ST8C_TERMINAL_MODEL, (K_i2 = 0.0,)),
    (ST8C_TERMINAL_MODEL, (K_i1 = 4.0, X_l = 0.4, theta_p = -30.0)),
    (ST8C_TERMINAL_MODEL, (K_p = 0.0, K_i1 = 6.0)),
    (ST8C_TERMINAL_MODEL, (VB1_max = 2.0,)),
    (ST8C_TERMINAL_MODEL, (K_c1 = 2.4, K_i2 = 0.0)),
    (ST8C_TERMINAL_MODEL, (K_c1 = 3.4, K_i2 = 0.0)),
)
const COMPOUND_RANGES = Dict{String, Set{Int}}()

@testset "Test the start of $(m.name) with a current, $changes" for (m, changes) in
                                                                    COMPOUND_VARIANTS
    avr = m.build(; changes...)
    for model in (ResidualModel, MassMatrixModel)
        sim = input_simulation(build_rebased_case(avr); model = model)
        @test sim.status == PSID.BUILT
        residual =
            residual_from(input_simulation(build_rebased_case(avr)), sim.x0_init, 0.0)
        @test maximum(abs, residual) < 1e-9
    end
    sim = input_simulation(build_rebased_case(avr))
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    V_ref = PSID.get_V_ref(wrapper)
    x0 = sim.x0_init
    bus = PSID.get_bus_ix(wrapper)
    bus_ix = [bus, bus + PSID.get_bus_count(sim.inputs)]
    index = PSID.get_global_index(wrapper)
    (; Ifd, P, Q) = gensal_outputs(x0, index, bus_ix, ac_machine())
    u = (; V_ref, Vt = hypot(x0[bus_ix]...), Ifd, P, Q)
    # The field current equals the field voltage at the start
    x, V_ref_diagram = m.start(avr, u.Vt, Ifd, Ifd; P, Q)
    @test V_ref ≈ V_ref_diagram
    load = rectifier_load(avr, u)
    load_range = searchsortedlast([0.0, 0.433, 0.75, 1.0], load)
    # Without its gain, ST8C has no second source
    isfinite(load) && push!(get!(Set{Int}, COMPOUND_RANGES, m.name), load_range)
    @test [x0[index[s]] for s in PSY.get_states(avr)] ≈ m.states(x, avr, u)
end

@testset "The starts of $name reach the three ranges of the rectifier" for (name, ranges) in
                                                                           COMPOUND_RANGES
    @test ranges == Set(1:3)
end

@testset "Test the transfer function of $(m.name) with a current, $changes" for (
    m,
    changes,
) in COMPOUND_VARIANTS
    avr = m.build(; changes...)
    sys = build_rebased_case(avr)
    bus = get_name(only(get_components(b -> get_number(b) == 102, ACBus, sys)))
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    ratio = PSY.get_base_power(sys) / PSY.get_base_power(unit)
    signals = (:Vf, :eq_p, :P, :Q)
    lin = linearize(
        input_simulation(sys);
        inputs = [ControlInput(DC_UNIT, :V_ref)],
        outputs = [
            ControlOutput(bus, :Vm);
            [ControlOutput(DC_UNIT, signal) for signal in signals]
        ],
    )
    Vt0, Vf0, _, P0, Q0 = lin.operating_point.y .* (1.0, 1.0, 1.0, ratio, ratio)
    x, V_ref = m.start(avr, Vt0, Vf0, Vf0; P = P0, Q = Q0)
    u = (V_ref = V_ref, Vt = Vt0, Ifd = Vf0, P = P0, Q = Q0)
    Td0_p = PSY.get_Td0_p(ac_machine())
    ω = exp10.(range(-2, 3; length = 40))
    H = frequency_response(lin, ω)
    for (k, ω_k) in enumerate(ω)
        s = im * ω_k
        dVt, dVf, deq_p, dP, dQ = H[:, 1, k] .* (1.0, 1.0, 1.0, ratio, ratio)
        # The network closes the loop. The field winding gives Td0' eq_p' = Vf - Ifd
        dIfd = dVf - s * Td0_p * deq_p
        G = m.transfer(s, avr, x, u)
        @test dVf ≈ G.V_ref + G.Vt * dVt + G.Ifd * dIfd + G.P * dP + G.Q * dQ rtol = 1e-6
    end
end

# Compare the field voltage after an event with the diagram. It can jump at the times `stops`.
function test_event_against_diagram(m, avr, event, stops, model, solver; tolerance, atol)
    sim = input_simulation(
        build_rebased_case(avr),
        event;
        model = model,
        tspan = (0.0, 5.0),
    )
    @test sim.status == PSID.BUILT
    sim.status == PSID.BUILT || return
    @test execute!(sim, solver; abstol = tolerance, reltol = tolerance) ==
          PSID.SIMULATION_FINALIZED
    times = collect(0.0:0.05:5.0)
    _, Vf = get_field_voltage_series(read_results(sim), DC_UNIT; dt = times)
    (; Vt, Ifd, P, Q) = ac_network_inputs(sim, Returns(0.0))(0.0)
    x0, V_ref = m.start(avr, Vt, Vf[1], Ifd; P, Q)
    inputs = ac_network_inputs(sim, Returns(V_ref))
    diagram = solve(
        ODEProblem(ac_diagram!, x0, (0.0, 5.0), (m, avr, inputs)),
        Rodas5P();
        abstol = tolerance,
        reltol = tolerance,
        tstops = stops,
        saveat = times,
    )
    @test SciMLBase.successful_retcode(diagram)
    for (k, t) in enumerate(times)
        any(≈(t), stops) && continue
        @test Vf[k] ≈ m.signals(diagram(t), avr, inputs(t)).Vf atol = atol
    end
    @test maximum(abs, Vf .- Vf[1]) > 0.05
    return
end

@testset "Test $(m.name) with a current in a line trip, $changes" for (m, changes) in (
    (ST8C_MODEL, (;)),
    (ST8C_MODEL, (K_i2 = 2.0, VB2_max = 1.2)),
)
    trip = BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1")
    options = (tolerance = 1e-10, atol = 1e-6)
    avr = m.build(; changes...)
    test_event_against_diagram(m, avr, trip, [1.0], MassMatrixModel, Rodas5P(); options...)
end

@testset "Test ST8C with the terminal source in a bus fault, $changes, $(nameof(typeof(solver)))" for changes in
                                                                                                      (
        (;),
        (K_i1 = 4.0, X_l = 0.4, theta_p = -30.0),
    ),
    (model, solver, tolerance) in
    ((MassMatrixModel, Rodas5P(), 1e-10), (ResidualModel, IDA(), 1e-9))

    fault = BusFault(1.0, 1.12, 102; r = 0.05)
    avr = ST8C_TERMINAL_MODEL.build(; changes...)
    test_event_against_diagram(
        ST8C_TERMINAL_MODEL,
        avr,
        fault,
        [1.0, 1.12],
        model,
        solver;
        tolerance = tolerance,
        atol = 1e-6,
    )
end

@testset "$(m.name) with a current does not allocate memory, $(nameof(typeof(machine)))" for m in
                                                                                             (
        ST8C_MODEL,
        ST8C_TERMINAL_MODEL,
    ),
    machine in (ac_machine(), machine_genrou(), machine_marconato(), machine_oneDoneQ())

    sim = input_simulation(build_rebased_case(m.build(); machine = machine))
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    x0 = sim.x0_init[PSID.get_ix_range(wrapper)]
    dual(x) = PSID.ForwardDiff.Dual{:test}(x, 1.0, 0.0)
    allocated(f, args) = @allocated f(args...)
    for x in (x0, dual.(x0))
        inner_vars = ones(eltype(x), PSID.GEN_INNER_VARS_SIZE)
        current = (x, inner_vars, wrapper)
        @inferred PSID._terminal_current(current...)
        allocated(PSID._terminal_current, current)
        @test allocated(PSID._terminal_current, current) == 0
        equations = (x, similar(x), inner_vars, wrapper, nothing, 0.0)
        allocated(PSID.mdl_avr_ode!, equations)
        @test allocated(PSID.mdl_avr_ode!, equations) == 0
    end
end

st8c_flag_case(flag) = build_rebased_case(ac_st8c(; SW1_Flag = flag))

@testset "Test the message about the source flag $flag of ST8C" for flag in -1:3
    inputs() =
        PSID.SimulationInputs(ResidualModel, st8c_flag_case(flag), ConstantFrequency())
    if flag in 0:2
        logs, _ = Test.collect_test_logs(inputs)
        messages = filter(contains("SW1_Flag"), [string(log.message) for log in logs])
        warning = "Device $DC_UNIT: ST8C has SW1_Flag = 0, and the simulation uses the source from the terminal, as for 1. The model defines only 1 and 2, so set 1 or 2."
        @test messages == (flag == 0 ? [warning] : [])
    else
        @test_throws "Device $DC_UNIT: ST8C has SW1_Flag = $flag" inputs()
    end
end

@testset "A source flag of 0 of ST8C is the terminal source, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in (
    (MassMatrixModel, Rodas5P()),
    (ResidualModel, IDA()),
)
    terminal_flags, constant = map(((0, 1), (2,))) do flags
        map(flags) do flag
            fault = BusFault(1.0, 1.12, 102; r = 0.05)
            sim = input_simulation(
                st8c_flag_case(flag),
                fault;
                model = model,
                tspan = (0.0, 2.0),
            )
            @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9, saveat = 0.01) ==
                  PSID.SIMULATION_FINALIZED
            results = read_results(sim)
            series = get_field_voltage_series(results, DC_UNIT; dt = 0.01)
            return sim.x0_init, results.solution.u, last(series)
        end
    end
    @test first(terminal_flags) == last(terminal_flags)
    @test maximum(abs, last(first(terminal_flags)) - last(only(constant))) > 0.1
end

@testset "Test the errors of ST8C without a voltage of its first rectifier" begin
    start(; changes...) =
        avr_block(ac_st8c(; changes...))
    @test_throws "its source voltage is 0.0, with SW1_Flag = 2, K_p = 0.0." start(;
        K_p = 0.0,
    )
    @test_throws "its source voltage is -4.0, with SW1_Flag = 2, K_p = -4.0." start(;
        K_p = -4.0,
    )
    message = "its source voltage is 0.0, with SW1_Flag = 1, K_p = 0.0 and K_i1 = 0.0."
    @test_throws message start(; SW1_Flag = 1, K_p = 0.0)
    @test_throws "the field current blocks it, with K_c1 = 9.0" start(; K_c1 = 9.0)
    @test_throws "VB1_max = 0.0" start(; VB1_max = 0.0)
end
