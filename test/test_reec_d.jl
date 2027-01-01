"""
Test REEC_D, the WECC electrical control for renewable units and batteries, with the converter
REGC_C.

The expected values come from the block diagram and the logic in the WECC memo Rev27b of February
2023: closed forms, transfer functions and a separate solution against an infinite bus.
"""

using PowerSimulationsDynamics:
    VoltageLogic, _change, _limit_commands, _limited_pi, _link_bounds, _table_limit

include(joinpath(TEST_FILES_DIR, "utils", "reec_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "network_cases.jl"))

const REEC_FLAGS = (
    "Q over V" => (;),
    "voltage control" => (; Q_Flag = true),
    "reactive power and voltage control" => (; Q_Flag = true, V_Flag = true),
    "power factor over V" => (; PF_Flag = true),
    "power factor, reactive power and voltage control" =>
        (; PF_Flag = true, Q_Flag = true, V_Flag = true),
)
const REEC_STATES = [:Vt_filt, :P_ord, :V_cmp, :ξ_icv, :I_icv, :ξ_Q, :P_filt, :P_rl]

@testset "REEC_D starts at the closed form: $name, P = $P" for (name, flags) in REEC_FLAGS,
    P in (0.7, -0.6)

    for options in (
        (; X_c = 0.08, R_c = 0.01, VC_Flag = true, dP_lim = (min = -2.0, max = 2.0)),
        (; K_c = 0.05, V_ref0 = 1.1, V_ref1 = 0.02),
    )
        p = reec_parameters(; flags..., options...)
        sys = reec_case(p; P)
        s, _ = reec_start(sys, p; P)
        for (model, solver) in REGC_SOLVERS
            sim = regc_simulation(sys; model)
            start = read_initial_conditions(sim)[REGC]
            for (name, value) in zip(REEC_STATES, s[12:end])
                haskey(start, name) && @test start[name] ≈ value atol = 1e-8
            end
            # The start is a steady state, so a run without a change stays there.
            @test is_stable(small_signal_analysis(sim))
            @test execute!(sim, solver; REGC_TOLERANCES...) ==
                  PSID.SIMULATION_FINALIZED
            solution = PSID.get_solution(read_results(sim)).u
            @test maximum(abs, last(solution) .- first(solution)) < 1e-7
        end
    end
end

@testset "REEC_D matches a separate solution of its diagram: $name" for (
    name,
    P,
    options,
    kinds,
) in (
    ("Q over V", 0.7, (;), (:P_ref, :Q_ref, :angle_jump, :fault)),
    ("charging, power ramp", -0.6, (; Rate_Flag = true), (:P_ref, :Q_ref, :fault)),
    (
        "voltage control, Q priority, reactive droop",
        0.7,
        (; Q_Flag = true, PQ_Flag = false, K_c = 0.05),
        (:P_ref, :V_ref, :fault),
    ),
    (
        "reactive power and voltage control, line drop",
        0.7,
        (; Q_Flag = true, V_Flag = true, VC_Flag = true, R_c = 0.01, X_c = 0.08),
        (:P_ref, :Q_ref, :fault),
    ),
    (
        "charging, reactive power and voltage control, Q priority",
        -0.6,
        (; Q_Flag = true, V_Flag = true, PQ_Flag = false),
        (:Q_ref, :fault),
    ),
    (
        "power factor, rate limit",
        0.7,
        (; PF_Flag = true, Q_Flag = true, V_Flag = true, dP_lim = (min = -1.0, max = 1.0)),
        (:P_ref, :angle_jump, :fault),
    ),
    (
        "tables",
        0.7,
        (;
            VDL_q = [(x = 0.2, y = 0.3), (x = 0.6, y = 1.2), (x = 1.2, y = 1.2)],
            VDL_p = [(x = 0.3, y = 0.2), (x = 0.8, y = 1.2)],
        ),
        (:fault, :deep_fault),
    ),
)
    p = reec_parameters(; options...)
    # The memo stops an integrator at its limit at once. With the 1 ms of the model, the two linked
    # integrators differ by 3e-5, and with 0.3 ms by 3e-6.
    limit = p.V_Flag ? 5e-5 : 1e-5
    for kind in kinds
        sys = reec_case(p; P)
        s, u = reec_start(sys, p; P)
        test_regc_reference(name, sys, p, kind, s, u; limit)
    end
end

const REEC_PLANTS = (
    "plant control of Q" => (;),
    "plant control of V, line drop, lead" => (;
        plant = plant_parameters(;
            reactive = (;
                Ref_Flag = true,
                VC_Flag = true,
                R_c = 0.02,
                X_c = 0.1,
                T_ft = 0.02,
            ),
        ),
        Q_Flag = true,
        V_Flag = true,
    ),
    "plant control of V gives a voltage" => (;
        plant = plant_parameters(; reactive = (; Ref_Flag = true, K_c = 0.05)),
        Q_Flag = true,
        V_ref1 = 0.02,
    ),
    "plant control of P and Q, rate limit" => (;
        plant = plant_parameters(; active = (; Freq_Flag = true)),
        dP_lim = (min = -1.0, max = 1.0),
    ),
    "plant control of P, power factor" =>
        (; plant = plant_parameters(; active = (; Freq_Flag = true)), PF_Flag = true),
    "plant control of P, slow frequency measurement" =>
        (; plant = plant_parameters(; active = (; Freq_Flag = true, T_freq = 0.1))),
)
with_plant(options) = reec_parameters(; plant = plant_parameters(), options...)

@testset "REEC_D starts at rest with its plant control: $name, P = $P" for (
        name,
        options,
    ) in
                                                                           REEC_PLANTS,
    P in (0.7, -0.6)

    p = with_plant(options)
    sys = reec_case(p; P)
    s, _ = reec_start(sys, p; P)
    a, r = p.plant
    # The integrators without their gains, and the part of the output without the lead
    x = s[28:33]
    expected = (
        p_flt = x[1],
        ξ_P = x[2] / a.K_ig,
        p_ext = x[3],
        q_flt = x[4],
        V_cflt = x[4],
        ξq_oc = x[5] / r.K_i,
        q_LL = x[6] * (1 - r.T_ft / r.T_fv),
    )
    for (model, solver) in REGC_SOLVERS
        sim = regc_simulation(sys; model)
        start = read_initial_conditions(sim)[REGC]
        found = filter(name -> haskey(start, name), keys(expected))
        @test length(found) == 3 * a.Freq_Flag + 3 * !p.PF_Flag
        for name in found
            @test start[name] ≈ expected[name] atol = 1e-8
        end
        @test is_stable(small_signal_analysis(sim))
        @test execute!(sim, solver; REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
        solution = PSID.get_solution(read_results(sim)).u
        @test maximum(abs, last(solution) .- first(solution)) < 1e-7
    end
end

@testset "REEC_D matches a separate solution with its plant control: $name" for (
    (name, options),
    P,
) in zip(
    REEC_PLANTS,
    (0.7, -0.6, 0.7, -0.6, 0.7, -0.6),
)
    p = with_plant(options)
    # With two integrators that come to their limits, as in the cases above
    limit = p.Q_Flag ? 5e-5 : 1e-5
    # Below 0.3 pu, PSID holds the frequency that it measures.
    drop = p.plant.active.Freq_Flag ? :sag : :fault
    signal =
        p.PF_Flag ? () : (p.plant.reactive.Ref_Flag ? (:V_ref,) : (:Q_ref,))
    for kind in (:P_ref, signal..., :angle_jump, drop)
        sys = reec_case(p; P)
        s, u = reec_start(sys, p; P)
        test_regc_reference(name, sys, p, kind, s, u; limit)
    end
end

@testset "REEC_D matches a separate solution with its plant control and its dip logic" begin
    p = with_plant((;
        plant = plant_parameters(;
            active = (; Freq_Flag = true),
            reactive = (; Ref_Flag = true, K_c = 0.05),
        ),
        Vdip_lim = (min = 0.9, max = 1.1),
        T_hld = 0.1,
        T_hld2 = 0.2,
        Q_Flag = true,
        V_Flag = true,
        PQ_Flag = false,
    ))
    sys = reec_case(p)
    s, u = reec_start(sys, p)
    test_regc_reference("dip logic", sys, p, :two_faults, s, u; limit = 5e-5)
end

@testset "The plant control of REEC_D does not wind up" begin
    # Both outputs are at their limits, and then the references go back.
    p = with_plant((;
        plant = plant_parameters(;
            active = (; Freq_Flag = true, P_lim = (min = 0.0, max = 0.8)),
            reactive = (; Q_lim = (min = -0.3, max = 0.3)),
        ),
    ))
    sys = reec_case(p)
    s, u = reec_start(sys, p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    steps = [
        ControlReferenceChange(0.1, unit, :P_ref, 1.0),
        ControlReferenceChange(0.1, unit, :Q_ref, 0.5),
        ControlReferenceChange(3.0, unit, :P_ref, u.P),
        ControlReferenceChange(3.0, unit, :Q_ref, u.Q),
    ]
    events = [(0.1, (P = 1.0, Q = 0.5)), (3.0, (P = u.P, Q = u.Q))]
    res = run_regc(sys, steps; tspan = (0.0, 5.0))
    @test regc_state(res, :p_ext)[300] ≈ 0.8 atol = 1e-6
    @test regc_state(res, :q_LL)[300] ≈ 0.3 atol = 1e-6
    differences =
        regc_differences(regc_series(res), regc_reference(s, p, u, events, 5.0; h = 1e-5))
    @test first(maximum(differences)) < 1e-3
end

@testset "REEC_D has the transfer functions of its diagram" begin
    # At a stiff bus, V = 1 and Q = Iq. The lags of the converter are faster by a known factor.
    p = reec_parameters(; Xg = 4e-4, rf = 0.0, T_e = 0.0, Rrpwr = 999.0, K_ip = 2.0)
    frequencies = exp10.(range(-1, 3; length = 40))
    current_loop(s) = regc_loop(p, s)
    C1(s) = p.K_qp + p.K_qi / s
    C2(s) = p.K_vp + p.K_vi / s
    # The reactance of the network gives a small voltage to the voltage control.
    voltage(s) = p.Xg * current_loop(s) / (1 + s * p.T_r1)
    cases = (
        ("P", (;), :P_ref, :P, s -> 1 / (1 + s * p.T_pord)),
        ("Q over V", (;), :Q_ref, :Q, s -> 1 / (1 + s * p.T_iq)),
        (
            "voltage control",
            (; Q_Flag = true),
            :V_ref,
            :Q,
            s -> C2(s) / (1 + C2(s) * voltage(s)),
        ),
        (
            "reactive power control",
            (; Q_Flag = true, V_Flag = true),
            :Q_ref,
            :Q,
            s -> C1(s) * C2(s) / (1 + C2(s) * (C1(s) * current_loop(s) + voltage(s))),
        ),
    )
    for (name, flags, input, output, H) in cases
        sys = reec_case(reec_parameters(; p..., flags...); V = 1.0)
        m = linearize(
            regc_simulation(sys);
            inputs = [ControlInput(REGC, input)],
            outputs = [ControlOutput(REGC, output)],
        )
        response = frequency_response(m, frequencies)
        expected =
            [H(im * ω) * current_loop(im * ω) for ω in frequencies] .* REGC_BASE ./ 100.0
        @testset "$name" begin
            @test maximum(abs.(response[1, 1, :] .- expected) ./ abs.(expected)) < 2e-2
        end
    end
end

@testset "REEC_D gives a table of current limits by voltage" begin
    table = IS.XY_COORDS[(x = 0.2, y = 0.0), (x = 0.5, y = 1.0), (x = 1.2, y = 0.4)]
    for (V, I) in ((0.0, 0.0), (0.2, 0.0), (0.35, 0.5), (0.5, 1.0), (0.85, 0.7), (1.5, 0.4))
        @test _table_limit(table, V) ≈ I
    end
    @test _table_limit(IS.XY_COORDS[], 1.0) == Inf
    # A maximum below zero forces the reactive current to it.
    p = reec_parameters(; VDL_q = [(x = 1.0, y = 1.0), (x = 1.2, y = -0.5)])
    control = reec_controls(p).inner_control
    @test _limit_commands(control, VoltageLogic(), 1.3, 0.2, (low, high) -> 0.9).Iq_cmd ==
          -0.5
end

@testset "REEC_D holds the current limit, P priority = $PQ_Flag, P = $P" for PQ_Flag in
                                                                             (true, false),
    P in (0.7, -0.7)

    # The part `Ke` of the limit is left for charging. The reactive reference asks for too much.
    p = reec_parameters(; PQ_Flag, Ke = 0.8, I_cmd = 0.9, K_qv = 0.0)
    sys = reec_case(p; P)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    steps = [
        ControlReferenceChange(0.1, unit, :P_ref, sign(P)),
        ControlReferenceChange(0.1, unit, :Q_ref, 0.8),
    ]
    final = map(last, regc_series(run_regc(sys, steps; tspan = (0.0, 30.0))))
    Ip, Iq = final.P / final.V, final.Q / final.V
    if PQ_Flag
        expected = P > 0.0 ? min(1.0 / final.V, 0.9) : -min(1.0 / final.V, 0.72)
        @test Ip ≈ expected atol = 1e-6
        @test Iq ≈ min(0.8 / final.V, sqrt(0.9^2 - expected^2)) atol = 1e-6
    else
        @test Iq ≈ 0.8 / final.V atol = 1e-6
        rest = sqrt(0.9^2 - Iq^2)
        @test Ip ≈ (P > 0.0 ? rest : -0.8 * rest) atol = 1e-6
    end
end

@testset "REEC_D does not wind up its two integrators, P priority = $PQ_Flag" for PQ_Flag in
                                                                                  (
    true,
    false,
)
    p = reec_parameters(;
        Q_Flag = true,
        V_Flag = true,
        PQ_Flag,
        I_cmd = 0.8,
        V_lim = (min = 0.8, max = 1.4),
    )
    sys = reec_case(p)
    s, u = reec_start(sys, p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    steps = [
        ControlReferenceChange(0.1, unit, :Q_ref, 1.2),
        ControlReferenceChange(3.0, unit, :Q_ref, u.Q),
    ]
    res = run_regc(sys, steps; tspan = (0.0, 5.0))
    # It rests while the current is at its limit, below the limit of the voltage reference.
    ξ_Q = regc_state(res, :ξ_Q)
    @test maximum(abs, ξ_Q[250:300] .- ξ_Q[250]) < 1e-6
    @test ξ_Q[300] < 1.39
    # With P priority the limit moves, and the result of the lines of the memo depends on the
    # integration method. So the separate solution is only for Q priority.
    PQ_Flag && continue
    @test regc_state(res, :ξ_icv)[300] ≈ 0.8 atol = 1e-6
    events = [(0.1, (Q = 1.2,)), (3.0, (Q = u.Q,))]
    differences =
        regc_differences(regc_series(res), regc_reference(s, p, u, events, 5.0; h = 1e-5))
    # The difference is in proportion to the 1 ms of the model: 1.0e-3 here, 1.0e-4 with 0.1 ms.
    @test first(maximum(differences)) < 1.2e-3
end

@testset "REEC_D without time constants is the limit of small ones, $name" for (
    name,
    flags,
) in
                                                                               REEC_FLAGS
    runs = map((0.0, 1e-5)) do T
        # The current loops keep the voltage from acting on itself without a delay.
        lags = (T_rv = T, T_p = T, T_r1 = T, T_iq = T, T_pord = T)
        p = reec_parameters(; flags..., lags...)
        sys = reec_case(p)
        s, u = reec_start(sys, p)
        return regc_series(run_regc(sys, first(regc_event(:P_ref, sys, u))))
    end
    for key in (:P, :Q, :V, :I, :δ)
        @test maximum(abs, runs[1][key] .- runs[2][key]) < 1e-3
    end
end

@testset "REGC_C limits the rate of the current of a battery that charges" begin
    # Down from zero at the rate `Rrpwr`, and up at once
    p = reec_parameters(; Rrpwr = 0.5)
    sys = reec_case(p; P = -0.7)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    steps = [
        ControlReferenceChange(0.1, unit, :P_ref, -0.4),
        ControlReferenceChange(0.3, unit, :P_ref, -0.7),
    ]
    x = regc_state(run_regc(sys, steps), :Ip_rl)
    @test x[18] > -0.45
    @test (x[75] - x[35]) / 0.4 ≈ -0.5 atol = 1e-6
end

@testset "REEC_D does not depend on the frame of the network" begin
    p = reec_parameters(; Q_Flag = true, V_Flag = true)
    series = map((ConstantFrequency(), ReferenceBus())) do frequency_reference
        sys = build_three_bus_case(generator -> regc_unit(generator, p; reec_controls(p)...))
        load = only(get_components(StandardLoad, sys))
        step = LoadChange(0.1, load, :P_ref_impedance, 1.7)
        res = run_regc(sys, step; frequency_reference)
        return last(get_reactivepower_series(res, REGC))
    end
    @test maximum(abs, series[1] .- first(series[1])) > 1e-4
    @test maximum(abs, series[1] .- series[2]) < 1e-6
end

@testset "REEC_D takes an InputSignal as a step of each reference" begin
    for (signal, flags) in ((:P_ref, (;)), (:Q_ref, (;)), (:V_ref, (; Q_Flag = true)))
        p = reec_parameters(; flags...)
        a, b = map((true, false)) do is_step
            sys = reec_case(p)
            _, u = reec_start(sys, p)
            unit = get_component(PSY.DynamicInverter, sys, REGC)
            value = (P_ref = u.P, Q_ref = u.Q, V_ref = u.V)[signal]
            change = if is_step
                ControlReferenceChange(0.1, unit, signal, value + 0.01)
            else
                InputSignal(ControlInput(REGC, signal), t -> t < 0.1 ? 0.0 : 0.01, [0.1])
            end
            return regc_series(run_regc(sys, change; tspan = (0.0, 0.5)))
        end
        @test maximum(abs, a.I .- first(a.I)) > 1e-3
        for key in (:P, :Q, :V, :I, :δ)
            @test maximum(abs, a[key] .- b[key]) < 1e-8
        end
    end
end

# The second converter itself is unstable on this network if it charges at 0.3 pu or more, so these
# runs only produce power.
@testset "REEC_D runs with the converter $name" for (name, converter, filter) in (
    ("REGCA", converter_regca(), filt_current()),
    (
        "REGCA as a voltage source",
        converter_regca_voltage(),
        LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.0, lg = 0.2, rg = 0.01),
    ),
)
    p = reec_parameters(; Q_Flag = true)
    sys = reec_case(p; converter, filter)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    res = run_regc(sys, ControlReferenceChange(0.1, unit, :P_ref, 0.6); tolerances = (;))
    P = last(get_activepower_series(res, REGC))
    @test abs(last(P) - 0.3) < 0.01
end

@testset "REEC_D starts to charge a battery from zero, $name" for (name, state, options) in
                                                                  (
        ("REGC_C", :Ip_rl, (;)),
        ("REGCA", :Ip, (; filter = filt_current())),
    ),
    Rrpwr in (1.0, 2.0),
    (model, solver) in REGC_SOLVERS

    # Without the lag of the power order, the command steps below the rate limit.
    p = reec_parameters(; Rrpwr, T_pord = 0.0)
    if name == "REGCA"
        converter = converter_regca()
        PSY.set_Rrpwr!(converter, Rrpwr)
        options = (; options..., converter)
    end
    sys = reec_case(p; P = 0.0, options...)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    res = run_regc(sys, ControlReferenceChange(0.1, unit, :P_ref, -0.5); model, solver)
    Ip = regc_state(res, state)
    @test maximum(abs, Ip[1:11]) < 1e-3
    @test (Ip[31] - Ip[16]) / 0.15 ≈ -Rrpwr atol = 1e-5
    @test last(Ip) ≈ -0.5 atol = 0.01
end

@testset "REEC_D rejects data that it cannot hold" begin
    inputs(sys) = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
    function start(sys)
        data = inputs(sys)
        wrapper = only(PSID.get_dynamic_injectors(data))
        return PSID.initialize_dynamic_device!(
            wrapper,
            get_component(ThermalStandard, sys, REGC),
            PSID.get_operating_point(data),
            zeros(PSID.get_inner_vars_count(PSID.get_device(wrapper))),
        )
    end
    for (text, options) in (
        ("speed of a wind turbine", (; P_Flag = true)),
        ("power factor would give a voltage", (; PF_Flag = true, Q_Flag = true)),
        ("between 0 and 1", (; Ke = 1.5)),
        ("must increase", (; VDL_p = [(x = 1.0, y = 1.0), (x = 0.5, y = 1.0)])),
        ("must not be negative", (; VDL_p = [(x = 0.5, y = -0.5), (x = 1.0, y = 1.0)])),
        ("set V_Flag = false, which is the same model", (; V_Flag = true)),
    )
        @test_throws Regex(text) inputs(reec_case(reec_parameters(; options...)))
    end
    # Each part of the control needs the other two.
    p = reec_parameters()
    controls = reec_controls(p)
    for (part, text) in (
        :active_power_control => "does not work with the reactive power control",
        :reactive_power_control => "does not work with the reactive power control",
        :inner_control => "does not give the references",
    )
        others = controls[filter(!=(part), keys(controls))]
        @test_throws text inputs(regc_case(p; others...))
    end
    @test_throws "does not give the references" inputs(
        regc_case(p; outer_control_TypeAB()..., controls.inner_control),
    )
    for (text, P, options) in (
        ("terminal voltage", 0.7, (; Vdip_lim = (min = 1.05, max = 2.0))),
        ("power order", 0.7, (; P_lim = (min = 0.0, max = 0.5))),
        ("active current", -0.7, (; Ke = 0.2)),
        ("reactive current", 0.7, (; VDL_q = [(x = 1.0, y = 0.05)])),
        ("voltage control", 0.7, (; Q_Flag = true, V_lim = (min = 0.9, max = 1.0))),
        ("reference", 0.7, (; Q_lim = (min = 0.0, max = 0.01))),
        ("no power factor to hold", 0.001, (; PF_Flag = true)),
        (
            "plant control of its ActiveRenewableControllerAD",
            0.7,
            (;
                plant = plant_parameters(;
                    active = (; Freq_Flag = true, P_lim = (min = 0.0, max = 0.5)),
                )
            ),
        ),
        (
            "plant control of its ReactiveRenewableControllerAD",
            0.7,
            (;
                plant = plant_parameters(;
                    reactive = (; Q_lim = (min = 0.0, max = 0.01)),
                )
            ),
        ),
    )
        @test_throws text start(reec_case(reec_parameters(; options...); P))
    end
    # The current before the injection has a limit only in the voltage control.
    injection = (;
        VDL_q = [(x = 1.0, y = 0.5)],
        K_qv = 100.0,
        V_ref0 = 1.2,
        Iqinj_lim = (min = -0.8, max = 0.8),
    )
    @test !isempty(start(reec_case(reec_parameters(; injection...))))
    @test_throws "reactive current without the injection" start(
        reec_case(reec_parameters(; injection..., Q_Flag = true)),
    )
end

@testset "REEC_D rejects a plant control without its data" begin
    inputs(p) = PSID.SimulationInputs(MassMatrixModel, reec_case(p), ConstantFrequency())
    plant = plant_parameters()
    @test_throws "Plant_Flag is true in its ActiveRenewableControllerAD and false" inputs(
        reec_parameters(; plant = (; plant.active, NO_PLANT.reactive)),
    )
    # The default of the flag without the data of the plant control
    @test_throws "K_i = 0.0 of its plant control must be above zero" inputs(
        reec_parameters(; plant = (active = (;), reactive = (;))),
    )
    for (part, name) in (
        (:active, :K_ig),
        (:active, :T_p),
        (:active, :T_g),
        (:reactive, :K_i),
        (:reactive, :T_fltr),
        (:reactive, :T_fv),
    )
        data = (; plant.active..., Freq_Flag = true), plant.reactive
        zero_data = NamedTuple{(:active, :reactive)}(data)
        zero_data = merge(zero_data, (; part => (; zero_data[part]..., name => 0.0)))
        text = "$name = 0.0 of its plant control must be above zero."
        name in (:K_ig, :K_i) && (text *= " For a plant control without this part, set it")
        @test_throws text inputs(reec_parameters(; plant = zero_data))
    end
    @test_logs (:warn, r"D_dn = -20.0 of its plant control") match_mode = :any inputs(
        reec_parameters(;
            plant = plant_parameters(; active = (; Freq_Flag = true, D_dn = -20.0)),
        ),
    )
end

@testset "REEC_D holds a part of the plant control as its error text says" begin
    p = reec_parameters(;
        plant = plant_parameters(;
            active = (; Freq_Flag = true),
            reactive = (; K_p = 0.0, K_i = 1.0, e_lim = (min = 0.0, max = 0.0)),
        ),
    )
    sys = reec_case(p)
    _, u = reec_start(sys, p)
    results = run_regc(sys, first(regc_event(:P_ref, sys, u)))
    output = last(get_state_series(results, (REGC, :q_LL)))
    @test all(q -> isapprox(q, u.Q; atol = 1e-9), output)
end

@testset "REEC_D warns about a change of a reference that it does not use" begin
    for (flags, unused, used) in (
        (
            (; Q_Flag = true, plant = plant_parameters()),
            :V_ref,
            ":P_ref, :Q_ref",
        ),
        (
            (;
                plant = plant_parameters(;
                    active = (; Freq_Flag = true),
                    reactive = (; Ref_Flag = true),
                )
            ),
            :Q_ref,
            ":V_ref, :ω_ref, :P_ref",
        ),
        ((; PF_Flag = true), :Q_ref, ":P_ref"),
        ((; Q_Flag = true), :Q_ref, ":V_ref, :P_ref"),
        ((;), :V_ref, ":P_ref, :Q_ref"),
        ((;), :ω_ref, ":P_ref, :Q_ref"),
    )
        sys = reec_case(reec_parameters(; flags...))
        unit = get_component(PSY.DynamicInverter, sys, REGC)
        change = ControlReferenceChange(0.1, unit, unused, 0.2)
        sim = regc_simulation(sys, [change])
        log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
        text = "$REGC: the ControlReferenceChange at 0.1 s sets :$unused, which has no effect at the start of the simulation. The references that act at the start: $used."
        @test occursin(text, log)
    end
end

@testset "REEC_D has no weight in the frequency of the buses" begin
    unit = get_component(PSY.DynamicInverter, reec_case(reec_parameters()), REGC)
    @test isnothing(@test_logs PSID._check_impedance(PSID._internal_impedance(unit), unit))
end

@testset "REEC_D is type stable: $name" for (name, flags) in
                                            (REEC_FLAGS..., REEC_PLANTS...)
    p = reec_parameters(; flags..., dP_lim = (min = -1.0, max = 1.0))
    wrapper = PSID.get_dynamic_wrapper(regc_simulation(reec_case(p)).inputs, REGC)
    device = PSID.get_device(wrapper)
    for one in (1.0, PSID.ForwardDiff.Dual{:test}(1.0, 1.0))
        states = fill(one, PSY.get_n_states(device))
        inner_vars = fill(0.9 * one, PSID.get_inner_vars_count(device))
        ode = zero(states)
        @inferred PSID.mdl_outer_ode!(states, ode, inner_vars, one, wrapper, nothing, 0.0)
        @inferred PSID.mdl_inner_ode!(states, ode, inner_vars, wrapper, nothing, 0.0)
    end
end

##################################### Voltage dip logic ####################################

const REEC_DIP = (; Vdip_lim = (min = 0.9, max = 1.1), K_qv = 1.0)

@testset "REEC_D matches a separate solution with its dip logic: $name" for (
    name,
    P,
    options,
    kinds,
) in
                                                                            (
    (
        "holds of the last commands",
        0.7,
        (; REEC_DIP..., T_hld = 0.1, T_hld2 = 0.2),
        (:fault, :two_faults),
    ),
    (
        "hold of a given current, P and Q control, Q priority",
        0.7,
        (;
            REEC_DIP...,
            T_hld = -0.1,
            Iq_frz = 0.1,
            Q_Flag = true,
            V_Flag = true,
            PQ_Flag = false,
        ),
        (:fault,),
    ),
    (
        "hold of a given current that goes on in a new dip",
        0.7,
        (; REEC_DIP..., T_hld = -0.2, Iq_frz = 0.1),
        (:two_faults,),
    ),
    (
        "blocking",
        0.7,
        (; V_blk_lim = (min = 0.7, max = 1.2), T_blk = 0.08, Rrpwr = 2.0),
        (:fault, :two_faults, :swell),
    ),
    (
        "blocking and holds of a battery that charges",
        -0.6,
        (;
            REEC_DIP...,
            T_hld = 0.1,
            T_hld2 = 0.05,
            V_blk_lim = (min = 0.7, max = 1.2),
            T_blk = 0.08,
            Q_Flag = true,
        ),
        (:fault,),
    ),
)
    p = reec_parameters(; options...)
    limit = p.V_Flag ? 5e-5 : 1e-5
    for kind in kinds
        sys = reec_case(p; P)
        s, u = reec_start(sys, p; P)
        test_regc_reference(name, sys, p, kind, s, u; limit)
    end
end

@testset "REEC_D blocks the current and gives it back after the delay" begin
    p = reec_parameters(; V_blk_lim = (min = 0.7, max = 1.2), T_blk = 0.1, Rrpwr = 1.0)
    sys = reec_case(p)
    _, u = reec_start(sys, p)
    sim = regc_simulation(sys, first(regc_event(:fault, sys, u)))
    # A second run starts without the state of the first one.
    x = map(1:2) do _
        @test execute!(sim, Rodas5P(); REGC_TOLERANCES..., saveat = 0.001) ==
              PSID.SIMULATION_FINALIZED
        return regc_series(read_results(sim))
    end
    @test x[1].I == x[2].I
    I, t, V = x[1].I, x[1].ts, regc_state(read_results(sim), :Vt_filt)
    first_block, end_block = t[findfirst(V .<= 0.7)], t[findlast(V .<= 0.7)]
    @test maximum(I[first_block + 0.01 .< t .< end_block + 0.099]) < 1e-3
    # Then the active current returns at its rate limit.
    Ip = regc_state(read_results(sim), :Ip_rl)
    a, b = findfirst(t .> end_block + 0.4), findfirst(t .> end_block + 0.5)
    @test (Ip[b] - Ip[a]) / (t[b] - t[a]) ≈ 1.0 atol = 1e-3
end

@testset "REEC_D holds Ipcmd and Ipmax after a dip" begin
    # Followed: the memo holds the command and `Ipmax`, and not only the limit of REEC_A.
    # The upper limit is above the voltage of the recovery, which would start a new dip.
    p = reec_parameters(; REEC_DIP..., Vdip_lim = (min = 0.9, max = 1.3), T_hld2 = 0.3)
    sys = reec_case(p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    _, u = reec_start(sys, p)
    steps = [
        first(regc_event(:fault, sys, u))
        ControlReferenceChange(0.35, unit, :P_ref, 0.4)
    ]
    res = run_regc(sys, steps; tspan = (0.0, 1.0))
    Ip, V = regc_state(res, :Ip_rl), regc_state(res, :Vt_filt)
    start = findlast(V .< 0.9)
    # The order of the start, 0.7, at the voltage where the dip ends, 0.9, with the 1 ms of `Ip_rl`
    @test maximum(abs, Ip[(start + 3):(start + 29)] .- 0.7 / 0.9) < 1e-6
    @test Ip[end] ≈ 0.4 / V[end] atol = 1e-3
end

@testset "REEC_D: limits of -1 and 2 disable a part at each voltage" begin
    disabled, enabled = (min = -1.0, max = 2.0), (min = 0.9, max = 1.1)
    for (Vdip_lim, V_blk_lim) in ((enabled, disabled), (disabled, enabled)), V in (2.0, 2.5)
        control = reec_controls(reec_parameters(; Vdip_lim, V_blk_lim)).inner_control
        commands = (Iq_bl = 0.3, Ip_cmd = 0.6, Ip_max = 0.7, I_icv = 0.2, P_ord = 0.5)
        measured = (; V, get_commands = () -> commands)
        logic = PSID._find_sides(control, measured, VoltageLogic(), 1.0)
        @test logic.is_dip == (Vdip_lim == enabled)
        @test logic.is_blocked == (V_blk_lim == enabled)
    end
end

@testset "REEC_D: a new dip ends a hold, and blocking wins over all" begin
    p = reec_parameters(; T_hld = 0.1, T_hld2 = 0.2, V_blk_lim = (min = 0.5, max = 1.3))
    control = reec_controls(reec_parameters(; p..., Vdip_lim = (min = 0.9, max = 1.1)))
    logic = VoltageLogic()
    commands = (Iq_bl = 0.3, Ip_cmd = 0.6, Ip_max = 0.7, I_icv = 0.2, P_ord = 0.5)
    step!(V, t) =
        logic = PSID._find_sides(
            control.inner_control,
            (; V, get_commands = () -> commands),
            logic,
            t,
        )
    step!(0.8, 1.0)
    @test logic.is_dip && !logic.is_blocked
    step!(1.0, 1.1)
    @test !logic.is_dip && logic.holds_Iq && logic.holds_Ip
    @test (logic.Iq_bl, logic.Ip_cmd, logic.Ip_max) == (0.3, 0.6, 0.7)
    step!(0.8, 1.15)
    @test logic.is_dip && !logic.holds_Iq && !logic.holds_Ip
    step!(1.0, 1.2)
    step!(1.0, 1.31)
    @test !logic.holds_Iq && logic.holds_Ip
    step!(0.4, 1.35)
    @test logic.is_blocked
    logic = _change(logic; holds_Ip = true, holds_Iq = true)
    signals = _limit_commands(control.inner_control, logic, 0.4, 0.9, (low, high) -> 0.9)
    @test iszero(signals.Ip_cmd) && iszero(signals.Iq_cmd)

    # The hold of `Iq_frz` goes on in a new dip until its time ends.
    control.inner_control.T_hld = -0.1
    logic = VoltageLogic()
    step!(0.8, 1.0)
    step!(1.0, 1.1)
    step!(0.8, 1.15)
    @test logic.is_dip && logic.holds_Iq && !logic.holds_Ip
    step!(0.8, 1.21)
    @test logic.is_dip && !logic.holds_Iq
end

# Commands for the voltage and the two currents in `x`, with both limits equal to the voltage
function limited_commands(PQ_Flag, x)
    table = [(x = 0.0, y = 0.0), (x = 1.0, y = 1.0)]
    p = reec_parameters(; PQ_Flag, VDL_q = table, VDL_p = table)
    control = reec_controls(p).inner_control
    commands = _limit_commands(control, VoltageLogic(), x[1], x[2], (low, high) -> x[3])
    return commands.Ip_cmd, commands.Iq_cmd
end

const THREE_SOLVERS = (
    ("Rodas5P", MassMatrixModel, Rodas5P(), (;)),
    ("IDA", ResidualModel, IDA(), (;)),
    (
        "IDA with KLU",
        ResidualModel,
        IDA(; linear_solver = :KLU),
        (; sparse_jacobian = true),
    ),
)

voltage_logic_changes(sim) =
    PSID._get_side_changes(
        first(PSID._get_switched_blocks(PSID.get_simulation_inputs(sim)))...,
    )

@testset "REEC_D settles in a sag where the hold of Iq_frz lowers the voltage, $name" for (
    name,
    model,
    solver,
    options,
) in THREE_SOLVERS
    p = reec_parameters(; Vdip_lim = (min = 0.9, max = 1.1), T_hld = -0.1)
    sys = reec_case(p; converter = converter_regca(), filter = filt_current())
    source = get_component(Source, sys, "InfBus")
    sag = [
        SourceBusVoltageChange(0.1, source, :V_ref, 0.84),
        SourceBusVoltageChange(0.6, source, :V_ref, 1.0),
    ]
    sim = regc_simulation(sys, sag; model, options...)
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, maxiters = 20_000) ==
          PSID.SIMULATION_FINALIZED
    # The end of a hold can start one more hold, so they are at least 0.1 s apart.
    @test length(voltage_logic_changes(sim)) < 20
end

const REEC_TIMERS =
    (;
        REEC_DIP...,
        T_hld = 0.1,
        T_hld2 = 0.2,
        V_blk_lim = (min = 0.7, max = 1.2),
        T_blk = 0.08,
    )

@testset "REEC_D stops at the end of each timer, also with another event, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in REGC_SOLVERS
    p = reec_parameters(; REEC_TIMERS...)
    sys = reec_case(p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    _, u = reec_start(sys, p)
    fault = first(regc_event(:fault, sys, u))
    function run_steps(steps)
        sim = regc_simulation(sys, PSID.Perturbation[fault; steps]; model)
        @test execute!(sim, solver; REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
        return sim
    end
    get_ends(logic) =
        filter(isfinite, collect(PSID._get_end_times(PSY.get_inner_control(unit), logic)))

    sim = run_steps([])
    changes = voltage_logic_changes(sim)
    ends = unique(reduce(vcat, get_ends.(last.(changes))))
    @test length(ends) == 3
    # The solution has the state before and after each end.
    for time in ends
        @test time in first.(changes)
        @test count(==(time), PSID.get_solution(read_results(sim)).t) == 2
    end
    # A change of the power reference at the same time, or earlier by a rounding error
    for time in (ends..., prevfloat(ends[1], 2))
        sim = run_steps([ControlReferenceChange(time, unit, :P_ref, 0.5)])
        @test length(voltage_logic_changes(sim)) == length(changes)
        @test first.(voltage_logic_changes(sim)) ≈ first.(changes) atol = 1e-9
        @test last(regc_state(read_results(sim), :P_ord)) ≈ 0.5 atol = 1e-3
    end
end

# Two units at bus 102, with half the reactance of the network, so equal units act as one.
const SECOND_UNIT = "generator-102-2"
function reec_pair(p, q; P = 0.7)
    sys = reec_case((; p..., Xg = p.Xg / 2); P)
    first_unit = only(get_components(ThermalStandard, sys))
    unit = ThermalStandard(;
        name = SECOND_UNIT,
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = PSY.get_bus(first_unit),
        active_power_setpoint = P,
        reactive_power_setpoint = nothing,
        rating = PSY.get_rating(first_unit, u"CU"),
        active_power_limits = PSY.get_active_power_limits(first_unit, u"CU"),
        reactive_power_limits = PSY.get_reactive_power_limits(first_unit, u"CU"),
        ramp_limits = nothing,
        operation_cost = PSY.ThermalGenerationCost(nothing),
        base_power = REGC_BASE,
        input_basis = u"CU",
    )
    add_component!(sys, unit)
    add_component!(sys, regc_unit(unit, q; reec_controls(q)...), unit)
    return sys
end

@testset "Two units with REEC_D, $name" for (name, model, solver, options) in THREE_SOLVERS
    p = reec_parameters(; REEC_TIMERS...)
    q = reec_parameters(; p..., T_hld = 0.06, T_hld2 = 0.13, T_blk = 0.03)
    run_fault(sys) = begin
        source = get_component(Source, sys, "InfBus")
        E = PSY.get_internal_voltage(source, u"SU")
        fault = [
            SourceBusVoltageChange(0.1, source, :V_ref, 0.4 * E),
            SourceBusVoltageChange(0.25, source, :V_ref, E),
        ]
        sim = regc_simulation(sys, fault; model, options...)
        @test execute!(sim, solver; REGC_TOLERANCES..., saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return sim
    end
    one, pair =
        read_results(run_fault(reec_case(p))), read_results(run_fault(reec_pair(p, p)))
    for unit in (REGC, SECOND_UNIT), state in (:Vt_filt, :P_ord, :Ip_rl)
        a, b = map(((one, REGC), (pair, unit))) do (results, name)
            return last(get_state_series(results, (name, state); dt = 0.01))
        end
        @test a ≈ b atol = 1e-5
    end
    # Each unit has its own timers.
    sim = run_fault(reec_pair(p, q))
    blocks = PSID._get_switched_blocks(PSID.get_simulation_inputs(sim))
    for (wrapper, control) in filter(block -> last(block) isa RECurrentControlD, blocks)
        changes = PSID._get_side_changes(wrapper, control)
        ends = filter(
            isfinite,
            reduce(vcat, collect.(PSID._get_end_times.(Ref(control), last.(changes)))),
        )
        @test length(unique(ends)) == 3
        @test all(in(first.(changes)), ends)
    end
end

@testset "REEC_D goes on in a dip from saved states" begin
    # A given reference, because zero means the voltage at the start
    p = reec_parameters(; REEC_TIMERS..., V_ref0 = 1.02)
    sys = reec_case(p)
    _, u = reec_start(sys, p)
    fault = first(regc_event(:fault, sys, u))
    execute(sim) =
        @test execute!(sim, Rodas5P(); REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    # `Simulation!` keeps the set points in the system.
    whole = Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), fault)
    execute(whole)
    solution = PSID.get_solution(read_results(whole))
    source = get_component(Source, sys, "InfBus")
    PSY.set_internal_voltage!(source, 0.4 * abs(u.E) * u"SU")
    rest = regc_simulation(
        sys,
        [last(fault)];
        tspan = (0.2, 1.0),
        initialize_simulation = false,
        initial_conditions = solution(0.2),
    )
    execute(rest)
    times = 0.2:0.01:1.0
    difference =
        Array(solution(times)) - Array(PSID.get_solution(read_results(rest))(times))
    @test maximum(abs, difference) < 1e-7
    # With V_ref0 = 0, the reference would be the voltage of the dip.
    control = PSY.get_inner_control(get_component(PSY.DynamicInverter, sys, REGC))
    wrapper = only(PSID.get_dynamic_injectors(PSID.get_simulation_inputs(rest)))
    @test_logs PSID._set_start_values!(wrapper, control, rest.inputs, solution(0.2))
    control.V_ref0 = 0.0
    @test_logs (:warn, r"generator-102-1 starts in a voltage dip, at 0\..* pu") PSID._set_start_values!(
        wrapper,
        control,
        rest.inputs,
        solution(0.2),
    )
    # The dip acts from the start of the run, and each timer after it gives an event.
    changes = voltage_logic_changes(rest)
    @test last(first(changes)).is_dip && last(first(changes)).is_blocked
    @test first.(changes[2:end]) ≈
          filter(>(0.2), first.(voltage_logic_changes(whole))) atol = 1e-7
end

# Without time constants, the dip also acts on algebraic states.
@testset "The build uses the dip of saved states, $(nameof(model))" for (model, solver) in
                                                                        REGC_SOLVERS
    p = reec_parameters(; REEC_TIMERS..., V_ref0 = 1.02, T_iq = 0.0, T_pord = 0.0)
    sys = reec_case(p)
    _, u = reec_start(sys, p)
    fault = first(regc_event(:fault, sys, u))
    whole = Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 0.24), fault)
    @test execute!(whole, Rodas5P(); REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    solution = PSID.get_solution(read_results(whole))
    source = get_component(Source, sys, "InfBus")
    PSY.set_internal_voltage!(source, 0.4 * abs(u.E) * u"SU")
    rest = regc_simulation(
        sys;
        model,
        tspan = (0.2, 0.24),
        initialize_simulation = false,
        initial_conditions = solution(0.2),
    )
    log = read(joinpath(rest.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test !occursin("do not satisfy the algebraic equations", log)
    if model == ResidualModel
        slope = (solution(0.2 + 1e-5) - solution(0.2 - 1e-5)) ./ 2e-5
        is_moving = PSID.get_DAE_vector(rest.inputs)
        @test maximum(abs, (rest.problem.du0 .- slope)[is_moving]) < 0.1
    end
    @test execute!(rest, solver; REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    @test last(PSID.get_solution(read_results(rest)).u) ≈ solution(0.24) atol = 1e-6
end

@testset "Wrong data before a second run leave no results, $field, $reset" for (
    field,
    value,
    reset,
    text,
) in (
    (:Ke, 1.5, false, "between 0 and 1"),
    (:I_max, 0.1, false, "active current"),
    (:Ke, 1.5, true, "between 0 and 1"),
)
    quiet = (; console_level = Logging.Error + 1)
    sim = regc_simulation(reec_case(reec_parameters()))
    read_log() = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test execute!(sim, Rodas5P(); quiet...) == PSID.SIMULATION_FINALIZED
    unit = get_component(PSY.DynamicInverter, PSID.get_system(sim), REGC)
    setproperty!(PSY.get_inner_control(unit), field, value)
    if reset
        PSID.reset!(sim; quiet...)
        @test sim.status == PSID.BUILD_FAILED
        @test isnothing(read_results(sim))
    end
    @test execute!(sim, Rodas5P(); quiet...) == PSID.SIMULATION_FAILED
    @test isnothing(read_results(sim))
    # A reset writes the error of the build in the log, and the run adds its own.
    log = read_log()
    @test occursin(text, log)
    @test occursin("status is BUILD_FAILED", log)
    @test occursin("make a new `Simulation`", log)
    # The failed simulation asks for a new one too.
    @test execute!(sim, Rodas5P(); quiet...) == PSID.SIMULATION_FAILED
    @test occursin(
        r"status is SIMULATION_FAILED.*make a new `Simulation`",
        read_log(),
    )
end

@testset "REEC_D freezes a state without a time constant in a dip" begin
    runs = map((0.0, 1e-5)) do T
        p = reec_parameters(; REEC_DIP..., T_iq = T, T_pord = T, T_hld = 0.1)
        sys = reec_case(p)
        _, u = reec_start(sys, p)
        return regc_series(run_regc(sys, first(regc_event(:fault, sys, u))))
    end
    for key in (:P, :Q, :V, :I, :δ)
        @test maximum(abs, runs[1][key] .- runs[2][key]) < 1e-3
    end
end

# A state or a command at a limit that moves with another state
@testset "The derivatives of the $name do not depend on the chunks" for (name, block, x) in
                                                                        (
    (
        "PI control at its limit",
        x -> _limited_pi(x[1], x[2], 1.0, 20.0, -x[3], x[3]),
        [0.0, 0.5, 0.5],
    ),
    (
        "bounds of the reactive power integrator",
        x -> _link_bounds(x[1], x[2], 20.0, -x[3], x[3]),
        [0.0, 0.5, 0.5],
    ),
    (
        "commands with P priority",
        x -> limited_commands(true, x),
        [0.5, 0.2, 0.5],
    ),
    (
        "commands with Q priority",
        x -> limited_commands(false, x),
        [0.5, 0.5, 0.5],
    ),
)
    f = collect ∘ block
    in_chunks(N) = PSID.ForwardDiff.jacobian(
        f,
        x,
        PSID.ForwardDiff.JacobianConfig(f, x, PSID.ForwardDiff.Chunk(N)),
    )
    @test in_chunks(1) == in_chunks(length(x))
end

@testset "REEC_D rejects data that its dip logic cannot hold" begin
    inputs(p) = PSID.SimulationInputs(MassMatrixModel, reec_case(p), ConstantFrequency())
    @test_throws "T_rv = 0" inputs(reec_parameters(; REEC_DIP..., T_rv = 0.0))
    @test_throws "must not be negative" inputs(
        reec_parameters(; REEC_DIP..., T_hld2 = -1.0),
    )
end
