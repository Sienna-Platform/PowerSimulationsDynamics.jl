"""
Test REGC_C, the WECC converter with a voltage source interface.

The expected values come from the block diagram in the WECC memo Rev27b of February 2023: closed
forms, transfer functions and a separate solution of the diagram against an infinite bus.
"""

using PowerSimulationsDynamics: _limit_phasor

include(joinpath(TEST_FILES_DIR, "utils", "regcc_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "network_cases.jl"))

######################################### Tests ############################################

@testset "REGC_C starts at the closed form, Rate_Flag = $Rate_Flag" for Rate_Flag in
                                                                        (true, false)
    p = regc_parameters(; Rate_Flag, Iqr_lims = (min = -2.0, max = 2.0))
    sys = regc_case(p)
    s, _ = regc_start(sys, p)
    names =
        [:Vmeas, :ξ_Ip, :ξ_Iq, :Ed, :Eq, :ξ_pll, :δ_pll, :Ip, :Iq, :Ip_rl, :Iq_rl]
    for model in (MassMatrixModel, ResidualModel)
        sim = regc_simulation(sys; model)
        start = read_initial_conditions(sim)[REGC]
        for (name, value) in zip(names, s)
            @test start[name] ≈ value atol = 1e-8
        end
        @test is_stable(small_signal_analysis(sim))
    end
end

@testset "REGC_C accepts an integer rate limit" begin
    limits = (min = -99.0, max = 99.0)
    for Rrpwr in (1, 99)
        @test PSY.get_RenewableEnergyConverterTypeC_states(Rrpwr, limits) ==
              PSY.get_RenewableEnergyConverterTypeC_states(Float64(Rrpwr), limits)
    end
end

@testset "REGC_C matches a separate solution of its diagram: $name" for (name, options) in (
    "current ramp" => (;),
    "power ramp, reactive ramp and Q priority" => (;
        Rate_Flag = true,
        PQ_Flag = false,
        Iqr_lims = (min = -2.0, max = 2.0),
    ),
    "no ramp" => (; Rrpwr = 999.0, K_ip = 1.0, K_ii = 100.0, T_e = 0.005),
)
    p = regc_parameters(; options...)
    for kind in (:P_ref, :Q_ref, :angle_jump, :fault, :deep_fault)
        sys = regc_case(p)
        s, u = regc_start(sys, p)
        test_regc_reference(name, sys, p, kind, s, u)
    end
end

@testset "REGC_C eigenvalues are the roots of the transfer functions of its loops" begin
    # At a stiff bus, no loop acts on another one.
    p = regc_parameters(; Xg = 1e-3, rf = 0.0)
    eigenvalues =
        get_eigenvalues(small_signal_analysis(regc_simulation(regc_case(p; V = 1.0))))
    pll(s) = s^2 + p.K_ppll * s + p.K_ipll
    current_loop(s) = evalpoly(s, reverse(last(regc_loop(p))))
    lags = -1 ./ (p.T_fltr, 1e-3, p.T_rv, p.T_iq)
    # An eigenvalue is a root if the next Newton step is small. The two axes have the same loop.
    slope(f, s) = (f(s * (1 + 1e-6)) - f(s * (1 - 1e-6))) / (2e-6 * s)
    for (f, count) in ((current_loop, 6), (pll, 2))
        @test sum(s -> abs(f(s) / slope(f, s)) < 1e-2 * abs(s), eigenvalues) == count
    end
    for value in lags
        @test minimum(abs, eigenvalues .- value) < 1e-2 * abs(value)
    end
end

@testset "REGC_C current loops have their transfer function, T_e = $T_e" for T_e in
                                                                             (0.01, 0.0)
    p = regc_parameters(; Xg = 4e-4, rf = 0.0, T_e, Rrpwr = 999.0)
    sim = regc_simulation(regc_case(p; V = 1.0))
    m = linearize(
        sim;
        inputs = [ControlInput(REGC, :P_ref), ControlInput(REGC, :Q_ref)],
        outputs = [ControlOutput(REGC, :P), ControlOutput(REGC, :Q)],
    )
    frequencies = exp10.(range(-1, 3; length = 40))
    response = frequency_response(m, frequencies)
    # The outputs are on the base of the system.
    differences = map(enumerate(frequencies)) do (k, ω)
        s = im * ω
        H = regc_loop(p, s)
        expected = [H 0.0; 0.0 H/(1 + s * p.T_iq)] * REGC_BASE / 100.0
        return maximum(abs, response[:, :, k] - expected)
    end
    @test maximum(differences) < 1e-3
end

@testset "REGC_C without time constants is the limit of small ones" begin
    runs = map((0.0, 1e-5)) do T
        p = regc_parameters(; T_e = T, T_fltr = T)
        sys = regc_case(p)
        _, u = regc_start(sys, p)
        return regc_grid_series(run_regc(sys, first(regc_event(:fault, sys, u))))
    end
    for key in (:P, :Q, :V, :I, :δ)
        @test maximum(abs, runs[1][key] .- runs[2][key]) < 1e-2
    end
end

@testset "REGC_C limits the phasor of its current" begin
    for active_priority in (true, false), angle_V in (0.0, 0.7), d in -2:0.25:2,
        q in -2:0.25:2

        V = 0.9 * cis(angle_V)
        expected = complex(regc_table(d, q, 1.25, active_priority)...) * cis(angle_V)
        I = _limit_phasor(complex(d, q) * cis(angle_V), V, 1.25, active_priority)
        @test I ≈ expected atol = 1e-12
        @test abs(I) <= 1.25 + 1e-12
    end
    # A bolted fault has no voltage to give an axis.
    @test abs(_limit_phasor(3.0 + 4.0im, 0.0im, 1.25, true)) ≈ 1.25
end

@testset "REGC_C holds its current limit with priority of $axis" for (axis, PQ_Flag) in
                                                                     (
    (:P, true),
    (:Q, false),
)
    # The axis with priority keeps its command, and the other one gets the rest of the current.
    p = regc_parameters(; I_max = 1.0, I_cmd = 1.0, PQ_Flag)
    sys = regc_case(p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    step = ControlReferenceChange(0.1, unit, :Q_ref, 1.2)
    final = map(last, regc_series(run_regc(sys, step; tspan = (0.0, 20.0))))
    command = axis == :P ? 0.7 : 1.2
    @test final.I ≈ 1.0 atol = 1e-6
    @test final[axis] ≈ command atol = 1e-6
    @test hypot(final.P, final.Q) ≈ final.V atol = 1e-6
end

@testset "REGC_C keeps its current at or below I_max in a fault, P priority = $PQ_Flag" for PQ_Flag in
                                                                                            (
    true,
    false,
)
    p = regc_parameters(; PQ_Flag)
    for kind in (:fault, :deep_fault), (model, solver) in REGC_SOLVERS
        sys = regc_case(p)
        _, u = regc_start(sys, p)
        perturbations = first(regc_event(kind, sys, u))
        # Every step of the solver, because the spike lasts for some ms
        res = run_regc(sys, perturbations; model, solver, saveat = Float64[])
        highest = maximum(regc_series(res).I)
        @info "$kind, P priority = $PQ_Flag, $(nameof(typeof(solver))): the highest current is $highest"
        @test 1.29 < highest < p.I_max + 1e-5
    end
end

@testset "REGC_C recovers as with a much faster current limit" begin
    # The separate solution has the same 1 ms as the model, so its agreement does not test this
    # choice. With 0.03 ms it is near the algebraic limit, which has one solution in these cases.
    p = regc_parameters()
    for kind in (:fault, :deep_fault)
        sys = regc_case(p)
        s, u = regc_start(sys, p)
        perturbations, events = regc_event(kind, sys, u)
        fast = regc_parameters(; T_net = 3e-5)
        reference = getproperty.(regc_reference(s, fast, u, events, 1.0; h = 2.5e-6), :P)
        differences = abs.(regc_grid_series(run_regc(sys, perturbations)).P .- reference)
        # The fault clears at 0.25 s.
        late = maximum(differences[28:end])
        @info "$kind: from 20 ms after the clearing, the power differs by $late"
        @test late < 0.02
    end
end

@testset "REGC_C does not give the voltage of a bus without capacitance" begin
    p = regc_parameters()
    for (model, solver) in REGC_SOLVERS, has_load in (false, true)
        sys = regc_case(p)
        # The conductance of the load gives the voltage.
        has_load && add_case_load!(sys, 102; active_power = 0.1)
        source = only(get_components(Source, sys))
        change = SourceBusVoltageChange(0.1, source, :V_ref, 1.0)
        sim = regc_simulation(sys, change; model, all_branches_dynamic = true)
        ix = PSID.get_lookup(sim.inputs)[102]
        bus = only(filter(b -> b.bus_ix == ix, PSID.get_balanced_buses(sim.inputs)))
        @test PSID._gives_voltage(bus, sim.inputs) == has_load
        has_load || continue
        @test execute!(sim, solver; REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    end
end

@testset "REGC_C limits the rate of its commands" begin
    # The active current goes down at once, and up at the rate `Rrpwr`.
    rate(states, a, b) = (states[b] - states[a]) / (0.01 * (b - a))
    for Rate_Flag in (true, false)
        p = regc_parameters(; Rrpwr = 0.5, Rate_Flag)
        sys = regc_case(p)
        unit = get_component(PSY.DynamicInverter, sys, REGC)
        steps = [
            ControlReferenceChange(0.1, unit, :P_ref, 0.4),
            ControlReferenceChange(0.3, unit, :P_ref, 0.7),
        ]
        x = regc_state(run_regc(sys, steps), :Ip_rl)
        @test x[13] < 0.45
        @test rate(x, 35, 75) ≈ 0.5 atol = 1e-6
    end
    # The sign of the reactive power at the start chooses the direction.
    for (V, sign) in ((1.02, 1), (0.97, -1))
        p = regc_parameters(; Iqr_lims = (min = -0.5, max = 0.5))
        sys = regc_case(p; V)
        _, u = regc_start(sys, p; V)
        @test sign * u.Q > 0.0
        unit = get_component(PSY.DynamicInverter, sys, REGC)
        limited, free = map((sign, -sign)) do direction
            step = ControlReferenceChange(0.1, unit, :Q_ref, u.Q + 0.3 * direction)
            return regc_state(run_regc(sys, step), :Iq_rl)
        end
        @test rate(limited, 25, 55) ≈ 0.5 * sign atol = 1e-6
        @test abs(free[31] - free[11]) > 0.28
    end
end

@testset "REGC_C holds the integrator of its phase-locked loop below V_frz" begin
    p = regc_parameters(; T_fltr = 0.0, V_frz = 0.5)
    sys = regc_case(p)
    _, u = regc_start(sys, p)
    res = run_regc(sys, first(regc_event(:deep_fault, sys, u)))
    x, V = regc_state(res, :ξ_pll), regc_state(res, :Vmeas)
    frozen = [k for k in 13:24 if all(<(0.49), V[k:(k + 1)])]
    @test length(frozen) > 3
    @test all(k -> abs(x[k + 1] - x[k]) < 1e-9, frozen)
end

@testset "REGC_C stops and releases this integrator at V_frz, $model" for (model, solver) in
                                                                          REGC_SOLVERS
    p = regc_parameters(; V_frz = 0.5)
    sys = regc_case(p)
    _, u = regc_start(sys, p)
    sim = regc_simulation(sys, first(regc_event(:deep_fault, sys, u)); model)
    @test execute!(sim, solver; REGC_TOLERANCES..., saveat = 0.001) ==
          PSID.SIMULATION_FINALIZED
    block = only(PSID._get_switched_blocks(sim.inputs))
    @test isnothing(PSID._get_sides(block...))
    _, (stop, is_stopped), (release, is_stopped_after) = PSID._get_side_changes(block...)
    @test is_stopped == (true,) && is_stopped_after == (false,)
    # The filter of the voltage gives both times: V_frz is between two points of the solver.
    solution = get_solution(read_results(sim))
    V = PSID.get_global_index(first(block))[:Vmeas]
    @test 0.1 < stop < 0.25 < release
    @test solution(stop)[V] ≈ 0.5 atol = 1e-6
    @test solution(release)[V] ≈ 0.5 atol = 1e-6
    ts, x = get_state_series(read_results(sim), (REGC, :ξ_pll))
    held = x[stop .<= ts .<= release]
    @test length(held) > 100
    @test maximum(held) - minimum(held) < 1e-9
end

@testset "REGC_C does not depend on the frame of the network" begin
    p = regc_parameters()
    series = map((ConstantFrequency(), ReferenceBus())) do frequency_reference
        sys = build_three_bus_case(generator -> regc_unit(generator, p))
        load = only(get_components(StandardLoad, sys))
        step = LoadChange(0.1, load, :P_ref_impedance, 1.7)
        res = run_regc(sys, step; frequency_reference)
        return (
            P = last(get_activepower_series(res, REGC)),
            Q = last(get_reactivepower_series(res, REGC)),
            δ = regc_state(res, :δ_pll),
        )
    end
    @test maximum(abs, series[1].P .- first(series[1].P)) > 1e-4
    @test maximum(abs, series[1].δ .- series[2].δ) > 1e-3
    for key in (:P, :Q)
        @test maximum(abs, series[1][key] .- series[2][key]) < 1e-6
    end
end

@testset "REGC_C output series after a trip and with an InputSignal" begin
    p = regc_parameters()
    sys = regc_case(p)
    _, u = regc_start(sys, p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    series = regc_series(run_regc(sys, GeneratorTrip(0.1, unit); tspan = (0.0, 0.5)))
    k = findfirst(≈(0.1), series.ts)
    @test all(iszero, series.I[(k + 1):end])
    @test last(series.V) ≈ abs(u.E) atol = 1e-6

    for signal in (:P_ref, :Q_ref)
        a, b = map((true, false)) do is_step
            sys = regc_case(p)
            _, u = regc_start(sys, p)
            unit = get_component(PSY.DynamicInverter, sys, REGC)
            value = signal == :P_ref ? u.P : u.Q
            change = if is_step
                ControlReferenceChange(0.1, unit, signal, value + 0.05)
            else
                InputSignal(ControlInput(REGC, signal), t -> t < 0.1 ? 0.0 : 0.05, [0.1])
            end
            return regc_series(run_regc(sys, change; tspan = (0.0, 0.5)))
        end
        for key in (:P, :Q, :V, :I, :δ)
            @test maximum(abs, a[key] .- b[key]) < 1e-8
        end
    end
end

@testset "REGC_C rejects a start outside its limits, and data without a source impedance" begin
    for (text, option) in
        (("current", (; I_max = 0.6, I_cmd = 0.6)), ("terminal voltage", (; V_frz = 1.1)))
        sys = regc_case(regc_parameters(; option...))
        inputs = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
        wrapper = only(PSID.get_dynamic_injectors(inputs))
        static = get_component(ThermalStandard, sys, REGC)
        op = PSID.get_operating_point(inputs)
        @test_throws "outside a limit: $text" PSID.initialize_dynamic_device!(
            wrapper,
            static,
            op,
            zeros(PSID.get_inner_vars_count(PSID.get_device(wrapper))),
        )
    end
    p = regc_parameters()
    for (text, filter) in (
        ("above zero", RLFilter(; rf = 0.0, lf = 0.0)),
        ("needs an RLFilter", filt()),
    )
        @test_throws text PSID.SimulationInputs(
            MassMatrixModel,
            regc_case(p; filter),
            ConstantFrequency(),
        )
    end
    for (text, options) in (
        ("w_lim", (; w_lim = (min = 1.0, max = 10.0))),
        ("Iqr_lims", (; Iqr_lims = (min = -2.0, max = -1.0))),
    )
        @test_throws text PSID.SimulationInputs(
            MassMatrixModel,
            regc_case(regc_parameters(; options...)),
            ConstantFrequency(),
        )
    end
end

@testset "REGC_C warns about a current limit below that of the electrical control" begin
    low, equal = map(I_max -> regc_case(regc_parameters(; I_max, I_cmd = 1.2)), (1.1, 1.2))
    inputs(sys) = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
    warning = (:warn, r"I_max = 1.1 .* below I_max = 1.2 ")
    @test_logs warning min_level = Logging.Warn inputs(low)
    @test_logs min_level = Logging.Warn inputs(equal)
end

@testset "REGC_C with a plant control that follows the grid has no weight in the bus frequency" begin
    sys = regc_case(regc_parameters())
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    @test isnothing(@test_logs PSID._check_impedance(PSID._internal_impedance(unit), unit))
end

@testset "REGC_C is type stable" begin
    for Rate_Flag in (true, false), PQ_Flag in (true, false)
        p = regc_parameters(; Rate_Flag, PQ_Flag, Iqr_lims = (min = -2.0, max = 2.0))
        wrapper = PSID.get_dynamic_wrapper(regc_simulation(regc_case(p)).inputs, REGC)
        device = PSID.get_device(wrapper)
        for one in (1.0, PSID.ForwardDiff.Dual{:test}(1.0, 1.0))
            states = fill(one, PSY.get_n_states(device))
            ode = zero(states)
            inner_vars = fill(0.9 * one, PSID.get_inner_vars_count(device))
            @inferred PSID._update_inner_vars!(states, ode, one, inner_vars, wrapper)
            @inferred PSID.mdl_converter_ode!(
                states,
                ode,
                inner_vars,
                wrapper,
                nothing,
                0.0,
            )
        end
    end
end

@testset "REGC_C does not take the commands of $(nameof(typeof(inner)))" for (
    inner,
    outer,
) in (
    (CurrentModeControl(; kpc = 1.27, kic = 14.3, kffv = 0.0), outer_control_gfoll()),
    (inner_control(), outer_control()),
)
    sys = regc_case(regc_parameters(); inner_control = inner, outer...)
    @test_throws "does not take the commands" PSID.SimulationInputs(
        MassMatrixModel,
        sys,
        ConstantFrequency(),
    )
end

@testset "REGC_C and a LimitedPLL stop at their own voltages" begin
    pll = LimitedPLL(;
        kp_pll = 0.1,
        ki_pll = 1.0,
        dw_lim = (min = -0.1, max = 0.1),
        V_frz = 0.1,
    )
    sys = regc_case(regc_parameters(; V_frz = 0.9); reference_frame_rotation = pll)
    source = only(get_components(Source, sys))
    dip = SourceBusVoltageChange(0.1, source, :V_ref, 0.8)
    sim = regc_simulation(sys, [dip]; tspan = (0.0, 0.3))
    @test execute!(sim, Rodas5P(); REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    turns = Dict(
        nameof(typeof(block)) => last.(PSID._get_side_changes(wrapper, block)) for
        (wrapper, block) in PSID._get_switched_blocks(sim.inputs)
    )
    @test last(turns[:RenewableEnergyConverterTypeC]) == (true,)
    @test all(==((false,)), turns[:LimitedPLL])
end
