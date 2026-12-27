"""
DC exciters. These tests check the equations against the block diagrams.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))

"""
Largest errors of the limited regulator output and of the field voltage against the diagram with
hard limits, for the inputs and the result of `avr_block_response`
"""
function dc_errors(m, avr, block, times, x; dV_ref = t -> 0.0, dVt = t -> 0.0, steps = 5000)
    # States in the order of the diagram
    names = m.lead_lag ? (:Vt, :Vr2, :Vf, :Vr3, :Vr1) : (:Vt, :Vr1, :Vf, :Vr2)
    order = [avr_state(avr, n) for n in names]
    # The inputs keep their value between two times
    inputs(d, start) = t -> start + d(t + 1e-9)
    p = (avr, m, inputs(dV_ref, block.V_ref), inputs(dVt, DC_VT0))
    x0 = block.x0[order]
    hard = hard_limit_response(dc_diagram!, dc_limits!, x0, p, times; steps = steps)
    regulator = map(times, x[order[2], :]) do t, Vr
        # A sample at a change of the inputs is the state before the change
        scale = m.scaled ? DC_VT0 + dVt(t - 1e-9) : 1.0
        return clamp(Vr, scale * avr.Vr_lim.min, scale * avr.Vr_lim.max)
    end
    return maximum(abs, hard[2, :] .- regulator), maximum(abs, hard[3, :] .- x[order[3], :])
end

@testset "Test the start of the DC exciters" begin
    for m in DC_MODELS
        variants = [NamedTuple(), (Tr = 0.0,), (Ta = 0.0,), (Ke = 0.0,)]
        m.lead_lag && push!(variants, (Tb = 0.0, Tc = 0.0))
        for changes in variants, model in (ResidualModel, MassMatrixModel)
            avr = m.build(; changes...)
            sim = input_simulation(build_controls_case(; avr = avr); model = model)
            @test sim.status == PSID.BUILT
            residual = residual_from(
                input_simulation(build_controls_case(; avr = avr)),
                sim.x0_init,
                0.0,
            )
            @test maximum(abs, residual) < 1e-9
        end

        # The PSS/E setting Ke = 0 puts the regulator at a tenth of its ceiling
        avr = m.build(; Ke = 0.0)
        block = avr_block(avr)
        @test PSID.get_ext(block.wrapper)["Ke"] ≈
              6.0 / (10 * DC_EFD0) - dc_saturation(avr, DC_EFD0) / DC_EFD0
        regulator = m.lead_lag ? :Vr2 : :Vr1
        @test block.x0[avr_state(avr, regulator)] ≈ 0.6

        m.lead_lag && @test_throws "with Tb = 0" avr_block(m.build(; Tb = 0.0))
        m.lead_lag && @test_throws "outside a limit: field voltage Vf" avr_block(
            m.build(; Ke = 1.0);
            Vf0 = -0.1,
        )
        @test_throws "Ka > 0" avr_block(m.build(; Ka = 0.0))
        @test_throws "Te > 0" avr_block(m.build(; Te = 0.0))
        @test_throws "Tf > 0" avr_block(m.build(; Tf = 0.0))
        @test !isempty(avr_block(m.build(; Se = (0.0, 0.3))).x0)
        @test_throws "Saturation data is inconsistent" m.build(; Se = (0.05, 0.0))
        @test_throws "Vr_max = 0" avr_block(m.build(; Vr_lim = (min = 0.0, max = 0.0)))
        @test_throws "outside a limit: regulator output Vr" avr_block(
            m.build(; Vr_lim = (min = -1.0, max = 1.0)),
        )
    end
end

@testset "Test that the DC exciters keep Ke = 0 in the system of the user" begin
    for m in DC_MODELS
        avr = m.build(; Ke = 0.0)
        sys = build_controls_case(; avr = avr)
        bus = only(get_components(b -> get_number(b) == 102, ACBus, sys))
        regulator = m.lead_lag ? :Vr2 : :Vr1
        exciter_constants = map((1.04, 1.0)) do voltage
            PSY.set_voltage_setpoint!(bus, voltage)
            sim = Simulation!(ResidualModel, sys, mktempdir(), (0.0, 1.0))
            wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
            @test PSY.get_Ke(avr) == 0.0
            @test sim.x0_init[PSID.get_global_index(wrapper)[regulator]] ≈ 0.6
            return PSID.get_ext(wrapper)["Ke"]
        end
        @test !isapprox(exciter_constants...; rtol = 1e-3)
    end
end

@testset "Test that a start from given states uses the Ke of the first start" begin
    for m in DC_MODELS, model in (ResidualModel, MassMatrixModel)
        avr = m.build(; Ke = 0.0)
        sys = build_controls_case(; avr = avr)
        without_start = deepcopy(sys)
        first_sim = Simulation!(model, sys, mktempdir(), (0.0, 1.0))
        x0 = copy(first_sim.x0_init)
        Ke = get_setpoints(first_sim)[DC_UNIT]["Ke"]
        restart(system) = Simulation(
            model,
            system,
            mktempdir(),
            (0.0, 1.0);
            initialize_simulation = false,
            initial_conditions = x0,
            console_level = Logging.Error + 1,
        )
        file = joinpath(mktempdir(), "sys.json")
        PSY.to_file(sys, file)
        for system in (sys, PSY.from_file(file))
            sim = restart(system)
            @test sim.status == PSID.BUILT
            @test get_setpoints(sim)[DC_UNIT]["Ke"] == Ke
            @test maximum(abs, residual_from(sim, x0, 0.0)) < 1e-9
        end

        # The given states do not have the value
        sim = restart(without_start)
        @test sim.status == PSID.BUILD_FAILED
        log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test occursin("$DC_UNIT has Ke = 0", log)
        @test occursin("get_setpoints", log)

        # A value of the user goes first
        PSY.set_Ke!(avr, 2 * Ke)
        sim = restart(sys)
        @test sim.status == PSID.BUILT
        @test !haskey(get_setpoints(sim)[DC_UNIT], "Ke")
        @test maximum(abs, residual_from(sim, x0, 0.0)) > 1e-2

        # A start with this value does not calculate Ke, so the one of the first start is gone
        Simulation!(model, sys, mktempdir(), (0.0, 1.0))
        PSY.set_Ke!(avr, 0.0)
        @test restart(sys).status == PSID.BUILD_FAILED
    end
end

@testset "Test the transfer functions of the DC exciters" begin
    ω = exp10.(range(-2, 3; length = 40))
    for m in DC_MODELS, changes in (NamedTuple(), (Tr = 0.0,), (Ta = 0.0,))
        avr = m.build(; changes...)
        sys = build_controls_case(; avr = avr)
        bus = get_name(only(get_components(b -> get_number(b) == 102, ACBus, sys)))
        lin = linearize(
            input_simulation(sys);
            inputs = [ControlInput(DC_UNIT, :V_ref)],
            outputs = [ControlOutput(DC_UNIT, :Vf), ControlOutput(bus, :Vm)],
        )
        Vf0 = lin.operating_point.y[1]
        A, B = avr.saturation_coeffs
        Ke = avr.Ke + (Vf0 > A ? 2 * B * (Vf0 - A) : 0.0)
        H = frequency_response(lin, ω)
        for (k, ω_k) in enumerate(ω)
            s = im * ω_k
            forward = avr.Ka / ((1 + s * avr.Ta) * (s * avr.Te + Ke))
            if m.lead_lag
                forward *= (1 + s * avr.Tc) / (1 + s * avr.Tb)
            end
            G = forward / (1 + forward * s * avr.Kf / (1 + s * avr.Tf))
            # The network closes the loop through the terminal voltage
            @test H[1, 1, k] ≈ G * (1 - H[2, 1, k] / (1 + s * avr.Tr)) rtol = 1e-6
        end
    end
end

@testset "Test the limiters of the DC exciters" begin
    for m in DC_MODELS
        avr = m.build()
        block = avr_block(avr)
        regulator = avr_state(avr, m.lead_lag ? :Vr2 : :Vr1)
        field = avr_state(avr, :Vf)
        ceiling = 6.0 * (m.scaled ? DC_VT0 : 1.0)
        for sign in (1.0, -1.0)
            dV_ref = pulse(0.1, 1.1, sign * 0.3)
            times, x = avr_block_response(block, [0.0, 0.1, 1.1, 10.0]; dV_ref = dV_ref)
            # The regulator state stops at the limit and leaves it again
            @test maximum(sign .* x[regulator, :]) ≈ ceiling atol = 1e-4
            @test abs(x[regulator, end]) < ceiling / 2
            if sign < 0
                if m.stop
                    @test minimum(x[field, :]) ≈ 0.0 atol = 1e-4
                else
                    @test minimum(x[field, :]) < -1.0
                end
            end
            _, error_Vf = dc_errors(m, avr, block, times, x; dV_ref = dV_ref)
            @test error_Vf < 1e-4
        end
    end
end

@testset "Test the DC exciters at a limit with Ta = 0" begin
    for m in DC_MODELS
        # The regulator is algebraic, and it is the limited value of its input
        avr = m.build(; Ta = 0.0)
        block = avr_block(avr)
        # The second step raises the input while the output is at the limit
        dV_ref(t) = pulse(0.1, 0.6, 0.2)(t) + pulse(0.6, 1.1, 0.3)(t)
        times, x = avr_block_response(block, [0.0, 0.1, 0.6, 1.1, 10.0]; dV_ref = dV_ref)
        regulator = avr_state(avr, m.lead_lag ? :Vr2 : :Vr1)
        ceiling = 6.0 * (m.scaled ? DC_VT0 : 1.0)
        @test maximum(x[regulator, :]) ≈ ceiling atol = 1e-6
        _, error_Vf = dc_errors(m, avr, block, times, x; dV_ref = dV_ref)
        @test error_Vf < 1e-4
    end
end

@testset "Test a voltage sag with the ESDC2A regulator at its ceiling" begin
    m = last(DC_MODELS)
    avr = m.build()
    block = avr_block(avr)
    dVt = pulse(0.4, 0.6, -0.2)
    # The regulator leaves its limit after the sag, and during the sag
    for (t_release, edges) in
        ((1.1, [0.0, 0.1, 0.4, 0.6, 1.1, 5.0]), (0.5, [0.0, 0.1, 0.4, 0.5, 0.6, 5.0]))
        dV_ref = pulse(0.1, t_release, 0.3)
        times, x = avr_block_response(
            block,
            edges;
            dV_ref = dV_ref,
            dVt = dVt,
            saveat = 0.005,
        )
        # The regulator returns to the limit after it falls
        sag = findall(t -> 0.4 < t < 0.5, times)
        excess = x[avr_state(avr, :Vr2), sag] .- 6.0 * (DC_VT0 - 0.2)
        decay = 6.0 * 0.2 .* exp.(-(times[sag] .- 0.4) ./ PSID.LIMIT_RETURN_TIME)
        @test maximum(abs, excess .- decay) < 1e-4

        error_Vr, error_Vf =
            dc_errors(m, avr, block, times, x; dV_ref = dV_ref, dVt = dVt, steps = 500)
        # Its rate is above 100 per second, so it leaves the limit within 0.1 ms of the hard limit
        @test error_Vr < 1e-2
        @test error_Vf < 1e-4
    end
end

@testset "Test the DC exciters in a line trip" begin
    for m in DC_MODELS
        avr = m.build()
        sys = build_controls_case(; avr = avr)
        sim = input_simulation(
            sys,
            BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1");
            model = MassMatrixModel,
            tspan = (0.0, 5.0),
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
              PSID.SIMULATION_FINALIZED
        solution = read_results(sim).solution
        wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
        bus = PSID.get_bus_ix(wrapper)
        states = PSID.get_ix_range(wrapper)[PSID.get_local_state_ix(wrapper, typeof(avr))]
        avr = PSY.get_excitation_system_dynamics(wrapper.device)
        # Order of the states in the diagram
        names = m.lead_lag ? (:Vt, :Vr2, :Vf, :Vr3, :Vr1) : (:Vt, :Vr1, :Vf, :Vr2)
        x = [sim.x0_init[states[findfirst(==(n), PSY.get_states(avr))]] for n in names]
        Vt(t) = hypot(
            solution(t; continuity = :right)[bus],
            solution(t; continuity = :right)[bus + PSID.get_bus_count(sim.inputs)],
        )
        times = 0.0:0.05:5.0
        Vf = states[findfirst(==(:Vf), PSY.get_states(avr))]
        for (a, b) in ((0.0, 1.0), (1.0, 5.0))
            # Before the trip the terminal voltage is constant
            voltage = b == 1.0 ? Returns(Vt(0.0)) : Vt
            diagram = solve(
                ODEProblem(dc_diagram!, x, (a, b), (avr, m, Returns(avr.V_ref), voltage)),
                Rodas5P();
                abstol = 1e-10,
                reltol = 1e-10,
            )
            for t in times
                a < t <= b || continue
                @test diagram(t)[3] ≈ solution(t; continuity = :left)[Vf] atol = 1e-6
            end
            x = diagram.u[end]
        end
        @test maximum(t -> abs(solution(t)[Vf] - sim.x0_init[Vf]), times) > 0.05
    end
end

@testset "Test the ESDC2A regulator at its ceiling with KLU" begin
    m = last(DC_MODELS)
    sys = build_controls_case(; avr = m.build())
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    step(sim) = PSID.get_V_ref(only(PSID.get_dynamic_injectors(sim.inputs))) + 0.3
    V_ref = step(input_simulation(sys))
    dense, sparse = map((IDA(), IDA(; linear_solver = :KLU))) do solver
        sim = input_simulation(sys, ControlReferenceChange(0.1, unit, :V_ref, V_ref))
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        series(state) =
            last(get_state_series(results, (DC_UNIT, state); dt = 0.0:0.01:2.0))
        Vt = last(get_voltage_magnitude_series(results, 102; dt = 0.0:0.01:2.0))
        # The regulator is at its ceiling for a part of the run.
        @test any(series(:Vr2) .> 0.999 .* 6.0 .* Vt)
        return series(:Vf)
    end
    @test maximum(abs, dense .- sparse) < 1e-5
end
