"""
Non-windup limits of the shared control blocks: the rate at a limit, runs of single blocks, and
network cases where an exciter reaches its limit, stays there and leaves it. The reference of the
network cases is the block diagram with hard limits, in small steps, at the simulated voltage.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))

const LIMIT_SOLVERS = (Rodas5P(), Rodas4(), FBDF())

@testset "Test the rate of a state at a non-windup limit" begin
    limited(rate, y, T = 0.1) = PSID._nonwindup_rate(rate, y, -1.0, 2.0, T)
    for T in (0.0, 1e-3, 0.1, 1.0)
        # A state inside its limits is free
        @test limited(0.5, 0.0, T) == 0.5
        # A state exactly at a limit does not move out, and is free to return
        @test limited(5.0, 2.0, T) == 0.0
        @test limited(-5.0, -1.0, T) == 0.0
        # A rate away from a limit is not reduced; with T = 0 there is no rate
        for outside in (-1e-3, 0.0, 0.1)
            iszero(T) && continue
            @test limited(-5.0, 2.0 + outside, T) <= -5.0
            @test limited(5.0, -1.0 - outside, T) >= 5.0
        end
        # A state outside its limits returns, also if its input is constant
        @test limited(0.0, 2.1, T) < 0.0 < limited(0.0, -1.1, T)
    end
    # The rate falls to zero without a jump
    rates = [limited(5.0, y) for y in range(1.9, 2.1; length = 200_001)]
    @test issorted(rates; rev = true)
    @test maximum(abs, diff(rates)) < 1e-3
    # Limits can be equal or absent
    @test PSID._nonwindup_rate(3.0, 1.0, 1.0, 1.0, 0.1) == 0.0
    @test PSID._nonwindup_rate(3.0, 1.0, -Inf, Inf, 0.1) == 3.0
end

@testset "Test the limited blocks with a time constant of zero" begin
    # The root of the equation is the limited value of the input
    for u in (-3.0, 0.2, 3.0), y0 in (-5.0, -1.0, 0.0, 1.0, 5.0)
        root(f) = find_root((r, y) -> (r[1] = f(y[1])), [y0]; ftol = 1e-12).zero[1]
        low_pass(y) = PSID.low_pass_nonwindup_mass_matrix(u, y, 2.0, 0.0, -1.0, 1.0)[2]
        @test root(low_pass) ≈ clamp(2.0 * u, -1.0, 1.0) atol = 1e-10
    end
end

@testset "Test the types and the memory of the limited blocks" begin
    dual(x, k) = PSID.ForwardDiff.Dual{:test}(x, ntuple(j -> Float64(j == k), 2))
    allocated(f, args) = @allocated f(args...)
    for (u, x) in ((1.0, 2.0), (dual(1.0, 1), dual(2.0, 2)))
        calls = (
            (PSID.low_pass_nonwindup, (u, x, 2.0, 0.1, 0.0, 1.5)),
            (PSID.low_pass_nonwindup_mass_matrix, (u, x, 2.0, 0.0, 0.0, 1.5)),
            (PSID.low_pass_nonwindup_mass_matrix, (u, x, 2.0, 0.1, -u, u)),
            (PSID.low_pass_nonwindup_ramp_limits, (u, x, 2.0, 0.1, 0.0, 1.5, -0.3, 0.3)),
            (PSID.integrator_nonwindup, (u, x, 2.0, 0.1, 0.0, 1.5)),
            (PSID.pi_block_nonwindup, (u, x, 2.0, 0.1, 0.0, 1.5)),
            (PSID.pi_block_nonwindup, (u, x, 2.0, 0.0, 0.0, 1.5)),
            (PSID.lead_lag_mass_matrix_nonwindup, (u, x, 2.0, 0.3, 1.0, 0.0, 1.5)),
            (PSID.lead_lag_mass_matrix_nonwindup, (u, x, 2.0, 0.0, 0.0, 0.0, 1.5)),
            (PSID.lead_lag_2nd_nonwindup, (u, x, x, 1.1, 0.15, 1.0, 0.1, 0.0, 1.5)),
        )
        for (f, args) in calls
            @inferred f(args...)
            allocated(f, args)
            @test allocated(f, args) == 0
        end
    end
end

"""
Runs a block with the output `y = output(u, x)` and the rate `rate(u, x)` of its states. The
input pushes it into the upper limit at 1 s and releases it at 3 s.
"""
function limited_block_run(rate, x0, solver, tol; push = 3.0, release = -0.5)
    u(t) = t < 1.0 ? 0.0 : t < 3.0 ? push : release
    solution = solve(
        # The state type follows the time type in the time gradient of the Rosenbrock methods
        ODEProblem((x, p, t) -> rate(u(t) + 0.0 * (x + t), x + 0.0 * t), x0, (0.0, 6.0)),
        solver;
        abstol = tol,
        reltol = tol,
        tstops = [1.0, 3.0],
        maxiters = 5_000,
    )
    @test SciMLBase.successful_retcode(solution)
    return solution
end

@testset "Test the blocks with one state at their limits" begin
    # Rate, output, state at the limit, and rate of the state when it leaves the limit
    kp, ki = 0.1, 4.0
    blocks = (
        low_pass = (
            (u, x) -> PSID.low_pass_nonwindup(u, x, 1.0, 0.5, -1.0, 1.0)[2],
            1.0,
            (-0.5 - 1.0) / 0.5,
        ),
        ramp = (
            (u, x) ->
                PSID.low_pass_nonwindup_ramp_limits(u, x, 1.0, 0.1, -1.0, 1.0, -2.0, 2.0)[2],
            1.0,
            -2.0,
        ),
        integrator = (
            (u, x) -> PSID.integrator_nonwindup(u, x, 1.0, 0.5, -1.0, 1.0)[2],
            1.0,
            -0.5 / 0.5,
        ),
        pi_block = (
            (u, x) -> PSID.pi_block_nonwindup(u, x, kp, ki, -1.0, 1.0)[2],
            (1.0 - kp * 3.0) / ki,
            -0.5,
        ),
    )
    for (rate, limit, release_rate) in blocks, solver in LIMIT_SOLVERS, tol in (1e-3, 1e-8)
        solution = limited_block_run(rate, 0.0, solver, tol)
        # It reaches the limit, holds it, and leaves it without a delay
        @test all(t -> isapprox(solution(t), limit; atol = 20 * tol), 2.5:0.01:2.99)
        @test maximum(solution.u) < limit + 1e-6 + 20 * tol
        left = solution(3.001) - solution(3.0; continuity = :right)
        @test left ≈ release_rate * 1e-3 atol = tol rtol = 0.05
        # A start exactly at the limit is no obstacle
        start = limited_block_run((u, x) -> rate(3.0 + 0.0 * u, x), limit, solver, tol)
        @test all(≈(limit; atol = 10 * tol), start.u)
    end
end

@testset "Test the first order lead-lag at its limits" begin
    block(u, x) = PSID.lead_lag_mass_matrix_nonwindup(u, x, 1.0, 0.3, 1.0, -1.0, 1.0)
    rate(u, x) = last(block(u, x))
    # At looser tolerances a step can pass the limit, and the state holds there
    for solver in LIMIT_SOLVERS, tol in (1e-6, 1e-8)
        solution = limited_block_run(rate, 0.0, solver, tol)
        # The state holds the part of the limit that the input does not give
        @test all(t -> isapprox(solution(t), 1.0 - 0.9; atol = 20 * tol), 2.5:0.01:2.99)
        # It leaves the limit without a delay
        left = solution(3.001) - solution(3.0; continuity = :right)
        @test left ≈ (0.7 * -0.5 - 0.1) * 1e-3 atol = tol rtol = 0.05
    end
    # An overshoot with the input inside the limits is cut at the output, and the state continues
    @test block(0.9, 0.8) == (1.0, 0.9 - (0.8 + 0.3 * 0.9))
    # With the input outside, the state holds
    @test block(1.1, 0.8) == (1.0, 0.0)
end

@testset "Test the second order lead-lag at its limits" begin
    # Data of CSVGN1, where the input does not act directly on the output, and a block where it does
    for (T1, T2, T3, T4) in ((1.154833, 0.154833, 1.0, 0.0), (0.7, 0.1, 0.5, 0.04))
        block(u, x, limit) =
            PSID.lead_lag_2nd_nonwindup(u, x[1], x[2], T1, T2, T3, T4, -limit, limit)
        output(solution, u, t, limit) = block(u, solution(t), limit)[1]
        for solver in LIMIT_SOLVERS, tol in (1e-3, 1e-8)
            u(t) = t < 1.0 ? 0.0 : t < 3.0 ? 3.0 : -0.5
            function f!(dx, x, p, t)
                _, dx[1], dx[2] = block(u(t) + 0.0 * x[1] + 0.0 * t, x .+ 0.0 * t, 1.0)
                return
            end
            solution = solve(
                ODEProblem(f!, [0.0, 0.0], (0.0, 20.0)),
                solver;
                abstol = tol,
                reltol = tol,
                tstops = [1.0, 3.0],
                maxiters = 5_000,
            )
            @test SciMLBase.successful_retcode(solution)
            @test all(t -> output(solution, 3.0, t, 1.0) ≈ 1.0, 2.5:0.01:2.99)
            # The block returns to its steady state, y = u
            @test output(solution, -0.5, 20.0, 1.0) ≈ -0.5 atol = 1e-3 + 10 * tol
        end
    end
end

"""
Cases of the network test. `limit` is the state with the limits, `states` are the states of the
AVR in the order of its diagram, and `scaled` says that the limits follow the terminal voltage.
"""
function limiter_cases()
    function psse_case(path)
        file = joinpath(TEST_FILES_DIR, "benchmarks/psse", path)
        sys, _ = load_case(joinpath(dirname(file), "ThreeBusMulti.raw"), file)
        foreach(
            transform_load_to_constant_impedance,
            get_components(PSY.StandardLoad, sys),
        )
        return sys
    end
    function sexs_case()
        sys = psse_case("SEXS/ThreeBus_SEXS.dyr")
        PSY.set_V_lim!(case_avr(sys), (min = 0.0, max = 4.0))
        return sys
    end
    esac1a = (
        build = () -> psse_case("AC1A/ThreeBus_ESAC1A_SAT.dyr"),
        diagram! = esac1a_diagram!,
        limits! = esac1a_limits!,
        states = (:Vm, :Vr2, :Ve, :Vr3, :Vr1),
        parameters = (avr, V_ref, Vt) -> (avr, V_ref, Vt),
        limit = 2,
        field = 3,
        bounds = (avr, Vt) -> avr.Va_lim,
    )
    sexs = (
        build = sexs_case,
        diagram! = sexs_diagram!,
        limits! = sexs_limits!,
        states = (:Vf, :Vr),
        parameters = (avr, V_ref, Vt) -> (avr, V_ref, Vt),
        limit = 1,
        field = 1,
        bounds = (avr, Vt) -> avr.V_lim,
    )
    ieeet1, _, esdc2a = DC_MODELS
    dc_case(m, states; kwargs...) = (
        build = () -> build_controls_case(; avr = m.build(; kwargs...)),
        diagram! = dc_diagram!,
        limits! = dc_limits!,
        states = states,
        parameters = (avr, V_ref, Vt) -> (avr, m, V_ref, Vt),
        limit = 2,
        field = 3,
        bounds = (avr, Vt) -> map(x -> x * (m.scaled ? Vt : 1.0), avr.Vr_lim),
    )
    scaled = dc_case(esdc2a, (:Vt, :Vr2, :Vf, :Vr3, :Vr1))
    algebraic = dc_case(ieeet1, (:Vt, :Vr1, :Vf, :Vr2); Ta = 0.0)
    fault = BusFault(1.0, 1.3, 102; r = 0.02)
    # `nothing` is no change of V_ref
    return (
        "ESAC1A, step of 0.05" => (esac1a, 0.05, nothing),
        "ESAC1A, step of 0.10" => (esac1a, 0.10, nothing),
        "SEXS, step of -0.30" => (sexs, -0.30, nothing),
        "ESDC2A, step of 0.30" => (scaled, 0.30, nothing),
        "ESDC2A, fault" => (scaled, 0.0, fault),
        "IEEET1 with Ta = 0, step of 0.30" => (algebraic, 0.30, nothing),
        "IEEET1 with Ta = 0, fault" => (algebraic, 0.0, fault),
    )
end

case_avr(sys) =
    PSY.get_excitation_system_dynamics(get_component(DynamicGenerator, sys, DC_UNIT))

"""
Runs a network case. Returns the times when the limiter reaches and leaves its limit in the
simulation and with hard limits, and the largest difference of the field voltage.
"""
function run_limiter_case((case, step, fault), model, solver; tolerances...)
    sys = case.build()
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    start = input_simulation(sys)
    V_ref = PSID.get_V_ref(PSID.get_dynamic_wrapper(start.inputs, DC_UNIT))
    perturbations = if isnothing(fault)
        [
            ControlReferenceChange(1.0, unit, :V_ref, V_ref + step),
            ControlReferenceChange(3.0, unit, :V_ref, V_ref),
        ]
    else
        [fault]
    end
    sim = input_simulation(sys, perturbations; model = model, tspan = (0.0, 6.0))
    status = execute!(sim, solver; maxiters = 50_000, tolerances...)
    status == PSID.SIMULATION_FINALIZED || error("The simulation stopped: $status")
    solution = read_results(sim).solution

    wrapper = PSID.get_dynamic_wrapper(sim.inputs, DC_UNIT)
    avr = PSY.get_excitation_system_dynamics(wrapper.device)
    index = PSID.get_global_index(wrapper)
    ix = [index[name] for name in case.states]
    bus = PSID.get_bus_ix(wrapper)
    bus_ix = [bus, bus + PSID.get_bus_count(sim.inputs)]
    voltage(t, side) = hypot(solution(t; idxs = bus_ix, continuity = side)...)
    reference(t) = 1.0 <= t < 3.0 ? V_ref + step : V_ref
    p = case.parameters(avr, reference, t -> voltage(t, :right))

    times = collect(range(0.0, 6.0; length = 1201))
    hard = hard_limit_response(
        case.diagram!,
        case.limits!,
        sim.x0_init[ix],
        p,
        times;
        steps = 50,
    )
    x = reduce(hcat, [solution(t; idxs = ix, continuity = :left) for t in times])
    bounds = [case.bounds(avr, voltage(t, :left)) for t in times]
    output(states) = clamp.(states[case.limit, :], first.(bounds), last.(bounds))
    is_held(y, (low, high)) = min(y - low, high - y) < 0.01 * (high - low)
    held, held_hard = (findall(is_held.(output(y), bounds)) for y in (x, hard))
    return (
        simulated = times[[first(held), last(held)]],
        hard = times[[first(held_hard), last(held_hard)]],
        error = maximum(abs, x[case.field, :] .- hard[case.field, :]),
    )
end

@testset "Test the limiters in a network" begin
    solvers =
        ((MassMatrixModel, Rodas5P()), (MassMatrixModel, Rodas4()), (ResidualModel, IDA()))
    for (name, case) in limiter_cases(), (model, solver) in solvers
        @testset "$name, $(nameof(typeof(solver)))" begin
            # The default options, and low tolerances
            for options in ((;), (abstol = 1e-8, reltol = 1e-8))
                run = run_limiter_case(case, model, solver; options...)
                # The limiter holds its limit for some time and leaves it before the end
                @test run.hard[1] + 0.1 < run.hard[2] < 6.0
                @test run.simulated ≈ run.hard atol = 0.0051
                @test run.error < 2e-3
            end
        end
    end
end

# With a relative tolerance of 1e-3, some of these runs leave the limit late
@testset "Test the default options over a range of steps and faults" begin
    cases = Dict(limiter_cases())
    esac1a, _, _ = cases["ESAC1A, step of 0.05"]
    esdc2a, _, _ = cases["ESDC2A, step of 0.30"]
    for step in 0.035:0.005:0.1
        run = run_limiter_case((esac1a, step, nothing), ResidualModel, IDA())
        @test run.error < 2e-3
    end
    for r in range(0.01, 0.05; length = 15)
        fault = BusFault(1.0, 1.15, 102; r = r)
        run = run_limiter_case((esac1a, 0.0, fault), ResidualModel, IDA())
        @test run.error < 2e-3
    end
    for step in range(0.24, 0.4; length = 10)
        run = run_limiter_case((esdc2a, step, nothing), MassMatrixModel, Rodas5P())
        @test run.error < 2e-3
    end
end

@testset "Test the default tolerances of execute!" begin
    sys = build_controls_case()
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
        for options in ((;), (reltol = 1e-3,), (abstol = 1e-4, reltol = 1e-9))
            sim = input_simulation(sys; model = model)
            tolerances = Ref((NaN, NaN))
            read_tolerances = SciMLBase.DiscreteCallback(
                Returns(false),
                identity;
                initialize = (c, u, t, integrator) ->
                    tolerances[] = (integrator.opts.abstol, integrator.opts.reltol),
            )
            execute!(sim, solver; callback = read_tolerances, options...)
            # A value of the user replaces the default
            @test tolerances[] ==
                  (get(options, :abstol, 1e-6), get(options, :reltol, 1e-6))
        end
    end
end

# Three bus case of the PSS/E benchmarks, after `change!` of its first dynamic generator
function limited_start_case(change!, dyr)
    path = joinpath(TEST_FILES_DIR, "benchmarks/psse", dyr)
    sys, _ = load_case(joinpath(dirname(path), "ThreeBusMulti.raw"), path)
    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    change!(get_component(DynamicGenerator, sys, "generator-102-1"))
    return sys
end

# Renewable plant of the PSS/E benchmarks, after `change!` of its reactive and inner control
function limited_renewable_case(change!; Q_Flag)
    dir = joinpath(TEST_FILES_DIR, "benchmarks/psse/RENA")
    dyr = joinpath(dir, "ThreeBus_REN_A_NOFREQFLAG_with_REF_FLAG.dyr")
    sys, _ = load_case(joinpath(dir, "ThreeBusRenewable.raw"), dyr)
    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    plant = get_component(DynamicInverter, sys, "generator-103-1")
    PSY.set_Q_Flag!(PSY.get_inner_control(plant), Q_Flag)
    change!(PSY.get_reactive_power_control(plant))
    return sys
end

# State `name` of unit 102 at the start of a three bus case that builds
function limited_start_state(sys, name)
    sim = input_simulation(sys)
    @test sim.status == PSID.BUILT
    unit = only(
        filter(
            d -> PSY.get_name(d) == "generator-102-1",
            collect(PSID.get_dynamic_injectors(sim.inputs)),
        ),
    )
    return sim.x0_init[PSID.get_global_index(unit)[name]]
end

limited_sexs(V_max) =
    PSY.SEXS(;
        Ta_Tb = 0.1,
        Tb = 10.0,
        K = 100.0,
        Te = 0.05,
        V_lim = (min = 0.0, max = V_max),
    )

@testset "Test that the build refuses a start outside a limit" begin
    avr = PSY.get_excitation_system_dynamics
    tg = PSY.get_turbine_governor_dynamics
    narrow = (min = 0.0, max = 0.1)
    low_voltage = (min = 0.9, max = 0.95)
    # The field voltage of the single machine case is 1.0065861336
    for (state, value, limits, sys) in (
        ("Vf", 1.0065861336, "(0.0, 0.7)", build_controls_case(; avr = limited_sexs(0.7))),
        (
            "Vf",
            2.1531155669,
            "(0.0, 1.0)",
            limited_start_case("SEXS/ThreeBus_SEXS.dyr") do g
                PSY.set_V_lim!(avr(g), (min = 0.0, max = 1.0))
            end,
        ),
        (
            "x_a3",
            0.4063734841,
            "(0.0, 0.1)",
            limited_start_case("ST8C/ThreeBus_ST8C.dyr") do g
                PSY.set_SW1_Flag!(avr(g), 2)
                PSY.set_Vr_lim!(avr(g), narrow)
            end,
        ),
        # The ceiling of the source voltage raises the regulator output that the field needs
        (
            "x_a3",
            3.1765059550,
            "(0.0, 1.0)",
            limited_start_case("ST8C/ThreeBus_ST8C.dyr") do g
                PSY.set_VB1_max!(avr(g), 0.5)
                PSY.set_Vr_lim!(avr(g), (min = 0.0, max = 1.0))
            end,
        ),
        (
            "Vr",
            2.1108976146,
            "(3.0, 4.81)",
            limited_start_case(
                g -> PSY.set_Vr_lim!(avr(g), (min = 3.0, max = 4.81)),
                "ST6B/ThreeBus_ST6B.dyr",
            ),
        ),
        (
            "x_g1",
            1.0,
            "(0.0, 0.1)",
            limited_start_case(
                g -> PSY.set_V_lim!(tg(g), (0.0, 0.1)),
                "GAST/ThreeBus_GAST.dyr",
            ),
        ),
        (
            "temperature limit AT",
            1.0,
            "(-Inf, 0.5)",
            limited_start_case(
                g -> PSY.set_AT!(tg(g), 0.5),
                "GAST/ThreeBus_GAST.dyr",
            ),
        ),
        map((0.0, 0.2)) do T2
            sys = limited_start_case("TGOV1/ThreeBus_TGOV1.dyr") do g
                PSY.set_T2!(tg(g), T2)
                PSY.set_valve_position_limits!(tg(g), narrow)
            end
            return ("x_g1", 1.0, "(0.0, 0.1)", sys)
        end...,
        (
            "V_oc",
            1.015,
            "(0.9, 0.95)",
            limited_renewable_case(r -> PSY.set_V_lim!(r, low_voltage); Q_Flag = 1),
        ),
        (
            "Q_ext",
            0.0995329178,
            "(0.0, 0.09)",
            limited_renewable_case(; Q_Flag = 1) do r
                PSY.set_Q_lim_inner!(r, (min = 0.0, max = 0.09))
            end,
        ),
        ("Pord", 1.0, "(0.0, 0.1)", build_dera_case(1; P_lim = narrow)),
    )
        sim = input_simulation(sys; console_level = Logging.Error + 1)
        @test sim.status == PSID.BUILD_FAILED
        log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
        message = match(
            r"The operating point of (\S+) is outside a limit: (.*) = (\S+), with limits (\(.*?\))",
            log,
        )
        @test !isnothing(message)
        isnothing(message) && continue
        @test endswith(message[2], state)
        @test parse(Float64, message[3]) ≈ value atol = 1e-6
        @test message[4] == limits
        @test !contains(log, "Voltage at bus")
    end

    # A start at the limit within rounding is accepted
    for V_max in (1.0065861336, 1.0065861336 - 5e-7)
        sim = input_simulation(build_controls_case(; avr = limited_sexs(V_max)))
        @test sim.status == PSID.BUILT
        index = PSID.get_global_index(only(PSID.get_dynamic_injectors(sim.inputs)))
        @test sim.x0_init[index[:Vf]] ≈ V_max atol = 1e-6
    end

    for (dyr, state, set_max!) in (
        (
            "TGOV1",
            :x_g1,
            (g, x) -> PSY.set_valve_position_limits!(tg(g), (min = 0.0, max = x)),
        ),
        ("GAST", :x_g1, (g, x) -> PSY.set_V_lim!(tg(g), (0.0, x))),
        ("GAST", :x_g1, (g, x) -> PSY.set_AT!(tg(g), x)),
        ("ST8C", :x_a3, (g, x) -> PSY.set_Vr_lim!(avr(g), (min = 0.0, max = x))),
    )
        file = "$dyr/ThreeBus_$dyr.dyr"
        start = limited_start_state(limited_start_case(identity, file), state)
        for V_max in (start, start - 5e-7)
            sys = limited_start_case(g -> set_max!(g, V_max), file)
            @test limited_start_state(sys, state) ≈ start atol = 1e-6
        end
    end
    sys = limited_start_case("ST6B/ThreeBus_ST6B.dyr") do g
        PSY.set_Vr_lim!(avr(g), (min = 2.1108976147, max = 4.81))
    end
    @test input_simulation(sys).status == PSID.BUILT

    # `V_lim` has no effect on a plant with `Q_Flag = 0`
    sys = limited_renewable_case(r -> PSY.set_V_lim!(r, low_voltage); Q_Flag = 0)
    @test input_simulation(sys).status == PSID.BUILT

    # `Q_lim_inner` neither, also when the reactive power of 0.0995 is outside it
    for limits in ((-0.1, 0.0994), (-0.1, 0.09), (0.2, 0.3))
        sys = limited_renewable_case(; Q_Flag = 0) do r
            return PSY.set_Q_lim_inner!(r, (min = limits[1], max = limits[2]))
        end
        sim = input_simulation(sys)
        @test sim.status == PSID.BUILT
        plant = PSID.get_dynamic_wrapper(sim.inputs, "generator-103-1")
        rates = PSID._evaluate_device(plant, sim.inputs, sim.x0_init).ode
        @test maximum(abs, rates) < 1e-8
    end

    # An analysis without a simulation gives an error too
    sys = build_controls_case(; avr = limited_sexs(0.7))
    Logging.with_logger(Logging.NullLogger()) do
        @test_throws "Failed to find operating point" small_signal_analysis(
            ResidualModel,
            sys,
        )
    end
end

@testset "Test the field current limiter of an ST6B with I_lr = $I_lr" for I_lr in
                                                                           (
    2.15,
    2.5,
    100.0,
)
    # The field current at the start is 2.153, and the trip needs more.
    avr = PSY.get_excitation_system_dynamics
    sys = limited_start_case(g -> PSY.set_I_lr!(avr(g), I_lr), "ST6B/ThreeBus_ST6B.dyr")
    unit = only(get_components(DynamicGenerator, sys))
    name = get_name(unit)
    trip = BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1")
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
        sim = Simulation!(model, sys, mktempdir(), (0.0, 5.0), trip)
        @test sim.status == PSID.BUILT
        @test PSY.get_I_lr(avr(unit)) == I_lr
        log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test contains(log, "field current limiter") == (I_lr == 2.15)
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        _, Vf = get_field_voltage_series(results, name; dt = 0.01)
        _, Vm = get_state_series(results, (name, :Vm); dt = 0.01)
        _, Ifd = get_field_current_series(results, name; dt = 0.01)
        limit = I_lr == 2.15 ? 21.531155669 : I_lr
        ceiling = (limit * PSY.get_K_ci(avr(unit)) .- Ifd) .* PSY.get_K_lr(avr(unit))
        @test maximum(Vf ./ Vm - ceiling) < 1e-6
        @test any(<(1e-6), abs.(Vf ./ Vm - ceiling)) == (I_lr == 2.5)
    end
end

@testset "Test that the start of ST6B refuses a limiter that no useful I_lr removes" begin
    sys = limited_start_case("ST6B/ThreeBus_ST6B.dyr") do unit
        avr = PSY.get_excitation_system_dynamics(unit)
        PSY.set_I_lr!(avr, 2.15)
        PSY.set_K_ci!(avr, 0.05)
    end
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 5.0))
    @test sim.status == PSID.BUILD_FAILED
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test contains(log, "K_ci = 0.05")
end

@testset "Test that a start from given states uses the I_lr of the first start" begin
    avr = PSY.get_excitation_system_dynamics
    sys = limited_start_case(g -> PSY.set_I_lr!(avr(g), 2.15), "ST6B/ThreeBus_ST6B.dyr")
    unit = only(get_components(DynamicGenerator, sys))
    name = get_name(unit)
    get_log(sim) =
        read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    for model in (ResidualModel, MassMatrixModel)
        PSY.set_I_lr!(avr(unit), 2.15)
        first_sim = Simulation!(model, sys, mktempdir(), (0.0, 5.0))
        x0 = copy(first_sim.x0_init)
        restart(system) = Simulation(
            model,
            system,
            mktempdir(),
            (0.0, 5.0);
            initialize_simulation = false,
            initial_conditions = x0,
            console_level = Logging.Error + 1,
        )
        sim = restart(sys)
        @test sim.status == PSID.BUILT
        @test get_setpoints(sim)[name] == get_setpoints(first_sim)[name]
        @test maximum(abs, residual_from(sim, x0, 0.0)) < 1e-6
        @test !occursin("field current limiter", get_log(sim))

        # A value of the user goes first, and here the limiter acts at the start
        PSY.set_I_lr!(avr(unit), 2.0)
        sim = restart(sys)
        @test !haskey(get_setpoints(sim)[name], "I_lr")
        @test maximum(abs, residual_from(sim, x0, 0.0)) > 1e-3
        @test occursin("field current limiter of the ST6B in $name acts", get_log(sim))

        # A start without the limiter removes the value of an earlier start
        PSY.set_I_lr!(avr(unit), 2.5)
        @test !haskey(
            get_setpoints(Simulation!(model, sys, mktempdir(), (0.0, 5.0)))[name],
            "I_lr",
        )
        sim = restart(sys)
        @test !haskey(get_setpoints(sim)[name], "I_lr")
        @test !occursin("field current limiter", get_log(sim))
    end
end

@testset "The slope of a droop at the edge of its deadband [$low, $high] is the one of a side" for (
    low,
    high,
) in (
    (-0.01, 0.0),
    (0.0, 0.01),
    (0.0, 0.0),
    (-0.01, 0.01),
)
    D_low, D_high = 20.0, 5.0
    droop(x) = PSID.droop_function(x, low, high, D_low, D_high)
    @test droop(low - 0.01) ≈ -0.01 * D_low
    @test droop(high + 0.01) ≈ 0.01 * D_high
    for edge in (low, high, -0.0), direction in (1.0, -1.0)
        # As in a Jacobian, `x` does not depend on the first unknown
        x = PSID.ForwardDiff.Dual{:test}(edge, copysign(0.0, direction), direction)
        slopes = PSID.ForwardDiff.partials(droop(x))
        sides = [(droop(edge + h) - droop(edge)) / h * direction for h in (1e-6, -1e-6)]
        @test iszero(slopes[1])
        @test any(side -> isapprox(side, slopes[2]; atol = 1e-6), sides)
    end
end

@testset "Start of a REGCA converter with an active current above LVPL, Lvpl_sw = $Lvpl_sw" for Lvpl_sw in
                                                                                                (
    0,
    1,
)
    sys = limited_renewable_case(identity; Q_Flag = 0)
    converter = PSY.get_converter(get_component(DynamicInverter, sys, "generator-103-1"))
    PSY.set_Lvpl_sw!(converter, Lvpl_sw)
    PSY.set_Lvpl1!(converter, 0.1)
    sim = input_simulation(sys; console_level = Logging.Error + 1)
    @test sim.status == (iszero(Lvpl_sw) ? PSID.BUILT : PSID.BUILD_FAILED)
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test contains(log, "active current of the converter") != iszero(Lvpl_sw)
end

# With V_Flag = Q_Flag = 1, a fault asks for more reactive current than the limit.
@testset "The voltage integrator of RECurrentControlB stops at its limit, PQ_Flag = $PQ_Flag" for PQ_Flag in
                                                                                                  (
    false,
    true,
)
    name = "generator-103-1"
    sys = limited_renewable_case(r -> PSY.set_V_Flag!(r, true); Q_Flag = 1)
    unit = get_component(DynamicInverter, sys, name)
    inner = PSY.get_inner_control(unit)
    PSY.set_PQ_Flag!(inner, PQ_Flag)
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
    faulted = copy(ybus.data)
    ix = PNM.get_bus_lookup(ybus)[103]
    faulted[ix, ix] += 1 / 0.3im
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        [NetworkSwitch(0.1, faulted), NetworkSwitch(0.6, ybus)],
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    times, V = get_voltage_magnitude_series(results, 103)
    @test minimum(V) < 0.85
    # The unit can keep the name of the state for Q_Flag = 0.
    state = only(intersect((:I_icv, :ξ_icv), PSY.get_states(unit)))
    integral = PSY.get_K_vi(inner) .* get_state_series(results, (name, state))[2]
    @test maximum(integral) < PSY.get_I_max(inner)
    # The control leaves its limit soon after the fault.
    @test all(<(1.05), V[times .> 0.7])
end

@testset "Start of RECurrentControlB with an injection above its current limit" begin
    sys = limited_renewable_case(r -> PSY.set_V_Flag!(r, true); Q_Flag = 1)
    inner = PSY.get_inner_control(get_component(DynamicInverter, sys, "generator-103-1"))
    PSY.set_V_ref0!(inner, 0.8)
    PSY.set_K_qv!(inner, 10.0)
    PSY.set_Iqinj_lim!(inner, (min = -2.0, max = 2.0))
    sim = input_simulation(sys; console_level = Logging.Error + 1)
    @test sim.status == PSID.BUILD_FAILED
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test contains(log, "reactive current without the injection")
end
