"""
Torque of the governors with a delay. The expected values come from the model of the governor.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))

const TG_UNIT = "generator-102-1"

# With `T1 = T2 = 0` the first block has index 2, and the solver stops at tight tolerances
tg_degov(; Td = 0.0) = PSY.DEGOV(;
    T1 = 0.05,
    T2 = 0.5,
    T3 = 0.05,
    K = 1.0,
    T4 = 5.0,
    T5 = 0.2,
    T6 = 0.1,
    Td = Td,
)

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
)
    sim = input_simulation(
        build_controls_case(; tg = tg),
        BranchImpedanceChange(1.0, Line, "BUS 1-BUS 2-i_1", 3.0);
        model = MassMatrixModel,
        tspan = (0.0, 4.0),
    )
    solver = iszero(delay) ? Rodas5P() : MethodOfSteps(Rodas5P())
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, JUMP_OPTIONS...) ==
          PSID.SIMULATION_FINALIZED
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

# An event at a multiple of the delay, and events one delay apart.
# The sum of the times is not always the next time: 0.7 + 0.1 < 0.8
const TG_DELAY_EVENTS = (
    (0.1, "event at 1.0", [(1.0, 2.0)]),
    (0.3, "event at 0.9", [(0.9, 2.0)]),
    (0.1, "events at 1.0 and 1.1", [(1.0, 2.0), (1.1, 0.5)]),
    (0.1, "events at 0.7 and 0.8", [(0.7, 2.0), (0.8, 0.5)]),
)
delay_events(steps) =
    [BranchImpedanceChange(t, Line, "BUS 1-BUS 2-i_1", factor) for (t, factor) in steps]

@testset "Test DEGOV with a delay of $delay, $label" for (delay, label, events) in
                                                         TG_DELAY_EVENTS
    times = collect(0.0:0.05:4.0)
    # At 1e-8 the error of the solver is below 6e-7 in all cases.
    options =
        ((abstol = 1e-8, reltol = 1e-8), (abstol = 1e-10, reltol = 1e-10, dtmax = 0.02))
    runs = map(options) do options
        sim = input_simulation(
            build_controls_case(; tg = tg_degov(; Td = delay)),
            delay_events(events);
            model = MassMatrixModel,
            tspan = (0.0, 4.0),
        )
        @test execute!(sim, MethodOfSteps(Rodas5P()); options..., JUMP_OPTIONS...) ==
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
