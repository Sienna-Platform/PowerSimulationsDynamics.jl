"""
Test the events that act when a condition on the states becomes true: their times against exact
values, their timers, jumps over the limit, and the results against planned perturbations.
"""

using PowerSystems: @u_str

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))

const STATE_EVENT_SOLVERS = ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
const SECOND_CIRCUIT = "second-circuit"
const MACHINE_VOLTAGE = ControlOutput("BUS 2", :Vm)
const MACHINE_SPEED = ControlOutput(EVENT_GENERATOR, :ω)
const TRIPPED_UNIT = "generator-103-1"

acted_times(sim) = last.(get_state_event_times(read_results(sim)))
trip_unit(sys) = t -> GeneratorTrip(t, event_device(sys, TRIPPED_UNIT))
trip_circuit(t) = BranchTrip(t, Line, SECOND_CIRCUIT)
close_circuit(t) = BranchImpedanceChange(t, Line, SECOND_CIRCUIT, 1.0)
undervoltage(sys; kwargs...) =
    StateEvent(ControlOutput("BUS 3", :Vm), trip_unit(sys); below = 0.8, kwargs...)
bus_fault(clearing_time) = BusFault(0.5, clearing_time, 103; r = 1e-3)
count_points(sim, time) = count(==(time), event_solution(sim).t)

# The first limit holds when both runs solve the algebraic states the same number of times.
function test_equal_to_plan(sim, model, solver, sys, planned; limit = 1e-9)
    plan = run_event_case(model, solver, sys, planned)
    @test solution_difference(sim, plan) <= limit
    return plan
end

# Time when the voltage of the machine passes `limit` after the trip of the second circuit, from
# the equations of a classical machine written by hand.
function crossing_by_hand(sys, limit, t_trip)
    V1, V2, P = 1.05, 1.04, 0.5
    unit = event_device(sys)
    machine, shaft = PSY.get_synchronous_machine_dynamics(unit), PSY.get_shaft(unit)
    source = only(get_components(Source, sys))
    x_line = PSY.get_x(get_component(Line, sys, "BUS 1-BUS 2-i_1"), u"SU")
    y_both, y_one = 1.5 / (im * x_line), 1.0 / (im * x_line)
    x_machine, x_source = PSY.get_Xd_p(machine), PSY.get_X_th(source, u"SU")
    V = V2 * cis(asin(P / (abs(y_both) * V1 * V2)))
    current = y_both * (V - V1)
    E = V + im * x_machine * current
    network = HandNetwork(
        abs(E),
        V1 - im * x_source * current,
        1 / (im * x_machine),
        1 / (im * x_source),
    )
    function swing!(du, u, p, t)
        _, P_electric = machine_voltage_and_power(network, u[1], y_one, 0.0)
        du[1] = 2 * π * 60.0 * (u[2] - 1.0)
        du[2] = (P - P_electric - PSY.get_D(shaft) * (u[2] - 1.0) / u[2])
        du[2] /= 2 * PSY.get_H(shaft)
        return
    end
    solution = solve(
        ODEProblem(swing!, [angle(E), 1.0], (t_trip, t_trip + 1.0)),
        Tsit5();
        abstol = 1e-13,
        reltol = 1e-13,
    )
    margin(t) =
        abs(first(machine_voltage_and_power(network, solution(t)[1], y_one, 0.0))) - limit
    ts = range(t_trip, t_trip + 1.0; length = 1001)
    k = findfirst(k -> margin(ts[k]) * margin(ts[k + 1]) < 0, 1:1000)
    low, high = ts[k], ts[k + 1]
    for _ in 1:50
        middle = (low + high) / 2
        margin(low) * margin(middle) > 0 ? (low = middle) : (high = middle)
    end
    return low, margin(ts[k]) > 0
end

@testset "Test the time of a crossing against exact values" begin
    sys = build_event_omib()
    reference = t -> event_reference(sys, :P_ref, 0.6; time = t)
    V_min, V_max =
        let sim = run_event_case(ResidualModel, IDA(), sys, trip_circuit(0.5))
            _, V = get_voltage_magnitude_series(read_results(sim), 102)
            extrema(V[52:end])
        end
    limit = 0.3 * V_min + 0.7 * V_max
    exact, is_falling = crossing_by_hand(sys, limit, 0.5)
    @test exact > 0.52
    kwargs = is_falling ? (below = limit,) : (above = limit,)
    for (model, solver) in STATE_EVENT_SOLVERS
        for delay in (0.0, 0.05)
            event = StateEvent(MACHINE_VOLTAGE, reference; kwargs..., delay)
            sim =
                run_event_case(model, solver, sys, [trip_circuit(0.5), event]; tol = 1e-10)
            @test only(acted_times(sim)) ≈ exact + delay atol = 1e-6
        end
        # The torque is P + t / 10, so it passes P + 0.05 at 0.5 s, and P + 0.02 at 0.2 s.
        ramp = InputSignal(ControlInput(EVENT_GENERATOR, :τm), t -> 0.1 * t)
        # The second circuit is closed, so this action does not change the torque.
        torque(limit) =
            StateEvent(ControlOutput(EVENT_GENERATOR, :τm), close_circuit; above = limit)
        sim = run_event_case(model, solver, sys, [ramp, torque(0.55), torque(0.52)])
        @test acted_times(sim) ≈ [0.2, 0.5] atol = 1e-6
        @test first.(get_state_event_times(read_results(sim))) == sim.perturbations[[3, 2]]
    end
end

@testset "Test an undervoltage trip with a timer" begin
    sys = build_event_threebus()
    event = undervoltage(sys; delay = 0.2)
    for (model, solver) in STATE_EVENT_SOLVERS
        short = run_event_case(model, solver, sys, [bus_fault(0.65), event])
        @test isempty(acted_times(short))
        # Two faults that are shorter than the delay do not add up.
        again = BusFault(0.7, 0.82, 103; r = 1e-3)
        twice = run_event_case(model, solver, sys, [bus_fault(0.6), again, event])
        @test isempty(acted_times(twice))

        long = run_event_case(model, solver, sys, [bus_fault(0.9), event])
        @test get_state_event_times(read_results(long)) == [event => 0.7]
        @test count_points(long, 0.7) == 2
        planned = [bus_fault(0.9), trip_unit(sys)(0.7)]
        plan = test_equal_to_plan(long, model, solver, sys, planned)
        # The results show the trip.
        for series in
            (get_activepower_series, get_real_current_series, get_field_voltage_series)
            _, values = series(read_results(long), TRIPPED_UNIT; unique_timestamps = false)
            _, expected =
                series(read_results(plan), TRIPPED_UNIT; unique_timestamps = false)
            @test values ≈ expected atol = 1e-9
            after = findlast(==(0.7), event_solution(long).t)
            @test all(iszero, values[after:end])
            @test !iszero(values[after - 1])
        end

        # The fault clears when the timer ends: both act, and the solution has two points.
        both = run_event_case(model, solver, sys, [bus_fault(0.7), event])
        @test acted_times(both) == [0.7]
        @test count_points(both, 0.7) == 2
        test_equal_to_plan(both, model, solver, sys, [bus_fault(0.7), trip_unit(sys)(0.7)])

        # The timer ends after the end of the run.
        late =
            run_event_case(model, solver, sys, [bus_fault(1.9), event]; tspan = (0.0, 0.6))
        @test isempty(acted_times(late))
        @test last(event_solution(late).t) == 0.6
    end
end

@testset "Test a crossing that starts and stops the timer" begin
    sys = build_event_omib()
    limit = 1.0005
    fault = BusFault(0.5, 0.6, 102; r = 0.05)
    tspan = (0.0, 5.0)
    grid = 0.0:0.01:5.0
    speed(sim) =
        last(get_state_series(read_results(sim), (EVENT_GENERATOR, :ω); dt = collect(grid)))
    for (model, solver) in STATE_EVENT_SOLVERS
        run(events...) = run_event_case(model, solver, sys, [fault, events...]; tspan)
        plain = speed(run())
        # Times that the speed stays above the limit in each swing.
        swings = Float64[]
        for k in 2:length(plain)
            plain[k] > limit || continue
            plain[k - 1] > limit ? (swings[end] += 0.01) : push!(swings, 0.0)
        end
        @test length(swings) > 5
        # Each swing is shorter than this delay, and all of them together are longer.
        delay = maximum(swings) + 0.03
        @test sum(swings) > 2 * delay
        never = run(StateEvent(MACHINE_SPEED, close_circuit; above = limit, delay))
        @test isempty(acted_times(never))
        @test maximum(abs, speed(never) - plain) < 1e-5
        acts = run(
            StateEvent(MACHINE_SPEED, close_circuit; above = limit, delay = delay - 0.1),
        )
        @test length(acted_times(acts)) == 1
        # Each crossing restarts the solver once, and a restart repeats its time in the solution.
        events = [fault, StateEvent(MACHINE_SPEED, close_circuit; above = limit, delay)]
        sim = event_simulation(model, sys, events; tspan)
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        crossings =
            count(k -> (plain[k] > limit) != (plain[k - 1] > limit), 2:length(plain))
        t = event_solution(sim).t
        @test length(unique(t[findall(iszero, diff(t))])) == crossings + 2
    end
end

@testset "Test a crossing of an algebraic output repeats no restart" begin
    sys = build_event_omib()
    fault = BusFault(0.5, 0.6, 102; r = 0.05)
    tspan = (0.0, 5.0)
    dt = collect(0.61:0.01:5.0)
    for (model, solver) in STATE_EVENT_SOLVERS
        sim = run_event_case(model, solver, sys, [fault]; tspan)
        _, plain = get_voltage_magnitude_series(read_results(sim), 102; dt)
        limit = (minimum(plain) + maximum(plain)) / 2
        crossings =
            count(k -> (plain[k] > limit) != (plain[k - 1] > limit), 2:length(plain))
        @test crossings > 10
        event = StateEvent(MACHINE_VOLTAGE, close_circuit; below = limit, delay = 10.0)
        # At 1e-4, the restarts of IDA move the last swing below the limit.
        tolerances = solver isa IDA ? (1e-6, 1e-8) : (1e-4, 1e-6, 1e-8)
        for tol in tolerances
            sim = event_simulation(model, sys, [fault, event]; tspan)
            @test execute!(sim, solver; abstol = tol, reltol = tol) ==
                  PSID.SIMULATION_FINALIZED
            t = event_solution(sim).t
            restarts = filter(>(0.61), unique(t[findall(iszero, diff(t))]))
            # A restart of IDA solves the voltage again, which can take it back over the limit.
            @test count(>(5e-3), diff([0.61; restarts])) == crossings
            solver isa IDA || @test length(restarts) == crossings
        end
    end
end

@testset "Test an action after the end of the run" begin
    sys = build_event_threebus()
    kwargs = (; below = 0.8, delay = 0.1)
    late = StateEvent(ControlOutput("BUS 3", :Vm), t -> trip_unit(sys)(t + 0.45); kwargs...)
    # The fault starts, and its end is after the end of the run.
    long = StateEvent(
        ControlOutput("BUS 3", :Vm),
        t -> BusFault(t, t + 0.45, 102; r = 1e-3);
        kwargs...,
    )
    for (model, solver) in STATE_EVENT_SOLVERS
        events = [bus_fault(0.9), late, long]
        sim = run_event_case(model, solver, sys, events; tspan = (0.0, 1.0))
        @test get_state_event_times(read_results(sim)) == [long => 0.6]
        @test count("does not act, because the simulation ends at 1.0", event_log(sim)) == 2
        _, power = get_activepower_series(read_results(sim), TRIPPED_UNIT)
        @test !iszero(last(power))
    end
end

@testset "Test an action with the state and with more than one perturbation" begin
    sys = build_event_threebus()
    trip = trip_unit(sys)
    load = get_component(PSY.StandardLoad, sys, "load1031")
    voltage = ControlOutput("BUS 3", :Vm)
    kwargs = (; below = 0.8, delay = 0.2)
    states = Vector{Float64}[]
    function shed(t, x)
        push!(states, x)
        return [trip(t), LoadTrip(t + 0.05, load)]
    end
    # A second argument with a default is not the state.
    late_trip(t, time = 0.05) = trip(t + time)
    # An action can decide from the state that nothing happens.
    decline(t, x) = PSID.Perturbation[]
    for (model, solver) in STATE_EVENT_SOLVERS
        run(events...) = run_event_case(model, solver, sys, [bus_fault(0.9), events...])
        event = StateEvent(voltage, shed; kwargs...)
        sim = run(event)
        @test get_state_event_times(read_results(sim)) == [event => 0.7]
        # The state is the one before the action.
        solution = event_solution(sim)
        @test last(states) == solution.u[findfirst(==(0.7), solution.t)]
        @test solution_difference(sim, run(trip(0.7), LoadTrip(0.7 + 0.05, load))) <= 1e-9

        sim = run(StateEvent(voltage, late_trip; kwargs...))
        t, power = get_activepower_series(read_results(sim), TRIPPED_UNIT)
        @test iszero.(power) == (t .> 0.7 + 0.05)

        sim = run(StateEvent(voltage, decline; kwargs...))
        @test isempty(acted_times(sim))
    end
end

@testset "Test jumps over the limit and a condition that is true at the start" begin
    sys = build_event_threebus()
    trip = trip_unit(sys)
    for (model, solver) in STATE_EVENT_SOLVERS
        jump = run_event_case(model, solver, sys, [bus_fault(0.9), undervoltage(sys)])
        @test acted_times(jump) == [0.5]
        @test count_points(jump, 0.5) == 2
        planned = [bus_fault(0.9), trip(0.5)]
        test_equal_to_plan(jump, model, solver, sys, planned; limit = 1e-5)

        for delay in (0.0, 0.3), t_start in (0.0, 1.0)
            event = StateEvent(ControlOutput("BUS 3", :Vm), trip; above = 0.8, delay)
            tspan = (t_start, t_start + 2.0)
            start = run_event_case(model, solver, sys, [event]; tspan)
            @test acted_times(start) == [t_start + delay]
            @test count_points(start, t_start + delay) == 2
            @test event_solution(start).u[1] == PSID.get_initial_conditions(start)
            _, power = get_activepower_series(read_results(start), TRIPPED_UNIT)
            @test iszero(last(power))
            @test last(event_solution(start).t) == t_start + 2.0
        end

        # A callback of the user takes the speed over the limit.
        ω = get_state_index(jump, EVENT_GENERATOR, :ω)
        push_speed = SciMLBase.DiscreteCallback(
            (u, t, integrator) -> t == 0.5,
            integrator -> begin
                integrator.u[ω] += 0.01
                PSID._restart_solver!(
                    integrator,
                    model(integrator.p, integrator.u, PSID.SimCache),
                )
            end,
        )
        event = StateEvent(MACHINE_SPEED, trip; above = 1.005)
        sim = event_simulation(model, sys, event)
        @test execute!(sim, solver; callback = push_speed, tstops = [0.5], dtmax = 1e-3) ==
              PSID.SIMULATION_FINALIZED
        @test 0.5 <= only(acted_times(sim)) <= 0.5011
    end
end

@testset "Test state events at the same time" begin
    sys = build_event_threebus()
    omib = build_event_omib()
    trip = trip_unit(sys)
    V_limit =
        let sim = run_event_case(MassMatrixModel, Rodas5P(), omib, trip_circuit(0.5))
            _, V = get_voltage_magnitude_series(read_results(sim), 102)
            (minimum(V[52:end]) + maximum(V[52:end])) / 2
        end
    for (model, solver) in STATE_EVENT_SOLVERS
        # Different conditions at the same time, and an action that lasts.
        fault(t) = BusFault(t, t + 0.1, 103; r = 1e-3)
        events = [
            StateEvent(ControlOutput("BUS 3", :Vm), fault; above = 0.8, delay = 0.3),
            StateEvent(MACHINE_SPEED, trip; above = 0.5, delay = 0.3),
        ]
        sim = run_event_case(model, solver, sys, events)
        @test acted_times(sim) == [0.3, 0.3]
        @test count_points(sim, 0.3) == count_points(sim, 0.4) == 2
        test_equal_to_plan(sim, model, solver, sys, [fault(0.3), trip(0.3)])

        # The first action makes the second condition true.
        events = [
            StateEvent(ControlOutput("BUS 3", :Vm), trip; below = 0.8),
            StateEvent(MACHINE_SPEED, fault; above = 0.5, delay = 0.3),
        ]
        sim = run_event_case(model, solver, sys, events)
        @test get_state_event_times(read_results(sim)) ==
              [events[2] => 0.3, events[1] => 0.3]

        # Two actions at the same crossing. The first one ends the condition with a jump.
        kwargs = (below = V_limit,)
        events = [
            StateEvent(MACHINE_VOLTAGE, close_circuit; kwargs...),
            StateEvent(
                MACHINE_VOLTAGE,
                t -> event_reference(omib, :P_ref, 0.6; time = t);
                kwargs...,
            ),
        ]
        sim = run_event_case(model, solver, omib, [trip_circuit(0.5); events])
        times = acted_times(sim)
        @test length(times) == 2
        @test times[1] == times[2] > 0.51
        # The solution keeps the state before them.
        solution = event_solution(sim)
        ix = findall(==(times[1]), solution.t)
        V = [hypot(solution.u[k][2], solution.u[k][4]) for k in ix]
        @test V[1] < V_limit + 1e-6
        @test V[end] > V_limit + 1e-3
        planned =
            [close_circuit(times[1]), event_reference(omib, :P_ref, 0.6; time = times[1])]
        plan = run_event_case(model, solver, omib, [trip_circuit(0.5); planned])
        t_end = event_solution(plan).u[end]
        @test maximum(abs, solution.u[end] - t_end) < 1e-6
    end
end

@testset "Test a crossing next to a planned event" begin
    # The solver cannot step to a time that differs from the last one only by rounding.
    sys = build_event_omib()
    ramp = InputSignal(ControlInput(EVENT_GENERATOR, :τm), t -> 0.1 * t)
    event = StateEvent(
        ControlOutput(EVENT_GENERATOR, :τm),
        t -> event_reference(sys, :P_ref, 0.6; time = t);
        above = 0.55,
    )
    for (model, solver) in STATE_EVENT_SOLVERS,
        difference in (-2e-15, 0.0, 2e-15, 5e-10, 5e-9)

        time = 0.5 + difference
        sim = run_event_case(model, solver, sys, [ramp, trip_circuit(time), event])
        @test only(acted_times(sim)) ≈ 0.5 atol = 1e-9
        _, current = get_real_current_branch_flow(read_results(sim), SECOND_CIRCUIT)
        @test iszero(last(current)) && !iszero(first(current))
        # The planned event does not act early.
        difference > 1e-10 && @test count_points(sim, time) == 2
        # The run ends next to the crossing.
        sim = run_event_case(model, solver, sys, [ramp, event]; tspan = (0.0, time))
        @test last(event_solution(sim).t) ≈ time atol = 1e-9
    end
end

@testset "Test a planned event some floats after a crossing" begin
    # IDA cannot start a step to a time that is so close.
    sys = build_event_omib()
    ramp = InputSignal(ControlInput(EVENT_GENERATOR, :τm), t -> 0.1 * t)
    event = StateEvent(ControlOutput(EVENT_GENERATOR, :τm), close_circuit; above = 0.55)
    for (model, solver) in STATE_EVENT_SOLVERS
        time = only(acted_times(run_event_case(model, solver, sys, [ramp, event])))
        for n in 1:5
            planned = trip_circuit(nextfloat(time, n))
            sim = run_event_case(model, solver, sys, [ramp, planned, event])
            @test acted_times(sim) == [time]
            @test last(event_solution(sim).t) == 2.0
        end
    end
end

@testset "Test a state event that does not act costs nothing" begin
    sys = build_event_threebus()
    fault = BusFault(0.5, 0.6, 103; r = 0.5)
    event = StateEvent(ControlOutput("BUS 3", :Vm), trip_unit(sys); below = 0.1)
    for (model, solver) in STATE_EVENT_SOLVERS
        with, without = map(([fault, event], [fault])) do events
            sim = event_simulation(model, sys, events)
            @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) ==
                  PSID.SIMULATION_FINALIZED
            return sim
        end
        @test isempty(get_state_event_times(read_results(with)))
        @test solution_difference(with, without) == 0.0
    end
end

@testset "Test a second run and a reset start clean" begin
    sys = build_event_threebus()
    event = undervoltage(sys; delay = 0.2)
    for (model, solver) in STATE_EVENT_SOLVERS
        sim = event_simulation(model, sys, [bus_fault(0.9), event])
        runs = map(1:3) do k
            k == 3 && PSID.reset!(sim)
            @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
                  PSID.SIMULATION_FINALIZED
            return (
                times = get_state_event_times(read_results(sim)),
                u = event_solution(sim).u,
            )
        end
        @test all(run -> run.times == [event => 0.7], runs)
        for run in runs[2:3]
            @test maximum(maximum(abs, a - b) for (a, b) in zip(runs[1].u, run.u)) < 1e-9
        end
        @test sim.perturbations == [bus_fault(0.9), event]
    end
end

@testset "Test the points at a crossing" begin
    sys = build_event_threebus()
    events = [
        BusFault(0.5, 0.55, 103; r = 0.05),
        StateEvent(MACHINE_SPEED, trip_unit(sys); above = 1.0005, delay = 0.05),
    ]
    for (model, solver) in STATE_EVENT_SOLVERS, options in ((;), (; saveat = 0.01))
        sim = event_simulation(model, sys, events; tspan = (0.0, 1.0))
        @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, options...) ==
              PSID.SIMULATION_FINALIZED
        time = only(acted_times(sim))
        t = event_solution(sim).t
        crossing = t[argmin(abs.(t .- (time - 0.05)))]
        @test crossing ≈ time - 0.05 atol = 1e-12
        @test count_points(sim, crossing) == count_points(sim, time) == 2
    end

    # The condition is true at the start, so the event acts there.
    at_start = StateEvent(ControlOutput("BUS 3", :Vm), trip_unit(sys); above = 0.8)
    after = map(STATE_EVENT_SOLVERS) do (model, solver)
        states =
            map(((;), (; saveat = 0.01), (; abstol = 1e-8, reltol = 1e-8))) do options
                sim = event_simulation(model, sys, at_start; tspan = (0.0, 1.0))
                @test execute!(sim, solver; options...) == PSID.SIMULATION_FINALIZED
                @test acted_times(sim) == [0.0]
                @test count_points(sim, 0.0) == 2
                solution = event_solution(sim)
                @test solution.u[1] == PSID.get_initial_conditions(sim)
                results = read_results(sim)
                _, Vm = get_voltage_magnitude_series(
                    results,
                    103;
                    unique_timestamps = false,
                )
                _, ω = get_state_series(
                    results,
                    (TRIPPED_UNIT, :ω);
                    unique_timestamps = false,
                )
                @test ω[1:2] == [1.0, 0.0]
                @test abs(Vm[2] - Vm[1]) > 1e-3
                haskey(options, :saveat) && return Vm[2]
                # The first step starts from the state after the event.
                step = solution.t[3]
                _, V_step =
                    get_voltage_magnitude_series(results, 103; dt = [step / 2, step])
                @test V_step ≈ fill(Vm[2], 2) atol = 1e-3
                return Vm[2]
            end
        @test all(≈(first(states); atol = 1e-9), states)
        return first(states)
    end
    @test after[1] ≈ after[2] atol = 1e-9
end

@testset "Test the condition of a device ends with its trip" begin
    sys = build_event_threebus()
    # The states of a tripped device are zero, which is below this limit.
    underspeed = StateEvent(
        ControlOutput(TRIPPED_UNIT, :ω),
        t -> LoadTrip(t, get_component(PSY.StandardLoad, sys, "load1031"));
        below = 0.9,
        delay = 0.1,
    )
    trip = trip_unit(sys)(0.5)
    for (model, solver) in STATE_EVENT_SOLVERS
        sim = run_event_case(model, solver, sys, [trip, underspeed])
        @test isempty(acted_times(sim))
    end
end

# All the series that an event at `time` can change. Most of the points are next to it.
function get_event_series(sim, time, load, branches)
    results = read_results(sim)
    dt = sort!(unique([0.0:1e-3:1.0; time .+ (-20.5:20.5) .* 1e-5]))
    device_getters = (
        get_real_current_series,
        get_imaginary_current_series,
        get_activepower_series,
        get_reactivepower_series,
    )
    branch_getters = (get_activepower_branch_flow, get_reactivepower_branch_flow)
    series = Pair{String, Vector{Float64}}[]
    for name in (load, TRIPPED_UNIT), getter in device_getters
        push!(series, "$getter of $name" => last(getter(results, name; dt)))
    end
    # The states of a tripped unit are zero, and these outputs are not zero with them.
    for getter in (
        get_field_current_series,
        get_field_voltage_series,
        get_mechanical_torque_series,
        get_frequency_series,
    )
        values = last(getter(results, TRIPPED_UNIT; dt))
        push!(series, "$getter of $TRIPPED_UNIT" => values)
    end
    for name in branches
        for getter in (get_real_current_branch_flow, get_imaginary_current_branch_flow)
            push!(series, "$getter of $name" => last(getter(results, name; dt)))
        end
        for getter in branch_getters, side in (:from, :to)
            push!(series, "$getter of $name" => last(getter(results, name, side; dt)))
        end
    end
    return series
end

@testset "Test the series after a state event, $T" for T in (
    LoadTrip,
    LoadChange,
    BranchTrip,
    GeneratorTrip,
)
    sys = build_event_threebus()
    line, other = "BUS 1-BUS 3-i_1", "BUS 2-BUS 3-i_1"
    for name in (line, other)
        PSY.set_b!(get_component(Line, sys, name), (from = 0.05 * u"SU", to = 0.05 * u"SU"))
    end
    load = get_component(PSY.StandardLoad, sys, "load1031")
    actions = Dict(
        LoadTrip => t -> LoadTrip(t, load),
        LoadChange => t -> LoadChange(t, load, :P_ref_impedance, 0.4),
        BranchTrip => t -> BranchTrip(t, Line, line),
        GeneratorTrip => trip_unit(sys),
    )
    action = actions[T]
    fault = BusFault(0.5, 0.55, 103; r = 0.05)
    # The speed crosses this limit inside a step. The branch opens at once or later.
    for (model, solver) in STATE_EVENT_SOLVERS, opening_time in (0.0, 0.05),
        dynamic_branches in (String[], [other])

        function run(perturbation)
            kwargs = (; dynamic_branches, tspan = (0.0, 1.0))
            events = [fault, perturbation]
            new_sim = event_simulation(model, sys, events; kwargs...)
            kwargs = (; abstol = 1e-9, reltol = 1e-9, maxiters = 3_000_000)
            @test execute!(new_sim, solver; kwargs...) == PSID.SIMULATION_FINALIZED
            return new_sim
        end
        sim = run(StateEvent(MACHINE_SPEED, t -> action(t + opening_time); above = 1.0005))
        time = only(acted_times(sim))
        @test 0.55 < time < 0.9
        plan = run(action(time + opening_time))
        series, planned = map((sim, plan)) do result
            return get_event_series(result, time, "load1031", (line, other))
        end
        for ((name, values), (_, expected)) in zip(series, planned)
            difference = maximum(abs, values - expected)
            @test (name, difference < 1e-5) == (name, true)
        end
    end
end

@testset "Test an overcurrent trip" begin
    sys = build_event_threebus()
    for line in get_components(Line, sys)
        PSY.set_b!(line, (from = 0.05 * u"SU", to = 0.05 * u"SU"))
    end
    name = "BUS 2-BUS 3-i_1"
    trip = t -> BranchTrip(t + 0.05, Line, "BUS 1-BUS 3-i_1")
    fault = BusFault(0.5, 0.8, 103; r = 1e-3)
    event = StateEvent(ControlOutput(name, :Im), trip; above = 2.0, delay = 0.1)
    for (model, solver) in STATE_EVENT_SOLVERS, dynamic_branches in (String[], [name])
        kwargs = (dynamic_branches, tspan = (0.0, 0.9), maxiters = 3_000_000)
        sim = run_event_case(model, solver, sys, [fault, event]; kwargs...)
        acted = only(acted_times(sim))
        # The current of a dynamic line does not jump.
        @test acted ≈ 0.6 atol = isempty(dynamic_branches) ? 0.0 : 5e-3
        # The branch opens later than the event acts.
        t, V = get_voltage_magnitude_series(read_results(sim), 103)
        _, current = get_real_current_branch_flow(read_results(sim), "BUS 1-BUS 3-i_1")
        @test all(iszero, current[t .> acted + 0.05])
        @test !any(iszero, current[0.5 .< t .< acted + 0.05])
        @test count_points(sim, acted + 0.05) == 2
    end
end

@testset "Test a timer that the run passes without a stop" begin
    sys = build_event_threebus()
    skip = SciMLBase.DiscreteCallback(
        (u, t, integrator) -> SciMLBase.first_tstop(integrator) == 0.3,
        SciMLBase.pop_tstop!;
        save_positions = (false, false),
    )
    event =
        StateEvent(ControlOutput("BUS 3", :Vm), trip_unit(sys); above = 0.8, delay = 0.3)
    sim = event_simulation(MassMatrixModel, sys, event)
    @test execute!(
        sim,
        Rodas5P();
        callback = skip,
        dtmax = 0.1,
        console_level = Logging.Error + 1,
    ) == PSID.SIMULATION_FAILED
    @test occursin("did not stop at the perturbation times [0.3]", event_log(sim))
end

@testset "Test a state event in a model with delays" begin
    governor = PSY.DEGOV(;
        T1 = 0.0,
        T2 = 0.0,
        T3 = 0.0,
        K = 18.0,
        T4 = 12.0,
        T5 = 5.0,
        T6 = 0.2,
        Td = 0.5,
        P_ref = 0.0,
    )
    sys = replace_controls!(build_event_omib(); governor)
    fault = BusFault(0.6, 0.7, 102; x = 0.01)
    event = StateEvent(MACHINE_VOLTAGE, trip_circuit; below = 0.8, delay = 0.05)
    solver = MethodOfSteps(Rodas5P())
    sim = run_event_case(MassMatrixModel, solver, sys, [fault, event])
    @test acted_times(sim) ≈ [0.65]
    test_equal_to_plan(
        sim,
        MassMatrixModel,
        solver,
        sys,
        [fault, trip_circuit(only(acted_times(sim)))],
    )
    torque = StateEvent(ControlOutput(EVENT_GENERATOR, :τm), trip_circuit; above = 2.0)
    sim = event_simulation(
        MassMatrixModel,
        sys,
        torque;
        console_level = Logging.Error + 1,
    )
    @test sim.status == PSID.BUILD_FAILED
    @test occursin("its governor has a delay", event_log(sim))
end

@testset "Test the errors of a state event" begin
    sys = build_event_threebus()
    trip = trip_unit(sys)
    bus = ControlOutput("BUS 3", :Vm)
    @test_throws "needs one limit" StateEvent(bus, trip)
    @test_throws "needs one limit" StateEvent(bus, trip; below = 0.8, above = 1.2)
    @test_throws "must be a finite number" StateEvent(bus, trip; below = NaN)
    for delay in (-0.1, Inf, NaN)
        @test_throws "cannot be negative" StateEvent(bus, trip; below = 0.8, delay)
    end
    @test_throws "is a function of the time" StateEvent(bus, trip(1.0); below = 0.8)

    load = get_component(PSY.StandardLoad, sys, "load1021")
    PSY.set_available!(load, false)
    # The bus keeps another load.
    second = PSY.PowerLoad(;
        name = "second-load",
        available = true,
        bus = PSY.get_bus(sys, 102),
        active_power = 0.1,
        reactive_power = 0.0,
        base_power = 100.0,
        max_active_power = 1.0,
        max_reactive_power = 1.0,
        input_basis = u"CU",
    )
    add_component!(sys, second)
    source = only(get_components(Source, sys))
    signal(t) = InputSignal(ControlInput(EVENT_GENERATOR, :V_ref), t -> 0.0)
    for (output, action, message) in (
        (
            ControlOutput("BUS 9", :Vm),
            trip,
            "BUS 9 is not a dynamic device, a branch or a bus",
        ),
        (ControlOutput("BUS 3", :ω), trip, "Its valid outputs are: :Vm, :θ"),
        (ControlOutput("BUS 1-BUS 2-i_1", :Vm), trip, "Its valid outputs are: :Im"),
        (bus, t -> trip(0.5), "at an earlier time"),
        (bus, t -> trip(t - 0.1), "at an earlier time"),
        (bus, t -> trip(NaN), "a GeneratorTrip at"),
        (
            bus,
            t -> PerturbState(NaN, (EVENT_GENERATOR, :ω), 0.1),
            "a PerturbState at",
        ),
        (bus, () -> trip(0.5), "must accept the time"),
        (bus, t -> nothing, "returned a value of type Nothing"),
        (bus, t -> [trip(t), nothing], "returned a value of type Nothing"),
        (
            bus,
            (t, x) -> [trip(t), signal(t)],
            "cannot be the perturbation InputSignal",
        ),
        (
            bus,
            t -> StateEvent(bus, trip; below = 0.8),
            "cannot be the perturbation StateEvent",
        ),
        (bus, signal, "cannot be the perturbation InputSignal"),
        (bus, t -> LoadTrip(t, load), "its device is unavailable"),
        (bus, t -> BranchTrip(t, Line, "no line"), "not existent or unavailable"),
        (bus, t -> BusFault(t, t + 0.1, 999; r = 1e-3), "bus 999"),
        (bus, t -> SourceBusVoltageChange(t, source, :P_ref, 1.0), "accepts the signals"),
        (bus, t -> NetworkSwitch(t, [1.0-1.0im -1.0im; -1.0im 1.0-1.0im]), "has 2 buses"),
    )
        event = StateEvent(output, action; below = 0.8)
        sim = event_simulation(
            ResidualModel,
            sys,
            event;
            console_level = Logging.Error + 1,
        )
        @test sim.status == PSID.BUILD_FAILED
        @test occursin(message, event_log(sim))
    end
end
