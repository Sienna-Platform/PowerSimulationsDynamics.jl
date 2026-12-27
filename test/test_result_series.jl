"""
Test the getters of the results: their times, the order of the events and the loads at a bus.
"""

include(joinpath(TEST_FILES_DIR, "utils", "fault_cases.jl"))

# Bus 103 has one load of each type, and one that is not available
function build_load_types()
    sys = build_three_bus_case()
    zip_load = only(get_components(StandardLoad, sys))
    PSY.set_constant_active_power!(zip_load, 0.1 * u"CU")
    PSY.set_current_active_power!(zip_load, 0.2 * u"CU")
    PSY.set_current_reactive_power!(zip_load, 0.05 * u"CU")
    ratings = (max_active_power = 1.0, max_reactive_power = 1.0, base_power = 100.0)
    common = (available = true, bus = PSY.get_bus(sys, 103), input_basis = u"CU")
    powers = (active_power = 0.1, reactive_power = 0.05)
    loads = [
        PSY.ExponentialLoad(;
            name = "exponential",
            alpha = 1.0,
            beta = 2.0,
            common...,
            powers...,
            ratings...,
        ),
        PSY.PowerLoad(; name = "power", common..., powers..., ratings...),
        PSY.PowerLoad(; name = "off", common..., powers..., ratings..., available = false),
    ]
    foreach(load -> add_component!(sys, load), loads)
    return sys, zip_load, loads...
end

# A fault at the loads from 0.1 to 0.2 s, and a line that trips at 0.15 s
function run_load_types()
    sys, loads... = build_load_types()
    line = first(sort!(get_name.(get_components(Line, sys))))
    signal = ControlInput("generator-102-1", :V_ref)
    events = [
        BusFault(0.1, 0.2, 103; r = 0.5),
        BranchTrip(0.15, Line, line),
        InputSignal(signal, t -> t >= 0.16 ? 0.01 : 0.0, [0.16]),
    ]
    sim = run_fault_case(
        MassMatrixModel,
        Rodas5P(),
        sys,
        events;
        tspan = (0.0, 0.3),
        all_lines_dynamic = false,
    )
    return read_results(sim), get_name.(loads), line
end

@testset "The values at a time do not depend on the other times" begin
    results, loads, line = run_load_types()
    all_times = collect(0.0:0.01:0.3)
    # The first of these times is during the fault.
    ix = [13, 17, 26]
    power = (
        get_real_current_series,
        get_imaginary_current_series,
        get_activepower_series,
        get_reactivepower_series,
    )
    machine = (
        power...,
        get_field_current_series,
        get_field_voltage_series,
        get_pss_output_series,
        get_mechanical_torque_series,
        get_frequency_series,
    )
    cases = [
        [(getter, load) for getter in power for load in loads]
        [(getter, "generator-10$n-1") for getter in machine for n in 1:2]
        [
            (getter, 103) for
            getter in (get_voltage_magnitude_series, get_voltage_angle_series)
        ]
        [
            (getter, line) for
            getter in (get_real_current_branch_flow, get_imaginary_current_branch_flow)
        ]
        [
            (getter, line, :to) for getter in
            (get_activepower_branch_flow, get_reactivepower_branch_flow)
        ]
    ]
    @testset "$getter $(join(args, " "))" for (getter, args...) in cases
        _, x = getter(results, args...; dt = all_times)
        ts, y = getter(results, args...; dt = all_times[ix])
        @test ts == all_times[ix]
        @test y ≈ x[ix] atol = 1e-9
        # The line trips between these times.
        for times in ([0.25, 0.12], [0.12, 0.25, 0.25])
            @test_throws "`unique_timestamps = false`" getter(results, args...; dt = times)
        end
    end
end

# Largest difference at bus 103 between the current of the loads and the current that the network
# model of the simulation gives. The solver keeps two points at an event, before and after it.
function load_bus_mismatch(sim)
    results = read_results(sim)
    inputs = PSID.get_simulation_inputs(sim)
    bus_ix = PSID.get_lookup(inputs)[103]
    n_buses = PSID.get_bus_count(inputs)
    from_network = map(get_solution(results).u) do x
        i = PSID.network_model(inputs, zeros(2 * n_buses), x[1:(2 * n_buses)])
        return complex(i[bus_ix], i[bus_ix + n_buses])
    end
    options = (dt = nothing, unique_timestamps = false)
    loads = collect(get_components(PSY.ElectricLoad, PSID.get_system(results)))
    @test length(loads) == 4
    into_loads = sum(loads) do load
        i_r = last(get_real_current_series(results, get_name(load); options...))
        i_i = last(get_imaginary_current_series(results, get_name(load); options...))
        return complex.(i_r, i_i)
    end
    return maximum(abs, from_network - into_loads)
end

@testset "The load getters follow the load events, $model" for (model, solver) in
                                                               FAULT_SOLVERS
    sys, zip_load, exponential, power, _ = build_load_types()
    events = [
        # Not in the order of the times
        LoadChange(0.25, exponential, :P_ref_power, 0.2),
        LoadChange(0.05, zip_load, :P_ref_impedance, 1.5),
        LoadChange(0.05, zip_load, :Q_ref_current, 0.1),
        LoadTrip(0.1, power),
        LoadTrip(0.15, exponential),
        # The load has its other terms again after the change.
        LoadTrip(0.2, zip_load),
        LoadChange(0.2, zip_load, :P_ref_power, 0.2),
    ]
    options = (tspan = (0.0, 0.3), all_lines_dynamic = false)
    sim = run_fault_case(model, solver, sys, events; options...)
    @test load_bus_mismatch(sim) < 1e-8
    results = read_results(sim)
    _, p = get_activepower_series(results, "exponential"; dt = [0.12, 0.2, 0.28])
    @test p[1] > 0.05
    @test p[2] == 0.0
    @test p[3] > 0.15
end

@testset "The getters use the order of the events in the simulation" begin
    # In floating point, 0.1 + 0.2 is more than 0.3, but the two events act at the same time, and
    # then the order of the perturbations counts.
    sys, zip_load, _ = build_load_types()
    line = "BUS 1-BUS 3-i_1"
    load_events = [
        LoadTrip(0.1 + 0.2, zip_load),
        LoadChange(0.3, zip_load, :P_ref_power, 0.2),
    ]
    branch_events = [
        BranchTrip(0.1 + 0.2, Line, line),
        BranchImpedanceChange(0.3, Line, line, 2.0),
    ]
    options = (tspan = (0.0, 0.4), all_lines_dynamic = false)
    ts = [0.35]
    for (model, solver) in FAULT_SOLVERS
        sim = run_fault_case(model, solver, sys, load_events; options...)
        @test load_bus_mismatch(sim) < 1e-8
        name = get_name(zip_load)
        p = last(get_activepower_series(read_results(sim), name; dt = ts))
        @test only(p) > 0.5

        sim = run_fault_case(model, solver, sys, branch_events; options...)
        results = read_results(sim)
        v_from, v_to = map((101, 103)) do bus
            only(last(get_voltage_magnitude_series(results, bus; dt = ts))) *
            cis(only(last(get_voltage_angle_series(results, bus; dt = ts))))
        end
        data = get_component(Line, sys, line)
        current = complex(
            only(last(get_real_current_branch_flow(results, line; dt = ts))),
            only(last(get_imaginary_current_branch_flow(results, line; dt = ts))),
        )
        z = 2 * complex(get_r(data, u"SU"), get_x(data, u"SU"))
        @test current ≈ (v_from - v_to) / z rtol = 1e-6
    end
end

@testset "Points less than 1 ns before an event have the values before it" begin
    sys, zip_load, _ = build_load_types()
    # Two events of different times, and IDA makes steps between them.
    events = [
        LoadChange(0.2, zip_load, :P_ref_power, 0.4),
        LoadChange(0.2 + 1.1e-9, zip_load, :P_ref_power, 0.2),
    ]
    for (model, solver) in FAULT_SOLVERS
        options = (tspan = (0.0, 0.3), all_lines_dynamic = false)
        sim = run_fault_case(model, solver, sys, events; options...)
        @test load_bus_mismatch(sim) < 1e-8
    end
end

@testset "The load getters use the reference voltage of the simulation, $model" for (
    model,
    solver,
) in FAULT_SOLVERS
    sys, _ = build_load_types()
    generator = get_component(DynamicInjection, sys, "generator-101-1")
    step = ControlReferenceChange(0.1, generator, :V_ref, 1.1)
    options = (all_lines_dynamic = false,)
    first_sim = run_fault_case(model, solver, sys, step; tspan = (0.0, 5.0), options...)
    x_end = last(get_solution(read_results(first_sim)).u)
    sim = run_fault_case(
        model,
        solver,
        sys,
        PSID.Perturbation[];
        initialize_simulation = false,
        initial_conditions = x_end,
        options...,
    )
    # The voltage at the start is not the one of the power flow.
    wrapper = only(PSID.get_static_loads(PSID.get_simulation_inputs(sim)))
    V_start = last(get_voltage_magnitude_series(read_results(sim), 103))[1]
    @test abs(V_start - PSID.get_V_ref(wrapper)) > 0.01
    @test load_bus_mismatch(sim) < 1e-8
end

@testset "Times of the result getters" begin
    getters = (
        (get_voltage_magnitude_series, 2),
        (get_state_series, ("line", :Il_R)),
        (get_real_current_series, "load"),
        (get_activepower_branch_flow, "line", :from),
    )
    # In floating point, 0.1 + 0.2 is more than 0.3, and 7 * 0.1 is more than 0.7.
    tspan = (0.1 + 0.2, 0.7)
    fault = BusFault(0.35, 0.4, 2; r = 0.05)
    for (model, solver) in FAULT_SOLVERS
        sim = run_fault_case(model, solver, build_radial(), fault; tspan)
        results = read_results(sim)
        for (getter, args...) in getters
            _, x = getter(results, args...)
            for times in ([0.3, 7 * 0.1], range(0.3, 7 * 0.1; length = 5), 0.1, 0.4)
                ts, y = getter(results, args...; dt = times)
                @test (first(ts), last(ts)) == tspan
                @test length(ts) ==
                      (times in (0.1, range(0.3, 7 * 0.1; length = 5)) ? 5 : 2)
                @test first(y) ≈ first(x) atol = 1e-9
                @test last(y) ≈ last(x) atol = 1e-9
            end
            for times in ([0.29, 0.5], [0.5, 0.7001], [NaN])
                @test_throws "is not in the simulation results" getter(
                    results,
                    args...;
                    dt = times,
                )
            end
            times = 0.31:0.01:0.69
            @test getter(results, args...; dt = times) ==
                  getter(results, args...; dt = collect(times))
            @test first(getter(results, args...; dt = 1)) == [first(tspan)]
        end
    end
end

@testset "A bus that is not in the network" begin
    sim = run_fault_case(MassMatrixModel, Rodas5P(), build_radial(), PSID.Perturbation[])
    @test_throws "Bus 999 is not in the network" get_voltage_magnitude_series(
        read_results(sim),
        999,
    )
end
