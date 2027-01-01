"""
Test for PSS model : PSS2C available in PSS/e
This case study defines a two bus system with a GENROU machine in bus 1
and an infinite bus in 2.
The GENROU machine has the SEXS and the PSS2C models.
The small disturbance is a change of Vref in SEXS.
"""
##################################################
############### LOAD DATA ########################
##################################################

raw_file = joinpath(TEST_FILES_DIR, "benchmarks/psse/PSS2A/OMIB.raw")
dyr_file = joinpath(TEST_FILES_DIR, "benchmarks/psse/PSS2A/OMIB_GENCLS.dyr")
csv_file = joinpath(TEST_FILES_DIR, "benchmarks/psse/PSS2C/results_PSSe.csv")
include(joinpath(TEST_FILES_DIR, "utils", "input_cases.jl"))

function get_gen_by_number(system, number)
    for gen in get_components(Generator, system)
        if get_number(get_bus(gen)) == number
            return gen
        end
    end
end

#MACHINE GENROU

genrou_machine() = PSY.RoundRotorQuadratic(;
    R = 0.0,
    Td0_p = 7.0,
    Td0_pp = 999.0,
    Tq0_p = 0.4,
    Tq0_pp = 999.0,
    Xd = 2.20,
    Xq = 2.20,
    Xd_p = 0.30,
    Xq_p = 0.30,
    Xd_pp = 0.30,
    Xl = 0.2,
    Se = (0.0, 0.0),
)

#Shafts

single_mass_shaft() = PSY.SingleMass(; H = 4.00, D = 0.00)

#AVR SEXS

sexs_avr() = PSY.SEXS(;
    Ta_Tb = 1.0,
    Tb = 1.0,
    K = 120.0,
    Te = 0.4,
    V_lim = (min = -10.0, max = 10.0),
)

#Prime Mover

fixed_torque() = PSY.TGFixed(; efficiency = 1.0)

#PSS2C

pss2c_pss() = PSY.PSS2C(;
    input_code_1 = 1,
    remote_bus_control_1 = 0,
    input_code_2 = 3,
    remote_bus_control_2 = 0,
    M_rtf = 5,
    N_rtf = 1,
    Tw1 = 1.5,
    Tw2 = 1.5,
    T6 = 0.0,
    Tw3 = 1.5,
    Tw4 = 0.0,
    T7 = 1.5,
    Ks2 = 0.1875,
    Ks3 = 1.0,
    T8 = 0.5,
    T9 = 0.1,
    Ks1 = 2.0,
    T1 = 0.59451,
    T2 = 0.0447,
    T3 = 0.59451,
    T4 = 0.0447,
    T10 = 1.0,
    T11 = 1.0,
    Vs1_lim = (-0.00055, 0.00035),
    Vs2_lim = (0.895, 0.915),
    Vst_lim = (-0.1, 0.1),
    T12 = 1.0,
    T13 = 1.0,
    PSS_Hysteresis_param = (0.885, 0.895),
    Xcomp = 1.0,
    Tcomp = 1.0,
)

@testset "Test 54 PSS2C ResidualModel" begin
    path = joinpath(pwd(), "test-psse-pss2c")
    !isdir(path) && mkdir(path)
    try
        # Define system
        sys, _ = load_case(raw_file, dyr_file)

        for l in get_components(PSY.StandardLoad, sys)
            transform_load_to_constant_impedance(l)
        end

        # Get gen at bus 1
        g = get_gen_by_number(sys, 1)

        # Initially the dynamic injector is a GENCLS.
        # So it needs to be removed and replaced.

        # Get the initial dynamic injector for the gen
        # at bus 1
        dynamic_injector = get_dynamic_injector(g)

        # Remove the initial dynamic injector
        remove_component!(sys, dynamic_injector)

        # Define the new dynamic injector
        dyn_gen = DynamicGenerator(;
            name = get_name(g),
            synchronous_machine_dynamics = genrou_machine(),
            shaft = single_mass_shaft(),
            excitation_system_dynamics = sexs_avr(),
            turbine_governor_dynamics = fixed_torque(),
            frequency_ref = 60.0, #Hz
            power_system_stabilizer_dynamics = pss2c_pss(),
        )

        # Attach the new dynamic injector to the gen
        # at bus 1
        add_component!(sys, dyn_gen, g)

        # Define Perturbation
        perturbation = ControlReferenceChange(1.0, dyn_gen, :V_ref, 1.04691)

        # Define Simulation Problem
        sim = Simulation(
            ResidualModel,
            sys, #system
            path,
            (0.0, 20.0), #time span
            perturbation, #Type of Fault
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in test54_x0_init
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end

        @test diff_val[1] < 1e-3

        # Obtain small signal results for initial conditions
        small_sig = small_signal_analysis(sim)
        # @test is_stable(small_sig)

        # In this test several blocks are bypassed resulting in problems for
        # the small signal stability analysis at initial conditions.

        # Solve problem
        @test execute!(
            sim,
            IDA();
            abstol = 1e-8,
            reltol = 1e-8,
            dtmax = 0.005,
            saveat = 0.005,
        ) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)

        # Obtain PSSE results
        M = get_csv_data(csv_file)
        t_psse = round.(M[:, 1], digits = 3)
        Pe_psse = M[:, 2]
        v1_psse = M[:, 3]
        omega_psse = M[:, 4]

        # Obtain results. The solution has more times, where the output switch turned.
        name = "generator-1-1"
        _, Pe_psid = get_activepower_series(results, name; dt = t_psse)
        _, v1_psid = get_voltage_magnitude_series(results, 1; dt = t_psse)
        _, omega_psid = get_state_series(results, (name, :ω); dt = t_psse)

        # Test Transient Simulation Results
        @test t_psse ⊆ get_solution(results).t
        @test LinearAlgebra.norm(Pe_psid - Pe_psse, Inf) <= 5e-3
        @test LinearAlgebra.norm(v1_psid - v1_psse, Inf) <= 2e-3
        @test LinearAlgebra.norm(omega_psid - omega_psse, Inf) <= 1e-4

    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

switch_sexs() = PSY.SEXS(; Ta_Tb = 0.4, Tb = 5.0, K = 20.0, Te = 0.1, V_lim = (-5.0, 5.0))

# Means over each step of `edges` of the signal that the exciter `switch_sexs` receives, from the
# integral of the equation of its lead-lag block, and of the series of the stabilizer. The rate
# of a solution is not exact in a solver step where the stabilizer reaches a limit.
function mean_signals(sim, edges)
    name, results, points = "generator-102-1", read_results(sim), 200
    times = vec([
        t + step(edges) * (k - 0.5) / points for k in 1:points, t in edges[1:(end - 1)]
    ])
    means(y) = vec(sum(reshape(y, points, :); dims = 1)) / points
    V_ref = PSID.get_V_ref(PSID.get_dynamic_wrapper(sim.inputs, name))
    _, V = get_voltage_magnitude_series(results, 102; dt = times)
    _, Vr = get_state_series(results, (name, :Vr); dt = times)
    _, Vr_edges = get_state_series(results, (name, :Vr); dt = collect(edges))
    _, saved = get_pss_output_series(results, name; dt = times)
    received = (5.0 * diff(Vr_edges) / step(edges) + means(Vr)) / 0.6 .- (V_ref .- means(V))
    return received, means(saved)
end

_on_periods(is_on) = [
    (k, something(findnext(!, is_on, k), length(is_on) + 1) - 1) for
    k in eachindex(is_on) if is_on[k] && (k == 1 || !is_on[k - 1])
]

# The reference of the switch is its rule, applied to the power of the results: on from PSSON,
# off from PSSOFF. The output of the stabilizer comes from the equation of the exciter SEXS.
@testset "The output switch of PSS2C, $name" for (name, limits, crosses, has_fault) in (
    ("the power stays below PSSON", (0.6, 0.945), false, false),
    ("the power crosses the limits", (0.72, 0.85), true, false),
    ("a fault takes the power over the limits", (0.2, 0.3), true, true),
)
    fields = []
    for (model, solver, tol) in (
        (ResidualModel, IDA(), 1e-9),
        (MassMatrixModel, Rodas5P(), 1e-4),
        (MassMatrixModel, Rodas5P(), 1e-9),
    )
        avr = switch_sexs()
        pss = PSS2C(;
            DUAL_INPUT_PSS...,
            PSS2B_DATA...,
            PSS2C_DATA...,
            Ks1 = 20.0,
            PSS_Hysteresis_param = limits,
        )
        sys = build_controls_case(; pss = pss, avr = avr, tg = tg_none())
        name = "generator-102-1"
        unit = get_component(DynamicGenerator, sys, name)
        event = if has_fault
            BusFault(0.5, 0.6, 102; r = 1e-3)
        else
            ControlReferenceChange(0.5, unit, :P_ref, 0.75)
        end
        sim = Simulation(model, sys, mktempdir(), (0.0, 4.0), event)
        @test execute!(sim, solver; abstol = tol, reltol = tol) == PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        edges = 0.0:0.005:4.0
        times = collect(edges[1:(end - 1)] .+ step(edges) / 2)
        _, power = get_activepower_series(results, name; dt = times)
        push!(fields, last(get_state_series(results, (name, :Vf); dt = times)))
        tol < 1e-6 || continue

        is_on = fill(power[1] >= limits[2], length(times))
        for k in 2:length(times)
            is_on[k] = power[k] >= limits[2] || (is_on[k - 1] && power[k] > limits[1])
        end
        turns = findall(!iszero, diff(is_on))
        @test crosses ? length(turns) >= 2 : isempty(turns)
        output, saved = mean_signals(sim, edges)
        far = [all(k -> abs(k - j) > 2, turns) for j in eachindex(times)]
        @test maximum(abs, output[far .& .!is_on]) < 1e-4
        @test maximum(abs, (saved - output)[far]) < 1e-4
        # Before the event the unit is at rest, with an output of zero.
        @test all(
            >(1e-2),
            [maximum(abs, output[a:b]) for (a, b) in _on_periods(is_on) if times[b] > 0.6],
        )
    end
    @test maximum(abs, fields[1] - fields[3]) < 1e-4
    @test maximum(abs, fields[2] - fields[3]) < 2e-2
end

# At rest the power is between the limits, so the start needs the side of the first run.
@testset "A second run starts with the first side of the switch of a PSS2C, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    pss = PSS2C(;
        DUAL_INPUT_PSS...,
        PSS2B_DATA...,
        PSS2C_DATA...,
        Ks1 = 20.0,
        PSS_Hysteresis_param = (0.3, 0.6),
    )
    sys = build_controls_case(; pss = pss, avr = switch_sexs(), tg = tg_none())
    unit = get_component(DynamicGenerator, sys, "generator-102-1")
    event = ControlReferenceChange(0.05, unit, :P_ref, 0.75)
    build(; kwargs...) = Simulation!(model, sys, mktempdir(), (0.0, 1.0), event; kwargs...)
    x0 = build().x0_init
    for options in ((;), (; initialize_simulation = false, initial_conditions = x0))
        PSY.set_hysteresis_binary_logic!(pss, 0)
        sim = build(; options...)
        ends = map(1:2) do _
            @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
                  PSID.SIMULATION_FINALIZED
            @test PSY.get_hysteresis_binary_logic(pss) == 1
            return get_final_operating_point(sim)
        end
        @test ends[1] ≈ ends[2] atol = 1e-8
    end
end

# The simulation has its own copy of the system, so the action reads the switch through this one
const ORDER_SIM = Ref{Any}()
const ORDER = Any[]
function record_order(t)
    # The build calls the action of a state event to check it.
    isassigned(ORDER_SIM) || return
    wrapper = PSID.get_dynamic_wrapper(ORDER_SIM[].inputs, "generator-102-1")
    pss = PSY.get_power_system_stabilizer_dynamics(wrapper)
    push!(ORDER, (t, PSY.get_hysteresis_binary_logic(pss)))
    return
end

@testset "The switch of a PSS2C and a state event at one time, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    name = "generator-102-1"
    pss = PSS2C(;
        DUAL_INPUT_PSS...,
        PSS2B_DATA...,
        PSS2C_DATA...,
        PSS_Hysteresis_param = (0.3, 0.4),
    )
    sys = build_controls_case(; pss = pss, avr = avr_type1())
    unit = get_component(DynamicGenerator, sys, name)
    function change_reference(t)
        record_order(t)
        return ControlReferenceChange(t, unit, :P_ref, 0.45)
    end
    events = [
        StateEvent(ControlOutput(name, :P), change_reference; below = 0.3),
        # The power falls from 0.5 to about 0.1 in the fault.
        BusFault(0.5, 0.6, 102; r = 1e-3),
    ]
    sim = Simulation(model, sys, mktempdir(), (0.0, 0.7), events)
    ORDER_SIM[] = sim
    empty!(ORDER)
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    @test ORDER == [(0.5, 0)]
    @test [(t, typeof(pert)) for (t, pert) in sim.event_queue.made] == [
        (0.5, BusFault),
        (0.5, ControlReferenceChange),
        (0.6, BusFault),
    ]
    # The run has one point before the changes and one after them.
    @test count(==(0.5), get_solution(read_results(sim)).t) == 2
end

@testset "The output series of a stabilizer is the signal that the exciter receives, $name" for (
    name,
    pss,
) in (
    ("STAB1", pss_stab1()),
    ("IEEEST, speed", pss_input(; input_code = 1)),
    ("IEEEST, torque minus P_ref", pss_input(; input_code = 4, A1 = 0.05, A3 = 0.05)),
    ("PSS2A", PSS2A(; DUAL_INPUT_PSS..., Ks1 = 20.0)),
    ("PSS2B", PSS2B(; DUAL_INPUT_PSS..., PSS2B_DATA..., Ks1 = 20.0)),
    ("PSS2C", PSS2C(; DUAL_INPUT_PSS..., PSS2B_DATA..., PSS2C_DATA..., Ks1 = 20.0)),
)
    sys = build_controls_case(; pss = pss, avr = switch_sexs(), tg = tg_type1())
    unit = get_component(DynamicGenerator, sys, "generator-102-1")
    events =
        [ControlReferenceChange(0.5, unit, :P_ref, 0.75), GeneratorTrip(1.5, unit)]
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 2.0), events)
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED
    received, V_pss = mean_signals(sim, 0.0:0.005:1.49)
    @test maximum(abs, V_pss) > 1e-4
    @test maximum(abs, V_pss - received) < 1e-2 * maximum(abs, V_pss)
    ts, V_pss = get_pss_output_series(read_results(sim), "generator-102-1")
    @test length(ts) == length(V_pss)
    @test all(iszero, V_pss[ts .> 1.5])
end

# With the limits (0.3, 0.7) the output is off at a power of 0.2, and on at 0.8. A run that starts
# at 0.4 starts with the output on, and it is off after a time at 0.2. With the limits (0.5, 0.7)
# it is off at both powers.
@testset "An analysis uses the output switch of PSS2C at its operating point, $P0" for (
    P0,
    P_refs,
) in (
    (0.2, [0.8]),
    (0.4, [0.2, 0.4]),
)
    name = "generator-102-1"
    function build(limits, P_refs = Float64[])
        pss = PSS2C(;
            DUAL_INPUT_PSS...,
            PSS2B_DATA...,
            PSS2C_DATA...,
            Ks1 = 20.0,
            PSS_Hysteresis_param = limits,
        )
        sys = build_controls_case(; pss = pss, avr = switch_sexs(), tg = tg_none())
        unit = get_component(DynamicGenerator, sys, name)
        generator = get_component(ThermalStandard, sys, name)
        PSY.set_active_power_setpoint!(generator, P0 * u"CU")
        events = PSID.Perturbation[
            ControlReferenceChange(10.0 * k - 9.0, unit, :P_ref, P_ref) for
            (k, P_ref) in enumerate(P_refs)
        ]
        return Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 20.0), events)
    end
    analyses = (
        (sim; kwargs...) -> get_eigenvalues(small_signal_analysis(sim; kwargs...)),
        (sim; kwargs...) ->
            linearize(
                sim;
                inputs = [ControlInput(name, :V_ref)],
                outputs = [ControlOutput(name, :ω)],
                kwargs...,
            ).A,
    )
    is_on(sim) = PSID._is_output_on(
        PSY.get_power_system_stabilizer_dynamics(
            PSID.get_dynamic_wrapper(sim.inputs, name),
        ),
    )
    sim = build((0.3, 0.7), P_refs)
    expected = [analysis(sim) for analysis in analyses]
    is_off = build((0.5, 0.7))
    @test !is_on(is_off)
    expected_off = [analysis(is_off) for analysis in analyses]
    starts_on = P0 > 0.3
    @test is_on(sim) == starts_on
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    @test is_on(sim) != starts_on
    # The components of this simulation have the last state of the switch, and it starts with
    # this state if the power is between the limits. Its output is off in both cases.
    from_start = Simulation(
        MassMatrixModel,
        PSID.get_system(sim),
        mktempdir(),
        (0.0, 1.0);
        initialize_simulation = false,
        initial_conditions = copy(sim.x0_init),
    )
    given = (; operating_point = copy(sim.x0_init))
    cases = if last(P_refs) == P0
        # The start has the first state of the switch, and given states between the limits have
        # the last one.
        [(sim, (;), expected), (sim, given, expected_off), (from_start, (;), expected_off)]
    else
        # With another reference, the start is not an equilibrium.
        @test_throws "not an equilibrium" last(analyses)(sim; given...)
        @test first(analyses)(sim; given...) ≈ first(expected) rtol = 1e-8
        [(from_start, (;), expected_off)]
    end
    for (simulation, options, values) in cases, (analysis, value) in zip(analyses, values)
        state = is_on(simulation)
        @test analysis(simulation; options...) ≈ value rtol = 1e-8
        @test is_on(simulation) == state
    end
    @test !isapprox(first(expected), first(expected_off); rtol = 1e-2) == starts_on
    @test execute!(from_start, Rodas5P()) == PSID.SIMULATION_FINALIZED
    @test !is_on(from_start)
end

@testset "A block that turns without end stops the run with an error" begin
    pss = PSS2C(; DUAL_INPUT_PSS..., PSS2B_DATA..., PSS2C_DATA...)
    sim = input_simulation(build_controls_case(; pss))
    block = only(PSID._get_switched_blocks(sim.inputs))
    n = PSID.MAX_TURNS_PER_SECOND
    check(step) = PSID._check_turns([(k * step, (true,)) for k in 0:n], n * step, block...)
    @test_throws "generator-102-1: its PSS2C changed its equations more than $n times" check(
        5e-5,
    )
    @test isnothing(check(1e-3))
end

@testset "The switches of all the machines are in one callback" begin
    sys = build_system(PSIDSystems, "psid_11bus_andes")
    units =
        collect(get_components(x -> !isnothing(get_dynamic_injector(x)), Generator, sys))
    for unit in units
        old = get_dynamic_injector(unit)
        remove_component!(sys, old)
        new = DynamicGenerator(;
            name = get_name(old),
            frequency_ref = PSY.get_frequency_ref(old),
            synchronous_machine_dynamics = PSY.get_synchronous_machine_dynamics(old),
            shaft = PSY.get_shaft(old),
            excitation_system_dynamics = switch_sexs(),
            turbine_governor_dynamics = PSY.get_turbine_governor_dynamics(old),
            power_system_stabilizer_dynamics = PSS2C(;
                DUAL_INPUT_PSS...,
                PSS2B_DATA...,
                PSS2C_DATA...,
                PSS_Hysteresis_param = (0.3, 0.5),
            ),
        )
        add_component!(sys, new, unit)
    end
    bus = first(sort!([get_number(PSY.get_bus(unit)) for unit in units]))
    ends = map(((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))) do (model, solver)
        sim = Simulation(
            model,
            sys,
            mktempdir(),
            (0.0, 2.0),
            BusFault(0.5, 0.6, bus; r = 1e-3),
        )
        blocks = PSID._get_switched_blocks(sim.inputs)
        @test length(blocks) == length(units) > 1
        side_callback = last(sim.callbacks)
        @test length(sim.callbacks) == 2 && side_callback.len == length(blocks)
        # Each block has its own margin, which is that of a callback with only this block
        margins = zeros(length(blocks))
        integrator = (; p = sim.inputs)
        side_callback.condition(margins, sim.x0_init, 0.0, integrator)
        for (margin, block) in zip(margins, blocks)
            single = zeros(1)
            PSID._write_margins!(single, block..., sim.inputs, sim.x0_init)
            @test only(single) == margin != 0
        end
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        last(read_results(sim).solution.u)
    end
    @test ends[1] ≈ ends[2] atol = 1e-4
end
