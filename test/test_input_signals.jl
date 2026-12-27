"""
Test the control inputs that InputSignal changes during a simulation: the value that each block
of a device receives, the errors, and the solution of the DAE and mass matrix solvers.
"""

using OrdinaryDiffEqRosenbrock: Rodas4, Rodas5P

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))

const INPUT_TOLERANCES = (abstol = 1e-9, reltol = 1e-9, saveat = 0.01)

function all_states(sim)
    results = read_results(sim)
    names = [
        (get_name(d), s) for d in PSID.get_dynamic_injectors(sim.inputs) for
        s in PSY.get_states(d)
    ]
    return reduce(hcat, [last(get_state_series(results, name)) for name in names])
end

function run_input_case(sys, perturbations; solver = IDA(), solver_options = (;), kwargs...)
    sim = input_simulation(sys, perturbations; kwargs...)
    @test sim.status == PSID.BUILT
    @test execute!(sim, solver; INPUT_TOLERANCES..., solver_options...) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

get_test_device(sim) = PSID.get_dynamic_wrapper(sim.inputs, "generator-102-1")

@testset "Test that a zero InputSignal does not change the solution" begin
    for name in keys(INPUT_CASES)
        sys = build_input_case(name)
        device = get_component(DynamicInjection, sys, "generator-102-1")
        step = ControlReferenceChange(0.5, device, :P_ref, PSY.get_P_ref(device) + 0.05)
        zero_signal = InputSignal(ControlInput("generator-102-1", :P_ref), t -> 0.0)
        @test all_states(run_input_case(sys, [step])) ==
              all_states(run_input_case(sys, [step, zero_signal]))
    end
end

@testset "Test that a constant InputSignal equals a ControlReferenceChange" begin
    sys = build_input_case("psid_test_threebus_marconato")
    name = "generator-102-1"
    device = get_component(DynamicInjection, sys, name)
    ΔV = 0.01

    # The same residual at a point that is not the equilibrium
    residuals = map((:reference, :offset)) do kind
        sim = input_simulation(sys)
        wrapper = get_test_device(sim)
        if kind == :reference
            PSID.set_V_ref(wrapper, PSID.get_V_ref(wrapper) + ΔV)
        else
            push!(
                sim.inputs.input_signals,
                PSID.ActiveSignal(
                    PSID.get_input_offsets(wrapper),
                    :V_ref,
                    t -> ΔV,
                    Float64[],
                    0,
                ),
            )
        end
        x = sim.x0_init .+ 0.01
        residual = similar(x)
        ResidualModel(sim.inputs, x, PSID.SimCache)(residual, zero(x), x, nothing, 0.0)
        residual
    end
    @test residuals[1] == residuals[2]

    V_ref = PSID.get_V_ref(get_test_device(input_simulation(sys)))
    change = ControlReferenceChange(0.5, device, :V_ref, V_ref + ΔV)
    signal = InputSignal(ControlInput(name, :V_ref), t -> t >= 0.5 ? ΔV : 0.0, [0.5])
    expected = all_states(run_input_case(sys, [change]))
    @test maximum(abs, expected[end, :] .- expected[1, :]) > 1e-3
    @test all_states(run_input_case(sys, [signal])) ≈ expected atol = 1e-6
end

@testset "Test an InputSignal on top of a ControlReferenceChange" begin
    sys = build_input_case("psid_test_threebus_marconato")
    device = get_component(DynamicInjection, sys, "generator-102-1")
    change = ControlReferenceChange(0.5, device, :P_ref, 0.9)
    signal = InputSignal(ControlInput(get_name(device), :P_ref), t -> 0.01 * t)
    sim = run_input_case(sys, [change, signal])
    @test PSID.get_P_ref(get_test_device(sim)) ≈ 0.9 + 0.01 * 2.0
end

@testset "Test that the blocks after an input receive it once" begin
    sim = input_simulation(build_input_case("psid_test_threebus_machine_vsm"))
    inputs, x0 = sim.inputs, sim.x0_init
    wrapper = get_test_device(sim)
    device = PSID.get_device(wrapper)
    machine = PSY.get_synchronous_machine_dynamics(device)
    avr = PSY.get_excitation_system_dynamics(device)
    states = PSY.get_states(device)
    step = 1e-3
    function change(signal)
        base = PSID._evaluate_device(wrapper, inputs, x0)
        moved = PSID._with_input_offset(wrapper, signal, step) do
            PSID._evaluate_device(wrapper, inputs, x0)
        end
        return Dict(states .=> (moved.ode .- base.ode) ./ step)
    end
    expected = Dict(
        :τm => (:ω, 1 / (2 * PSY.get_H(PSY.get_shaft(device)))),
        :Vf => (:eq_p, 1 / PSY.get_Td0_p(machine)),
        :V_pss => (:Vr1, PSY.get_Ka(avr) / PSY.get_Ta(avr)),
        :V_ref => (:Vr1, PSY.get_Ka(avr) / PSY.get_Ta(avr)),
    )
    for (signal, (state, value)) in expected
        rates = change(signal)
        @test rates[state] ≈ value rtol = 1e-6
        @test all(iszero(rates[s]) for s in states if s != state)
    end
    @test all(iszero, values(change(:Q_ref)))

    # The stabilizer with input code 4 reads the mechanical torque
    sim = input_simulation(
        build_controls_case(; pss = pss_input(; input_code = 4, A1 = 0.05, A3 = 0.05)),
    )
    @test sim.status == PSID.BUILT
    wrapper = get_test_device(sim)
    moved = PSID._with_input_offset(wrapper, :τm, step) do
        PSID._evaluate_device(wrapper, sim.inputs, sim.x0_init)
    end
    x_p1 = findfirst(==(:x_p1), PSY.get_states(wrapper))
    @test moved.ode[x_p1] ≈ step atol = 1e-8
end

@testset "Test the errors of the control inputs" begin
    sys = build_input_case("psid_test_threebus_machine_vsm")
    sim = input_simulation(sys)
    add(name, signal) = PSID._add_input_signal!(
        sim.inputs,
        sim.x0_init,
        InputSignal(ControlInput(name, signal), t -> 0.0),
        0.0,
    )
    machine_inputs = "Its valid inputs are: :V_ref, :P_ref, :τm, :V_pss, :Vf\""
    inverter_inputs = "Its valid inputs are: :V_ref, :ω_ref, :P_ref, :Q_ref\""
    @test_throws machine_inputs add("generator-102-1", :unknown)
    @test_throws machine_inputs add("generator-102-1", :Q_ref)
    @test_throws inverter_inputs add("generator-103-1", :Vf)
    @test_throws "generator-103-1" add("generator-105-1", :V_ref)
    add("generator-102-1", :V_ref)
    @test_throws "Two InputSignal" add("generator-102-1", :V_ref)

    # The classic machine has a constant internal voltage
    sim = input_simulation(build_input_case("psid_test_omib"))
    @test_throws "Its valid inputs are: :P_ref, :τm\"" add("generator-102-1", :Vf)
end

@testset "Test an InputSignal that moves all the time in both models" begin
    sys = build_input_case("psid_test_threebus_marconato")
    signal = InputSignal(ControlInput("generator-102-1", :Vf), t -> 0.1 * sin(2π * t))
    dae = all_states(run_input_case(sys, [signal]))
    ode = run_input_case(sys, [signal]; model = MassMatrixModel, solver = Rodas5P())
    @test all_states(ode) ≈ dae atol = 1e-6
    # A Rosenbrock method without the time derivative of the signal needs many more steps
    @test read_results(ode).solution.stats.naccept < 400
end

# Value that the model gives to an output at each time, from the states of the solution
function model_series(sim, name, output, times)
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, name)
    return map(times) do t
        PSID.update_input_signals!(sim.inputs, t)
        output(
            PSID._evaluate_device(wrapper, sim.inputs, read_results(sim).solution(t)),
        )
    end
end

unit_step(input, value, time) = InputSignal(input, t -> t >= time ? value : 0.0, [time])

# The droop case with a virtual oscillator
function oscillator()
    sys = build_input_case("psid_test_droop_inverter", STABLE_DROOP)
    device = only(get_components(DynamicInverter, sys))
    generator = get_component(StaticInjection, sys, get_name(device))
    remove_component!(sys, device)
    inverter = PSY.DynamicInverter(
        get_name(generator),
        60.0,
        converter_low_power(),
        outer_voc()...,
        inner_control(),
        dc_source_lv(),
        no_pll(),
        filt_voc(),
    )
    add_component!(sys, inverter, generator)
    return sys
end

@testset "Test that the saved series include the input signals" begin
    name = "generator-102-1"
    unit_output(ix) = device -> device.inner_vars[ix]
    marconato() = build_input_case("psid_test_threebus_marconato")
    vsm() = build_input_case("psid_test_threebus_machine_vsm")
    tgov1() = build_controls_case(; tg = psse_controls("TGOV1/ThreeBus_TGOV1.dyr").tg)
    function st6b()
        avr = psse_controls("ST6B/ThreeBus_ST6B.dyr").avr
        return build_controls_case(; machine = machine_genrou(), avr = avr)
    end
    droop() = build_input_case("psid_test_droop_inverter", STABLE_DROOP)
    # The damping shows the step in the torque at once
    function hydro(dyr, set_damping!)
        tg = psse_controls(dyr).tg
        set_damping!(tg, 0.5)
        return build_controls_case(; tg = tg)
    end
    hygov() = hydro("HYGOV/ThreeBus_HYGOV.dyr", PSY.set_D_T!)
    pidgov() = hydro("PIDGOV/ThreeBus_PIDGOV_PowerFlag.dyr", PSY.set_D_turb!)
    wpidhy() = hydro("WPIDHY/ThreeBus_WPIDHY.dyr", PSY.set_D!)
    voltage, torque = get_field_voltage_series, get_mechanical_torque_series
    Vf, τm = unit_output(PSID.Vf_var), unit_output(PSID.τm_var)
    ω_oc = unit_output(PSID.ω_oc_var)
    cases = [
        (:Vf, voltage, Vf, marconato),
        (:τm, torque, τm, marconato),
        (:V_pss, get_pss_output_series, unit_output(PSID.V_pss_var), marconato),
        (:V_ref, voltage, Vf, () -> build_controls_case(; avr = avr_fixed())),
        (:V_ref, voltage, Vf, st6b),
        (:P_ref, torque, τm, build_controls_case),
        (:P_ref, torque, τm, () -> build_controls_case(; tg = tg_type2())),
        (:ω_ref, torque, τm, () -> build_controls_case(; tg = tg_type2())),
        (:P_ref, torque, τm, tgov1),
        (:ω_ref, torque, τm, hygov),
        (:ω_ref, torque, τm, pidgov),
        (:ω_ref, torque, τm, wpidhy),
        (:P_ref, get_frequency_series, ω_oc, droop),
        (:ω_ref, get_frequency_series, ω_oc, droop),
        (:P_ref, get_real_current_series, d -> d.current[1], () -> build_dera_case(0)),
    ]
    times = [0.25, 0.5, 0.51, 1.5]
    @testset "$signal in $(nameof(series))" for (signal, series, output, build) in cases
        input = ControlInput(name, signal)
        sim = input_simulation(
            build(),
            [unit_step(input, 1e-3, 0.5)];
            model = MassMatrixModel,
        )
        @test sim.status == PSID.BUILT
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        saved = last(series(results, name; dt = times))
        after = [1, 3, 4]
        @test saved[after] ≈ model_series(sim, name, output, times[after]) rtol = 1e-8
        # The same step with a change of the reference gives the same series
        start = get(get_setpoints(sim)[name], String(signal), nothing)
        if !isnothing(start)
            sys = build()
            unit = get_component(DynamicInjection, sys, name)
            change = ControlReferenceChange(0.5, unit, signal, start + 1e-3)
            other = input_simulation(sys, [change]; model = MassMatrixModel)
            @test execute!(other, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
                  PSID.SIMULATION_FINALIZED
            by_change = last(series(read_results(other), name; dt = times))
            @test by_change ≈ saved atol = 1e-6
        end
        # A time on the step gives the value before it
        @test saved[2] ≈ saved[1] rtol = 1e-6
        @test abs(saved[3] - saved[1]) > 1e-5

        # The setpoints do not include the signal
        reference = get(results.setpoints[name], String(signal), nothing)
        isnothing(reference) || @test reference ==
              getproperty(PSID.get_dynamic_wrapper(sim.inputs, name), signal)[]
    end
end

@testset "Test the saved frequency of a virtual oscillator" begin
    # The saved series uses the power at the bus, not at the capacitor of the filter
    sys = oscillator()
    name = get_name(only(get_components(DynamicInverter, sys)))
    k1, γ = 0.0033, pi / 4 - pi / 2
    cases = (
        (:P_ref, E -> k1 * cos(γ) / E^2),
        (:Q_ref, E -> k1 * sin(γ) / E^2),
        (:ω_ref, E -> 1.0),
    )
    for (signal, gain) in cases
        sim = run_input_case(
            sys,
            [unit_step(ControlInput(name, signal), 1e-3, 0.5)];
            model = MassMatrixModel,
            solver = Rodas5P(),
        )
        results, times = read_results(sim), [0.5, 0.5 + 1e-6]
        ω = last(get_frequency_series(results, name; dt = times))
        E = first(last(get_state_series(results, (name, :E_oc); dt = times)))
        @test ω[2] - ω[1] ≈ 1e-3 * gain(E) rtol = 0.02
    end
end

@testset "Test the warning about a reference that a machine does not use" begin
    sys = build_input_case("psid_test_threebus_marconato")
    device = get_component(DynamicInjection, sys, "generator-102-1")
    change = ControlReferenceChange(0.5, device, :Q_ref, 0.1)
    sim = input_simulation(sys, [change])
    @test sim.status == PSID.BUILT
    check(warned = Set{String}()) = PSID._check_reference_change(
        change,
        sim.inputs,
        PSID.get_initial_conditions(sim),
        warned,
    )
    warned = Set{String}()
    text =
        r"Device generator-102-1: the ControlReferenceChange at 0.5 s sets :Q_ref, which has no effect at the start of the simulation"
    @test_logs (:warn, text) check(warned)
    # One warning for each reference
    @test_logs check(warned)
    # A unit after its trip uses no reference.
    PSID.set_connection_status(get_test_device(sim), 0)
    @test_logs check()
end

@testset "Test the stops of the user with those of the perturbations" begin
    sys = build_input_case("psid_test_threebus_marconato")
    device = get_component(DynamicInjection, sys, "generator-102-1")
    change = ControlReferenceChange(0.5, device, :P_ref, 0.9)
    calls = Ref(0)
    counter = DiscreteCallback((u, t, integrator) -> t == 1.0, _ -> calls[] += 1)
    for options in (
        (tstops = [1.0],),
        (tstops = [1.0], callback = counter),
        (tstops = [0.25, 0.5, 1.0],),
    )
        sim = run_input_case(sys, [change]; solver_options = options)
        @test PSID.get_P_ref(get_test_device(sim)) == 0.9
    end
    @test calls[] == 1

    # A step after another perturbation needs no stop from the user
    step = unit_step(ControlInput("generator-102-1", :V_ref), 1e-3, 1.0)
    states = all_states(run_input_case(sys, [change, step]))
    @test states ≈ all_states(
        run_input_case(sys, [change, step]; model = MassMatrixModel, solver = Rodas5P()),
    ) atol = 1e-6

    # The solver never stops at its start, so this change is an error
    late = ControlReferenceChange(0.0, device, :P_ref, 0.9)
    sim = input_simulation(sys, [late])
    @test execute!(sim, IDA()) == PSID.SIMULATION_FAILED
end

@testset "Test that IDA passes a small voltage step at a low tolerance" begin
    sys = build_input_case("psid_test_threebus_marconato")
    device = get_component(DynamicInjection, sys, "generator-102-1")
    V_ref = PSID.get_V_ref(get_test_device(input_simulation(sys)))
    change = ControlReferenceChange(1.0, device, :V_ref, V_ref + 1e-3)
    step = unit_step(ControlInput("generator-102-1", :V_ref), 1e-3, 1.0)
    expected = all_states(
        run_input_case(sys, [change]; model = MassMatrixModel, solver = Rodas5P()),
    )
    @test maximum(abs, expected[end, :] .- expected[1, :]) > 1e-4
    for perturbation in (change, step)
        @test all_states(run_input_case(sys, [perturbation])) ≈ expected atol = 1e-6
    end
end

@testset "Test the jumps of an InputSignal" begin
    sys = build_input_case("psid_test_threebus_marconato")
    input = ControlInput("generator-102-1", :Vf)
    # A pulse, with its times out of order
    pulse = InputSignal(input, t -> 0.5 <= t < 1.0 ? 0.1 : 0.0, [1.0, 0.5])
    dae = run_input_case(sys, [pulse])
    ode = run_input_case(sys, [pulse]; model = MassMatrixModel, solver = Rodas5P())
    @test all_states(dae) ≈ all_states(ode) atol = 1e-6
    @test only(dae.inputs.input_signals).n_jumps == 2
    # A second run starts again without the jumps
    states = all_states(dae)
    @test execute!(dae, IDA(); INPUT_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    @test all_states(dae) == states
    # A jump that differs from the time of another event by rounding happens with it
    device = get_component(DynamicInjection, sys, "generator-102-1")
    change = ControlReferenceChange(0.5, device, :P_ref, 0.9)
    pair = map((0.5, nextfloat(0.5))) do time
        sim = run_input_case(sys, [change, unit_step(input, 0.01, time)])
        @test sim.tstops == [0.5]
        return all_states(sim)
    end
    @test pair[1] ≈ pair[2] atol = 1e-9
    # A jump at the start already happened
    start = InputSignal(input, t -> 0.1, [0.0])
    sim = run_input_case(sys, [start]; model = MassMatrixModel, solver = Rodas5P())
    @test last(get_field_voltage_series(read_results(sim), input.device; dt = [0.01]))[1] ≈
          0.1 + last(
        get_state_series(read_results(sim), (input.device, :Vf); dt = [0.01]),
    )[1]
end

@testset "Test an InputSignal in a model with delays" begin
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
    sys = build_controls_case(; tg = governor)
    name = "generator-102-1"
    device = get_component(DynamicInjection, sys, name)
    # The delay solver fails at a tolerance of 1e-9, also without a signal
    run(pert, solver) = all_states(
        run_input_case(
            sys,
            [pert];
            model = MassMatrixModel,
            solver = MethodOfSteps(solver),
            solver_options = (abstol = 1e-8, reltol = 1e-8),
        ),
    )
    V_ref = PSID.get_V_ref(
        get_test_device(input_simulation(sys; model = MassMatrixModel)),
    )
    input = ControlInput(name, :V_ref)
    change = ControlReferenceChange(0.5, device, :V_ref, V_ref + 0.01)
    @test run(unit_step(input, 0.01, 0.5), Rodas5P()) ≈ run(change, Rodas5P()) atol = 1e-6

    wave = InputSignal(ControlInput(name, :τm), t -> 0.01 * sin(2π * t))
    states = run(wave, Rodas5P(; autodiff = AutoFiniteDiff()))
    @test maximum(abs, states .- states[1:1, :]) > 1e-3
    expected = run(wave, Rodas4(; autodiff = AutoFiniteDiff()))
    @test maximum(abs, states .- expected) < 1e-6
    # The default solver takes the time derivative with dual numbers.
    @test maximum(abs, run(wave, Rodas5P()) .- expected) < 1e-6

    # Its time derivative has the slope of the signal, as a finite difference has.
    sim = input_simulation(sys, [wave]; model = MassMatrixModel)
    x0, f = sim.x0_init, sim.problem.f
    h(p, t; idxs) = x0[idxs]
    slope(t) =
        PSID.ForwardDiff.derivative((dx, t) -> f(dx, x0, h, sim.inputs, t), similar(x0), t)
    function difference(t; dt = 1e-4)
        after, before = similar(x0), similar(x0)
        f(after, x0, h, sim.inputs, t + dt)
        f(before, x0, h, sim.inputs, t - dt)
        return (after .- before) ./ 2dt
    end
    for t in (0.0, 0.13, 0.5)
        @test maximum(abs, difference(t)) > 1e-3
        @test slope(t) ≈ difference(t) rtol = 1e-4
    end
end
