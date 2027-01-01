"""
Test the linear model of the system: its eigenvalues, its outputs, its response against the
nonlinear simulation and against a transfer function written by hand, and its warnings.
"""

import ControlSystemsBase

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))

const UNIT = "generator-102-1"

# Response of the linear model to a step du in its only input, at multiples of dt
function linear_step(m::LinearModel, du::Float64, dt::Float64, n::Int)
    n_x = length(get_states(m))
    transition = exp([get_state_matrix(m) get_input_matrix(m); zeros(1, n_x + 1)] * dt)
    y = zeros(length(get_outputs(m)), n)
    z = [zeros(n_x); du]
    for k in 1:n
        y[:, k] = get_output_matrix(m) * z[1:n_x] + get_feedthrough_matrix(m)[:, 1] * du
        z = transition * z
    end
    return y
end

# Series of the nonlinear simulation for the outputs that the tests compare
function nonlinear_series(results, output::ControlOutput)
    output.signal == :τm &&
        return last(get_mechanical_torque_series(results, output.component))
    output.signal == :ω && return last(get_frequency_series(results, output.component))
    output.signal == :Vm && startswith(output.component, "BUS") &&
        return last(get_voltage_magnitude_series(results, 102))
    output.signal == :θ && return last(get_voltage_angle_series(results, 102))
    output.signal == :P && return last(get_activepower_series(results, output.component))
    output.signal == :Q && return last(get_reactivepower_series(results, output.component))
    return last(get_state_series(results, (output.component, output.signal)))
end

"""
Largest difference between the linear and the nonlinear response to a step, relative to the
largest change of each output.
"""
function step_errors(
    sys,
    signal;
    unit = UNIT,
    signals = (:P, :Q, :ω),
    du = 2.5e-4,
    t_step = 0.5,
    t_end = 10.5,
    kwargs...,
)
    bus = get_name(only(get_components(b -> get_number(b) == 102, ACBus, sys)))
    outputs = [
        ControlOutput(bus, :Vm),
        ControlOutput(bus, :θ),
        (ControlOutput(unit, s) for s in signals)...,
    ]
    input = ControlInput(unit, signal)
    m = linearize(input_simulation(sys; kwargs...); inputs = [input], outputs = outputs)
    sim = input_simulation(
        sys,
        [InputSignal(input, t -> t >= t_step ? du : 0.0, [t_step])];
        tspan = (0.0, t_end),
        kwargs...,
    )
    # The power moves by 1e-5, so the error of the solver must stay below 1e-7
    @test execute!(
        sim,
        IDA();
        abstol = 1e-9,
        reltol = 1e-9,
        dtmax = 1e-3,
        saveat = 0.01,
    ) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    times = first(get_voltage_magnitude_series(results, 102))
    # The output at the time of the step is still the one before it
    after = findall(>(t_step + 1e-6), times)
    expected = linear_step(m, du, 0.01, length(after) + 1)[:, 2:end]
    return map(enumerate(outputs)) do (k, output)
        change = nonlinear_series(results, output)[after] .- get_operating_point(m).y[k]
        maximum(abs, change .- expected[k, :]) / maximum(abs, change)
    end
end

function eigenvalue_error(m::LinearModel, sim; kwargs...)
    eigenvalues = get_eigenvalues(small_signal_analysis(sim; kwargs...))
    by_value(λ) = (round(real(λ); digits = 6), imag(λ))
    return maximum(
        abs,
        sort(ComplexF64.(LinearAlgebra.eigvals(get_state_matrix(m))); by = by_value) .-
        sort(eigenvalues; by = by_value),
    )
end

@testset "Test that the eigenvalues equal small_signal_analysis" begin
    for name in keys(INPUT_CASES), model in (ResidualModel, MassMatrixModel)
        sim = input_simulation(build_input_case(name); model = model)
        m = linearize(sim; inputs = ControlInput[], outputs = ControlOutput[])
        @test eigenvalue_error(m, sim) < 1e-9
        @test size(get_input_matrix(m)) == (length(get_states(m)), 0)
        @test size(get_output_matrix(m)) == (0, length(get_states(m)))
    end

    # A time constant of zero makes Vf algebraic
    exciter(Te) = PSY.SEXS(;
        Ta_Tb = 0.4,
        Tb = 5.0,
        K = 20.0,
        Te = Te,
        V_lim = (min = -50.0, max = 50.0),
    )
    models = map((0.1, 0.0)) do Te
        sim = input_simulation(build_controls_case(; avr = exciter(Te)))
        m = linearize(
            sim;
            inputs = [ControlInput(UNIT, :V_ref)],
            outputs = [ControlOutput(UNIT, :Vf)],
        )
        @test eigenvalue_error(m, sim) < 1e-9
        m
    end
    @test (UNIT, :Vf) in get_states(models[1])
    @test !((UNIT, :Vf) in get_states(models[2]))
    @test iszero(get_feedthrough_matrix(models[1]))
    # The reference passes the lead-lag block and acts on Te * dVf/dt
    @test get_input_matrix(models[1])[findfirst(==((UNIT, :Vf)), get_states(models[1]))] ≈
          20.0 * 0.4 / 0.1 rtol =
        1e-6
    # Without the lag, the lead-lag block passes the reference to the field voltage
    @test only(get_feedthrough_matrix(models[2])) ≈ 20.0 * 0.4 rtol = 1e-6
end

@testset "Test a system without an infinite source" begin
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        "psid_test_threebus_multimachine_dynlines";
        force_build = true,
    )
    sim = input_simulation(sys)
    m = linearize(
        sim;
        inputs = [ControlInput(UNIT, :P_ref)],
        outputs = [ControlOutput(UNIT, :ω)],
    )
    eigenvalues = LinearAlgebra.eigvals(get_state_matrix(m))
    @test count(λ -> abs(λ) < 1e-6, eigenvalues) == 1
    @test eigenvalue_error(m, sim) < 1e-9
    @test all(isfinite, frequency_response(m, [0.1, 1.0, 10.0]))
end

@testset "Test the step response against the nonlinear simulation" begin
    sys = build_input_case("psid_test_threebus_marconato")
    for signal in (:V_ref, :P_ref, :Vf, :V_pss, :τm)
        # The turbine of this unit gives a constant torque without these two signals
        signals = signal in (:P_ref, :τm) ? (:P, :Q, :ω, :τm) : (:P, :Q, :ω)
        @test all(<(0.01), step_errors(sys, signal; signals = signals))
    end
    # The filter of the inverter has mass matrix entries other than one
    sys = build_input_case("psid_test_threebus_machine_vsm")
    @test all(<(0.01), step_errors(sys, :V_ref))
    for signal in (:V_ref, :ω_ref, :P_ref, :Q_ref)
        @test all(<(0.01), step_errors(sys, signal; unit = "generator-103-1"))
    end
end

@testset "Test the bus voltages of dynamic branches as states" begin
    sys = build_input_case("psid_test_threebus_marconato")
    for line in get_components(Line, sys)
        PSY.set_b!(line, (from = 0.05 * u"SU", to = 0.05 * u"SU"))
    end
    for model in (ResidualModel, MassMatrixModel)
        sim = input_simulation(sys; model = model, all_lines_dynamic = true)
        m = linearize(sim; inputs = ControlInput[], outputs = ControlOutput[])
        @test count(state -> startswith(first(state), "V_"), get_states(m)) == 6
        @test eigenvalue_error(m, sim) < 1e-6
    end
    for signal in (:V_ref, :P_ref)
        @test all(<(0.01), step_errors(sys, signal; all_lines_dynamic = true))
    end

    # Without line charging, only current states meet at the bus of the inverter
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        "psid_test_vsm_inverter";
        force_build = true,
        frequency = 60.0,
    )
    foreach(bus -> PSY.set_voltage_setpoint!(bus, 1.0), get_components(ACBus, sys))
    sim = input_simulation(sys; all_lines_dynamic = true)
    m = linearize(sim; inputs = ControlInput[], outputs = ControlOutput[])
    @test eigenvalue_error(m, sim) < 1e-6
    # The derivative of the current balance adds these two.
    @test count(
        λ -> isapprox(λ, -2 * π * 60; rtol = 1e-6),
        LinearAlgebra.eigvals(get_state_matrix(m)),
    ) == 2
end

@testset "Test a governor that reads the electric torque" begin
    governor = psse_controls("DEGOV1/ThreeBus_DEGOV1_nodelay_flag1.dyr").tg
    sim = input_simulation(build_controls_case(; tg = governor))
    m = linearize(
        sim;
        inputs = [ControlInput(UNIT, :P_ref)],
        outputs = [ControlOutput(UNIT, :τm)],
    )
    @test eigenvalue_error(m, sim) < 1e-9

    # The same reduction with a Jacobian from evaluations that share nothing
    J = difference_jacobian(sim, sim.x0_init)
    mass = LinearAlgebra.diag(PSID.get_mass_matrix(sim.inputs))
    diff, alg = findall(!iszero, mass), findall(iszero, mass)
    A = (J[diff, diff] - J[diff, alg] * (J[alg, alg] \ J[alg, diff])) ./ mass[diff]
    slowest(A) = maximum(real, LinearAlgebra.eigvals(A))
    @test slowest(get_state_matrix(m)) ≈ slowest(A) atol = 1e-4
    @test slowest(get_state_matrix(m)) < 0
end

@testset "Test the field voltage against the transfer function of AVRTypeI" begin
    sys = build_input_case("psid_test_threebus_marconato")
    avr = PSY.get_excitation_system_dynamics(get_component(DynamicInjection, sys, UNIT))
    bus = get_name(only(get_components(b -> get_number(b) == 102, ACBus, sys)))
    m = linearize(
        input_simulation(sys);
        inputs = [ControlInput(UNIT, :V_ref), ControlInput(UNIT, :Vf)],
        outputs = [
            ControlOutput(UNIT, :Vf),
            ControlOutput(bus, :Vm),
            ControlOutput(UNIT, :Vr1),
        ],
    )
    Vf0 = get_operating_point(m).y[1]
    ω = exp10.(range(-2, 3; length = 40))
    H = frequency_response(m, ω)
    Ke =
        PSY.get_Ke(avr) +
        PSY.get_Ae(avr) * exp(PSY.get_Be(avr) * Vf0) * (1 + PSY.get_Be(avr) * Vf0)
    for (k, ω_k) in enumerate(ω)
        s = im * ω_k
        amplifier = PSY.get_Ka(avr) / (1 + s * PSY.get_Ta(avr))
        exciter = 1 / (Ke + s * PSY.get_Te(avr))
        feedback = s * PSY.get_Kf(avr) / (1 + s * PSY.get_Tf(avr))
        G = amplifier * exciter / (1 + amplifier * exciter * feedback)
        measurement = 1 / (1 + s * PSY.get_Tr(avr))
        # The network closes the loop through the terminal voltage
        @test H[1, 1, k] ≈ G * (1 - measurement * H[2, 1, k]) rtol = 1e-6
        # An offset after the AVR adds to its output
        @test H[1, 2, k] ≈ 1 - G * measurement * H[2, 2, k] rtol = 1e-6
    end
end

@testset "Test the control toolbox and the frequency response" begin
    sim = input_simulation(build_input_case("psid_test_droop_inverter", STABLE_DROOP))
    m = linearize(
        sim;
        inputs = [ControlInput(UNIT, :P_ref), ControlInput(UNIT, :Q_ref)],
        outputs = [
            ControlOutput(UNIT, :P),
            ControlOutput(UNIT, :Q),
            ControlOutput(UNIT, :ω),
        ],
    )
    ω = [0.1, 1.0, 50.0]
    H = frequency_response(m, ω)
    @test size(H) == (3, 2, 3)
    for (k, ω_k) in enumerate(ω)
        @test H[:, :, k] ≈
              get_output_matrix(m) *
              ((im * ω_k * LinearAlgebra.I - get_state_matrix(m)) \ get_input_matrix(m)) +
              get_feedthrough_matrix(m)
    end
    toolbox_model = ControlSystemsBase.ss(m)
    @test ControlSystemsBase.freqresp(toolbox_model, ω) ≈ H
    # The droop returns to the frequency of the source, so the power follows its reference
    @test all(<(0), real.(LinearAlgebra.eigvals(get_state_matrix(m))))
    device = PSID.get_dynamic_wrapper(sim.inputs, UNIT)
    @test ControlSystemsBase.dcgain(toolbox_model)[1, 1] ≈
          PSY.get_base_power(device) / PSID.get_system_base_power(device) rtol = 0.05
end

@testset "Test the warning of a unit at a limiter" begin
    function linearize_unit(avr)
        sim = input_simulation(build_controls_case(; avr = avr))
        return () -> linearize(
            sim;
            inputs = [ControlInput(UNIT, :V_ref)],
            outputs = [ControlOutput(UNIT, :Vf)],
        )
    end
    avr = avr_type2()
    run = linearize_unit(avr)
    m = @test_logs min_level = Logging.Warn run()
    # The regulator voltage equals the field voltage in this AVR without ceiling
    PSY.set_Va_lim!(avr, (min = -50.0, max = only(get_operating_point(m).y) + 1e-8))
    run = linearize_unit(avr)
    @test_logs (:warn, r"generator-102-1 is at a limiter") run()
end

@testset "Test the warning of an input without effect" begin
    build(; kwargs...) = input_simulation(build_dera_case(1; kwargs...))
    linearize_input(sim, signal) = linearize(
        sim;
        inputs = [ControlInput(UNIT, signal)],
        outputs = [ControlOutput(UNIT, :P)],
    )
    # A dead band of 99 per unit disables the voltage control, which is not a limiter
    sim = build()
    @test_logs min_level = Logging.Warn linearize_input(sim, :P_ref)
    m = @test_logs (
        :warn,
        r":ω_ref .* no effect .* inside its dead band \(-0.0006, 0.0006\)",
    ) min_level =
        Logging.Warn linearize_input(sim, :ω_ref)
    @test iszero(get_input_matrix(m)) && iszero(get_feedthrough_matrix(m))
    @test_logs (:warn, r":V_ref .* no effect .* dead band \(-99.0, 99.0\)") min_level =
        Logging.Warn linearize_input(sim, :V_ref)
    # The limiter does not hold a higher frequency, so only the dead band hides the input
    P_lim = (min = 0.0, max = 1.0)
    sim = build(; P_lim = P_lim)
    @test_logs (:warn, r"is at a limiter") (:warn, r":ω_ref .* inside its dead band") min_level =
        Logging.Warn linearize_input(sim, :ω_ref)
    # Without the dead band, the input acts
    sim = build(; P_lim = P_lim, fdbd_pnts = (0.0, 0.0))
    m = linearize_input(build(; fdbd_pnts = (0.0, 0.0)), :ω_ref)
    @test !iszero(get_input_matrix(m))
    # A power below its reference pushes the control into the limiter
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, UNIT)
    x = copy(sim.x0_init)
    x[PSID.get_global_index(wrapper)[:Pmeas]] -= 0.3
    @test_logs (:warn, r":ω_ref .* a limiter hides it") PSID._warn_input_without_effect(
        wrapper,
        sim.inputs,
        x,
        :ω_ref,
    )

    # The plant control of a renewable inverter has a dead band too
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse/RENA")
    sys, _ = load_case(
        joinpath(folder, "ThreeBusRenewable.raw"),
        joinpath(folder, "ThreeBus_REN_A_DEFAULT_FLAG.dyr"),
    )
    foreach(transform_load_to_constant_impedance, get_components(PSY.StandardLoad, sys))
    sim = input_simulation(sys)
    linearize_plant(signal) = linearize(
        sim;
        inputs = [ControlInput("generator-103-1", signal)],
        outputs = ControlOutput[],
    )
    @test_logs min_level = Logging.Warn linearize_plant(:P_ref)
    @test_logs (:warn, r":Q_ref .* no effect .* dead band \(-0.01, 0.01\)") min_level =
        Logging.Warn linearize_plant(:Q_ref)
end

@testset "Test the inputs and outputs from tuples" begin
    tuples = [("unit-1", :V_ref), ("unit-2", :ω)]
    for T in (ControlInput, ControlOutput)
        @test T.(tuples) == [T("unit-1", :V_ref), T("unit-2", :ω)]
    end
end

@testset "Test the errors of linearize" begin
    sys = build_input_case("psid_test_threebus_marconato")
    bus = get_name(only(get_components(b -> get_number(b) == 102, ACBus, sys)))
    sim = input_simulation(sys)
    linearize_output(component, signal) = linearize(
        sim;
        inputs = [ControlInput(UNIT, :V_ref)],
        outputs = [ControlOutput(component, signal)],
    )
    @test_throws "Its valid outputs are: :P, :Q, :Vf, :τm" linearize_output(UNIT, :Vdc)
    @test_throws "Its valid outputs are: :Vm, :θ" linearize_output(bus, :P)
    @test_throws "unknown is not" linearize_output("unknown", :P)
    @test_throws "does not use the input :Q_ref" linearize(
        sim;
        inputs = [ControlInput(UNIT, :Q_ref)],
        outputs = ControlOutput[],
    )

    # A new reference of an executed simulation does not match its initial condition
    device = get_component(DynamicInjection, sys, UNIT)
    V_ref = get_setpoints(sim)[UNIT]["V_ref"] + 0.01
    sim = input_simulation(sys, [ControlReferenceChange(0.1, device, :V_ref, V_ref)])
    execute!(sim, IDA())
    @test_throws "not an equilibrium" linearize_output(bus, :Vm)
end

# The run changes a line, a load and a reference, and disconnects a unit and another line.
@testset "Test the linear model after a run, $model" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    sys = build_event_threebus()
    load = get_component(PSY.StandardLoad, sys, "load1021")
    events = [
        BranchTrip(0.1, Line, "BUS 1-BUS 3-i_1"),
        BranchImpedanceChange(0.1, Line, "BUS 1-BUS 2-i_1", 1.2),
        LoadChange(0.1, load, :P_ref_impedance, 0.8),
        event_reference(sys, :V_ref, 1.03; time = 0.1),
        GeneratorTrip(0.1, event_device(sys, "generator-103-1")),
    ]
    t_rest, du, dt = 100.0, 2.5e-4, 0.01
    function run(events, t_end; kwargs...)
        simulation = event_simulation(model, sys, events; tspan = (0.0, t_end))
        @test execute!(simulation, solver; abstol = 1e-9, reltol = 1e-9, kwargs...) ==
              PSID.SIMULATION_FINALIZED
        return simulation
    end
    sim = run(events, t_rest; dtmax = 0.05)
    operating_point = get_final_operating_point(sim)
    input = ControlInput(UNIT, :V_ref)
    bus = get_name(PSY.get_bus(sys, 102))
    outputs = [
        [ControlOutput(bus, s) for s in (:Vm, :θ)]
        [ControlOutput(UNIT, s) for s in (:P, :Q, :ω)]
        [ControlOutput("BUS 1-BUS 2-i_1", :Im), ControlOutput("BUS 1-BUS 3-i_1", :Im)]
    ]
    m = linearize(sim; inputs = [input], outputs, operating_point)
    @test eigenvalue_error(m, sim; operating_point) < 1e-9
    new_modes, old_modes = (
        get_eigenvalues(small_signal_analysis(s; operating_point = x)) for
        (s, x) in ((sim, operating_point), (event_simulation(model, sys, events), nothing))
    )
    @test minimum(abs, new_modes .- argmin(abs, old_modes)) > 1e-3
    # A tripped line has no current, also after a small change
    @test iszero(get_operating_point(m).y[end])
    @test iszero(get_output_matrix(m)[end, :]) && iszero(get_feedthrough_matrix(m)[end, :])

    # The same run, and a small step of the reference at rest. The difference of a step up and a
    # step down removes the curvature, which is large for the magnitude of a small current.
    times = range(t_rest, t_rest + 10; step = dt)
    function series(step)
        results = read_results(
            run(
                [events; InputSignal(input, t -> t >= t_rest ? step : 0.0, [t_rest])],
                last(times);
                saveat = times,
                dtmax = 0.05,
            ),
        )
        return map(outputs) do output
            values = if output.signal == :Im
                flow = (
                    last(get(results, output.component)) for
                    get in (get_real_current_branch_flow, get_imaginary_current_branch_flow)
                )
                hypot.(flow...)
            else
                nonlinear_series(results, output)
            end
            # The first time is the one before the step
            return values[(end - length(times) + 2):end]
        end
    end
    expected = linear_step(m, du, dt, length(times))[:, 2:end]
    for (k, (up, down)) in enumerate(zip(series(du), series(-du)))
        @test up[1] ≈ get_operating_point(m).y[k] atol = 1e-8
        change = (up .- down) ./ 2
        @test maximum(abs, change .- expected[k, :]) <= 0.01 * maximum(abs, change)
    end

    # A tripped unit has no inputs and outputs, and its bus stays
    tripped = "generator-103-1"
    @test_throws "$tripped tripped" linearize(
        sim;
        inputs = [ControlInput(tripped, :P_ref)],
        outputs = ControlOutput[],
        operating_point,
    )
    for signal in (:P, :ω, :δ)
        @test_throws "$tripped tripped" linearize(
            sim;
            inputs = [input],
            outputs = [ControlOutput(tripped, signal)],
            operating_point,
        )
    end
    # The start and the middle of the run do not fit the system at its end
    options = (inputs = [input], outputs = [ControlOutput(bus, :Vm)])
    @test_throws "get_final_operating_point" linearize(sim; options...)
    @test_throws "is not an equilibrium of the system, so it has no linear model" linearize(
        sim;
        options...,
        operating_point = event_solution(sim)(0.3),
    )
    short = operating_point[1:(end - 1)]
    message = "has $(length(short)) values, and the model has $(length(operating_point))"
    @test_throws message linearize(sim; options..., operating_point = short)
    @test_throws message small_signal_analysis(sim; operating_point = short)
end
