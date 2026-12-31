# Systems and references for the tests of the sensitivities

import LinearAlgebra

const SENSITIVITY_INVERTER = "generator-103-1"
const MACHINE = :synchronous_machine_dynamics

# A source, a machine with its controls and a grid-forming inverter in a ring of three buses
build_sensitivity_case(; kwargs...) = replace_controls!(
    build_input_case("psid_test_threebus_machine_vsm");
    machine = machine_marconato(),
    shaft = shaft_damping(),
    governor = tg_type2(),
    kwargs...,
)
machine_of(unit) = PSY.get_synchronous_machine_dynamics(unit)

const SENSITIVITY_LINE = "BUS 1-BUS 2-i_1"
sensitivity_fault(; clearing = 1.1) = BusFault(1.0, clearing, 103; r = 0.05, x = 0.1)

# A relay that trips a line some time after the speed of the machine passes a limit
speed_relay(; above = 1.0005, delay = 0.1) = StateEvent(
    ControlOutput(EVENT_GENERATOR, :ω),
    t -> BranchTrip(t, Line, SENSITIVITY_LINE);
    above,
    delay,
)

const TIGHT = (abstol = 1e-9, reltol = 1e-9, enable_progress_bar = false)

const SENSITIVITY_OUTPUTS =
    ControlOutput.([
        (EVENT_GENERATOR, :ω),
        (EVENT_GENERATOR, :δ),
        (EVENT_GENERATOR, :P),
        ("BUS 3", :Vm),
        (SENSITIVITY_INVERTER, :q_oc),
    ])

const SENSITIVITY_PARAMETERS =
    DeviceSensitivityParameter.([
        (EVENT_GENERATOR, :shaft, :H),
        (EVENT_GENERATOR, MACHINE, :Xd_p),
        (EVENT_GENERATOR, MACHINE, :Td0_p),
        (EVENT_GENERATOR, :excitation_system_dynamics, :Ka),
        (EVENT_GENERATOR, :excitation_system_dynamics, :Ta),
        (EVENT_GENERATOR, :turbine_governor_dynamics, :R),
        (SENSITIVITY_INVERTER, :filter, :lf),
        (SENSITIVITY_INVERTER, :active_power_control, :Ta),
        (SENSITIVITY_INVERTER, :reactive_power_control, :kq),
    ])

"""
Values of the `outputs` at the `times` of a complete run of `sim`. The run is tight, so the difference
of two of them is a reference.
"""
function run_series(sim, outputs, times)
    status = execute!(
        sim,
        Rodas5P();
        abstol = 1e-11,
        reltol = 1e-11,
        enable_progress_bar = false,
    )
    @test status == PSID.SIMULATION_FINALIZED
    res = read_results(sim)
    series = map(outputs) do (; component, signal)
        signal == :P && return get_activepower_series(res, component; dt = times)
        signal == :Vm || return get_state_series(res, (component, signal); dt = times)
        bus = get_component(ACBus, sim.sys, component)
        return get_voltage_magnitude_series(res, get_number(bus); dt = times)
    end
    return reduce(hcat, last.(series))
end

"""
Derivative of the series that `run` gives for the value of a parameter.
"""
function difference_of_runs(run, value; step)
    up, down = map(h -> run(value * (1 + h)), (step, -step))
    return (up .- down) ./ (2 * step * value)
end

"""
A system for complete runs, with another value of a parameter.
"""
function with_parameter(sys, p, value)
    set_parameter_values!(sys, [p], [value])
    return sys
end

# Relative steps of the complete runs. A time needs a small one, because of the fast transients.
reference_step(::DeviceSensitivityParameter) = 1e-3
reference_step(::EventTimeSensitivityParameter) = 2e-5
# A smaller step of a branch shows the rounding of the Ybus, which has single precision.
const REFERENCE_STEPS = Dict(
    :voltage_setpoint => 1e-3, :x => 2e-2, :tap => 2e-2,
    :r => 0.2, :b => 0.2, :alpha => 0.2,
)
reference_step((; parameter)::PowerFlowSensitivityParameter) =
    get(REFERENCE_STEPS, parameter, 5e-3)

# Rounding of the Ybus in the reference, over the step
get_rounding(::AbstractSensitivityParameter) = 0.0
get_rounding(::PowerFlowSensitivityParameter) = 1e-5

reference_slope(p, run, value) = difference_of_runs(run, value; step = reference_step(p))
# These steps are large, so two of them cancel the first error.
function reference_slope(p::PowerFlowSensitivityParameter, run, value)
    small, large =
        [difference_of_runs(run, value; step = k * reference_step(p)) for k in (1, 2)]
    return (4 .* small .- large) ./ 3
end

"""
Compare the derivatives of each output with the difference of complete runs. `run(p, value)` gives the
series with a parameter, or `run(p)` its present value.
"""
function test_series(run, sensitivity; limit = 2e-3)
    (; parameters, outputs, values) = sensitivity
    for (k, p) in enumerate(parameters)
        reference = reference_slope(p, value -> run(p, value), run(p))
        for (j, output) in enumerate(outputs)
            difference = largest(values[:, j, k] .- reference[:, j])
            scale = largest(reference[:, j])
            bound = limit * scale + get_rounding(p)
            difference <= bound || @error "dy/dp" p output scale difference
            @test difference <= bound
        end
    end
    return
end

largest(values) = maximum(abs, values)

"""
Compare the derivatives with complete runs, and the gradient of a loss with the derivatives. `make`
gives the simulation of a system.
"""
function test_both_directions(make, build, parameters, outputs, times; options...)
    options = (; saveat = times, enable_progress_bar = false, options...)
    sensitivity =
        get_output_sensitivity(make(build()), Rodas5P(), parameters, outputs; options...)
    run(p) = only(get_parameter_values(build(), [p]))
    run(p, value) = run_series(make(with_parameter(build(), p, value)), outputs, times)
    test_series(run, sensitivity)
    weights = reshape(sin.(1:(length(times) * length(outputs))), length(times), :)
    _, gradient = get_loss_gradient(
        make(build()), Rodas5P(), parameters, outputs, y -> sum(weights .* y);
        options...,
    )
    forward = [sum(weights .* dy) for dy in eachslice(sensitivity.values; dims = 3)]
    @test gradient ≈ forward rtol = 1e-6
    return sensitivity
end

"""
Compare the derivative of the equations of one device with the difference of the equations of two
complete builds, for each of the parameters. `build` makes a simulation of a system.
"""
function test_local_derivatives(build, sys, parameters = nothing)
    sim = build(sys)
    @test sim.status == PSID.BUILT
    x = sim.x0_init .+ 1e-3 .* sin.(eachindex(sim.x0_init))
    make_phase(sim) = PSID._make_phase(PSID._copy_inputs(sim.inputs), x, 0.0, 1.0)
    function equations(phase)
        values = similar(x)
        phase.f!(values, x, 0.5)
        return values
    end
    phase = make_phase(sim)
    f = equations(phase)
    mass = LinearAlgebra.diag(PSID.get_mass_matrix(phase.inputs))
    parameters = something(parameters, get_device_parameters(sim))
    @test !isempty(parameters)
    for p in parameters
        column = PSID._make_column(sim, p)
        values = zeros(length(x))
        values[column.rows] = PSID._get_local_derivative(column, phase, x, f, mass, 0.5)
        value = only(get_parameter_values(sys, [p]))
        up, down = map((column.step, -column.step)) do h
            set_parameter_values!(sys, [p], [value + h])
            return equations(make_phase(build(sys)))
        end
        set_parameter_values!(sys, [p], [value])
        expected = (up .- down) ./ (2 * column.step)
        for (i, m) in zip(PSID.get_ix_range(column.up), column.mass)
            iszero(m) || (expected[i] -= m * f[i] / mass[i])
        end
        difference = largest(expected .- values) / max(largest(expected), 1e-6)
        difference < 1e-5 || @error "Local derivative" p difference
        @test difference < 1e-5
    end
    return
end
