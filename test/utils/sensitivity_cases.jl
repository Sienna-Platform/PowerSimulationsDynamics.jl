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
    DeviceParameter.([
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
Values of `SENSITIVITY_OUTPUTS` at the `times` of a complete run with another value of a parameter.
The run is tight, so the difference of two of them is a reference.
"""
function run_with_parameter(p::DeviceParameter, value, events, times; tspan = (0.0, 2.0))
    sys = build_sensitivity_case()
    set_parameter_values!(sys, [p], [value])
    sim = event_simulation(MassMatrixModel, sys, events(sys); tspan)
    status =
        execute!(
            sim,
            Rodas5P();
            abstol = 1e-11,
            reltol = 1e-11,
            enable_progress_bar = false,
        )
    @test status == PSID.SIMULATION_FINALIZED
    res = read_results(sim)
    state(name) = last(get_state_series(res, (name...,); dt = times))
    return hcat(
        state((EVENT_GENERATOR, :ω)),
        state((EVENT_GENERATOR, :δ)),
        last(get_activepower_series(res, EVENT_GENERATOR; dt = times)),
        last(get_voltage_magnitude_series(res, 103; dt = times)),
        state((SENSITIVITY_INVERTER, :q_oc)),
    )
end

function difference_of_runs(p::DeviceParameter, events, times; step = 1e-3, kwargs...)
    value = only(get_parameter_values(build_sensitivity_case(), [p]))
    up, down = map((step, -step)) do h
        run_with_parameter(p, value * (1 + h), events, times; kwargs...)
    end
    return (up .- down) ./ (2 * step * value)
end

largest(values) = maximum(abs, values)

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
        values[column.rows] = PSID._get_local_derivative(column, phase, x, f, mass)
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
        difference < 1e-5 || @info "Local derivative" p difference
        @test difference < 1e-5
    end
    return
end
