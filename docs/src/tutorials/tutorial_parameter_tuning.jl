# # Tuning Parameters with Sensitivities
#
# ## Introduction
#
# This tutorial changes parameters of dynamic models to reach a goal, with the derivatives of the
# simulation. It has two parts:
#
# 1. Fit four parameters of a machine to a measurement, with [`get_output_sensitivity`](@ref).
# 2. Tune the stabilizers of four machines together, with [`get_loss_gradient`](@ref).
#
# [Compute Sensitivities to Parameters](@ref) lists the options of the two functions, and
# [Parameter Sensitivities](@ref) explains the method.
#
# ## Dependencies

using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using DataFrames
using Logging
using OrdinaryDiffEq
using Plots
using Random

# The system data give many warnings, so we show only the errors:

Logging.disable_logging(Logging.Warn);

# !!! note
#     `PowerSystemCaseBuilder.jl` is a helper library that makes it easier to reproduce
#     examples in the documentation and tutorials. Normally you would pass your local files
#     to create the system data instead of calling the function [`PowerSystemCaseBuilder.build_system`](@extref).
#
# ## Part 1: fit parameters to a measurement
#
# The system has an infinite bus, a machine and a grid-forming inverter. A fault at bus 102 clears
# after 0.1 s:

sys = build_system(PSIDTestSystems, "psid_test_threebus_machine_vsm")
for (number, voltage) in ((101, 1.02), (102, 1.0142), (103, 1.0059))
    set_voltage_setpoint!(get_bus(sys, number), voltage)
end
fault = BusFault(1.0, 1.1, 102; r = 0.01, x = 0.1)
make_simulation() = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 4.0), fault)

# We look for four parameters of the machine. A [`DeviceSensitivityParameter`](@ref) has the name of the
# device, the field of the component and the name of the parameter:

machine = "generator-102-1"
parameters = [
    DeviceSensitivityParameter(machine, :shaft, :H),
    DeviceSensitivityParameter(machine, :machine, :Xd_p),
    DeviceSensitivityParameter(machine, :machine, :Td0_p),
    DeviceSensitivityParameter(machine, :avr, :Ka),
]
true_values = get_parameter_values(sys, parameters)

# ### Make the measurement
#
# A run with these values plus noise takes the place of a field record of the speed and of the
# voltage at bus 103:

outputs = [ControlOutput(machine, :ω), ControlOutput("BUS 3", :Vm)]
times = collect(0.5:0.01:4.0)
options = (abstol = 1e-8, reltol = 1e-8, enable_progress_bar = false)

function read_outputs(sim)
    results = read_results(sim)
    _, speed = get_state_series(results, (machine, :ω); dt = times)
    _, voltage = get_voltage_magnitude_series(results, 103; dt = times)
    return [speed voltage]
end

sim = make_simulation()
execute!(sim, Rodas5P(); options...)
noise = [2e-5 5e-4] # of the speed and of the voltage
measured = read_outputs(sim)
measured .+= noise .* randn(Xoshiro(1), size(measured));

# ### Start from wrong data

start_values = true_values .* [1.4, 0.7, 1.35, 0.6]
set_parameter_values!(sys, parameters, start_values)

# ### Compute the step
#
# [`get_output_sensitivity`](@ref) runs the simulation and gives the derivative of each output, at
# each time, for each parameter:

sim = make_simulation()
sensitivity =
    get_output_sensitivity(sim, Rodas5P(), parameters, outputs; saveat = times, options...)
size(sensitivity.values) # times, outputs, parameters

# With them, the change of the parameters that explains the error best is a linear least squares
# problem. This is the Gauss-Newton method. We divide each output by its noise, use relative
# changes, and limit each step:

function fit_step!(sys, values)
    sim = make_simulation()
    sensitivity = get_output_sensitivity(
        sim,
        Rodas5P(),
        parameters,
        outputs;
        saveat = times,
        options...,
    )
    error = (measured .- read_outputs(sim)) ./ noise
    slope = reshape(sensitivity.values ./ noise, :, length(values)) .* values'
    values .*= exp.(clamp.(slope \ vec(error), -0.5, 0.5))
    set_parameter_values!(sys, parameters, values)
    return values
end

# ### Repeat it
#
# Six steps are sufficient. The table has the error of each parameter in percent:

values = copy(start_values)
history = [copy(values)]
for _ in 1:6
    push!(history, copy(fit_step!(sys, values)))
end
errors = round.(100 .* (reduce(hcat, history)' ./ true_values' .- 1); digits = 2)
DataFrame("Step" => 0:6, (string.([:H, :Xd_p, :Td0_p, :Ka]) .=> eachcol(errors))...)

# The errors that remain come from the noise. `Ka` has the largest one, because it changes these
# two outputs the least. The curves now agree with the measurement:

fitted_sim = make_simulation()
execute!(fitted_sim, Rodas5P(); options...)
plot(
    times,
    measured[:, 1];
    seriestype = :scatter,
    markersize = 2,
    markerstrokewidth = 0,
    label = "Measured",
);
plot!(times, read_outputs(sim)[:, 1]; label = "Wrong data");
plot!(
    times,
    read_outputs(fitted_sim)[:, 1];
    label = "After the fit",
    xlabel = "Time [s]",
    ylabel = "Speed [pu]",
)

# ## Part 2: tune controls
#
# A tuning has no measurement. It has a loss, one number that must become small. For one number,
# [`get_loss_gradient`](@ref) goes backward in time once, for any number of parameters.
#
# The system has two areas with two machines each, and a weakly damped swing between them.
# [Tuning a Power System Stabilizer](@ref) designs one stabilizer for it with a linear model. Here
# we add one to each machine, and tune the four together in the nonlinear simulation.

area_sys = build_system(PSIDSystems, "psid_11bus_andes")
units = sort(collect(get_name.(get_components(DynamicGenerator, area_sys))))
area_fault = BusFault(0.5, 0.6, 8; r = 0.001, x = 0.02)
make_area_simulation() =
    Simulation(MassMatrixModel, area_sys, mktempdir(), (0.0, 10.0), area_fault)

"The speed of the units 3 and 4 minus the one of the units 1 and 2"
function get_swing()
    sim = make_area_simulation()
    execute!(sim, Rodas5P(); options...)
    results = read_results(sim)
    ω = [last(get_state_series(results, (unit, :ω); dt = 0.02)) for unit in units]
    t = first(get_state_series(results, (units[1], :ω); dt = 0.02))
    return t, (ω[3] .+ ω[4] .- ω[1] .- ω[2]) ./ 2
end
t, swing_without = get_swing();

# ### Add the stabilizers
#
# All units get the same first guess, with the speed as input:

make_pss() = IEEEST(;
    input_code = 1,
    remote_bus_control = 0,
    A1 = 0.0,
    A2 = 0.0,
    A3 = 0.0,
    A4 = 0.0,
    A5 = 0.0,
    A6 = 0.0,
    T1 = 0.2,
    T2 = 0.05,
    T3 = 0.2,
    T4 = 0.05,
    T5 = 2.0,
    T6 = 2.0,
    Ks = 2.0,
    Ls_lim = (-0.1, 0.1),
    Vcu = 0.0,
    Vcl = 0.0,
)
for unit in units
    static_unit = get_component(ThermalStandard, area_sys, unit)
    old_unit = get_dynamic_injector(static_unit)
    new_unit = DynamicGenerator(;
        name = unit,
        frequency_ref = get_frequency_ref(old_unit),
        synchronous_machine_dynamics = get_synchronous_machine_dynamics(old_unit),
        shaft = get_shaft(old_unit),
        excitation_system_dynamics = get_excitation_system_dynamics(old_unit),
        turbine_governor_dynamics = get_turbine_governor_dynamics(old_unit),
        power_system_stabilizer_dynamics = make_pss(),
        base_power = get_base_power(old_unit),
    )
    remove_component!(area_sys, old_unit)
    add_component!(area_sys, new_unit, static_unit)
end
_, swing_first = get_swing();

# The gain and the four time constants of the lead stages give 20 parameters:

pss_names = (:Ks, :T1, :T2, :T3, :T4)
pss_parameters =
    DeviceSensitivityParameter.([
        (unit, :pss, name) for unit in units for name in pss_names
    ])
first_guess = get_parameter_values(area_sys, pss_parameters);

# ### Write the loss
#
# The loss is a function of the matrix of the outputs, with a row for each time and a column for
# each output. We want machines that move together, and a voltage at bus 8 near its value before
# the fault. The two divisors set how much each goal counts:

pss_outputs = [[ControlOutput(unit, :ω) for unit in units]; ControlOutput("BUS 8", :Vm)]
initial_voltage = read_initial_conditions(make_area_simulation())["Vm"][8]
function loss(y)
    ω = y[:, 1:4]
    swing = sum(abs2, ω .- sum(ω; dims = 2) ./ 4) / 1e-6
    voltage = sum(abs2, y[:, 5] .- initial_voltage) / 1e-3
    return (swing + voltage) / size(y, 1)
end

# ### Get the gradient
#
# The optimizer uses the logarithm of the parameters, because they have different sizes and must
# stay positive. So each slope is times its parameter:

function get_log_gradient(z)
    values = first_guess .* exp.(z)
    set_parameter_values!(area_sys, pss_parameters, values)
    value, gradient = get_loss_gradient(
        make_area_simulation(),
        Rodas5P(),
        pss_parameters,
        pss_outputs,
        loss;
        saveat = 0.65:0.02:10.0,
        substeps = 1,
        options...,
    )
    return value, gradient .* values
end

# ### Run an optimizer
#
# Any optimizer that takes a gradient can do this. To need no other package, we write Adam [1], with
# bounds: a gain of at most 5 times the first guess, and time constants that keep the ratio of
# each lead stage at 10 or less:

bound = [p.parameter == :Ks ? log(5) : log(10 / 4) / 2 for p in pss_parameters]
function tune(get_gradient, bound; steps, rate = 0.1)
    z, mean, square = zero(bound), zero(bound), zero(bound)
    losses = Float64[]
    for k in 1:steps
        value, gradient = get_gradient(z)
        push!(losses, value)
        mean .= 0.9 .* mean .+ 0.1 .* gradient
        square .= 0.99 .* square .+ 0.01 .* gradient .^ 2
        change = (mean ./ (1 - 0.9^k)) ./ sqrt.(square ./ (1 - 0.99^k))
        z .= clamp.(z .- rate .* change, -bound, bound)
    end
    return z, losses
end
z, losses = tune(get_log_gradient, bound; steps = 50)
plot(losses; xlabel = "Step", ylabel = "Loss", legend = false)

# ### Check the result

tuned = first_guess .* exp.(z)
set_parameter_values!(area_sys, pss_parameters, tuned)
_, swing_tuned = get_swing()
plot(t, 1e3 .* swing_without; label = "Without stabilizers", color = :gray);
plot!(t, 1e3 .* swing_first; label = "First guess");
plot!(
    t,
    1e3 .* swing_tuned;
    label = "Tuned",
    linewidth = 2,
    xlabel = "Time [s]",
    ylabel = "Speed between areas [0.001 pu]",
)

# The swing between the areas now decays in a few seconds. These are the values:

DataFrame(
    "Parameter" => ["Ks", "T1", "T2", "T3", "T4"],
    "First guess" => first_guess[1:5],
    (units .=> eachcol(round.(reshape(tuned, 5, 4); digits = 3)))...,
)

# Several values are at their bounds, so the bounds are part of the design. The result is for one
# operating point and one fault. For a real design, add the losses of more cases, and check the
# modes with [`small_signal_analysis`](@ref).

Logging.disable_logging(Logging.Debug); #hide

# ## References
#
# 1. D. P. Kingma and J. Ba, "Adam: A Method for Stochastic Optimization", *3rd International
#    Conference on Learning Representations*, 2015.
