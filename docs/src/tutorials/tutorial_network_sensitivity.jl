# # Studying a Network with Sensitivities
#
# ## Introduction
#
# The data of lines and loads, the dispatch and the voltage set points change the power flow, and
# with it the start of all the devices. This tutorial uses the derivatives of a simulation with
# respect to these parameters to answer three questions:
#
# 1. Which network parameters matter for an event?
# 2. What are the correct data of a line and of two loads, if a record does not agree with the model?
# 3. Which change of the dispatch and of the voltages makes the event less severe?
#
# [Tuning Parameters with Sensitivities](@ref) does the same for the parameters of machines and
# controls, and [Parameter Sensitivities](@ref) explains the method.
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
# ## The system and the event
#
# The system has two areas with two machines each. Area 1 sends power to area 2 through buses 7, 8
# and 9, with two parallel lines in each section. One of the lines between buses 7 and 8 trips
# after 0.5 s:

sys = build_system(PSIDSystems, "psid_11bus_andes")
trip = BranchTrip(0.5, Line, "BUS 7-BUS 8-i_1")
make_simulation() = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 10.0), trip)

# We look at the speeds of the four machines and at the voltages of the buses 7, 8 and 9:

units = ["generator-$k-1" for k in 1:4]
outputs = [
    [ControlOutput(unit, :ω) for unit in units]
    [ControlOutput("BUS $k", :Vm) for k in 7:9]
]
times = collect(0.0:0.05:10.0)
options = (abstol = 1e-8, reltol = 1e-8, enable_progress_bar = false);

# The swing is the speed of area 2 minus the speed of area 1:

get_swing(y) = (y[:, 3] .+ y[:, 4] .- y[:, 1] .- y[:, 2]) ./ 2;

# ## Part 1: find the parameters that matter
#
# A [`PowerFlowSensitivityParameter`](@ref) has a component and the name of its parameter. We take
# the reactance of all the lines and transformers, the power of the two loads, and the set points of
# the machines. Machine 3 is at the reference bus, so the power flow computes its power and
# it has only a voltage set point:

by_name(T) = sort!(collect(get_components(T, sys)); by = get_name)
branches = [by_name(Line); by_name(TwoWindingTransformer)]
loads = by_name(StandardLoad) # they have a constant impedance
machines = [get_component(ThermalStandard, sys, unit) for unit in units]
parameters = [
    [PowerFlowSensitivityParameter(branch, :x) for branch in branches]
    [PowerFlowSensitivityParameter(load, :impedance_active_power) for load in loads]
    [PowerFlowSensitivityParameter(m, :active_power_setpoint) for m in machines[[1, 2, 4]]]
    [PowerFlowSensitivityParameter(get_bus(m), :voltage_setpoint) for m in machines]
]
values = get_parameter_values(sys, parameters);

# One call gives the derivative of all the outputs for the 21 parameters. It includes the new power
# flow and the new start of the machines:

sensitivity = get_output_sensitivity(
    make_simulation(),
    Rodas5P(),
    parameters,
    outputs;
    saveat = times,
    options...,
)
size(sensitivity.values) # times, outputs, parameters

# The parameters have different units, so we compare the effect of a change of 1 % of each one:

effects = sensitivity.values .* reshape(0.01 .* values, 1, 1, :)
ranking = DataFrame(
    "Component" => [p.name for p in parameters],
    "Parameter" => [p.parameter for p in parameters],
    "Swing [0.001 pu]" =>
        [1e3 * maximum(abs, get_swing(effect)) for effect in eachslice(effects; dims = 3)],
    "Voltage at bus 8 [pu]" => vec(maximum(abs, effects[:, 6, :]; dims = 1)),
)
sort!(ranking, 3; rev = true)
labels = ranking[!, 1] .* "  " .* string.(ranking[!, 2])
bar(
    1:nrow(ranking),
    ranking[!, 3];
    permute = (:x, :y),
    xticks = (1:nrow(ranking), labels),
    xflip = true,
    xlims = (0.4, nrow(ranking) + 0.6),
    ylims = (0, 1.05 * ranking[1, 3]),
    ylabel = "Largest change of the swing [0.001 pu]",
    legend = false,
    size = (800, 600),
    left_margin = 5Plots.mm,
)

# The voltages of the machines, the power of area 1 and the load at bus 7 matter most. Of the lines,
# the one that stays between buses 7 and 8 matters most:

transform(first(ranking, 8), [3, 4] .=> (x -> round.(x; digits = 4)); renamecols = false)

# ### Two parameters with the same effect
#
# The two lines between buses 8 and 9 are equal and parallel, so they have the same derivatives:

k1, k2 = [findfirst(p -> p.name == "BUS 8-BUS 9-i_$k", parameters) for k in 1:2]
maximum(abs, sensitivity.values[:, :, k1] .- sensitivity.values[:, :, k2])

# No record of these outputs can separate them. Look for this before you estimate parameters.
#
# ## Part 2: estimate the data of a line and of the loads
#
# We now have a record of the event that does not agree with the model. The data of the line that
# stays between buses 7 and 8, of the two loads and of the inertia of machine 1 are not certain.
# Parameters of the network and of a device go in the same list:

unknown = [
    PowerFlowSensitivityParameter(get_component(Line, sys, "BUS 7-BUS 8-i_2"), :x)
    [PowerFlowSensitivityParameter(load, :impedance_active_power) for load in loads]
    DeviceSensitivityParameter(units[1], :shaft, :H)
]
true_values = get_parameter_values(sys, unknown)

# ### Make the record
#
# A run with the correct data plus noise takes the place of a field record:

function read_outputs(sim, times)
    results = read_results(sim)
    speeds = [last(get_state_series(results, (unit, :ω); dt = times)) for unit in units]
    voltages = [last(get_voltage_magnitude_series(results, k; dt = times)) for k in 7:9]
    return reduce(hcat, [speeds; voltages])
end

function run_outputs()
    sim = make_simulation()
    execute!(sim, Rodas5P(); options...)
    return read_outputs(sim, times)
end

noise = [fill(2e-5, 1, 4) fill(5e-4, 1, 3)] # of the speeds and of the voltages
correct = run_outputs()
measured = correct .+ noise .* randn(Xoshiro(1), size(correct));

# ### Start from wrong data

start_values = true_values .* [1.4, 0.9, 1.08, 1.3]
set_parameter_values!(sys, unknown, start_values)
wrong = run_outputs();

# ### Fit the first second after the event, then all of it
#
# Each step is the one of Gauss-Newton: the change that explains the error best, as a linear least
# squares problem. A step changes no parameter by more than about 30 %. The keyword `stop` gives the
# part of the record that the step uses:

function fit_step!(sys, values; stop)
    rows = findall(<=(stop), times)
    sim = make_simulation()
    result = get_output_sensitivity(
        sim,
        Rodas5P(),
        unknown,
        outputs;
        saveat = times[rows],
        options...,
    )
    error = (measured[rows, :] .- read_outputs(sim, times[rows])) ./ noise
    slope = reshape(result.values ./ noise, :, length(values)) .* values' # relative changes
    change = slope \ vec(error)
    values .*= exp.(change .* min(1, 0.3 / maximum(abs, change)))
    set_parameter_values!(sys, unknown, values)
    return values
end

# With the wrong data the two areas lose synchronism, but the record does not show this. A fit of the
# complete record can then stop at a wrong answer. In the first second after the event the curves are
# still close. So four steps use the record up to 1.5 s, and two more use all of it:

estimate = copy(start_values)
history = [copy(estimate)]
stops = [1.5, 1.5, 1.5, 1.5, 10.0, 10.0]
for stop in stops
    push!(history, copy(fit_step!(sys, estimate; stop)))
end
errors = round.(100 .* (reduce(hcat, history)' ./ true_values' .- 1); digits = 2)
DataFrame(
    "Step" => 0:length(stops),
    "Record until [s]" => [missing; stops],
    (["Line x", "Load 7", "Load 9", "Inertia"] .=> eachcol(errors))...,
)

# The table has the error of each parameter in percent. The ones that remain come from the noise.
# The swing now agrees with the record. The curve with the wrong data leaves the figure:

fitted = run_outputs()
plot(
    times,
    1e3 .* get_swing(measured);
    seriestype = :scatter,
    markersize = 2,
    markerstrokewidth = 0,
    label = "Record",
);
plot!(times, 1e3 .* get_swing(wrong); label = "Wrong data");
plot!(
    times,
    1e3 .* get_swing(fitted);
    label = "After the fit",
    linewidth = 2,
    ylims = (-6, 6),
    xlabel = "Time [s]",
    ylabel = "Speed between areas [0.001 pu]",
)

# ## Part 3: find a better operating point
#
# The ranking of part 1 says that the set points matter, but not in which direction to move them.
# For this we need one number that must become small. Here it is the mean square of the swing:

set_parameter_values!(sys, unknown, true_values)
loss(y) = 1e6 * sum(abs2, get_swing(y)) / size(y, 1)

# [`get_loss_gradient`](@ref) gives its derivative for all the set points together:

set_points = parameters[15:21]
get_gradient() = get_loss_gradient(
    make_simulation(),
    Rodas5P(),
    set_points,
    outputs,
    loss;
    saveat = times,
    options...,
)
value, gradient = get_gradient()
DataFrame(
    "Component" => [p.name for p in set_points],
    "Set point" => [p.parameter for p in set_points],
    "Slope of the loss" => round.(gradient; digits = 2),
)

# A positive slope says that a smaller set point reduces the swing. Less power in area 1 does
# it, because less power then goes through the line that stays. Machine 3 supplies the rest.
#
# ### Check a small change with a new run
#
# We move each power by 0.01 pu on the base of its machine, which is 9 MW, and each voltage by 0.002 pu,
# against its slope. The gradient predicts this change of the loss:

change = -[fill(0.01, 3); fill(0.002, 4)] .* sign.(gradient)
predicted = sum(gradient .* change)

# A complete run with the new set points gives nearly the same change. The difference is the
# curvature of the loss:

move!(change) = set_parameter_values!(
    sys,
    set_points,
    get_parameter_values(sys, set_points) .+ change,
)
move!(change)
loss(run_outputs()) - value

# ### Repeat it
#
# The slopes change with the operating point, so we compute them again after each change:

losses = [value]
for _ in 1:5
    new_value, new_gradient = get_gradient()
    push!(losses, new_value)
    move!(-abs.(change) .* sign.(new_gradient))
end
better = run_outputs()
push!(losses, loss(better))
round.(losses; digits = 3)

#

plot(times, 1e3 .* get_swing(correct); label = "First operating point");
plot!(
    times,
    1e3 .* get_swing(better);
    label = "After six changes",
    linewidth = 2,
    xlabel = "Time [s]",
    ylabel = "Speed between areas [0.001 pu]",
)

# The new set points differ by at most 0.06 pu in power and 0.012 pu in voltage:

DataFrame(
    "Component" => [p.name for p in set_points],
    "Set point" => [p.parameter for p in set_points],
    "First" => values[15:21],
    "New" => round.(get_parameter_values(sys, set_points); digits = 4),
)

# This result is for one event, and the loss has no cost of the power and no limit of a machine or
# of a line. For a real study, add the losses of more events and these limits.

Logging.disable_logging(Logging.Debug); #hide
