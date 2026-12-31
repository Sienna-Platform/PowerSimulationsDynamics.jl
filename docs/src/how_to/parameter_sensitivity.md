# Compute Sensitivities to Parameters

A sensitivity tells how a run changes with a parameter of a device, a line or a load, with a set point of the power flow, or with the time of an event.
Two functions give it:

| You need                                                                 | Function                         | Cost                                                             |
|:------------------------------------------------------------------------ |:-------------------------------- |:---------------------------------------------------------------- |
| The derivative of each output at each time, for a few parameters         | [`get_output_sensitivity`](@ref) | Grows with the number of parameters                              |
| The gradient of one number, such as a fitting error, for many parameters | [`get_loss_gradient`](@ref)      | Grows only with the evaluations of the devices of the parameters |

[Parameter Sensitivities](@ref) explains the method.
[Tuning Parameters with Sensitivities](@ref) and [Studying a Network with Sensitivities](@ref) are complete examples.

## Name the parameters

This system has a fault at bus 102 that clears after 0.1 s:

```@example sensitivity
using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using OrdinaryDiffEq
import Logging # hide
Logging.disable_logging(Logging.Warn) # hide

sys = build_system(PSIDTestSystems, "psid_test_threebus_marconato")
set_voltage_setpoint!(get_bus(sys, 101), 1.02) # The power flow needs the voltage of the source
fault = BusFault(0.5, 0.6, 102; r = 0.01, x = 0.1)
make_simulation() = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 3.0), fault)
sim = make_simulation()
length(get_device_parameters(sim))
```

[`get_device_parameters`](@ref) lists every parameter that has a sensitivity.
A [`DeviceSensitivityParameter`](@ref) has the name of the device, the field of the component, and the name of the parameter in PowerSystems:

```@example sensitivity
name = "generator-102-1"
parameters =
    DeviceSensitivityParameter.([(name, :shaft, :H), (name, :avr, :Ka)])
get_parameter_values(sys, parameters)
```

The field can have its short name: `:avr` is the same as `:excitation_system_dynamics`.

## Name a line, a load or a set point

The power flow depends on these parameters.
A [`PowerFlowSensitivityParameter`](@ref) has the component and the name of its parameter, and it goes in the same list as the others:

```@example sensitivity
line = get_component(Line, sys, "BUS 1-BUS 2-i_1")
network_parameters = [
    PowerFlowSensitivityParameter(line, :x),
    PowerFlowSensitivityParameter(get_bus(sys, 102), :voltage_setpoint),
]
get_parameter_values(sys, network_parameters)
```

The sensitivities include the new power flow and the new start of all the devices.
The documentation of the type lists the parameters of each component.

## Get the derivative of a series

The outputs are those of a [`ControlOutput`](@ref):

```@example sensitivity
outputs = ControlOutput.([(name, :ω), ("BUS 2", :Vm)])
options = (saveat = 0.05, abstol = 1e-8, reltol = 1e-8)
sensitivity = get_output_sensitivity(sim, Rodas5P(), parameters, outputs; options...)
size(sensitivity.values) # times, outputs, parameters
```

`sensitivity.values[:, 1, 1]` is the derivative of the speed with respect to `H`, at `sensitivity.times`.
The simulation also has its results, as after [`execute!`](@ref).

## Tune a parameter

Write what you want to reduce as a function of the matrix of the outputs, with a row for each time and a column for each output.
This loss is the deviation of the speed:

```@example sensitivity
loss(y) = 1e4 * sum(abs2, y[:, 1] .- 1.0)
value, gradient =
    get_loss_gradient(make_simulation(), Rodas5P(), parameters, outputs, loss; options...)
```

[`set_parameter_values!`](@ref) changes the parameters for the next run.
A change of 1 % against the gradient reduces the loss:

```@example sensitivity
values = get_parameter_values(sys, parameters)
set_parameter_values!(sys, parameters, values .* (1 .- 0.01 .* sign.(gradient)))
new_value, _ =
    get_loss_gradient(make_simulation(), Rodas5P(), parameters, outputs, loss; options...)
set_parameter_values!(sys, parameters, values) # hide
new_value < value
```

An optimizer such as those of Optim.jl does this until the loss is at its minimum.
Give it a function that sets the parameters, builds the simulation and returns the value and the gradient.

## Tune for several events

Parameters that are good for one event can be bad for another one.
Give [`get_loss_gradient`](@ref) a simulation for each event, and it runs them in parallel:

```@example sensitivity
faults = [BusFault(0.5, 0.6, bus; r = 0.01, x = 0.1) for bus in (102, 103)]
sims =
    [Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 3.0), fault) for fault in faults]
losses, gradients =
    get_loss_gradient(sims, Rodas5P(), parameters, outputs, loss; options...)
gradients # parameters, simulations
```

The gradient of the sum of the losses is the sum of the columns:

```@example sensitivity
sum(losses), vec(sum(gradients; dims = 2))
```

A vector with a loss for each simulation, in place of `loss`, compares each event with its own record.

The simulations run in parallel only if Julia has threads.
More memory is in use at the same time, so give some threads to the garbage collector too:

```
julia --threads=8 --gcthreads=4,1
```

Build the simulations one after the other, as above.
Two builds from one `System` at the same time can stop Julia.

## Fit parameters to a measurement

For few parameters, the derivatives of the series give the Gauss-Newton method, which needs only a few runs:

```julia
for _ in 1:8
    sim = make_simulation()
    sensitivity = get_output_sensitivity(sim, Rodas5P(), parameters, outputs; options...)
    results = read_results(sim)
    _, speed = get_state_series(results, (name, :ω); dt = sensitivity.times)
    slope = sensitivity.values[:, 1, :]
    values .+= slope \ (measured_speed .- speed)
    set_parameter_values!(sys, parameters, values)
end
```

## Move the time of an event

An [`EventTimeSensitivityParameter`](@ref) names the time of a perturbation.
This is the effect of the clearing time on the loss:

```@example sensitivity
clearing = EventTimeSensitivityParameter(fault, :clearing_time)
_, clearing_slope =
    get_loss_gradient(make_simulation(), Rodas5P(), [clearing], outputs, loss; options...)
```

The time of a [`StateEvent`](@ref), such as a relay, follows the parameters without any option.

## Get a more accurate result

The tolerances of the solver set the accuracy, because the sensitivities use the states of the run.
Use `1e-8` when a fast inverter control or filter is important.
Then increase `substeps`: two times as many give an error about eight times smaller.

For thousands of parameters without such controls, `substeps = 1` is about four times faster.
In a system of 240 buses with 3,574 parameters, a gradient takes 75 s with the default and 20 s with `substeps = 1`.
The two gradients differ by 0.14 % of the largest value.
