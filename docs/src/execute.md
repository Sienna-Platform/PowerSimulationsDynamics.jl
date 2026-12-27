# Executing a Simulation

After constructing a [`PowerSystems.System`](@extref) with its dynamic components (see [`PowerSystems.jl`](https://sienna-platform.github.io/PowerSystems.jl/stable/) documentation), a [`Simulation`](@ref) structure must be constructed. Check the API for [`Simulation`](@ref) and [`Simulation!`](@ref) for its construction and available arguments.

Once a [`Simulation`](@ref) is constructed and properly initialized, the [`execute!`](@ref) command is used to run the simulation. If no perturbation was included, then a steady state simulation will be run over the time span defined. See the API of [`execute!`](@ref) for more details.

## Solvers

Solvers must be chosen accordingly depending on the type of model used in the [`Simulation`](@ref). For example, a [`ResidualModel`](@ref) can be executed using Sundials IDA solver:

```julia
using Sundials
sim = Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0),
    perturbation,
)
execute!(sim, IDA())
```

[`execute!`](@ref) returns the status of the simulation.
Look at it before you read the results: only `SIMULATION_FINALIZED` is a complete run.
After an error, `read_results` gives the results up to the error, or `nothing`.

Results can be explored using:

```julia
results = read_results(sim)
```

Similarly, a [`MassMatrixModel`](@ref) can be executed using `Rodas5P` solver.

```julia
using OrdinaryDiffEq
sim2 = Simulation(
    MassMatrixModel,
    sys,
    pwd(),
    (0.0, 20.0),
    perturbation,
)
execute!(sim2, Rodas5P())
```

A run can stop because the network equations have no solution.
The log then gives the time and the bus.
Two causes are common:

  - The network is too weak for the loads at constant power, for example after the trip of a line.
  - The current of a device follows the angle of its voltage without a delay, after a fault nearby. An `AggregateDistributedGenerationA` and a `RenewableEnergyConverterTypeA` do so.

This check uses the saved states of the run.
The log can give no bus, or only the return code, if you use `saveat`, `save_everystep = false` or `save_on = false`.
To get the time and the bus, make a new `Simulation` and run it without these options.

### Limiters

A state with a non-windup limit approaches the limit with a time constant of 0.3 ms, because solvers can stall at a rate that jumps to zero.
It then stays at the limit, and leaves it without a delay when its input reverses.
A state that is outside its limits, for example after a limit falls with the terminal voltage, returns with a time constant of 10 ms, or with the time constant of the block if that is shorter.
The output of the block is always within the limits.

The build of a [`Simulation`](@ref) fails if the operating point is outside a limit, because it cannot be a steady state.
The error names the device, the variable, its value and the limits.

A lead-lag block with limits holds its states only while its steady output for the present input is outside the limits.
An overshoot of the block with a steady output inside the limits is cut at the output, and the states continue.
The states that hold in a lead-lag or a PI block stay where they are, also if they are outside the limits, and do not return with the 10 ms.

At looser tolerances than the defaults of [`execute!`](@ref), a solver can leave a limit late: at a `reltol` of `1e-3`, the error in a test was up to 0.19 per unit with `IDA` and 0.38 per unit with `Rodas5P`.

## Exploring the Solution

Once a [`Simulation`](@ref) is executed and the results are stored via `results = read_results(sim)` (see [`read_results`](@ref)), the following functions can be used to explore the [`SimulationResults`](@ref):

### Show initial conditions

The function [`show_states_initial_value`](@ref)`(results)` can be used to display the initial condition of the voltages and dynamic states of each dynamic component.

### Explore bus voltages

The function [`get_voltage_magnitude_series`](@ref)`(results, BusNumber)` can be used to obtain the voltage magnitude time series of the specified bus. Similarly, [`get_voltage_angle_series`](@ref)`(results, BusNumber)` can be used to obtain the voltage angle time series of the specified bus.

### Explore output currents

The functions [`get_real_current_series`](@ref)`(results, "DeviceName")` and [`get_imaginary_current_series`](@ref)`(results, "DeviceName")` can be used to obtain the output current time series of the specified device.

### Explore output power

The functions [`get_activepower_series`](@ref)`(results, "DeviceName")` and [`get_reactivepower_series`](@ref)`(results, "DeviceName")` can be used to obtain the output power time series of the specified device.

A static load or shunt gives the current and the power that it takes from its bus. A device with a dynamic model, also a load, gives what it adds to the bus.

### Explore branch currents and power

The functions [`get_real_current_branch_flow`](@ref)`(results, "BranchName")` and [`get_imaginary_current_branch_flow`](@ref)`(results, "BranchName")` give the current in the series element of a branch.
The functions [`get_activepower_branch_flow`](@ref)`(results, "BranchName", :from)` and [`get_reactivepower_branch_flow`](@ref)`(results, "BranchName", :from)` give the power that enters it at one end, `:from` or `:to`.
The flows do not include the line charging.

#### Branches After a NetworkSwitch

The `Ybus` of `PowerNetworkMatrices.jl` in a [`NetworkSwitch`](@ref) has the entries of each branch, so the functions know the state of each branch of the `System`.
This includes a new impedance, tap ratio, phase shift or line charging, and a branch that is unavailable in the `System` and that the new network connects.
A branch that is not there has no flow.
If a network reduction of this `Ybus` puts a branch in a chain with others, it has no entries of its own, and the rules for a plain matrix apply.

A plain matrix has only the sum of the branches between two buses.
The functions compare it before and after the switch, and it tells only which branches of the `System` are in, also those that are unavailable at the start:

| Admittance between the two buses                                        | Result                                                             |
|:----------------------------------------------------------------------- |:------------------------------------------------------------------ |
| The same as before, for example in a fault that changes only a diagonal | Each branch stays as it was, also one that a `BranchTrip` took out |
| Zero                                                                    | All the branches there are out                                     |
| Another one, after a `BranchImpedanceChange` or other new data there    | A warning                                                          |
| The sum of one set of the branches of the `System`                      | These branches are in, and the others are out                      |
| The sum of more than one set                                            | A warning for each branch that is not the same in all these sets   |
| Any other, for example with a new impedance, tap ratio or line          | A warning                                                          |

With a warning, the function takes the branch as it is in the `System`.
For example, a matrix does not tell which one of two equal circuits is out.
With an equal line out of service, a matrix with twice the admittance has two readings: both lines are in, or one line has half the impedance.
The functions take the first one, without a warning.
Use a `Ybus` of `PowerNetworkMatrices.jl` or a [`BranchTrip`](@ref), which name the branch.

The flows of active and reactive power do not include the line charging.
A trip after a matrix with a new line charging takes out the shunts of the `System`, so the difference stays in the network at the two buses, without a warning.

A later [`BranchTrip`](@ref) or [`BranchImpedanceChange`](@ref) starts from the same state of the branch.
If the state is not known, it has no correct start, so it is an error and not a warning.

The output `:Im` of a [`ControlOutput`](@ref) follows the same rules, and it is zero while the branch is out.
It is an error for a branch that is unavailable in the `System` if the simulation has no [`NetworkSwitch`](@ref).

For the differences from version 0.16, see [Changes from 0.16](@ref).

### Explore dynamic states

The function [`get_state_series`](@ref)`(results, ("DeviceName", :StateSymbol)` can be used to obtain the specified state time series of the specified device.

### Explore Reference Setpoints

The function [`get_setpoints`](@ref)`(sim)` can be used to obtain the reference setpoints of each dynamic device. **Note:** If a setpoint was changed via a perturbation, this function will return the modified setpoint.

## Keyword Arguments

[`execute!`](@ref) passes the options that all the solvers have in common to the solver.
The [Common Solver Options](https://diffeq.sciml.ai/stable/basics/common_solver_opts/) in the `DifferentialEquations.jl` documentation explain them.
Any other option gives an `ArgumentError`:

  - An option of only one solver goes to the solver itself, such as `IDA(; linear_solver = :KLU)`.
  - `maxtime` is not accepted, because the solvers ignore it. Use `maxiters` to limit the work of a run.
  - `save_idxs` is not accepted, because the result functions need all the states.

Most common solver options used are `dtmax` to control the maximum dt for adaptive timestepping. `abstol` and `reltol` are also commonly used to control the tolerance in the adaptive timestepping. Both are `1e-6` by default, because a looser tolerance can give a large error when a state leaves a limit. `saveat` is also used to store the results at a specified time stamps. For example, the following code is valid to further specify your solver options:

```julia
execute!(sim, IDA(); dtmax = 0.01, abstol = 1e-9, reltol = 1e-6, saveat = 0.01)
```

In addition, the keyword argument `enable_progress_bar = false` can be used to disable the progress bar.
