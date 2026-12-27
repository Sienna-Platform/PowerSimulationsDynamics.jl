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

At a relative tolerance above `1e-6`, a solver can leave a limit late.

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
The flows do not include the line charging, and they do not follow a [`NetworkSwitch`](@ref).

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

Most common solver options used are `dtmax` to control the maximum dt for adaptive timestepping. `abstol` and `reltol` are also commonly used to control the tolerance in the adaptive timestepping. `saveat` is also used to store the results at a specified time stamps. For example, the following code is valid to further specify your solver options:

```julia
execute!(sim, IDA(); dtmax = 0.01, abstol = 1e-9, reltol = 1e-6, saveat = 0.01)
```

In addition, the keyword argument `enable_progress_bar = false` can be used to disable the progress bar.
