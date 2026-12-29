# Run a Simulation

A run has three steps: build a [`Simulation`](@ref) from a [`PowerSystems.System`](@extref) with dynamic components, run it with [`execute!`](@ref), and read the results.
See [`PowerSystems.jl`](https://sienna-platform.github.io/PowerSystems.jl/stable/) for the data of the system.

## Build and Run

The model of the [`Simulation`](@ref) decides which solvers work.
Run a [`ResidualModel`](@ref) with `IDA` from Sundials:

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

Then read the results:

```julia
results = read_results(sim)
```

Run a [`MassMatrixModel`](@ref) with a solver such as `Rodas5P`:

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

Without a perturbation, the run stays at the steady state.
[`Simulation!`](@ref) builds the simulation too, and it writes the set points of the equilibrium in the components of `sys`.

## Check the Status

[`execute!`](@ref) returns the status of the simulation.
Look at it before you read the results: only `SIMULATION_FINALIZED` is a complete run.
After an error, `read_results` gives the results up to the error, or `nothing`.

See [Read the Results](@ref) for the functions that read them.

## Set the Options of the Solver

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

## Large Systems

The keyword `sparse_jacobian` of a [`Simulation`](@ref) selects the matrix of the Jacobian.
The matrix does not change the results, only the time:

| Model                     | Default               | Dense solution | Sparse solution                          |
|:------------------------- |:--------------------- |:-------------- |:---------------------------------------- |
| [`MassMatrixModel`](@ref) | `false`, dense matrix | `Rodas5P()`    | `sparse_jacobian = true` and `Rodas5P()` |
| [`ResidualModel`](@ref)   | `true`, sparse matrix | `IDA()`        | `IDA(; linear_solver = :KLU)`            |

Use the defaults for a small system, where the time is short with both.
Use the sparse solution for a system with more than about 100 states.
With a dense matrix, the build recommends it in the log file from 100 states, and also on the screen from 500 states.
`IDA()` makes a dense matrix of a sparse one, so `execute!` recommends KLU on the screen from 500 states:

```julia
sim = Simulation(
    MassMatrixModel,
    sys,
    pwd(),
    (0.0, 20.0),
    perturbation;
    sparse_jacobian = true,
)
execute!(sim, Rodas5P())
```

See [Dense and Sparse Jacobian](@ref) for the time of each solver and the limits of KLU.

## If a Run Stops

A run can stop because the network equations have no solution.
The log then gives the time and the bus.
Two causes are common:

  - The network is too weak for the loads at constant power, for example after the trip of a line.
  - The current of a device follows the angle of its voltage without a delay, after a fault nearby. An `AggregateDistributedGenerationA` and a `RenewableEnergyConverterTypeA` do so if `ext["voltage_filter_time_constant"]` is `0.0`.

This check uses the saved states of the run.
The log can give no bus, or only the return code, if you use `saveat`, `save_everystep = false` or `save_on = false`.
To get the time and the bus, make a new `Simulation` and run it without these options.

See [If the Simulation Stops](@ref) for the causes at the time of a perturbation.
