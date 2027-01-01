# Run a Small-Signal Analysis

[`small_signal_analysis`](@ref) returns the results of the reduced system:

```julia
sm = small_signal_analysis(sim)
get_damping(sm)
summary_eigenvalues(sm)
summary_participation_factors(sm)
summary_mode_shape(sm, 39)
```

See [Damping, participation factors and mode shapes](@ref) for the equations.
See [Tuning a Power System Stabilizer](@ref) for an example.

[Find the Transfer Margin for Stability](@ref) follows the eigenvalues as more power goes from a source to a sink.

## After a Run

A run changes the simulation: a trip or a load change stays after it.
The start is then not an equilibrium any more, and [`small_signal_analysis`](@ref) and [`linearize`](@ref) give an error for it.
For the modes before the run, build a new simulation.
For the modes after it, let the run end at rest and use its last states from [`get_final_operating_point`](@ref):

```julia
using Sundials

sim = Simulation(
    ResidualModel,
    sys,
    mktempdir(),
    (0.0, 100.0),
    BranchTrip(1.0, Line, "line-1"),
)
execute!(sim, IDA())
small_signal_analysis(sim; operating_point = get_final_operating_point(sim))
```

If the system still moves at these states, [`small_signal_analysis`](@ref) gives a warning, because the eigenvalues are only an approximation, and [`linearize`](@ref) gives an error.
Both give the largest residual and the equation that has it.

A system without an infinite source can settle at another frequency than the nominal one, for example after the trip of a unit.
Its angles then turn for ever in the frame of [`ConstantFrequency`](@ref), so the end of the run is not at rest.
Build the simulation with `frequency_reference = CenterOfInertia()`, or with `ReferenceBus()` if the unit at the reference bus stays connected: their frames turn with the system.
`CenterOfInertia()` needs a unit with inertia, because without one its frame has constant speed.
After a split, each island can have its own frequency, and then no frame is at rest for all of them.
See [Speed of the Network Frame](@ref).

The analysis uses the network and the devices at the end of the run.
So states from the middle of the run do not fit if a later event changed the system.
A unit that tripped has no inputs and outputs in [`linearize`](@ref), and an output of it is an error.
Its states stay in the model without a connection to the others: each one adds a mode that decays.

## Modes of a Large System

All the eigenvalues of a system with many thousands of states need too much memory and time.
With `frequencies` in Hz, [`small_signal_analysis`](@ref) uses the sparse Jacobian, and it gives only the modes near these frequencies:

```julia
sm = small_signal_analysis(sim; frequencies = 0.0:0.1:3.0)
summary_eigenvalues(sm)
```

The search can miss a mode between two frequencies.
`stable` is then only about the modes in the result.
A state that depends on others at each instant, such as the derivative of the speed in a stabilizer, keeps its own participation factor here, and the analysis of all the modes removes it.

## Accessing the Jacobian function

[`get_jacobian`](@ref) gives the Jacobian function of a system:

```julia
jacobian = get_jacobian(ResidualModel, system)
```

By default, it is a sparse matrix.
Its stored entries come from the structure of the system: each device, branch and load has a block with its states and the voltages of its buses.
They are the same for all states, and an entry can have the value zero.

With `sparse_jacobian = false`, the function uses a full matrix with the same values:

```julia
jacobian = get_jacobian(ResidualModel, system; sparse_jacobian = false)
```

The methods of [`get_jacobian`](@ref) and [`small_signal_analysis`](@ref) that take a `System` hold all loads at constant power in the power flow.
To use the load models in the power flow, build a [`Simulation`](@ref) with `use_constant_power_loads_in_pf = false` and give it to [`small_signal_analysis`](@ref).
See [Loads in the power flow](@ref).

The result is a function of the operating point `x`:

| Call                               | Result                                                                                                 |
|:---------------------------------- |:------------------------------------------------------------------------------------------------------ |
| `jacobian(x)`                      | The matrix. Julia cannot infer its type, so do not use this call in fast code                          |
| `jacobian(JM, x)`                  | Writes the matrix in `JM`                                                                              |
| `jacobian(JM, x, p, t)`            | The same, for the ODE solvers, with the inputs `p` at the time `t`                                     |
| `jacobian(JM, dx, x, p, gamma, t)` | Writes ``J(x) - \gamma M`` in `JM`, for the DAE solvers. ``M`` is the mass matrix, and `dx` has no use |

See the [interface of the solvers](https://diffeq.sciml.ai/stable/features/performance_overloads/#Examples) for more details.
