# Solvers and Limiters

This page explains what the choice of the solver changes, and how the limiters work inside a run.
To choose a solver, see [Run a Simulation](@ref).

## Dense and Sparse Jacobian

The keyword `sparse_jacobian` of a [`Simulation`](@ref) changes only the time of a run, not its results.
This table has the time of the solver for 20 s with one event, at the default tolerances, on one computer with one thread for the matrices:

| Buses           | States | `Rodas5P`, dense | `Rodas5P`, sparse | `IDA()` | `IDA` with KLU |
|:--------------- |:------ |:---------------- |:----------------- |:------- |:-------------- |
| 3               | 24     | 1.9 ms           | 2.0 ms            | 2.3 ms  | 2.5 ms         |
| 6               | 48     | 5.0 ms           | 4.0 ms            | 8.8 ms  | 8.7 ms         |
| 12              | 96     | 15 ms            | 7.7 ms            | 30 ms   | 21 ms          |
| 24              | 192    | 63 ms            | 16 ms             | 35 ms   | 20 ms          |
| 48              | 384    | 0.28 s           | 31 ms             | 0.18 s  | 55 ms          |
| 72              | 576    | 0.70 s           | 44 ms             | 0.30 s  | 60 ms          |
| 240 (WECC case) | 2,224  | 38 s             | 0.54 s            | 5.8 s   | 0.20 s         |

With 8 threads, the dense `Rodas5P` run of the WECC case takes 12 s.
In this case, the error of the voltages and speeds was `2e-7` per unit with `Rodas5P` and `1e-5` with `IDA`.
At equal error, the two solvers with a sparse matrix take about the same time.

The sparse matrix has the entries of the perturbations that the build knows.
It does not know a [`NetworkSwitch`](@ref) that connects two more buses, if the action of a [`StateEvent`](@ref) returns it only during the run, or if a callback of your own makes this change.
`IDA` with KLU then stops with an error.
Use `IDA()` or `Rodas5P()`, which accept the new entries.

`IDA` with KLU keeps the pivots of an earlier matrix, to save time.
It takes new pivots when one of them becomes zero or very small, for example when an inverter leaves its current limit.
If the matrix itself is singular, `IDA` tries a smaller step, as with the dense solver.
If a run stops only with KLU, use `IDA()`, or `Rodas5P()` with `sparse_jacobian = true` in a [`MassMatrixModel`](@ref).

## Limiters

A state with a non-windup limit approaches the limit with a time constant of 0.3 ms, because solvers can stall at a rate that jumps to zero.
It then stays at the limit, and leaves it without a delay when its input reverses.
A state that is outside its limits, for example after a limit falls with the terminal voltage, returns with a time constant of 10 ms, or with the time constant of the block if that is shorter.
The output of the block is always within the limits.

The build of a [`Simulation`](@ref) fails if the operating point is outside a limit, because it cannot be a steady state.
The error names the device, the variable, its value and the limits.

A lead-lag block with limits holds its states only while its steady output for the present input is outside the limits.
An overshoot of the block with a steady output inside the limits is cut at the output, and the states continue.
The states that hold in a lead-lag or a PI block stay where they are, also if they are outside the limits, and do not return with the 10 ms.

In [`small_signal_analysis`](@ref) and [`linearize`](@ref), a state that its input pushes against a limit gives an eigenvalue of about -3300 per second just inside the limit, and of about -100 per second on the limit or just outside.
If the input balances a state exactly on its limit, the linear model has the -100 per second and no effect of the input, and not the true eigenvalue of the block, ``-1/T``.

At looser tolerances than the defaults of [`execute!`](@ref), a solver can leave a limit late: at a `reltol` of `1e-3`, the error in a test was up to 0.19 per unit with `IDA` and 0.38 per unit with `Rodas5P`.
