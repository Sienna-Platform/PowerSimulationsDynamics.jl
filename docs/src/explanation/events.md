# Events during a Simulation

This page explains what the simulation does at a perturbation and at a condition that becomes true.
For the calls, see [Apply Perturbations](@ref) and [Start a Perturbation from a Condition](@ref).

## What happens at the time of a perturbation

The simulation stops at the time of the perturbation, applies it, and starts the solver again:

  - The differential states, such as rotor angles, keep their values. Only a device that trips and an island without a source lose theirs: see [Islands](@ref).
  - The algebraic states, such as the voltages of a network without dynamic branches, are solved again for the new system.
  - The solution keeps two points at that time: the state before the perturbation and the state after it.
    `IDA` with `saveat` and `save_everystep = true` together has the state before it two times, if that time is also in `saveat`.

A network with constant power loads can have a second solution with a low voltage.
When a [`BusFault`](@ref) clears, the simulation also solves the network from the voltages before the fault, and keeps the solution with the higher voltages.

Perturbations at the same time act together, in the order of the vector.
A perturbation must be later than the start of the simulation.
One after the end does not act, and gives a warning.
Some perturbations cannot act at a bus without capacitance: see [Buses without Capacitance](@ref).

Each new start adds an error with `IDA`, also if the perturbation is small.
In a test with one machine, 40 perturbations in 10 seconds at a tolerance of `1e-6` increased the error of the rotor angle from 1.1e-4 to 1.1e-3 rad.
For many perturbations, use `Rodas5P` with a [`MassMatrixModel`](@ref), which kept its error of 4e-6 rad, or a lower tolerance.

### If the Simulation Stops

If the new system has no solution, the simulation stops with the status `SIMULATION_FAILED`, and the log gives the time of the perturbation.
Constant power loads near a fault are a common cause.
Use `transform_load_to_constant_impedance` for those loads.
A constant power load that connects behind a live bus with a capacitance at the instant when a bolted fault clears there also stops the simulation, because the capacitance has almost no voltage at that instant.
Connect the load a few milliseconds later.
A constant power load near a small capacitance, such as the charging of a short dynamic line, can be unstable, and the simulation then stops a few milliseconds or less after an event.
In a test, a load of 0.03 per unit behind dynamic lines was unstable, and the simulation ran with static lines.
Keep the line static, or use a constant impedance load.
Another possible cause is a `RenewableEnergyConverterTypeA` or an `AggregateDistributedGenerationA` with `ext["voltage_filter_time_constant"]` at `0.0`: see [Lag of the Voltage](@ref).
With this value, the run can also stop a short time after the event, and the log then has only the error of the solver about its step size.
The simulation also stops if the voltage of a bus goes above 1000 per unit, which can occur at a bus without capacitance that loses almost all its load.
The simulation also stops if a control needs the derivative of an input that jumps, such as a `DEGOV` with `T1 = 0` and `T3` above zero after a jump of the speed.
The log then gives the names of its states and the parameter to change.

Some models have states that do not appear in their own equations, such as an `IEEEST` stabilizer with `A1 = A2 = 0` and `A5` above zero or a converter filter without capacitance.
With these models, `IDA` can stop at a perturbation when the tolerance is below 1e-6.
Use a [`MassMatrixModel`](@ref) with a solver such as `Rodas5P` for low tolerances.

## Branches After a NetworkSwitch

The `Ybus` of `PowerNetworkMatrices.jl` in a [`NetworkSwitch`](@ref) has the entries of each branch, so the functions for the [flows of a branch](@ref "Explore branch currents and power") know the state of each branch of the `System`.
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

## State Events

A [`StateEvent`](@ref) starts a perturbation at a time that is not known before the run.

### When a State Event Acts

  - The solver finds the time when the output crosses the limit. After each perturbation and at the start of the simulation, the condition is also checked, because the output can jump over the limit.
  - The action goes through the same steps as a planned perturbation, so the run is the same as one with this perturbation planned at the time that was found.
  - An event acts once in a run. It does not act again if the condition ends and comes back. For a trip with a reclose, return both from one action: `t -> [BranchTrip(t, Line, "line"), BranchImpedanceChange(t + 0.5, Line, "line", 1.0)]`.
  - At the same time, planned perturbations act first, and then the state events in the order of the vector. An action can make the condition of another event true, and this event then acts at the same time.
  - A change of the power can also turn the output of a `PSS2C` on or off at this time. It turns before the state events act, and after each perturbation the check repeats.
  - If the condition ends exactly when the timer ends, because a planned perturbation acts then, the action still runs.
  - After the trip of a device, its states are zero and are not a measurement, so a condition on this device is not true.

### Limits

  - Set the limit away from the steady state value. Rounding errors cross a limit that is equal to it.
  - The solver looks at ten points in each step, so it can miss an output that passes the limit and comes back between two of them. A crossing that it misses is shallow: at a tolerance of `1e-6`, it found all those deeper than 0.01 % of the swing in a test. Use a lower tolerance first, because the error of the solution hides more crossings than the points do. `dtmax` in [`execute!`](@ref) adds points.
  - The time is as accurate as the solution. Use a `reltol` of `1e-8` or lower for an error below a millisecond when the output changes slowly.
  - Each crossing restarts the solver, also if the timer does not end. With `IDA`, each restart takes 30 to 70 more steps and adds an error. In a test with one machine, 40 crossings in 10 seconds at a tolerance of `1e-6` increased the error of the rotor angle from 1.1e-4 to 1.2e-3 rad. An output that is not a differential state, such as `:Vm`, can also cross two or three times, within microseconds at low tolerances and up to about a millisecond at loose ones.
  - If the output crosses its limit many times, use `Rodas5P` with a [`MassMatrixModel`](@ref), or a lower tolerance. In the same test, `Rodas5P` needed about one more step for each crossing and kept its error of 5e-6 rad.
  - A condition on `:P` or `:Q` of a device evaluates its model several times in each step.
  - An [`InputSignal`](@ref) cannot be an action, because the build of the simulation must know it.
  - The mechanical torque `:τm` of a generator with a delay in its governor cannot be a condition.

The build of the simulation fails, and the log gives the reason, if the output does not exist or the action cannot act in this simulation.

## Loss of Synchronism

With the keyword `angle_limit` of [`execute!`](@ref), a run stops when the angles of two units in an island are too far apart.

  - These units count: machines, with the angle of the rotor, grid-forming inverters, with the angle of their outer control, and infinite sources. A model of your own counts if its angle is the state `δ` or `θ_oc`.
  - Grid-following inverters do not count, because their angle follows the voltage of the network.
  - The run compares only units in the same island. After its trip, a unit does not count.
  - The phase shifts of the transformers do not count. With a phase shifter in a loop, the angle between two units depends on the path, and the log has a warning.
    These are the phase shifts at the start: a new one from a [`NetworkSwitch`](@ref) counts as a change of the angle.
  - Two islands that connect again after their angles moved apart by more than the limit are a loss of synchronism.
  - The time is the end of the step in which the difference passed the limit. Use `dtmax` for a shorter step.
