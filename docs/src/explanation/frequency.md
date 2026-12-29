# Frequency Results

These functions calculate frequencies from the results of a simulation.
They do not change the simulation, and no control uses them.
The controls have [their own measurement](@ref "Measured Frequency of a Bus").

| Function                                                          | Result                                           |
|:----------------------------------------------------------------- |:------------------------------------------------ |
| [`get_frequency_series`](@ref)`(results, "DeviceName")`           | Speed of a device                                |
| [`get_frequency_series`](@ref)`(results, BusNumber)`              | Frequency of a bus                               |
| [`get_rocof_series`](@ref)`(results, BusNumber)`                  | Its rate of change                               |
| [`get_coi_frequency_series`](@ref)`(results)`                     | Frequency of the center of inertia of the system |
| [`get_coi_frequency_series`](@ref)`(results, BusNumber)`          | The same for the island of a bus                 |
| [`get_coi_rocof_series`](@ref)`(results)`, `(results, BusNumber)` | Its rate of change                               |

Frequencies are in per unit, and rates of change in per unit per second.
Multiply both by the nominal frequency to get Hz and Hz/s.
The results do not depend on the speed of the network frame: see [Speed of the Network Frame](@ref).

## Frequency of the Center of Inertia

The frequency of the center of inertia is a mean of speeds:

```math
\omega_\text{COI} = \frac{\sum_k H_k S_k \omega_k}{\sum_k H_k S_k} \tag{1}
```

``H_k`` is an inertia constant in seconds, and ``S_k`` is the base power of the device.
These devices count:

  - A machine with a `SingleMass` shaft, with its `H`.
  - A machine with a `FiveMassShaft`, with the `H` and the speed of each of its five masses.
  - An inverter with `VirtualInertia`, with ``H = T_a / 2``. Its equation ``T_a \dot{\omega} = \Delta p`` is a swing equation with this inertia.

No other device counts.
Without a device that counts, in the system or in the island, the result is `NaN`.
[`get_islands`](@ref) gives the islands and the times when they changed.
An inverter with a droop or an oscillator has a speed but no inertia in its data, and a grid-following inverter has neither.
An induction motor has an inertia, but its speed is not that of a voltage.
An infinite source has no finite inertia, so the result is the frequency of the units and not that of the source.

A simulation with [`CenterOfInertia`](@ref) uses this mean as the speed of its network frame: see [Center of inertia](@ref).

A unit leaves the sums when it trips.
Without a bus number, the sums have all the units of the system, also if it has islands.
With a bus number, they have only the units with a path of branches to that bus.

## Frequency of a Bus

Each call solves the network again for one bus, which is fast.
A loop over all the buses of a large system is not: at some thousand buses it can take minutes.

The frequency of a bus comes from the frequency divider of Milano and Ortega [1]:

```math
\begin{align}
\omega_B &= 1 + D (\omega_G - 1) \tag{2a} \\
D &= -(B_{BB} + B_{B0})^{-1} B_{BG} \tag{2b}
\end{align}
```

``\omega_G`` has the known speeds.
``B_{BB}`` has the series susceptances of the branches, ``x / (r^2 + x^2)``.
``B_{BG}`` and ``B_{B0}`` have the susceptances between each bus and the internal voltages that turn at the speeds ``\omega_G``.
The formula is the derivative of the bus voltages as a function of these internal voltages, with all magnitudes at 1 per unit and without the currents of loads.

The matrices here have no shunts and no tap ratios, so each row of ``D`` adds up to one.
With one speed in the network, all the buses have this speed.
This is a difference from the paper, which uses the standard admittance matrix of the network, with its shunts.
The true weights of the speeds, ``\text{Re}(D_k e_k / v)`` in [Error of the formula](@ref), add up to one for each network, also with shunts.
A branch without reactance has no susceptance, so it counts as open.

### Devices

| Device                                                                                                       | Speed                            | Reactance                       |
|:------------------------------------------------------------------------------------------------------------ |:-------------------------------- |:------------------------------- |
| Machine with subtransient data                                                                               | Rotor                            | ``(x''_d + x''_q) / 2``         |
| `OneDOneQMachine`, `BaseMachine`                                                                             | Rotor                            | ``(x'_d + x'_q) / 2``, ``x'_d`` |
| `VirtualInertia`, `ActivePowerDroop` or `ActiveVirtualOscillator`, with `VoltageModeControl` and `LCLFilter` | Outer control                    | ``l_v + l_g``                   |
| `Source`                                                                                                     | 1                                | Its internal impedance          |
| `PeriodicVariableSource`                                                                                     | Derivative of its internal angle | Its internal impedance          |

The paper has only the machines.
The other rows apply its equations to the other devices that hold a voltage at a known speed.
The control of a grid-forming inverter holds the voltage of its capacitor behind the virtual impedance, so the reactance to the bus is the virtual one plus that of the grid side.

Grid-following inverters, renewable plants, motors and loads have no part in the formula.
They have no voltage with a speed of its own: their currents follow the voltage of the bus, and a PLL measures the frequency but does not set it.
Their buses get the frequency from the rest of the network.
While an island has only such units, the frequency of its buses is the derivative of the voltage angle.
It needs all the steps of the solver, so it is `NaN` after a run with `saveat`, with a warning.

For any other model, the functions for a bus give a warning, because they do not know if it holds a voltage.
To give a new model a weight, add a method of `PowerSimulationsDynamics._internal_impedance` with the impedance between its internal voltage and its bus, and a method of `PowerSimulationsDynamics.compute_frequency` with the speed of this voltage.
A model whose current follows the voltage needs a method of `_internal_impedance` that returns `nothing`.

### Error of the formula

The formula gives the slow part of the frequency.
It differs from the derivative of the voltage angle of the simulation in three terms:

  - The true weight of a speed is ``\text{Re}(D_k e_k / v)``, for an internal voltage ``e_k`` and a bus voltage ``v``, and the formula takes ``e_k = v``. The error is a part of the difference between the speeds.
  - The internal voltage of a machine turns in its rotor while the rotor fluxes change. The formula takes the speed of the rotor.
  - The currents of loads change the angles while they change.

These are the largest differences at the buses of a 9-bus system, against the derivatives of the voltage angle.
The rate has the largest value of the angle next to the error.

| Case                                              | Time after the event | Frequency            | Rate of change        |
|:------------------------------------------------- |:-------------------- |:-------------------- |:--------------------- |
| Trip of a line, static lines                      | 2 ms to 0.1 s        | 9.8e-4 pu (0.06 Hz)  | 0.057 pu/s of 0.052   |
|                                                   | 0.1 s to 3 s         | 1.4e-4 pu (0.008 Hz) | 0.0013 pu/s of 0.0068 |
| The same with one dynamic line                    | 2 ms to 0.1 s        | 3.0e-2 pu (1.8 Hz)   | 34 pu/s of 34         |
|                                                   | 0.1 s to 3 s         | 1.4e-4 pu (0.008 Hz) | 0.0013 pu/s of 0.0068 |
| Split into islands, two machines 60 degrees apart | 2 ms to 0.1 s        | 6.0e-3 pu (0.4 Hz)   | 0.36 pu/s of 0.31     |
|                                                   | 0.1 s to 0.5 s       | 1.1e-3 pu (0.06 Hz)  | 0.012 pu/s of 0.031   |

After the trip of the line, the speeds had a deviation of up to 1.2e-2 per unit (0.7 Hz).

In the first 0.1 s, the rotor fluxes change fast, and the current of a dynamic line has a component that decays and turns the angle of the voltage.
The formula has neither.
With a dynamic line, the difference in the first 2 ms is much larger still.

Do not use the rate of change of a bus, for example to compare it with a limit, in these cases:

  - In the first 0.1 s after an event. The error can be larger than the rate.
  - Where the machines of an island are far apart in angle. At 60 degrees, the error is more than a third of the largest rate, also after 0.1 s.

[`get_coi_rocof_series`](@ref) has none of these errors, because it has no network in it.

### Events and low voltages

The angle of a voltage jumps at an event, and its derivative has a false peak.
The formula has no such peak from a machine or an inverter with `VirtualInertia`, because their speeds are states and do not jump.
The speed of an `ActivePowerDroop` jumps with its reference, and the frequency of the buses then also jumps.
The speed of an `ActiveVirtualOscillator` changes within about 1 ms, so the rate of change has a high peak after an event.

  - After a [`BranchTrip`](@ref), a [`BranchImpedanceChange`](@ref), a [`NetworkSwitch`](@ref) or a [`GeneratorTrip`](@ref), the formula uses the new network. The frequency of a bus can then jump, because its distance to each machine changed.
  - At the time of an event, the result is the value before it. With `unique_timestamps = false`, the result has both values, as for the other series.
  - A rate of change uses only points on one side of an event, so a jump gives no peak.
  - A fault or a load is a shunt and does not change the weights.
  - While the voltage of the bus is below 0.3 per unit, the frequency and its rate of change are `NaN`. The angle of such a small voltage does not define a frequency. The limit is a choice of this package.
  - A bus without a path of branches to a source or a motor gives `NaN`.

## Reference

[1] F. Milano and A. Ortega, "Frequency Divider," *IEEE Transactions on Power Systems*, vol. 32, no. 2, pp. 1493-1501, 2017, [doi:10.1109/TPWRS.2016.2569563](https://doi.org/10.1109/TPWRS.2016.2569563).
