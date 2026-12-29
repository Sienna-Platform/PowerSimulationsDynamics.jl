# Islands

A trip can split the network into islands.
After each event the simulation finds the islands from its network, and all of them stay in the same run.
[`get_islands`](@ref) gives their buses and the times when they changed:

```julia
get_islands(results)
# [(time = 0.0, islands = [[1, 2, 3, 4]]), (time = 1.0, islands = [[1, 2], [3, 4]])]
```

The units that are connected to an island decide what happens in it:

| Units in the island                                      | Result                                                                                                                                   |
|:-------------------------------------------------------- |:---------------------------------------------------------------------------------------------------------------------------------------- |
| An infinite source, a machine or a grid-forming inverter | The island works as a system of its own.                                                                                                 |
| Only grid-following inverters                            | The run goes on with a warning. Nothing holds the frequency, so the voltage and the frequency can go to values that no real network has. |
| None, or only motors, active loads and `CSVGN1`          | The island is dead: the run goes on with a warning, and the voltage is zero.                                                             |
| One unit whose current is a state, without a load        | The run stops, because the current has no path. Trip the unit at the same time with a [`GeneratorTrip`](@ref).                           |

Each warning and each error names the island and its buses.
For a model of your own without a method of `PowerSimulationsDynamics._internal_impedance`, there is no warning, and its island is never dead.

## Dead Islands

The simulation decides from the network and its devices at each event, not from the value of the voltage.
In a dead island, all voltages, currents and powers are zero from the event on.
The energy of capacitances, dynamic lines and motors is lost at once.
The warning names the buses, the motors that stop and the units that go off.

When the island connects again:

| Device                                                  | After the connection                                                  |
|:------------------------------------------------------- |:--------------------------------------------------------------------- |
| Static loads and `DynamicExponentialLoad`               | They come back. A `DynamicExponentialLoad` keeps its recovery states. |
| Motors without a constant load torque, `C = 0`          | They start from standstill.                                           |
| Motors with `C` other than 0, active loads and `CSVGN1` | They stay off, as after a [`GeneratorTrip`](@ref).                    |
| Units with a [`GeneratorTrip`](@ref) before             | They stay off.                                                        |

In the model, a constant torque at standstill would turn a motor backwards, so this motor does not start.
The model of an active load has no start.

An event on a device or a bus of a dead island has no effect there, and it gives a warning.
Its change counts when the island connects again, but that of a [`PerturbState`](@ref) does not.

A capacitance starts without charge after the connection.
If one of the connected buses has a constant power or constant current load, all their capacitances start at the voltage of the nearest live bus, because these loads have no solution at zero voltage.

[`small_signal_analysis`](@ref) with an `operating_point` after the split gives the modes of the live islands.
Each differential state of a dead island adds a stable mode of its own.

## Results and Limits

  - **Frequency.** [`get_coi_frequency_series`](@ref) with a bus number gives the frequency of the island of that bus. [`get_frequency_series`](@ref) gives the frequency of a bus, also with only grid-following inverters. Both are `NaN` in a dead island.
  - **Connection.** A [`BranchImpedanceChange`](@ref) with multiplier 1.0 can connect two islands again. The simulation has no synchronism check, so it connects them at any difference. A warning gives the voltages of the two buses, and the differences of their angles and frequencies before the connection.
  - **Start.** A system can have several islands at the start. An island with loads and no unit gives an error before the power flow.
  - **Speed.** All the islands have the same network frame, so the solver needs more steps after a split: see [Speed of the Network Frame](@ref).
  - **Not supported.** The simulation does not trip a unit or a load of a live island on its own.
