# Read the Results

Read the results of a run with [`read_results`](@ref):

```julia
results = read_results(sim)
```

The functions below take these [`SimulationResults`](@ref), and some take the simulation.

## Show initial conditions

The function [`show_states_initial_value`](@ref)`(results)` can be used to display the initial condition of the voltages and dynamic states of each dynamic component.

## Show final values

The function [`show_states_final_value`](@ref)`(sim)` displays the voltages and the states at the end of the run, in the same format.
It takes the simulation and not the results, because the results can leave out the end of the run with the option `saveat`.
The states of a unit that tripped are zero.
[`get_final_operating_point`](@ref)`(sim)` returns the same values as a vector, for the [small signal analysis](@ref "After a Run").

## Explore bus voltages

The function [`get_voltage_magnitude_series`](@ref)`(results, BusNumber)` can be used to obtain the voltage magnitude time series of the specified bus. Similarly, [`get_voltage_angle_series`](@ref)`(results, BusNumber)` can be used to obtain the voltage angle time series of the specified bus.

## Explore output currents

The functions [`get_real_current_series`](@ref)`(results, "DeviceName")` and [`get_imaginary_current_series`](@ref)`(results, "DeviceName")` can be used to obtain the output current time series of the specified device.

## Explore output power

The functions [`get_activepower_series`](@ref)`(results, "DeviceName")` and [`get_reactivepower_series`](@ref)`(results, "DeviceName")` can be used to obtain the output power time series of the specified device.

A static load or shunt gives the current and the power that it takes from its bus. A device with a dynamic model, also a load, gives what it adds to the bus.

## Explore branch currents and power

The functions [`get_real_current_branch_flow`](@ref)`(results, "BranchName")` and [`get_imaginary_current_branch_flow`](@ref)`(results, "BranchName")` give the current in the series element of a branch.
The functions [`get_activepower_branch_flow`](@ref)`(results, "BranchName", :from)` and [`get_reactivepower_branch_flow`](@ref)`(results, "BranchName", :from)` give the power that enters it at one end, `:from` or `:to`.
The flows do not include the line charging.

After a [`NetworkSwitch`](@ref), the flows follow the new network: see [Branches After a NetworkSwitch](@ref).

## Explore frequencies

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

See [Frequency Results](@ref) for the equations and the limits.

## Explore dynamic states

The function [`get_state_series`](@ref)`(results, ("DeviceName", :StateSymbol))` can be used to obtain the specified state time series of the specified device.

## Explore reference setpoints

The function [`get_setpoints`](@ref)`(sim)` can be used to obtain the reference setpoints of each dynamic device. **Note:** If a setpoint was changed via a perturbation, this function will return the modified setpoint.

For the differences from version 0.16, see [Changes from 0.16](@ref).
