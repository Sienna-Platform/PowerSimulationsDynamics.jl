# Perturbations

Perturbations are used to alter the system from its steady state operation. If a Simulation is properly initialized, all states will remain fixed in their initial condition if no perturbation is applied to the system.

See [Apply Perturbations](@ref) for an example of each one.

## List of Perturbations

  - [`NetworkSwitch`](@ref): allows to modify directly the admittance matrix, `Ybus`, used in the Simulation.
  - [`BranchTrip`](@ref): completely disconnects a branch from the system.
  - [`BranchImpedanceChange`](@ref): change the impedance of a branch by a user defined multiplier.
  - [`BusFault`](@ref): connects a three-phase fault to a bus and removes it at the clearing time.
  - [`GeneratorTrip`](@ref): allows to disconnect a Dynamic Generation unit from the system.
  - [`ControlReferenceChange`](@ref): allows to change the reference setpoint provided by a generator/inverter.
  - [`LoadChange`](@ref): allows to change one term of the active or reactive power of a load.
  - [`LoadTrip`](@ref): allows the user to disconnect a load from the system.
  - [`SourceBusVoltageChange`](@ref): allows to change the reference setpoint provided by a voltage source.
  - [`InputSignal`](@ref): adds a function of time to a control signal of a generator/inverter.
  - [`StateEvent`](@ref): starts one of the perturbations above when a condition becomes true, such as a low voltage. See [Start a Perturbation from a Condition](@ref).

## Signals of a Load

A [`LoadChange`](@ref) changes one term of a load.

The signal names the term that changes, and the other terms of the load keep their value:

| Load                                                                     | Signals for the active power                            | Signals for the reactive power                          |
|:------------------------------------------------------------------------ |:------------------------------------------------------- |:------------------------------------------------------- |
| `StandardLoad`, `InterruptibleStandardLoad`                              | `:P_ref_power`, `:P_ref_current` and `:P_ref_impedance` | `:Q_ref_power`, `:Q_ref_current` and `:Q_ref_impedance` |
| `PowerLoad`, `InterruptiblePowerLoad`, `ShiftablePowerLoad`, `MotorLoad` | `:P_ref_power`                                          | `:Q_ref_power`                                          |
| `ExponentialLoad`                                                        | `:P_ref_power`                                          | `:Q_ref_power`                                          |

A signal that the load does not have is an error, and it lists the signals of the load.
