# Changes from 0.16

This page is for users with scripts for version 0.16.
It has two parts: what to edit in a script, and which calls now give other results.

## Edit Your Script

### System Data

This version needs the next major version of `PowerSystems.jl`, which has other names and units.
A generator changes in this way:

**0.16**

```julia
gen = DynamicGenerator(;
    name = "generator-102-1",
    ω_ref = 1.0,
    machine = BaseMachine(0.0, 0.2995, 0.7087),
    shaft = SingleMass(3.148, 2.0),
    avr = AVRFixed(0.0),
    prime_mover = TGFixed(1.0),
    pss = PSSFixed(0.0),
)
```

**Now**

```julia
gen = DynamicGenerator(;
    name = "generator-102-1",
    frequency_ref = 60.0, # Hz
    synchronous_machine_dynamics = BaseMachine(0.0, 0.2995, 0.7087),
    shaft = SingleMass(3.148, 2.0),
    excitation_system_dynamics = AVRFixed(0.0),
    turbine_governor_dynamics = TGFixed(1.0),
    power_system_stabilizer_dynamics = PSSFixed(0.0),
)
```

The getters and setters follow the new names, for example `get_excitation_system_dynamics` for `get_avr`.
Look at the units of the frequencies: a value in the old unit can give wrong results without an error.
`frequency_ref` is the frequency of the `System`, so it is 50.0 in a system of 50 Hz.

| 0.16                                                      | Now                                                                             |
|:--------------------------------------------------------- |:------------------------------------------------------------------------------- |
| `ω_ref = 1.0`, per unit                                   | `frequency_ref = 60.0`, Hz                                                      |
| `DynamicInverter(; outer_control = OuterControl(a, r))`   | `DynamicInverter(; active_power_control = a, reactive_power_control = r)`       |
| `DynamicInverter(; freq_estimator)`                       | `DynamicInverter(; reference_frame_rotation)`                                   |
| `VirtualInertia(; kω)`                                    | `VirtualInertia(; k_frequency)`                                                 |
| `ReactivePowerDroop(; ωf = 1000.0)`, rad/s                | `ReactivePowerDroop(; reactive_power_filter_frequency = 1000.0 / (2π))`, Hz     |
| `ActivePowerDroop(; ωz)` and `ActivePowerPI(; ωz)`, rad/s | `active_power_filter_frequency`, Hz                                             |
| `VoltageModeControl(; ωad)`, rad/s                        | `active_damping_filter_frequency`, Hz                                           |
| `FixedFrequency(; frequency = 1.0)`, per unit             | `FixedFrequency(; frequency = 60.0)`, Hz                                        |
| `KauraPLL(; ω_lp)` and `ReducedOrderPLL(; ω_lp)`, rad/s   | `frequency_lp`, Hz                                                              |
| `Source(; active_power, reactive_power)`                  | `Source(; active_power_setpoint, reactive_power_setpoint, input_basis = u"CU")` |
| `set_active_power!(load, 0.5)`                            | `set_active_power!(load, 0.5 * u"SU")`, with the unit                           |
| `set_magnitude!(bus, 1.05)`                               | `set_voltage_setpoint!(bus, 1.05)`                                              |
| `to_json(sys, file)`                                      | `to_file(sys, file)`                                                            |
| `ThermalStandard(; active_power, reactive_power)`         | `ThermalStandard(; active_power_setpoint, reactive_power_setpoint)`             |
| `ExponentialLoad(; α, β)`                                 | `ExponentialLoad(; alpha, beta)`                                                |
| `DynamicInverter(; limiter)`                              | `DynamicInverter(; current_limitation)`                                         |
| `ReactivePowerPI(; ωf)`, rad/s                            | `reactive_power_filter_frequency`, Hz                                           |
| `ActiveVirtualOscillator(; ψ)`                            | `ActiveVirtualOscillator(; psi)`                                                |
| `HydroTurbineGov(; R, r)`                                 | `HydroTurbineGov(; R_BIG, R_SMALL)`                                             |
| `TGTypeII(; τ_limits)`                                    | `TGTypeII(; tau_limits)`                                                        |
| `ST8C(; θ_p)`                                             | `ST8C(; theta_p)`                                                               |
| `PSSSimple(; K_ω)`                                        | `PSSSimple(; K_frequency)`                                                      |
| `τ_ref` of the induction motors                           | `torque_ref`                                                                    |
| `V_Flag = 1`, also other flags of plant controls and DERA | `V_Flag = true`                                                                 |
| `is_filter_differential = 1` of an active load            | `is_filter_differential = true`                                                 |

`Transformer2W`, `TapTransformer` and `PhaseShiftingTransformer` are now one type.
Write `BranchTrip(1.0, TwoWindingTransformer, name)` for the trip of each of them.

The solver packages also changed.
`OrdinaryDiffEq` exports `Rodas5P`, and the other Rosenbrock solvers, such as `Rodas4`, need `using OrdinaryDiffEqRosenbrock`.
Write `autodiff = AutoFiniteDiff()` instead of `autodiff = false`.

Use `using PowerSystems: @u_str` for the units: `u"SU"` is per unit on the system base, and `u"CU"` on the base of the component.

If the reference bus has only a `Source`, set the voltage of the bus for the power flow:

```julia
set_voltage_setpoint!(ref_bus, 1.02)
```

A bus no longer stores a solved voltage.
Read the voltages at the start from the simulation:

**0.16**

```julia
sim = Simulation!(ResidualModel, sys, pwd(), (0.0, 20.0))
V = get_magnitude(get_component(ACBus, sys, "BUS 2"))
```

**Now**

```julia
sim = Simulation!(ResidualModel, sys, pwd(), (0.0, 20.0))
V = read_initial_conditions(sim)["Vm"][102]
```

### Dynamic Lines

Give the names of the lines to the [`Simulation`](@ref).
The system does not change.
A [`BranchTrip`](@ref) or a [`BranchImpedanceChange`](@ref) of a dynamic line is an error, as in 0.16.

**0.16**

```julia
line = DynamicBranch(get_component(Line, sys, "BUS 2-BUS 3-i_1"))
add_component!(sys, line)
sim = Simulation(ResidualModel, sys, pwd(), (0.0, 20.0))
```

**Now**

```julia
sim = Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0);
    dynamic_branches = ["BUS 2-BUS 3-i_1"],
)
```

`all_lines_dynamic` and `all_branches_dynamic` still work.
Only lines have a dynamic model, so another branch gives an error.
See [Dynamic Branches](@ref).

### Impedance of a Branch

The multiplier of a [`BranchImpedanceChange`](@ref) now multiplies the series impedance, as its name says.
In 0.16 it changed the admittance, so 2.0 halved the impedance.
Both calls halve it:

**0.16**

```julia
change = BranchImpedanceChange(1.0, Line, "BUS 1-BUS 3-i_1", 2.0)
```

**Now**

```julia
change = BranchImpedanceChange(1.0, Line, "BUS 1-BUS 3-i_1", 0.5)
```

To repeat a run of 0.16 with the multiplier `m`, use `1 / m` for `m > 1`, and `1 / (2 - m)` for `m < 1`.
The line charging differs: 0.16 changed it too, and now it stays the same.
A multiplier of zero is an error.

### Options of `execute!`

An option that [`execute!`](@ref) does not know is now an `ArgumentError`.
0.16 ignored it without a message.
Give an option of one solver to the solver:

**0.16**

```julia
execute!(sim, IDA(); linear_solver = :KLU) # had no effect
```

**Now**

```julia
execute!(sim, IDA(; linear_solver = :KLU))
```

`gamma`, `beta1`, `beta2`, `qmin`, `qmax`, `qsteady_min`, `qsteady_max` and `qoldinit` are no longer accepted, and `calculate_errors` is now `calculate_error`.
`save_idxs` is not accepted either: with it, the result functions of 0.16 returned other states.

## Same Call, Other Results

### Start of the Simulation

  - [`Simulation`](@ref) solves the power flow, and the `System` does not change. If the power flow does not converge, the build fails.
  - The angle of the reference bus is zero, because a bus of the new `PowerSystems.jl` has no angle. 0.16 took it from the bus record, so all the angles move by that value. A [`SourceBusVoltageChange`](@ref) of `:θ_ref` sets an absolute angle: subtract the angle of the bus record from its value to get the same step. With your own `power_flow`, the angles are those of its solution.
  - A start outside a limit of a device stops the build. The error names the device, the variable, its value and the limits. For most models, 0.16 wrote an error to the log and continued, although this point is not a steady state. Change the operating point or the limits: see [Limiters](@ref).
  - A load that depends on the voltage gives a warning. The power flow holds it at constant power, as in 0.16. To use the model of the load, see [Loads in the power flow](@ref).
  - A `SynchronousCondenser` can have a dynamic model, and it starts with its `active_power_losses`. In 0.16 the build failed. A `HydroPumpTurbine` starts with its `active_power_pump_setpoint`.
  - If a dynamic model has another base power than its unit, the log of the simulation names it, with both values. The per unit values of a model are on the base power of the model.
  - A dynamic device and a dynamic branch cannot have the same name.
  - Two parts of a unit cannot have a state with the same name. In 0.16 a unit with `ST8C` and `DEGOV` used one place in the state vector for a state of each, so the results were wrong.
  - The states `:x_a1`, `:x_a2` and `:x_a3` of a `DEGOV` are now `:x_act1`, `:x_act2` and `:x_act3`, because `ST8C` has the old names.
  - With several units at the reference bus, [`ReferenceBus`](@ref) uses the largest one. 0.16 used the smallest.
  - A generator that is available but not `ONLINE` is not part of the dynamics, and a warning names it.
  - `InterruptiblePowerLoad`, `InterruptibleStandardLoad`, `ShiftablePowerLoad`, `MotorLoad` and `SwitchedAdmittance` are now part of the dynamics. 0.16 left them out.
  - An HVDC line has no model, as in 0.16. If it has a flow, the start is not the power flow, and a warning now names the line.
  - With a voltage source at any bus, the network frame has constant speed. 0.16 looked only at the reference bus.
  - A perturbation must be later than the start of the simulation, or the build fails.

### Changes and Trips

  - [`LoadChange`](@ref) sets the new value, also after an earlier change. The reactive power is correct for a load with its own base power.
  - A second [`BranchTrip`](@ref) of the same branch changes nothing.
  - A [`LoadTrip`](@ref) does not change the `System`, and leaves the other `ExponentialLoad` of the bus in place.
  - A [`LoadChange`](@ref) or a [`LoadTrip`](@ref) of a load with a dynamic model is an error. Use a [`GeneratorTrip`](@ref) of the model.
  - A [`LoadChange`](@ref) or a [`LoadTrip`](@ref) of an unavailable load has no effect.
  - A [`BranchTrip`](@ref) of a transformer with two windings works. In 0.16 the run stopped with an error. A trip of a `ThreeWindingTransformer` stops the build.
  - A [`GeneratorTrip`](@ref) also disconnects a `PeriodicVariableSource` and an `AggregateDistributedGenerationA`.

### Results

  - The flows of the branches follow the tap, the phase shift, the trips and the impedance changes.
  - The series of torque, voltages, loads and sources follow the changes of their references and their trips. 0.16 used the values of the start.
  - The series of a unit are zero after its trip.
  - The mechanical torque of `DEGOV` and `DEGOV1` includes the delay of the engine, and that of `WPIDHY` the limits of the gate and the power.
  - The output current of a `RenewableEnergyConverterTypeA` with an `RLFilter`, and the field current of the round rotor and salient pole machines, had errors that are corrected.
  - The damping of a state in [`small_signal_analysis`](@ref) is that of the mode in which the state takes part the most.
  - A run does not change the initial conditions of the simulation.
  - The states follow the names of the units, and of the dynamic lines. In 0.16 the order could change between sessions, so do not use a saved vector of 0.16 as `initial_conditions`.

### Solver

  - Your own `tstops` and `callback` add to the perturbations. In 0.16 they replaced them, so the perturbations did not act.
  - A state approaches a non-windup limit with a short time constant, and the output stays within the limits: see [Limiters](@ref).

### Corrected Models

These corrections change the results of the model, or its start:

| Model                                                                                        | Correction                                                                                                                           |
|:-------------------------------------------------------------------------------------------- |:------------------------------------------------------------------------------------------------------------------------------------ |
| `AndersonFouadMachine`, `SimpleAFMachine`                                                    | The current of the d axis had the wrong sign in the equation of the field voltage                                                    |
| `RoundRotorQuadratic`, `SalientPoleQuadratic`, `ESAC1A`, `EXAC1`                             | The quadratic saturation is zero below its first point                                                                               |
| `RoundRotorQuadratic`, `RoundRotorExponential`, `SalientPoleExponential`                     | The start finds the rotor angle in all quadrants                                                                                     |
| `EXAC1`, `ESAC1A`, `ESST1A`, `EXST1`, `ST6B`, `ST8C`                                         | They get the field current from all machines. In 0.16 it was zero, except with the round rotor and salient pole machines             |
| `ST6B`                                                                                       | The field current limiter uses `I_lr` from the data. 0.16 replaced it                                                                |
| `PIDGOV`, `WPIDHY`                                                                           | The speed error is relative to the reference                                                                                         |
| `DEGOV1`, `PIDGOV`, `WPIDHY`                                                                 | They measure the electrical power at the terminals. 0.16 used the electrical torque of the evaluation before                         |
| `PSS2A`, `PSS2B`, `PSS2C`                                                                    | With `T7 = 0`, the second input acts                                                                                                 |
| `PSS2C`                                                                                      | Only a step that the solver accepts turns the output on or off                                                                       |
| `IEEEST`, `PSS2A`, `PSS2B`, `PSS2C`                                                          | The input code 3 and the output switch of `PSS2C` use the electrical power at the terminals. 0.16 used the electrical torque         |
| `IEEEST`                                                                                     | With the input code 3 or 5, the washout starts at rest                                                                               |
| `IEEEST`                                                                                     | The input code 3 is on the base power of the unit. 0.16 used that of the system: undo a correction of `Ks` that you made for this    |
| `PSSFixed`                                                                                   | A `V_pss` that is not zero is part of the start                                                                                      |
| `ESAC1A`                                                                                     | With `Tr = 0`, the voltage sensor has no lag                                                                                         |
| `ESAC1A`                                                                                     | `Tc` without `Tb` is an error                                                                                                        |
| `EXAC1`                                                                                      | `Tc` without `Tb` is an error. 0.16 ignored `Tc`                                                                                     |
| `ST8C`                                                                                       | With `SW1_Flag = 0`, the source is the terminal of the unit. 0.16 used the constant source                                           |
| `ST8C`                                                                                       | The second source follows the current of the terminal, with `K_i2`                                                                   |
| `RenewableEnergyConverterTypeA`, `RenewableEnergyVoltageConverterTypeA`                      | The rate limits `Rrpwr` and `Iqr_lims` are in per unit per second, and LVPL limits the state of the active current                   |
| `RenewableEnergyConverterTypeA`                                                              | At low voltage, the gain of the active current goes from 0 to 1                                                                      |
| `RECurrentControlB`                                                                          | With `V_ref0 = 0`, each start uses its own voltage. With `V_ref0` outside the dead band, the unit starts at the power flow           |
| `RECurrentControlB`                                                                          | With priority for the active current, a negative command no longer reduces the limit of the reactive current                         |
| `ReactiveRenewableControllerAB`                                                              | The line drop compensation uses `X_c`, and the start includes `T_ft`, `R_c`, `X_c` and `K_c`                                         |
| `ActiveVirtualOscillator`                                                                    | The droop is relative to `frequency_ref`                                                                                             |
| `ActiveConstantPowerLoad`                                                                    | The speed of the PLL is relative to the nominal frequency                                                                            |
| `LCLFilter` with `ext["is_filter_differential"] = 0`, `SimplifiedSingleCageInductionMachine` | Without differential equations, the reactances are those of the nominal frequency, as in a static line                               |
| `AggregateDistributedGenerationA`                                                            | The current has the correct direction for all voltage angles, and the power control with `Freq_Flag = 1` follows the published model |
| `AggregateDistributedGenerationA`, `CSVGN1`                                                  | They add their current to that of the other devices at the bus                                                                       |
| `PeriodicVariableSource`                                                                     | The voltage uses its own frequencies                                                                                                 |
| Transformers with a phase shift                                                              | The network uses the admittance matrix. 0.16 used its transpose                                                                      |
| `CSVGN1`, `ExponentialLoad`, sources, motors, `ActiveConstantPowerLoad`                      | The base power of the device can be different from that of the system                                                                |
| All units with a dynamic model                                                               | The base power of the unit can be different from that of its model. 0.16 then started at another power                               |
