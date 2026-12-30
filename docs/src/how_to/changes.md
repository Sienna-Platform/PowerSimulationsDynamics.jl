# Changes from 0.16

This page is for users with scripts for version 0.16.
It has three parts: what to edit in a script, which calls now give other results, and what is new.
All the names that 0.16 exports are still here.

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
`all_branches_dynamic` gives an error if a branch has no dynamic model.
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

### Signals of a Load Change

A [`LoadChange`](@ref) has no signals `:P_ref` and `:Q_ref` any more.
They changed the impedance term of a `StandardLoad`, and the power of the other loads.
Write the term that you want to change:

| Load              | 0.16               | Now                                    |
|:----------------- |:------------------ |:-------------------------------------- |
| `StandardLoad`    | `:P_ref`, `:Q_ref` | `:P_ref_impedance`, `:Q_ref_impedance` |
| `PowerLoad`       | `:P_ref`, `:Q_ref` | `:P_ref_power`, `:Q_ref_power`         |
| `ExponentialLoad` | `:P_ref`, `:Q_ref` | `:P_ref_power`, `:Q_ref_power`         |

A `StandardLoad` also has `:P_ref_power`, `:Q_ref_power`, `:P_ref_current` and `:Q_ref_current`.
The other terms of the load keep their value.
The signals `:P_ref` and `:Q_ref` of a [`ControlReferenceChange`](@ref) stay the same.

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

### Damping of the Modes

The results of [`small_signal_analysis`](@ref) have accessors, such as [`get_eigenvalues`](@ref), and the damping has one entry for each mode, not one for each state:

**0.16**

```julia
sm = small_signal_analysis(sim)
sm.damping["generator-102-1"][:ω]
```

**Now**

```julia
sm = small_signal_analysis(sim)
mode = argmin(mode -> mode.damping, get_damping(sm))
mode.eigenvalue, mode.damping, mode.state
```

A keyword that [`small_signal_analysis`](@ref) does not know is an error.

### Dense Jacobian

A keyword of [`get_jacobian`](@ref) replaces the number of loops:

**0.16**

```julia
jacobian = get_jacobian(ResidualModel, sys, 0)
```

**Now**

```julia
jacobian = get_jacobian(ResidualModel, sys; sparse_jacobian = false)
```

## Same Call, Other Results

### Solver and Events

  - The default tolerances of `execute!` are `abstol = 1e-6` and `reltol = 1e-6`. 0.16 used those of the solver, usually `1e-6` and `1e-3`. The results are more accurate, and a run can take more steps. To get the old value, pass `reltol = 1e-3`.
  - The solver starts again at each perturbation, and the voltages are solved again. The results have two points at that time, before and after: see [What happens at the time of a perturbation](@ref).
  - Your own `tstops` and `callback` add to the perturbations. In 0.16 they replaced them, so the perturbations did not act.
  - A perturbation must be later than the start of the simulation, or the build fails. One after the end gives a warning.
  - A state approaches a non-windup limit with a short time constant, and the output stays within the limits: see [Limiters](@ref).
  - After an error in the solver, `read_results` gives the results up to the error.

### Start of the Simulation

  - A start outside a limit of a device stops the build. The error names the device, the variable, its value and the limits. For most models, 0.16 wrote an error to the log and continued, although this point is not a steady state. Change the operating point or the limits: see [Limiters](@ref).
  - A load that depends on the voltage gives a warning. The power flow holds it at constant power, as in 0.16. To use the model of the load, see [Loads in the power flow](@ref).
  - `InterruptiblePowerLoad`, `InterruptibleStandardLoad`, `ShiftablePowerLoad` and `MotorLoad` are now part of the dynamics. 0.16 left them out. A load without a model gives an error.
  - A `SwitchedAdmittance` is now part of the dynamics, as a constant admittance. 0.16 left it out.
  - An HVDC line has no model, as in 0.16. If it has a flow, the start is not the power flow, and a warning now names the line.
  - A `SynchronousCondenser` can have a dynamic model, and it starts with its `active_power_losses`. In 0.16 the build failed. A `HydroPumpTurbine` starts with its `active_power_pump_setpoint`.
  - If a dynamic model has another base power than its unit, the log of the simulation names it, with both values. The per unit values of a model are on the base power of the model.
  - A dynamic device and a dynamic branch cannot have the same name.
  - Two parts of a unit cannot have a state with the same name. In 0.16 a unit with `ST8C` and `DEGOV` used one place in the state vector for a state of each, so the results were wrong.
  - The states `:x_a1`, `:x_a2` and `:x_a3` of a `DEGOV` are now `:x_act1`, `:x_act2` and `:x_act3`, because `ST8C` has the old names.
  - The angle of the reference bus is zero, because a bus of the new `PowerSystems.jl` has no angle. 0.16 took it from the bus record, so all the angles move by that value. A [`SourceBusVoltageChange`](@ref) of `:θ_ref` sets an absolute angle: subtract the angle of the bus record from its value to get the same step. With your own `power_flow`, the angles are those of its solution.
  - A generator that is available but not `ONLINE` is not part of the dynamics, and a warning names it.

### Frequency of the Network

  - With a voltage source at any bus, the network frame has constant speed. 0.16 looked only at the reference bus.
  - With several units at the reference bus, [`ReferenceBus`](@ref) uses the largest one. 0.16 used the smallest.
  - The entry `"is_not_reference"` in the `ext` of an `ActivePowerDroop` or an `ActiveVirtualOscillator` has no effect. 0.16 kept the angle of the unit constant with the value 0.
  - A dynamic line uses the speed of the network frame in its equations. 0.16 used the nominal speed.

### States

A result file or an index into the state vector can change, because some models have more states:

| Model                             | New states           | Reason                                                       |
|:--------------------------------- |:-------------------- |:------------------------------------------------------------ |
| `RenewableEnergyConverterTypeA`   | `:Vr_lag`, `:Vi_lag` | [Lag of the Voltage](@ref), so a run continues after a fault |
| `AggregateDistributedGenerationA` | `:θ_lag`             | [Lag of the Voltage](@ref)                                   |
| Controls that use the frequency   | `:θ_freq`            | [Measured Frequency of a Bus](@ref)                          |

In an `AggregateDistributedGenerationA` with `Freq_Flag = 1`, `:θ_freq` replaces `:Fmeas`.
The states `:x_a1`, `:x_a2` and `:x_a3` of a `DEGOV` are now `:x_act1`, `:x_act2` and `:x_act3`, because `ST8C` has the old names.
Use [`get_state_series`](@ref) or [`get_state_index`](@ref) with the name of the state, not a number.

The states follow the names of the units, and then the names of the dynamic branches.
In 0.16 the order could change between sessions, so do not use a saved vector of 0.16 as `initial_conditions`.

### Changes and Trips

  - [`LoadChange`](@ref) sets the new value, also after an earlier change or a [`LoadTrip`](@ref). The reactive power is correct for a load with its own base power.
  - A second [`BranchTrip`](@ref) or [`LoadTrip`](@ref) of the same component changes nothing.
  - A [`LoadTrip`](@ref) does not change the `System`. In 0.16 the load stayed unavailable, so the next simulation or run started without it.
  - A [`LoadTrip`](@ref) leaves the other `ExponentialLoad` of the bus in place. In 0.16 the next change could act on another load.
  - A [`LoadChange`](@ref) or a [`LoadTrip`](@ref) of a load with a dynamic model is an error. 0.16 changed the static load, and the model stayed. Use a [`GeneratorTrip`](@ref) of the model.
  - A [`LoadChange`](@ref) or a [`LoadTrip`](@ref) of an unavailable load has no effect. In 0.16 the run failed.
  - A [`BranchTrip`](@ref) of a transformer with two windings works. In 0.16 the run stopped with an error. A trip of a `ThreeWindingTransformer` stops the build.
  - A [`GeneratorTrip`](@ref) also disconnects a `PeriodicVariableSource` and an `AggregateDistributedGenerationA`. In 0.16 they stayed connected.
  - A [`NetworkSwitch`](@ref) with a matrix works as before: the matrix must not contain the dynamic branches. A warning names the ones that it contains. A `PowerNetworkMatrices.Ybus` must now contain them.
  - A [`BranchTrip`](@ref) or a [`BranchImpedanceChange`](@ref) after a [`NetworkSwitch`](@ref) starts from the branch in the new network. 0.16 always took the branch of the `System`, so the trip of a branch that was already out gave a wrong network. If the new matrix does not tell the state of the branch, this is an error: see [Branches After a NetworkSwitch](@ref).
  - A [`ControlReferenceChange`](@ref) that has no effect at the start of the simulation gives a warning with the references that act there. 0.16 gave no message. An example is `P_ref` of a unit with `DEGOV`, if its stabilizer does not read `P_ref`.
  - A [`PerturbState`](@ref) of an algebraic state is an error.

### Split Networks

0.16 did not support islands, and it gave no message about them.

  - Each part of a split network that has a source runs as a system of its own. The connection of two islands gives a warning.
  - An island without a source gets zero voltage, and the run goes on with a warning. In 0.16 the equations of its loads were not defined at zero voltage. When it connects again, its loads come back.
  - An island with only grid-following inverters gives a warning, because nothing holds its frequency.
  - An island that has loads and no available unit at the start stops the build. The error names its buses.
  - The simulation ignores a load or unit at a bus out of service, and a warning names it.

See [Islands](@ref).

### Modes and Stability

  - The participation factors of one eigenvalue sum to one. In 0.16 those of one state did, so the state with the largest factor can change.
  - [`small_signal_analysis`](@ref) needs an equilibrium. After a run that changed the system, 0.16 used the old start with the new network, and now this is an error. Build a new simulation, or give the states at the end of a run that ends at rest: `operating_point = get_final_operating_point(sim)`. See [After a Run](@ref).
  - An algebraic variable that is equal to the derivative of a state is part of the analysis. 0.16 left it out, so a unit with an `IEEEST` without its time constants `A3` and `A4`, or an `LCLFilter` with `cf = 0`, had wrong eigenvalues.
  - `stable` ignores eigenvalues below 1e-6 1/s. In 0.16 a zero eigenvalue with a rounding error could make a system unstable.

### Result Functions

  - The current of a dynamic branch is its state. The flows of all branches follow the tap, the phase shift, the trips and the impedance changes: see [Explore branch currents and power](@ref).
  - The flow of a branch follows a [`NetworkSwitch`](@ref) that takes it out, connects it or changes its data, if the new `Ybus` tells it. In 0.16 it stayed as the branch of the `System`. See [Branches After a NetworkSwitch](@ref).
  - The series of torque and voltages follow a [`ControlReferenceChange`](@ref) from its time. 0.16 used one set point for the whole run.
  - The power and the current of a load follow its [`LoadChange`](@ref) and [`LoadTrip`](@ref), and are zero for an unavailable load. 0.16 gave the values of the start.
  - The current of a `Source` follows a [`SourceBusVoltageChange`](@ref). 0.16 used the voltage of the start.
  - The series of a unit are zero after its trip. In 0.16 some of them kept a value.
  - The series of `SCRX`, `ESST1A` and `IEEEST` do not depend on the name of the unit. In 0.16 the name needed the bus number.
  - The torque of `WPIDHY` includes the limits of the gate and the power.
  - The current and the power of a `SalientPoleExponential` had a wrong sign in the flux of the q axis.
  - A run does not change the initial conditions of the simulation. In 0.16 a run of a `ResidualModel` did, so [`read_initial_conditions`](@ref) and [`small_signal_analysis`](@ref) after it used another point.
  - The mechanical torque of `DEGOV` and `DEGOV1` includes the delay of the engine.
  - The output current of a `RenewableEnergyConverterTypeA` with an `RLFilter`, and the field current of the round rotor and salient pole machines, had errors that are corrected.

### Corrected Models

These corrections change the results of the model, or its start:

| Model                                                                                        | Correction                                                                                                                                     |
|:-------------------------------------------------------------------------------------------- |:---------------------------------------------------------------------------------------------------------------------------------------------- |
| `AndersonFouadMachine`, `SimpleAFMachine`                                                    | The current of the d axis had the wrong sign in the equation of the field voltage                                                              |
| `RoundRotorQuadratic`, `SalientPoleQuadratic`, `ESAC1A`, `EXAC1`                             | The quadratic saturation is zero below its first point                                                                                         |
| `RoundRotorQuadratic`, `RoundRotorExponential`, `SalientPoleExponential`                     | The start finds the rotor angle in all quadrants                                                                                               |
| `EXAC1`, `ESAC1A`, `ESST1A`, `EXST1`, `ST6B`, `ST8C`                                         | They get the field current from all machines. In 0.16 it was zero, except with the round rotor and salient pole machines                       |
| `ST6B`                                                                                       | The field current limiter uses `I_lr` from the data. 0.16 replaced it                                                                          |
| `PIDGOV`, `WPIDHY`                                                                           | The speed error is relative to the reference. In 0.16 it was relative to the network frame                                                     |
| `DEGOV1`, `PIDGOV`, `WPIDHY`                                                                 | They measure the electrical power at the terminals. 0.16 used the electrical torque of the evaluation before                                   |
| `IEEEST`, `PSS2A`, `PSS2B`, `PSS2C`                                                          | The input code 3 and the output switch of `PSS2C` use the electrical power at the terminals. 0.16 used the electrical torque                   |
| `PSS2A`, `PSS2B`, `PSS2C`                                                                    | With `T7 = 0`, the second input acts. In 0.16 it was lost                                                                                      |
| `IEEEST`, `PSS2A`, `PSS2B`, `PSS2C`                                                          | The input code 2 measures the frequency of the bus. 0.16 used the speed of the network frame                                                   |
| `IEEEST`                                                                                     | The input code 3 is on the base power of the generator. In 0.16 it was on that of the system. Undo a correction of `Ks` that you made for this |
| `PSSFixed`                                                                                   | A `V_pss` that is not zero is part of the start                                                                                                |
| `RenewableEnergyConverterTypeA`, `RenewableEnergyVoltageConverterTypeA`                      | The rate limits `Rrpwr` and `Iqr_lims` are in per unit per second. In 0.16 they were higher by the factor `1 / T_g`                            |
| `IEEEST`                                                                                     | With the input code 3 or 5, the washout starts at rest, so the unit starts at the power flow                                                   |
| `PSS2C`                                                                                      | Only a step that the solver accepts turns the output on or off. In 0.16 a trial step could do it                                               |
| `ESAC1A`                                                                                     | With `Tr = 0`, the voltage sensor has no lag. In 0.16 it had a lag of 1 s                                                                      |
| `EXAC1`                                                                                      | `Tc` without `Tb` is an error. 0.16 ignored `Tc`                                                                                               |
| `ST8C`                                                                                       | With `SW1_Flag = 0`, the source is the terminal of the unit. 0.16 used the constant source                                                     |
| `RenewableEnergyConverterTypeA`                                                              | At low voltage, the gain of the active current goes from 0 to 1. In 0.16 it went from 0 to -1                                                  |
| `RenewableEnergyConverterTypeA`, `RenewableEnergyVoltageConverterTypeA`                      | With `Lvpl_sw = 1`, LVPL limits the state of the active current. 0.16 limited only the output                                                  |
| `RECurrentControlB`                                                                          | With `V_ref0 = 0`, each start uses its own voltage. With `Simulation!`, 0.16 kept the voltage of the first start                               |
| `RECurrentControlB`                                                                          | With priority for the active current, the limit of the reactive current uses the limited active current                                        |
| `RECurrentControlB`                                                                          | With `V_ref0` outside the dead band, the unit starts at the voltage of the power flow                                                          |
| `RECurrentControlB`                                                                          | With `Q_Flag = 1`, the limits of the reactive current also limit the voltage integrator. In 0.16 it grew during a fault                        |
| `RECurrentControlB`                                                                          | Outside `Vdip_lim`, the integrators and the lags stop. 0.16 ignored `Vdip_lim`. The limits -1 and 2 disable this                               |
| `ReactiveRenewableControllerAB`                                                              | The line drop compensation uses `X_c`. 0.16 used `R_c` in its place                                                                            |
| `ReactiveRenewableControllerAB`                                                              | With `T_ft` above zero, the unit starts at the voltage of the power flow                                                                       |
| `ReactiveRenewableControllerAB`                                                              | The start includes `R_c`, `X_c` and `K_c`. In 0.16 the simulation could start away from the power flow                                         |
| `ReactiveRenewableControllerAB`                                                              | Below `V_frz`, the integrator of the plant control stops. 0.16 ignored `V_frz`                                                                 |
| `ActiveRenewableControllerAB`                                                                | The frequency droop measures the frequency of the bus. 0.16 used the speed of the network frame                                                |
| `ActiveVirtualOscillator`                                                                    | The droop is relative to `frequency_ref`. In 0.16 it was relative to the network frame                                                         |
| `AggregateDistributedGenerationA`                                                            | The current has the correct direction for all voltage angles. The power control with `Freq_Flag = 1` follows the published model               |
| `AggregateDistributedGenerationA`, `CSVGN1`                                                  | They add their current to the bus. In 0.16 they replaced the current of other devices there                                                    |
| `PeriodicVariableSource`                                                                     | The voltage uses its own frequencies. 0.16 used those of the angle                                                                             |
| `PhaseShiftingTransformer`, transformers with a winding group                                | The network uses the admittance matrix. 0.16 used its transpose, which is another matrix with a phase shift                                    |
| `ExponentialLoad`, `CSVGN1`                                                                  | The base power of the device can be different from that of the system. 0.16 then gave wrong values                                             |
| `LCLFilter` with `ext["is_filter_differential"] = 0`, `SimplifiedSingleCageInductionMachine` | Without differential equations, the reactances are those of the nominal frequency, as in a static line                                         |
| `ActiveConstantPowerLoad`                                                                    | The speed of the PLL is relative to the nominal frequency. In 0.16 it was relative to the network frame                                        |
| `Source`, `PeriodicVariableSource`, motors, `ActiveConstantPowerLoad`                        | The base power of the device can be different from that of the system. 0.16 then gave wrong values                                             |
| All units with a dynamic model                                                               | The base power of the unit can be different from that of its model. 0.16 then started at another power                                         |

## New

  - [Dynamic Branches](@ref): two-winding transformers, and buses without capacitance.
  - [`BusFault`](@ref): a three-phase fault with a clearing time, without a new admittance matrix.
  - [Merged Buses](@ref): a line or a closed switch without impedance joins its buses, and the devices at both start and run.
  - [State Events](@ref): a perturbation that starts when a voltage, a current, a power or a state crosses a limit.
  - [`get_state_index`](@ref): the index of a state in the vector of all the states.
  - [`InputSignal`](@ref): a function of time on a control input.
  - [Loss of Synchronism](@ref) and [`critical_clearing_time`](@ref).
  - The keyword `frequencies` of [`small_signal_analysis`](@ref), for the [Modes of a Large System](@ref).
  - [Build a Linear Model](@ref): the matrices of the system with inputs and outputs, and [`frequency_response`](@ref).
  - [`get_final_operating_point`](@ref): the states at the end of a run, to analyze the system [After a Run](@ref). [`show_states_final_value`](@ref) prints them.
  - [`summary_mode_shape`](@ref) for the shape of a mode.
  - [Large Systems](@ref): the option `sparse_jacobian`, and KLU for `IDA`.
  - The first simulation of a session starts in a few seconds in place of about 100 seconds. See [Precompile Workload](@ref).
  - The second simulation of a session starts faster, because systems of all sizes share the compiled Jacobian of a model.
  - Machines with saturated inductances: `GENTPJ` and `GENQEC`. See [Machines](@ref).
  - Exciters `ESST3A`, `ESAC7C`, `ESST4C` and `REXS`, and the [Voltage Compensation](@ref) of the exciters.
  - Governors `GGOV3`, `HYG3`, `HYGOV4` and `HYGOVR`.
  - Models: the converter `RenewableEnergyConverterTypeC` (REGC_C), the electrical control `RECurrentControlD` (REEC_D) with its plant control, the battery plant control, and the grid-forming inverters REGFM_A1 and REGFM_B1 with separate [controls and converter](@ref "Grid-Forming Inverters").
  - The fields `Plant_Flag`, `Ke`, `T_vlag`, `T_freq`, `R_comp` and `X_comp`.
  - `ReactiveRenewableControllerAB`: a constant power factor with `PF_Flag = true`, and a voltage reference from the plant control with `V_Flag = false` and `Q_Flag = true`.
  - [`get_islands`](@ref): the islands of the network, and the times when they changed.
  - [Frequency Results](@ref): the frequency of a bus and of the center of inertia, and their rates of change.
  - [`CenterOfInertia`](@ref) as the frequency reference.
  - The option `power_flow` of [`Simulation`](@ref): start from your own power flow.
  - Exciters: `IEEET1`, `ESDC1A`, `ESDC2A`, `ESAC6A`, `ESAC8B`, `ESST4B`, `EXAC1A`, `EXAC2`, `EXPIC1` and `EX4VSA`. `ST8C` can take its source from the terminal. See [Automatic Voltage Regulators (AVR)](@ref).
  - Governors: `IEEETurbineGov1` and `GeneralGovModel`. See [Prime Movers and Turbine Governors (TG)](@ref).
  - Other models: [`DynamicExponentialLoad`](@ref "Dynamic loads") and [`PriorityOutputCurrentLimiter`](@ref "Priority Output Current Limiter [`PowerSystems.PriorityOutputCurrentLimiter`](@extref)").
