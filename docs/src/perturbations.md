# Perturbations

Perturbations are used to alter the system from its steady state operation. If a Simulation is properly initialized, all states will remain fixed in their initial condition if no perturbation is applied to the system.

## List of perturbations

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
  - [`StateEvent`](@ref): starts one of the perturbations above when a condition becomes true, such as a low voltage. See [State Events](@ref).

## What happens at the time of a perturbation

The simulation stops at the time of the perturbation, applies it, and starts the solver again:

  - The differential states, such as rotor angles, keep their values.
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

## Examples

### Example 1: Circuit Disconnection using [`NetworkSwitch`](@ref)

Consider a two bus system connected via a double circuit line, on which each circuit has parameters, `r = 0.0, x = 0.1, b = 0.0` per unit, then the admittance matrix of the original system is given by:

```julia
yb = [0.0-20.0im 0.0+20.0im
    0.0+20.0im 0.0-20.0im]
```

Triping one circuit can be modeled by doubling the impedance, i.e., dividing by 2 the admittance:

```julia
new_yb = [0.0-10.0im 0.0+10.0im
    0.0+10.0im 0.0-10.0im]
```

A Network Switch takes any complex matrix, dense or sparse, or a `Ybus` of `PowerNetworkMatrices.jl`.
Its rows and columns follow the bus numbers in ascending order.
This perturbation, ocurring at ``t = 1.0`` seconds, can be included as:

```julia
ns1 = NetworkSwitch(1.0, new_yb)
```

### Example 2: Three Phase Fault using [`NetworkSwitch`](@ref)

Another perturbation that can be modeled is a three phase fault at Bus 1 with impedance `r_f = 0.0001, x_f = 0.0` per unit, then the admittance of this new system is:

```julia
new_yb2 = [10000.0-20.0im 0.0+20.0im
    0.0+20.0im 0.0-20.0im]
```

Then, this perturbation ocurring at ``t = 1.0`` seconds can be included as:

```julia
ns2 = NetworkSwitch(1.0, new_yb2)
```

Now, consider that the fault is cleared at ``t = 1.05`` seconds by disconnecting the Circuit 2 of the line. This can be modeled with the single circuit admittance matrix:

```julia
new_yb3 = [0.0-10.0im 0.0+10.0im
    0.0+10.0im 0.0-10.0im]
```

and the perturbation as:

```julia
ns3 = NetworkSwitch(1.05, new_yb3)
```

Then, the entire perturbation for the Simulation can be included in a vector of perturbations as:

```julia
three_fault = [ns2, ns3]
```

that can be passed as a perturbation argument in the Simulation construction.

**Note:** The new admittance matrix replaces the whole network, with all earlier changes.
A later [`BranchTrip`](@ref) or [`BranchImpedanceChange`](@ref) starts from the branch as it is in the new matrix, also if the branch is out or has another impedance there.
A [`BranchImpedanceChange`](@ref) keeps the tap ratio, the phase shift and the shunts of the new matrix, and its multiplier refers to the impedance in the `System`.
So a multiplier of 1.0 puts the impedance of the `System` back, also after a `Ybus` with a new `r` or `x`.
A matrix does not tell a new line charging: a later trip leaves the difference in the network, without a warning.
If a matrix does not tell the state of that branch, the trip or the change is an error: see [Branches After a NetworkSwitch](@ref).

**Note:** If the simulation uses [Dynamic Branches](@ref), a new admittance matrix must leave them out.
A `Ybus` of `PowerNetworkMatrices.jl` is the complete network, so it must contain them, and the simulation takes them out.

**Note:** Build a `Ybus` of `PowerNetworkMatrices.jl` with `include_constant_impedance_loads = false`.
The simulation has its own model of the loads, so with the default they count twice, and the build gives a warning.

### Example 3: [`BranchTrip`](@ref)

Consider the following 2 bus system defined by:

```julia
using PowerSystems
using PowerSystems: @u_str

buses = [
    ACBus(;
        number = number,
        name = name,
        available = true,
        bustype = bustype,
        voltage_limits = (min = 0.9, max = 1.05),
        base_voltage = 230.0,
        voltage_setpoint = 1.0,
        input_basis = u"CU",
    ) for (number, name, bustype) in
    ((1, "nodeA", ACBusTypes.REF), (2, "nodeB", ACBusTypes.PV))
]

arc = Arc(; from = buses[1], to = buses[2])
lines = [
    Line(;
        name = name,
        available = true,
        arc = arc,
        r = 0.0,
        x = 0.1,
        b = (from = 0.0, to = 0.0),
        rating = 2.0,
        angle_limits = (min = -0.7, max = 0.7),
        input_basis = u"CU",
    ) for name in ("Circuit1", "Circuit2")
]

sys = System(100.0, buses, lines)
```

A Branch Trip of Circuit 2 at time ``t = 1.0`` seconds, can be implemented as:

```julia
b_trip = BranchTrip(1.0, Line, "Circuit2")
```

**Note:** [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref) work on static branches between two AC buses, and give an error for [Dynamic Branches](@ref) and three-winding transformers.

**Note:** A trip can split the network. See [Islands](@ref) for what the simulation does then.

### Example 4: [`BranchImpedanceChange`](@ref)

The multiplier scales the series resistance and reactance of the branch.
The shunts, such as the line charging, stay the same.

Following the same example as before, this perturbation doubles the impedance of Circuit 2:

```julia
b_change = BranchImpedanceChange(1.0, Line, "Circuit2", 2.0)
```

A multiplier of 0.5 halves the impedance, as if Circuit 2 became two equal circuits in parallel.
The multiplier must be larger than zero.

### Several perturbations of one branch

The multiplier always refers to the impedance in the `System`.
For example, a change with multiplier 2.0 and a later change with multiplier 1.0 restore the branch.

A trip removes the branch as it is at that time, with its shunts.
A second trip of the same branch changes nothing.

An impedance change after a trip connects the branch again, with its shunts.
A multiplier of 1.0 therefore models reclosing:

```julia
trip = BranchTrip(1.0, Line, "Circuit2")
reclose = BranchImpedanceChange(1.5, Line, "Circuit2", 1.0)
```

Pass both as the vector `[trip, reclose]`.
Perturbations at the same time act in the order of the vector.

### Example 5: [`GeneratorTrip`](@ref)

Consider that you have a generator at bus 102, named `"generator-102-1"` in your system called `sys`. The constructor to trip it from the system is:

```julia
g = get_component(DynamicGenerator, sys, "generator-102-1")
g_trip = GeneratorTrip(1.0, g)
```

If the generator is at the reference bus, build the simulation with `frequency_reference = CenterOfInertia()`.
The solver then needs far fewer steps after the trip: see [Speed of the Network Frame](@ref).

### Example 6: [`ControlReferenceChange`](@ref)

Consider that you have a generator at bus 102, named `"generator-102-1"` in your system called `sys`. The constructor to change is active power reference to `0.5` is:

```julia
g = get_component(DynamicGenerator, sys, "generator-102-1")
crc = ControlReferenceChange(1.0, g, :P_ref, 0.5)
```

### Example 7: [`LoadChange`](@ref)

Consider that you have a `StandardLoad` at bus 103, named `"load-103-1"` in your system called `sys`. The constructor to change its active power at constant impedance to `0.8` per unit at ``t = 1.0`` seconds is:

```julia
l_device = get_component(StandardLoad, sys, "load-103-1")
l_change = LoadChange(1.0, l_device, :P_ref_impedance, 0.8)
```

The signal names the term that changes, and the other terms of the load keep their value:

| Load                                                                     | Signals for the active power                            | Signals for the reactive power                          |
|:------------------------------------------------------------------------ |:------------------------------------------------------- |:------------------------------------------------------- |
| `StandardLoad`, `InterruptibleStandardLoad`                              | `:P_ref_power`, `:P_ref_current` and `:P_ref_impedance` | `:Q_ref_power`, `:Q_ref_current` and `:Q_ref_impedance` |
| `PowerLoad`, `InterruptiblePowerLoad`, `ShiftablePowerLoad`, `MotorLoad` | `:P_ref_power`                                          | `:Q_ref_power`                                          |
| `ExponentialLoad`                                                        | `:P_ref_power`                                          | `:Q_ref_power`                                          |

A signal that the load does not have is an error, and it lists the signals of the load.

### Example 8: [`LoadTrip`](@ref)

Consider that you have a load at bus 103, named `"load-103-1"` in your system called `sys`. The constructor to disconnect such load at ``t = 1.0`` seconds is:

```julia
l_device = get_component(ElectricLoad, sys, "load-103-1")
l_trip = LoadTrip(1.0, l_device)
```

A second trip of the same load changes nothing.
A `LoadChange` after a trip connects the load again, with the new value and its other terms from before the trip.

### Example 9: [`SourceBusVoltageChange`](@ref)

Consider that you have a voltage source at bus 101, named `"source-101-1"` in your system called `sys`. The constructor to change is voltage magnitude reference to `1.02` per unit at ``t = 1.0`` seconds is:

```julia
s_device = get_component(Source, sys, "source-101-1")
s_change = SourceBusVoltageChange(1.0, s_device, :V_ref, 1.02)
```

### Example 10: Fault cleared by a line trip using [`BusFault`](@ref)

Consider the system of Example 3, with a three-phase fault at bus 2 at ``t = 1.0`` seconds.
The protection trips Circuit 2 at ``t = 1.05`` seconds, which clears the fault:

```julia
fault = BusFault(1.0, 1.05, 2; r = 1e-4)
trip = BranchTrip(1.05, Line, "Circuit2")
sim = Simulation(ResidualModel, sys, pwd(), (0.0, 10.0), [fault, trip])
```

The fault is a shunt of impedance `r + jx`, in per unit on the system base.
Its impedance cannot be zero, because a bolted fault has no finite admittance.
A value of `1e-4` gives almost the same currents.
The fault is an event between phasors: its current stops at the clearing time.

**Note:** At a bus with [Dynamic Branches](@ref), use a fault with resistance.
A fault with only reactance adds a fast oscillation with little damping, and the solver needs many more steps.
If the return code is `MaxIters`, pass a larger `maxiters` to [`execute!`](@ref).

### Example 11: [`InputSignal`](@ref)

Consider that you have a generator at bus 102, named `"generator-102-1"`. The constructor to add a sine of 0.01 per unit and 0.5 Hz to its field voltage is:

```julia
signal = InputSignal(ControlInput("generator-102-1", :Vf), t -> 0.01 * sin(2π * 0.5 * t))
```

[`ControlInput`](@ref) lists the signals and their units. The function works during the whole simulation, so it has no event time. If it jumps, give the times of the jumps:

```julia
input = ControlInput("generator-102-1", :V_ref)
step = InputSignal(input, t -> t >= 1.0 ? 0.01 : 0.0, [1.0])
sim = Simulation(ResidualModel, sys, pwd(), (0.0, 20.0), step)
execute!(sim, IDA())
```

## State Events

A [`StateEvent`](@ref) acts when a condition becomes true, at a time that is not known before the run.
It has three parts:

  - The condition: a [`ControlOutput`](@ref) with a limit, `below` or `above`. An output is a bus voltage, a state or the power of a dynamic device, or the current of a branch.
  - The action: a function that receives the time and returns the perturbation to start, or a vector of them.
  - The `delay`: the condition must be true for this time without a break. If it ends earlier, the timer goes back to zero.

### Example: Undervoltage Trip

This system has two machines and a source. The machine at bus 103 trips when its voltage is below 0.8 per unit for 0.2 seconds:

```@example state_event
using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using Sundials
import Logging # hide
Logging.disable_logging(Logging.Warn) # hide

sys = build_system(PSIDTestSystems, "psid_test_threebus_marconato")
set_voltage_setpoint!(get_bus(sys, 101), 1.02) # The power flow needs the voltage of the source
Logging.disable_logging(Logging.BelowMinLevel) # hide
machine = get_component(DynamicGenerator, sys, "generator-103-1")
undervoltage = StateEvent(
    ControlOutput("BUS 3", :Vm),
    t -> GeneratorTrip(t, machine);
    below = 0.8,
    delay = 0.2,
)
nothing # hide
```

A fault of 0.15 seconds is shorter than the delay, and one of 0.3 seconds is longer:

```@example state_event
function trip_times(clearing_time)
    fault = BusFault(1.0, clearing_time, 103; r = 1e-3)
    sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 3.0), [fault, undervoltage])
    execute!(sim, IDA(); abstol = 1e-8, reltol = 1e-8)
    return last.(get_state_event_times(read_results(sim)))
end
trip_times(1.15), trip_times(1.3)
```

[`get_state_event_times`](@ref) gives a pair `event => time` for each event that acted.

### More Conditions and Actions

```julia
# Overcurrent of a line, with a trip 0.05 seconds after the event
StateEvent(
    ControlOutput("line", :Im),
    t -> BranchTrip(t + 0.05, Line, "line");
    above = 2.0,
    delay = 0.1,
)

# Underfrequency load shedding
StateEvent(ControlOutput("generator-102-1", :ω), t -> LoadTrip(t, load); below = 0.99)

# A fault that starts at a high voltage and lasts 0.1 seconds
StateEvent(
    ControlOutput("BUS 3", :Vm),
    t -> BusFault(t, t + 0.1, 103; r = 1e-3);
    above = 1.1,
)
```

The action can also read the state vector `x`, and it can return more than one perturbation:

```julia
# The index of the speed in `x`, from a simulation `sim` of the same system with the same options
ω = get_state_index(sim, "generator-102-1", :ω)

# Undervoltage load shedding, with a second load if the speed is also low
StateEvent(
    ControlOutput("BUS 3", :Vm),
    (t, x) ->
        x[ω] < 0.99 ? [LoadTrip(t, load), LoadTrip(t, second_load)] : LoadTrip(t, load);
    below = 0.8,
)
```

`x` has the order of the solver, and it is a copy, so a change of `x` has no effect.

### When a State Event Acts

  - The solver finds the time when the output crosses the limit. After each perturbation and at the start of the simulation, the condition is also checked, because the output can jump over the limit.
  - The action goes through the same steps as a planned perturbation, so the run is the same as one with this perturbation planned at the time that was found.
  - An event acts once in a run. It does not act again if the condition ends and comes back. For a trip with a reclose, use two events with the same condition, and give the time of the reclose in the second: `t -> BranchImpedanceChange(t + 0.5, Line, "line", 1.0)`.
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

With `angle_limit`, a run stops when the largest difference of the angles in an island passes this limit, in rad:

```julia
execute!(sim, IDA(); angle_limit = π)
get_loss_of_synchronism(read_results(sim)) # nothing, or (time = 1.42, units = ("machine-1", "machine-2"))
```

  - These units count: machines, with the angle of the rotor, grid-forming inverters, with the angle of their outer control, and infinite sources. A model of your own counts if its angle is the state `δ` or `θ_oc`.
  - Grid-following inverters do not count, because their angle follows the voltage of the network.
  - The run compares only units in the same island. After its trip, a unit does not count.
  - The phase shifts of the transformers do not count. With a phase shifter in a loop, the angle between two units depends on the path, and the log has a warning.
    These are the phase shifts at the start: a new one from a [`NetworkSwitch`](@ref) counts as a change of the angle.
  - Two islands that connect again after their angles moved apart by more than the limit are a loss of synchronism.
  - The time is the end of the step in which the difference passed the limit. Use `dtmax` for a shorter step.

### Critical Clearing Time

[`critical_clearing_time`](@ref) finds the longest fault without a loss of synchronism.
It needs a function that returns the perturbations for a clearing time, and an interval that starts stable and ends unstable.
This fault at bus 102 clears alone, or with the trip of a line:

```@example clearing_time
using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using Sundials
import Logging # hide
Logging.disable_logging(Logging.Warn) # hide

sys = build_system(PSIDTestSystems, "psid_test_threebus_marconato")
set_voltage_setpoint!(get_bus(sys, 101), 1.02) # The power flow needs the voltage of the source
Logging.disable_logging(Logging.BelowMinLevel) # hide
fault(t) = BusFault(0.5, 0.5 + t, 102; r = 1e-4)
fault_and_trip(t) = [fault(t), BranchTrip(0.5 + t, Line, "BUS 1-BUS 2-i_1")]
clearing_time(perturbations) = critical_clearing_time(
    perturbations,
    ResidualModel,
    sys,
    IDA(),
    (0.0, 8.0),
    (0.02, 1.5),
)
clearing_time(fault)
```

```@example clearing_time
clearing_time(fault_and_trip)
```

The critical clearing time is between `stable` and `unstable`, in seconds.
The keyword `tolerance` sets their largest difference.
"Stable" means that no loss of synchronism happened until the end of the run.
A longer run can find a later one, and the search does not see a voltage collapse.

## Islands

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

### Dead Islands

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

### Results and Limits

  - **Frequency.** [`get_coi_frequency_series`](@ref) with a bus number gives the frequency of the island of that bus. [`get_frequency_series`](@ref) gives the frequency of a bus, also with only grid-following inverters. Both are `NaN` in a dead island.
  - **Connection.** A [`BranchImpedanceChange`](@ref) with multiplier 1.0 can connect two islands again. The simulation has no synchronism check, so it connects them at any difference. A warning gives the voltages of the two buses, and the differences of their angles and frequencies before the connection.
  - **Start.** A system can have several islands at the start. An island with loads and no unit gives an error before the power flow.
  - **Speed.** All the islands have the same network frame, so the solver needs more steps after a split: see [Speed of the Network Frame](@ref).
  - **Not supported.** The simulation does not trip a unit or a load of a live island on its own.
