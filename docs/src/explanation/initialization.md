# Initialization Routine

Dynamic Simulations require a reasonable initial condition for the system model.
In most analysis, power systems models are initialized at a stable equilibrium, which implies that:

```math
\begin{align}
0 = F(x, u, \eta)
\end{align}
```

Finding the solution of a large non-linear system is challenging and requires a reasonable
initial guess. In classical power systems literature, the routine to find equilibrium points
for the dynamic injection devices' components is well known and used in free and commercial
software (see [Power System Modelling and Scripting](https://www.springer.com/gp/book/9783642136689) page 224).
However, in the case of converter interface dynamic injection models, such routines are not documented.

Initializing the system also requires finding valid set-points for the devices in the system.
For instance, finding the reference voltage in an AVR to match the voltage magnitude resulting from
the power flow solution. `PowerSimulationsDynamics.jl` prioritizes mathching the dynamic components
control references to match the power flow results.

Finally, the initialization must instantiate not only the values of the states but also the
inner vars. `PowerSimulationsDynamics.jl` handles all this initializations by default.

## Initialization interface

By default `PowerSimulationsDynamics.jl` initializes the system following the steps described below.
It is possible to provide an initial guess for the initial conditions to speed up the initialization process.
The following uses [`Simulation`](@ref) with [`ResidualModel`](@ref) (other simulation models and kwargs are available in the API reference):

```julia
Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0);
    initial_conditions = x0_init,
)
```

It is also possible to initialize the simulation using a flat start (`V_mag = 1.0`, `V_angle = 0.0` and `x0 = zeros`)
using `initialize_simulation = false`. However, for medium or large system this is unlikely to
result in a valid initial condition for the simulation.

```julia
Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0);
    initialize_simulation = false,
)
```

If you want to avoid `PowerSimulationsDynamics.jl` from finding an stable equilibrium automatically
and provide the initial condition manually you can use the following flag combination.

```julia
Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0);
    initialize_simulation = false,
    initial_conditions = x0_init,
)
```

<span style="color:red">*WARNING!*</span>: when the `initialize_simulation` is set to `false`,
neither the device set points nor the inner vars are initialized. Use these keywords with care
and make sure the values in the system components match the initial conditions provided.

The initial conditions can also be the states of another simulation in the middle of a transient, if they fit the network of the new simulation:

  - At the time of an event, `solution(t)` gives the states before the event. Take the states after it with `solution(t; continuity = :right)`.
  - The new system must already contain the change of the network, such as an open line or a unit that tripped. A unit that tripped must not stay in the system, and its states must not stay in the vector.
  - The loads that depend on the voltage take the voltage of the power flow as their reference. After a change of the network, such as a generator trip, the power flow of the new system can give another voltage at a bus with a load. The states then do not fit.

The build gives a warning if the states do not satisfy the algebraic equations. It gives the size and the place of the largest residual. The solver can then fail, or give other results.
The build also gives a warning if all the states of a unit are zero, as after its trip.
A build without a warning does not prove that the states fit: at strict tolerances, `IDA` can also fail with a smaller residual, and `Rodas5P` then helps.

The set points `P_ref` and `V_ref` come from the components, and `Q_ref` from the operating point.
A `CSVGN1` gets its `V_ref` from the operating point.
An `AggregateDistributedGenerationA` does so too if its `V_ref` is zero, or outside its dead band at the start.
The log gives a warning with both values if the dead band is the reason.
A `RECurrentControlB` with `V_ref0 = 0` takes the voltage of the given states as its reference. For a start in the middle of a transient, give `V_ref0`.
A second `execute!` of the simulation starts from the same given states, also after a change of a parameter.
It gives an error if a bus, a device, a dynamic branch or the state of [`CenterOfInertia`](@ref) is new or not there any more, or has another type or other states.
Then make a new `Simulation` with the states of the new system.
Do so also after a change of a control flag.
[`Simulation!`](@ref) writes the set points of the equilibrium in the components of `sys`, and [`Simulation`](@ref) works on a copy, so `sys` keeps its values.

With set points from `Simulation!`, a system starts at rest without initialization.
The initialization also replaces two parameters of the exciters, and `Simulation!` keeps their values in the `ext` of the exciter:

  - `Ke` of an `IEEET1`, `ESDC1A` or `ESDC2A` with `Ke = 0`. Without this value, a start from given states is an error.
  - `I_lr` of an `ST6B` whose field current limiter acts at the operating point. Without this value, the start uses the data, and gives a warning if the limiter acts there.

[`get_setpoints`](@ref) of the first simulation gives both values. A change of the parameter in the data goes before the value in `ext`.

## Loads in the initial power flow

By default the initial power flow holds all loads at constant power, and the dynamics then use the model of each load from the solved voltage.
The build gives a warning if the system has loads that depend on the voltage.
Use the model of each load in the power flow too with:

```julia
Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0);
    use_constant_power_loads_in_pf = false,
)
```

The loads then have their rated power at 1.0 per unit, so the initial voltages and powers are different.
[Loads in the power flow](@ref) compares both options with numbers.

A solved `PowerFlowData` in `power_flow` must hold the loads in the same way:

| Loads in the data | `true` (default)                                                                               | `false`                                                          |
|:----------------- |:---------------------------------------------------------------------------------------------- |:---------------------------------------------------------------- |
| Constant power    | Used without a new solve                                                                       | Error, because the voltages do not satisfy the network equations |
| Their own models  | Solved again at constant power from its voltages, with a warning that gives the largest change | Used without a new solve                                         |

The voltages of an outputs artifact are only the start of a new power flow, so the build accepts it in both modes.
It gives a warning if the solution differs from the artifact.

## System-wide initialization routine

The initialization routine starts from the solution of the power flow equations. For each
dynamic injection device `PowerSimulationsDynamics.jl` finds the start of each dynamic component
from the closed form of its equations at rest, in the sequences described in the forthcoming
sections.

Once each device is individually initialized, the system-wide initial guess is used to solve the
system (1) with a trust region method. The method takes Newton steps, and shorter steps where the
linear equations do not describe the residual well. The Jacobian of a system without an infinite bus
is singular, because all the angles can turn together. The method then takes the shortest
least-squares step, so the angles stay near the ones of the power flow. The tolerance is
`1e-9`. If the solver stops with a residual above `1e-6`, it might usually reflect small signal
stability problems in the system. The simulation then continues only with a residual below `1e-4`,
and the user is warned. There is no warning if a last Newton step near zero shows that the solver
cannot come closer.

![Initialization of the system](../assets/sys_init.svg)

## Initialization of the Synchronous Machines

The initialization of Synchronous Machines is standard in power systems and follows the scheme
shown in the figure. Other internal variables are calculated recursively from the power flow
solution for the node on which the dynamic device isconnected. (Adapted from
[Power System Modelling and Scripting](https://www.springer.com/gp/book/9783642136689) Figure 9.2)

![init_machine](../assets/synch_init.png)

## Initialization of the Inverters

Initializing the inverters follows the sequence shown in the figure and has been developed
to be compatible with the implementation of custom dynamic components. Given that the process
is less studied and standard than the one of the synchronous machine, this page contains more
detailed documentation of the process.

![init_machine](../assets/inverter_init.png)

 1. The first component to be initialized is the filter. Given that the filter is an RLC
    circuit connected to the grid, its currents and voltages need to match the results of the
    power flow. The initialization of the filter provides the values for the ``P`` and ``Q``
    used in the outer control and the ``V`` and ``I`` needed in the inner controls.
 2. Based on the bus voltage in the system's reference frame ``V_r`` and the bus angle ``\theta``
    the PLL's can be initialized to obtain the angle and frequency estimates needed by the
    outer control.
 3. The Outer Control calculates the internal angle ``\delta_{olc}`` required by the inner control
    to estimate the voltage and current phase difference.
 4. The DC Source uses the power set-point consistent with the power outputs of the filter
    to initialize the ``V_{dc}`` set-points. This value is used in the inner control.
 5. The inner control takes the phase angle ``\delta_{olc}`` and the ``V_{dc}`` to estimate the
    modulation values of the PWM converter.

**Note:** The initialization of an inverter through the proposed meta-model is actively under
development and subject to change. This page will maintain the latest version of the sequence.
