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
To give your own initial conditions, see [Set the Initial Conditions](@ref).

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

## Disabled Blocks

A block that the data of a stabilizer, an exciter or a governor turns off has no states and no equations in the simulation.
For example, `T7 = 0` in a `PSS2B` turns off a lag, and `K_ir = 0` in an `ESST4B` turns off an integrator.
The results do not show these states, and a request for one gives an error with the data that turned it off.
So two units with the same model can have different states.
After a change of this data, start again from the power flow and not from the states of an earlier run.

A low pass filter with a time constant of zero keeps its state, because its equation still gives the output.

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
