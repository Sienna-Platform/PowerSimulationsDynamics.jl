# Parameter Sensitivities

[`get_output_sensitivity`](@ref) and [`get_loss_gradient`](@ref) use the same equations, one forward and the other backward in time.
[Compute Sensitivities to Parameters](@ref) shows how to use them.

## The Equations

Between two events, a run solves ``M \dot{x} = f(x, t, p)`` with a diagonal mass matrix ``M`` that has zeros for the algebraic equations.
The sensitivity ``S = \partial x / \partial p`` follows from its linear equations:

```math
\frac{d}{dt} (M S) = J S + \frac{\partial f}{\partial p} - \frac{\partial M}{\partial p} \dot{x}
```

``J`` is the Jacobian of the model at the states of the run.
A parameter is in the equations of one device, load or branch only, so PSID evaluates that component twice, with the parameter a small step up and down.
The rest of the system stays.

First the run finishes with your solver.
Then PSID solves the linear equations along its states with an implicit method of order 3 [^1].
Its steps are those of the run, divided in `substeps`.
Each stage needs one sparse factorization for all the parameters.

[^1]: R. Alexander, "Diagonally Implicit Runge-Kutta Methods for Stiff O.D.E.'s," SIAM Journal on Numerical Analysis, vol. 14, no. 6, pp. 1006-1021, 1977.
## The Backward Direction

[`get_loss_gradient`](@ref) applies the transpose of these steps, from the end of the run to its start.
It carries one vector, the slope of the loss with respect to the states, and not one for each parameter.
Both directions give the same gradient up to rounding errors.

## The Start

A parameter also changes the start of the run.
With a [`DeviceSensitivityParameter`](@ref), the power flow does not change, so the device keeps its power and voltage.
Its states and its set points, such as `V_ref`, follow the parameter.
For this reason, a set point of a control is not a parameter.

A [`PowerFlowSensitivityParameter`](@ref) changes the power flow.
PSID solves it two times near the operating point, with the parameter a small step up and down, which gives the slopes of all the voltages and powers.
Then it finds how the start and the set points of each device follow its own voltage and power.
This second part is the same for all the parameters, so many of them cost little more than one.

```math
\frac{\partial x_0}{\partial p} = \frac{\partial x_0}{\partial (V, P, Q)} \frac{\partial (V, P, Q)}{\partial p}
```

The total derivative is that of a new [`Simulation`](@ref) with another value of the parameter.

## Events

An event at the time ``t_e`` changes the equations from ``f^-`` to ``f^+``.
If the parameter moves its time, the states after it also move:

```math
M S^+ = M S^- + (f^- - f^+) \frac{d t_e}{d p}
```

The move of the time depends on the cause of the event:

  - A planned perturbation does not move, except with an [`EventTimeSensitivityParameter`](@ref).
  - A [`StateEvent`](@ref) or a control that stops at a limit acts when a quantity ``g`` crosses its limit. Its time moves by ``-(\partial g / \partial x \, S + \partial g / \partial p) / \dot{g}``. A delay does not change the move.
  - An event that another event causes moves with it. A relay that a fault starts does not move with a parameter of a machine.

The value of an output at the time of an event is the one before it.

## Limits

The sensitivities are derivatives.
They do not see that a larger change of a parameter makes a relay act that did not act in the run.

These runs give an error, because the result would be wrong:

  - a device with a delay
  - a run that stops early, for example at a loss of synchronism
  - a [`StateEvent`](@ref) with an action that uses the states, or that uses the time in another way than `t` or `t` plus a constant
  - a control or an island that holds a value of the states after an event
  - two events at the same time that move in different ways
  - two quantities that cross their limits at the same time, for example in two equal units at one bus
  - a perturbation at the start of the run
  - a parameter of a device that is zero, or one that changes the states of the device or the dynamic branch with a small step

A [`PowerFlowSensitivityParameter`](@ref) also gives an error in these cases:

  - The simulation does not start from the power flow of its `System`, for example because you gave a power flow with other set points.
  - The parameter is the active power of a unit that the power flow computes, or the voltage of a bus that does not hold it.
  - The load has a dynamic model, or its bus is between dynamic branches without a capacitance.
  - A branch without impedance joins the buses of the parameter.
  - A [`NetworkSwitch`](@ref) replaces the network, and the parameter is of a branch. Use a [`BranchTrip`](@ref) or a [`BranchImpedanceChange`](@ref).
  - A device does not start with a small step of its power or voltage, for example because it starts at a limit.

The size of a perturbation has no sensitivity.
If a [`LoadChange`](@ref) or a change of a set point gives a number, this number does not follow the parameter.
