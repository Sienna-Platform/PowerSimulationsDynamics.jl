# Reference Frames

Each dynamic device is defined in its own ``dq`` synchronous reference frame (SRF). It is
important to note that there are several conventions to do reference frame transformations.

## Synchronous Machines

The grid is modeled in its own real-imaginary (RI) reference frame. With such, this follows
the standard convention that for a voltage angle ``\theta = 0``, there is no imaginary part
and hence ``v_h = v_r + j0``. Traditionally, the reference frame ``dq`` with rotor angle
``\delta`` for synchronous machines connected to a bus ``v_h\angle \theta = v_r + jv_i``
follows the following convention for transformation of per-unit RMS phasors:

```math
\begin{align}
v_d + jv_q &= (v_r + jv_i) e^{-j(\delta- \pi/2)} \tag{1a} \\
v_d &=  v_h \sin(\delta - \theta) \tag{1b} \\
v_q &= v_h \cos(\delta - \theta) \tag{1c} \\
\left[ \begin{array}{c} v_d \\ v_q \end{array} \right] &= \left[ \begin{array}{cc} \sin(\delta) & -\cos(\delta) \\ \cos(\delta) & \sin(\delta) \end{array} \right] \left[ \begin{array}{c} v_r \\ v_i \end{array} \right] \tag{1d}
\end{align}
```

Note that hence in a bus of ``1.0\angle 0``, a rotor angle of ``\delta = 0`` implies that
``v_q = 1.0`` and ``v_d = 0.0``. This transformation is the one that can be found in most
books of Power Systems, such as Kundur, Sauer Pai and in Milano too, and is the convention
used in the software to model dynamic models of synchronous machines in their own reference
frame.

## Inverters

The previously convention is not the standard one used for modeling inverters. Most of
inverter and phase-lock loop (PLL) models follow the next convention:

```math
\begin{align}
v_d + jv_q &= (v_r + jv_i) e^{-j \delta} \tag{2a}  \\
v_d &=  v_h \cos(\delta - \theta) \tag{2b} \\
v_q &= -v_h \sin(\delta - \theta) \tag{2c}
\end{align}
```

That, contrary to the previous case, when ``\delta = \theta = 0`` implies that ``v_d = 1.0``
and ``v_q = 0.0``. This yields the typical PLL conditions that steer ``v_q \to 0`` when ``\delta``
locks in ``\theta``, or when both SRF lock between each other.

## Transformation used

Given the predominancy of both convention in current work, the software uses both conventions
depending on the device modeled. For synchronous machines we used the standard convention (1a)-(1d),
while for inverter models we use the predominant convention used nowadays in such models, i.e. (2a)-(2c).

## Speed of the Network Frame

The speed ``\omega_{\text{sys}}`` of the network frame is a choice of the simulation, the argument `frequency_reference`:

| `frequency_reference`                   | ``\omega_{\text{sys}}``                                                         | Use it when                                   |
|:--------------------------------------- |:------------------------------------------------------------------------------- |:--------------------------------------------- |
| [`ReferenceBus`](@ref)`()`, the default | Speed of the device at the reference bus                                        | The unit at the reference bus stays connected |
| [`CenterOfInertia`](@ref)`()`           | [Frequency of the center of inertia](@ref "Frequency of the Center of Inertia") | The unit at the reference bus can trip        |
| [`ConstantFrequency`](@ref)`()`         | 1.0                                                                             | The frequency stays at its nominal value      |

Voltage magnitudes, powers and speeds do not depend on this choice.
For this, the models use ``\omega_{\text{sys}}`` only to change frame:

  - The angle of a rotor, a PLL or an oscillator changes with its own speed minus ``\omega_{\text{sys}}``.
  - The differential equations of fluxes, lines and filters have the rotation terms of the frame.

A control compares a physical speed with its reference, never ``\omega_{\text{sys}}``.
An algebraic stator, line or filter has its reactances at nominal frequency.

The choice changes the number of steps.
When the network settles at another speed than the frame, all its phasors turn in the frame, and the solver must follow them.
These are the points of `Rodas5P` for a system of three buses with two machines, with tolerances of 1e-6:

| Case                                     | `ReferenceBus` | `ConstantFrequency` | `CenterOfInertia` |
|:---------------------------------------- |:-------------- |:------------------- |:----------------- |
| The unit at the reference bus trips, 5 s | 24,567         | 3,552               | 63                |
| The other unit trips, 5 s                | 62             | 3,637               | 62                |
| Load step with governors, 300 s          | 167            | 81,830              | 162               |

In the WECC system of 240 buses, the trip of a large unit at the reference bus took 30,743 steps and 71 s with `ReferenceBus`, and 95 steps and 0.25 s with `CenterOfInertia`, for 10 s with `Rodas5P` and the sparse Jacobian.
After the trip of another unit, the two frames took the same time.

With `ReferenceBus`, the speed of the unit is zero after its trip, so the frame stands still and the phasors turn at the full frequency of the network.
The build gives a warning for such a [`GeneratorTrip`](@ref).

### Center of inertia

With [`CenterOfInertia`](@ref), ``\omega_{\text{sys}}`` is one more algebraic state of the simulation, after the states of the devices:

```math
0 = \frac{\sum_k u_k H_k S_k \omega_k}{\sum_k u_k H_k S_k} - \omega_{\text{sys}}
```

``u_k`` is 1 for a connected unit and 0 after its trip.
The sums have the devices of [Frequency of the Center of Inertia](@ref), so `get_state_series(results, ("CenterOfInertia", :ω))` and [`get_coi_frequency_series`](@ref)`(results)` give the same values.

  - A trip changes the weights, so ``\omega_{\text{sys}}`` jumps. The speeds of the units, the voltages and the powers do not jump because of it.
  - After the trip of the last unit with inertia, ``\omega_{\text{sys}} = 1``.
  - All the islands have the same frame. The results are correct, but after a split the phasors of each island turn in it, and the solver needs about as many steps as with `ConstantFrequency`.
  - An inverter with a droop or an oscillator has no inertia in its data, so it does not count. A system with only such units has a frame at constant speed. For two droops after a load step, 20 s took 2,171 points, and a frame with their speed needed 94.
  - A system with an infinite source also has a frame at constant speed.

The eigenvalues, damping ratios and transfer functions of a [small signal analysis](@ref "Small Signal Analysis") do not depend on the frame, with one exception.
With [`ConstantFrequency`](@ref), an operating point at another frequency than the nominal one is not at rest in the frame, so the eigenvalues of a system with dynamic lines or filters are wrong there.
The participation factors of angles, and of currents and voltages in the network frame, depend on the frame.

Some controls need the frequency of their bus.
They measure it with a filter on the angle of the bus voltage: see [Measured Frequency of a Bus](@ref).
[`get_frequency_series`](@ref) gives the frequency of a bus after the simulation: see [Frequency Results](@ref).
