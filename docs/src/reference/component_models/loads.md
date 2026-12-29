Here we discuss the models used to describe load modeling in `PowerSimulationsDynamics.jl`.
In a similar fashion of other devices, loads will withdraw power (i.e. current) from the current-injection balances at the nodal level. Based on the specified parameters and model chosen, the equations for computing such withdrawal will change.

## Static Loads (or Algebraic Loads)

### ZIP + Exponential Load Model

`PowerSimulationsDynamics.jl` uses all the static ZIP and exponential loads at each bus to obtain a single structure that creates an aggregate ZIP load model and a collection of all exponential loads.

The ZIP load model given by:

```math
\begin{align}
P_\text{zip} &= P_\text{power} + P_\text{current} \cdot \frac{V}{V_0} + P_\text{impedance} \cdot \left(\frac{V}{V_0}\right)^2 \tag{1a}\\
Q_\text{zip} &= Q_\text{power} + Q_\text{current}  \cdot \frac{V}{V_0} + Q_\text{impedance} \cdot \left(\frac{V}{V_0}\right)^2\tag{1b}
\end{align}
```

with ``V = \sqrt{V_r^2 + V_i^2}`` and ``V_0`` the reference voltage magnitude of the loads at the bus.
By default ``V_0`` is the solved voltage of the power flow. See [Loads in the power flow](@ref) for the other option.

The current taken for the load is computed as:

```math
\begin{align}
I_\text{zip} &= \frac{(P_\text{zip} + j Q_\text{zip})^*}{(V_r + j V_i)^*}\tag{1c} \\
I_\text{zip} &= \frac{P_\text{zip} - j Q_\text{zip}}{V_r - j V_i}\tag{1d}
\end{align}
```

For constant impedance load, the current obtained is:

```math
\begin{align}
I_\text{re}^z &= \frac{1}{V_0^2} \cdot (V_r \cdot P_\text{impedance} + V_i \cdot Q_\text{impedance})\tag{1e} \\
I_\text{im}^z &= \frac{1}{V_0^2} \cdot (V_i \cdot P_\text{impedance} - V_r \cdot Q_\text{impedance})\tag{1f}
\end{align}
```

For constant current load, the current obtained is:

```math
\begin{align}
I_\text{re}^i  &= \frac{1}{V_0} \cdot \frac{V_r * P_\text{current} + V_i * Q_\text{current}}{V} \tag{1g}\\
I_\text{im}^i  &= \frac{1}{V_0} \cdot \frac{V_i * P_\text{current} - V_r * Q_\text{current}}{V} \tag{1h}
\end{align}
```

For constant power load, the current obtained is:

```math
\begin{align}
I_\text{re}^p  =  \frac{V_r \cdot P_\text{power} + V_i \cdot Q_\text{power}}{V^2} \tag{1i} \\
I_\text{im}^p =  \frac{V_i \cdot P_\text{power} - V_r \cdot Q_\text{power}}{V^2} \tag{1j}
\end{align}
```

Then the total current withdrawed from the ZIP load model is simply

```math
\begin{align}
I_\text{zip}^\text{re}  &=  I_\text{re}^z + I_\text{re}^i + I_\text{re}^p \tag{1k} \\
I_\text{zip}^\text{im}  &=  I_\text{im}^z + I_\text{im}^i + I_\text{im}^p \tag{1l}
\end{align}
```

The simulation models the other loads without a dynamic model as PowerFlows does:

  - `InterruptiblePowerLoad`, `ShiftablePowerLoad` and `MotorLoad` are constant power loads, such as a `PowerLoad`.
  - `InterruptibleStandardLoad` is a ZIP load, such as a `StandardLoad`.

A `SwitchedAdmittance` is a constant impedance in this model.
Its admittance is `admittance_setting`, or the sum of the engaged blocks if that field is `nothing`.
The simulation does not switch its blocks.

On the case of Exponential Loads, the model is given by:

```math
\begin{align}
P_\text{exp} = P_0 \cdot \left(\frac{V}{V_0}\right)^\alpha \tag{1m}\\
Q_\text{exp} = Q_0 \cdot \left(\frac{V}{V_0}\right)^\beta \tag{1n}
\end{align}
```

The current taken for the load is computed as:

```math
\begin{align}
I_\text{exp} &= \frac{(P_\text{exp} + j Q_\text{exp})^*}{(V_r + j V_i)^*} \tag{1o} \\
I_\text{exp} &= \frac{P_\text{exp} - j Q_\text{exp}}{V_r - j V_i} \tag{1p}
\end{align}
```

that results:

```math
\begin{align}
I_\text{exp}^\text{re}  &= V_r \cdot P_0 \cdot \frac{V^{\alpha - 2}}{V_0^\alpha} + V_i \cdot Q_0 \cdot \frac{V^{\beta - 2}}{V_0^\beta} \tag{1q}\\
I_\text{exp}^\text{im}  &= V_i \cdot P_0 \cdot \frac{V^{\alpha - 2}}{V_0^\alpha} - V_r \cdot Q_0 \cdot \frac{V^{\beta - 2}}{V_0^\beta} \tag{1r}
\end{align}
```

A power with an exponent above 1 is that of a constant impedance below ``10^{-6}`` per unit of voltage, so the current and its derivative are finite at zero voltage.

### Loads in the power flow

The keyword `use_constant_power_loads_in_pf` of [`Simulation`](@ref) sets how the power flow holds the loads that depend on the voltage.
These are a `StandardLoad` or `InterruptibleStandardLoad` with a constant current or constant impedance term, and an `ExponentialLoad` with an exponent that is not zero.

|                                               | `true` (default)                     | `false`                                             |
|:--------------------------------------------- |:------------------------------------ |:--------------------------------------------------- |
| Power flow                                    | Constant power, the sum of all terms | The model of the load                               |
| ``V_0`` in the dynamics                       | The solved voltage                   | 1.0 per unit                                        |
| Voltage at which a load takes its rated power | The solved voltage                   | 1.0 per unit, as in `PowerSystems` and `PowerFlows` |

In both modes the load takes the same power in the power flow and at the start of the dynamics, so the simulation starts in steady state.
By default the build gives a warning if the system has such loads.

For example, a constant impedance load of 1.0 per unit has unity power factor.
A line with a reactance of 0.2 per unit connects it to a source with a voltage of 1.0 per unit:

|                                                         | `true` (default) | `false`          |
|:------------------------------------------------------- |:---------------- |:---------------- |
| Solved voltage ``V`` of the load                        | 0.9789           | 0.9806           |
| Power of the load at the start                          | 1.0              | ``V^2`` = 0.9615 |
| ``V_0``                                                 | 0.9789           | 1.0              |
| Conductance of the load, ``P_\text{impedance} / V_0^2`` | 1.0436           | 1.0              |

With `false`:

  - The build fails if PowerFlows has no model of a load, and the error names the load. PowerFlows supports only the exponents 0, 1 and 2 of an `ExponentialLoad`, and it has no model of an induction machine.
  - The value of a [`LoadChange`](@ref) is the power at 1.0 per unit, and not at the solved voltage.

These models are the same in both modes:

  - A switched or fixed admittance is a constant admittance.
  - A `MotorLoad` without a dynamic model is a constant power load.

A load with a dynamic model starts from the power of its static load at the solved voltage:

  - An induction machine and a `DynamicExponentialLoad` need the default. Their power depends on the voltage, but the power flow holds their static load at constant power.
  - An `ActiveConstantPowerLoad` works in both modes, because its control holds the active power. Its reactive power is not constant: the control holds the reactive current of the converter, so the reactive power changes with the voltage. The power flow does not see this change.
  - Any other dynamic model needs the default.

## Dynamic loads

### 5th-order Single Cage Induction Machine [`PowerSystems.SingleCageInductionMachine`](@extref)

The following model is used to model a 5th-order induction machine with a quadratic relationship speed-torque.
Refer to "Analysis of Electric Machinery and Drive Systems" by Paul Krause, Oleg Wasynczuk and Scott Sudhoff for the equations derivation

```math
\begin{align}
\dot{\psi}_{qs} &= \Omega_b (v_{qs} - \omega_\text{sys} \psi_{ds} - R_s i_{qs}) \tag{2a}\\
\dot{\psi}_{ds} &= \Omega_b (v_{ds} + \omega_\text{sys} \psi_{qs} - R_s i_{ds}) \tag{2b} \\
\dot{\psi}_{qr} &= \Omega_b \left(v_{qr} - (\omega_\text{sys} - \omega_r) \psi_{dr} + \frac{R_r}{X_{lr}} (\psi_{mq} - \psi_{qr})\right) \tag{2c}\\
\dot{\psi}_{dr} &= \Omega_b \left(v_{dr} + (\omega_\text{sys} - \omega_r) \psi_{qr} + \frac{R_r}{X_{lr}} (\psi_{md} - \psi_{dr})\right) \tag{2d}\\
\dot{\omega}_r &= \frac{1}{2H} (\tau_e - \tau_{m0}(A \omega_r^2 + B \omega_r + C)) \tag{2e}
\end{align}
```

where:

```math
\begin{align*}
X_{ad} = X_{aq} &= \left(\frac{1}{X_m} + \frac{1}{X_{ls}} + \frac{1}{X_{lr}}\right)^{-1} \\
v_{qs} &= V_i^\text{bus} \\
v_{ds} &= V_r^\text{bus} \\
v_{qr} = v_{dr} &= 0 \\
\psi_{mq} &= X_{aq} \left(\frac{\psi_{qs}}{X_{ls}}+ \frac{\psi_{qr}}{X_{lr}}\right) \\
\psi_{md} &= X_{ad} \left(\frac{\psi_{ds}}{X_{ls}}+ \frac{\psi_{dr}}{X_{lr}}\right) \\
i_{qs} &= \frac{1}{X_{ls}} (\psi_{qs} - \psi_{mq}) \\
i_{ds} &= \frac{1}{X_{ls}} (\psi_{ds} - \psi_{md}) \\
\tau_e &= \psi_{ds} i_{qs} - \psi_{qs} i_{ds} 
\end{align*}
```

Finally, the withdrawed current from the bus is:

```math
\begin{align*}
I_r = \left(\frac{S_\text{motor}}{S_\text{base}}\right) (i_{ds} - v_{qs} B_{sh}) \\
I_i = \left(\frac{S_\text{motor}}{S_\text{base}}\right) (i_{qs} + v_{ds} B_{sh}) 
\end{align*}
```

### 3rd-order Single Cage Induction Machine [`PowerSystems.SimplifiedSingleCageInductionMachine`](@extref)

The following models approximates the stator fluxes dynamics of the 5th-order model by using algebraic equations.
These equations have the stator reactances at nominal frequency, as the static lines do.

```math
\begin{align}
\dot{\psi}_{qr} &= \Omega_b \left(v_{qr} - (\omega_\text{sys} - \omega_r) \psi_{dr} - R_r i_{qr} \right) \tag{3a} \\
\dot{\psi}_{dr} &= \Omega_b \left(v_{dr} + (\omega_\text{sys} - \omega_r) \psi_{qr} - R_r i_{dr}\right) \tag{3b} \\
\dot{\omega}_r &= \frac{1}{2H} (\tau_e - \tau_{m0}(A \omega_r^2 + B \omega_r + C)) \tag{3c}
\end{align}
```

where

```math
\begin{align*}
v_{qs} &= V_i^\text{bus} \\
v_{ds} &= V_r^\text{bus} \\
v_{qr} = v_{dr} &= 0 \\
i_{qs} &= \frac{1}{R_s^2 + X_p^2} \left( (R_s v_{qs} - X_p v_{ds}) - \left(R_s \frac{X_m}{X_{rr}} \psi_{dr} + X_p \frac{X_m}{X_{rr}} \psi_{qr} \right) \right) \\
i_{ds} &= \frac{1}{R_s^2 + X_p^2} \left( (R_s v_{ds} + X_p v_{qs}) - \left(-R_s \frac{X_m}{X_{rr}} \psi_{qr} + X_p \frac{X_m}{X_{rr}} \psi_{dr} \right) \right) \\
i_{qr} &= \frac{1}{X_{rr}} (\psi_{qr} - X_m i_{qs}) \\
i_{dr} &= \frac{1}{X_{rr}} (\psi_{dr} - X_m i_{ds}) \\
\tau_e &= \psi_{qr} i_{dr} - \psi_{dr} i_{qr} 
\end{align*}
```

Finally, the withdrawed current from the bus is:

```math
\begin{align*}
I_r = \left(\frac{S_\text{motor}}{S_\text{base}}\right) (i_{ds} - v_{qs} B_{sh}) \\
I_i = \left(\frac{S_\text{motor}}{S_\text{base}}\right) (i_{qs} + v_{ds} B_{sh}) 
\end{align*}
```

### Active Constant Power Load Model

The following 12-state model Active Load model  that measures the AC side using a Phase-Lock-Loop (PLL) and regulates a DC voltage to supply a resistor $r_L$. This model induces a constant power load-like behavior as it tries to maintain a fixed DC voltage to supply ``P = v_\text{DC}^2 / r_L``. The model is based on [the following reference](https://www.sciencedirect.com/science/article/pii/S0142061516000740).

The complete model is given by:

```math
\begin{align}
    \dot{\theta} &= \Omega_b (\omega_\text{pll} - \omega_s) \tag{4a} \\
    \dot{\epsilon} &= v_\text{o}^q \tag{4b}\\
    \omega_\text{pll} &= \omega^\star + k^p_\text{pll} v_\text{o}^q + k_\text{pll}^i \epsilon \tag{4c}\\
    \dot{\zeta} &= v_\text{DC}^\star - v_\text{DC} \tag{4d} \\
    i_\text{cv}^{d,\star} &= k_\text{DC}^p ( v_\text{DC}^\star - v_\text{DC}) + k_\text{DC}^i \zeta \tag{4e}  \\
    \frac{c_\text{DC}}{\Omega_b} \dot{v}_\text{DC} &= \frac{p_\text{cv}}{v_\text{DC}} - \frac{v_\text{DC}}{r_L} \tag{4f} \\
    \dot{\gamma}_d &= i_\text{cv}^d - i_\text{cv}^{d,\star} \tag{4g}\\
    \dot{\gamma}_q &= i_\text{cv}^q - i_\text{cv}^{q,\star} \tag{4h} \\
    v_\text{cv}^{d,\star} &= k_\text{pc}( i_\text{cv}^d - i_\text{cv}^{d,\star}) + k_\text{ic} \gamma_d + \omega_\text{pll} l_f i_\text{cv}^q \tag{4i}\\
    v_\text{cv}^{q,\star} &= k_\text{pc}( i_\text{cv}^q - i_\text{cv}^{q,\star}) + k_\text{ic} \gamma_q - \omega_\text{pll} l_f i_\text{cv}^d \tag{4j}
\end{align}
```

Equations (4a)--(4c)  describes the PLL dynamics to lock the active load to the grid. Equations (4d)-(4e)  describes the DC Voltage Controller to steer the DC voltage to ``v_\text{DC}^\star``, while equation (4f) describes the DC voltage dynamics at the capacitor assuming an ideal converter. Finally, equations (4g)--(4j) describes the dynamics of the AC Current Controller. Additionally six states are defined for the LCL filter in a similar fashion of GFM inverters.

### Dynamic Exponential Load [`PowerSystems.DynamicExponentialLoad`](@extref)

This load follows the transient exponents ``\alpha`` and ``\beta`` after a change of the voltage, and recovers to the static exponents ``a`` and ``b``.
The states ``x_p`` and ``x_q`` are the recovery factors.
The model is the one of W. Xu and Y. Mansour, [Voltage stability analysis using generic dynamic load models](https://doi.org/10.1109/59.317575), with the equations of [arXiv 2108.02409](https://arxiv.org/pdf/2108.02409).
That paper has fitted polynomials for the transient characteristics, equations (6) and (7). The exponential form ``v^\alpha`` is the choice of this model:

```math
\begin{align}
T_p \dot{x}_p &= v^a - x_p f_\alpha(v) \tag{5a} \\
T_q \dot{x}_q &= v^b - x_q f_\beta(v) \tag{5b} \\
P &= P_0 x_p f_\alpha(v) \tag{5c} \\
Q &= Q_0 x_q f_\beta(v) \tag{5d}
\end{align}
```

with ``v = V / V_0`` and

```math
\begin{align*}
f_n(v) =
\begin{cases}
v^n & \text{if } v \ge 0.7 \\
0.7^n \left(\dfrac{v}{0.7}\right)^2 & \text{otherwise}
\end{cases}
\end{align*}
```

``P_0``, ``Q_0`` and ``V_0`` are the power of the static load and its voltage in the power flow, and the start is ``x_p = x_q = 1``.
Around the start, the response is:

```math
\begin{align*}
\frac{\Delta P}{\Delta V} = \frac{P_0}{V_0} \cdot \frac{a + \alpha s T_p}{1 + s T_p}, \qquad
\frac{\Delta Q}{\Delta V} = \frac{Q_0}{V_0} \cdot \frac{b + \beta s T_q}{1 + s T_q}
\end{align*}
```

  - Below 0.7 per unit of ``V_0``, the response to a fast change is that of a constant impedance.
    So the current is zero at a voltage of zero, and a bolted fault has a solution if ``T_p`` and ``T_q`` are above zero.
    The limit and its value are a choice of `PowerSimulationsDynamics.jl`, and not a part of the equations of the reference.
  - The static characteristics have no limit.
    At each voltage, the load recovers to ``P_0 v^a`` and ``Q_0 v^b``.
  - **A voltage collapse is a valid result.**
    If the network cannot supply the static power, the recovery factors grow and the voltage falls slowly, with the time constants ``T_p`` and ``T_q``.
  - With ``a \ge 0`` and a voltage below ``V_0``, ``x_p`` grows by at most ``1 / T_p`` each second, so a short fault changes it little.
    With ``a < 0`` it grows very fast at a low voltage, and the voltage can stay near zero after a deep fault.
  - The recovery takes a time ``T_p / f_\alpha(v)``, so it is slower at a low voltage.
    At a voltage of zero a state stops if its static exponent is above zero. With an exponent of zero, it grows by ``1 / T`` each second.
  - With ``T_p = 0`` or ``T_q = 0``, the load takes its static power at once, at each voltage.
    A deep fault can then have no solution, and the run stops with an error.
    The run also fails if the bus loses its connection, because a voltage of zero gives no value for ``x_p`` or ``x_q``.
  - A [`LoadTrip`](@ref) and a [`LoadChange`](@ref) do not apply to a load with a dynamic model.
    Use a [`GeneratorTrip`](@ref) of the model to disconnect it, and a [`ControlReferenceChange`](@ref) of `:P_ref` or `:Q_ref` to change ``P_0`` or ``Q_0``, in per unit of the base power of the load.
