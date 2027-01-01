# Frequency Estimators

This component is used to estimate the frequency of the grid based on the voltage at the bus.

## Fixed Frequency [`PowerSystems.FixedFrequency`](@extref)

This is a simple model that set the measured frequency to a desired constant value (i.e. does not measure the frequency)
``\omega_{pll} = \omega_{\text{fix}}``. Used by default when grid-forming inverters do not use frequency estimators.

The field `frequency` is in Hz, and the model divides it by the frequency of the system.
Usually the two are equal, so ``\omega_{\text{fix}} = 1.0`` p.u.
The default is 60 Hz, so set the field in a system with another frequency.

## Phase-Locked Loop (PLL) for VSM [`PowerSystems.KauraPLL`](@extref)

The following equations present a PLL used to estimate the frequency and PLL angle of
the grid. There are two reference frames considered in this inverter. Those are the VSM
of the outer-loop control ``\theta_{\text{olc}}`` and the PLL one
``\theta_{\text{pll}}``. The notation used a ``\delta\theta`` refers as the variation
of the respective angle ``\theta^\text{grid}`` with respect to the grid SRF (instead of the fixed
``\alpha`` component of the ``\alpha\beta`` transformation):

```math
\begin{align}

\dot{v}_{d,\text{pll}} &= \omega_{\text{lp}} \left [v_{d,\text{out}} - v_{d,\text{pll}} \right] \tag{1a} \\
\dot{v}_{q,\text{pll}} &= \omega_{\text{lp}} \left [v_{q,\text{out}} - v_{q,\text{pll}} \right] \tag{1b} \\
\dot{\varepsilon}_{\text{pll}} &= \tan^{-1}\left(\frac{v_{q,\text{pll}}}{v_{d,\text{pll}}} \right) \tag{1c} \\
\dot{\theta}_{\text{pll}} &= \Omega_b \delta \omega_{\text{pll}} \tag{1d}
\end{align}
```

with

```math
\begin{align}
\delta\omega_{\text{pll}} &= 1.0 - \omega_{\text{sys}} + k_{p,\text{pll}} \tan^{-1} \left(\frac{v_{q,\text{pll}}}{v_{d,\text{pll}}} \right) + k_{i,\text{pll}} \varepsilon_{\text{pll}} \tag{1e} \\
\omega_{\text{pll}} &= \delta\omega_{\text{pll}} + \omega_{\text{sys}} \tag{1f} \\
v_{d,\text{out}} + jv_{q,\text{out}} &= (v_r + jv_i)e^{-\delta\theta_\text{pll}}  \tag{1g}
\end{align}
```

on which ``v_r + jv_i`` is the voltage in the grid reference frame on which the PLL is
measuring (i.e. point of common coupling), that could be in the capacitor of an LCL filter
or the last branch of such filter.

## Reduced Order Phase-Locked Loop (PLL) [`PowerSystems.ReducedOrderPLL`](@extref)

The following equations presents a simplified PLL used to estimate the frequency and PLL angle of the grid. The model attempts to steer the voltage in the q-axis to zero (i.e. lock the q-axis to zero) using a PI controller. With that the equations are given by:

```math
\begin{align}
\dot{v}_{q,\text{pll}} &= \omega_{\text{lp}} \left [v_{q,\text{out}} - v_{q,\text{pll}} \right] \tag{2a} \\
\dot{\varepsilon}_{\text{pll}} &= v_{q,\text{pll}} \tag{2b} \\
\dot{\theta}_{\text{pll}} &= \Omega_b \delta \omega_{\text{pll}} \tag{2c}
\end{align}
```

with

```math
\begin{align}
\delta\omega_{\text{pll}} &= 1.0 - \omega_{\text{sys}} + k_{p,\text{pll}} v_{q,\text{pll}} + k_{i,\text{pll}} \varepsilon_{\text{pll}} \tag{2d} \\
\omega_{\text{pll}} &= \delta\omega_{\text{pll}} + \omega_{\text{sys}} \tag{2e} \\
v_{d,\text{out}} + jv_{q,\text{out}} &= (v_r + jv_i)e^{-\delta\theta_\text{pll}}  \tag{2f}
\end{align}
```

on which ``v_r + jv_i`` is the voltage in the grid reference frame on which the PLL is
measuring (i.e. point of common coupling), that could be in the capacitor of an LCL filter
or the last branch of such filter.

## Phase-Locked Loop with Limits `PowerSystems.LimitedPLL`

This PLL is that of the grid-forming model REGFM_B1.
Its integrator ``\varepsilon_{\text{pll}}`` is a speed, with the gain in it.
It has no filter of the voltage, and ``\Delta\omega_{\min}`` and ``\Delta\omega_{\max}`` limit its output and its integrator:

```math
\begin{align}
\dot{\varepsilon}_{\text{pll}} &= k_{i,\text{pll}} v_{q} \tag{3a} \\
\Delta\omega_{\text{pll}} &= \left[ k_{p,\text{pll}} v_{q} + \varepsilon_{\text{pll}} \right]_{\Delta\omega_{\min}}^{\Delta\omega_{\max}} \tag{3b} \\
\dot{\theta}_{\text{pll}} &= \Omega_b \left( 1 + \Delta\omega_{\text{pll}} - \omega_{\text{sys}} \right) \tag{3c}
\end{align}
```

Below the voltage `V_frz`, ``v_q`` is zero and the angle stops: ``\dot{\theta}_{\text{pll}} = \Omega_b (1 - \omega_{\text{sys}})``.
The integrator keeps its value, and ``\Delta\omega_{\text{pll}}`` with it, as in the specification of the model.
The solver stops at the time when the voltage passes `V_frz`.

## Measured Frequency of a Bus

These controls need the frequency of their bus, and their models have no PLL.
The simulation adds a filter to each of them, with one more state `:θ_freq`:

| Device                                                                          | Measures when                                                           | Time constant ``T`` |
|:------------------------------------------------------------------------------- |:----------------------------------------------------------------------- |:------------------- |
| `AggregateDistributedGenerationA`                                               | `Freq_Flag = 1`                                                         | `Trf`               |
| An inverter with `ActiveRenewableControllerAB` or `ActiveRenewableControllerAD` | `Plant_Flag` and `Freq_Flag` are true, and `D_dn` or `D_up` is not zero | `T_freq`            |
| A machine with `IEEEST`, `PSS2A`, `PSS2B`, `PSS2C`                              | The input code is 2, for one or both of the two inputs                  | `T_freq`            |

The default of `T_freq` is 0.02 s.
A `T_freq` of zero or less is an error when the device measures.

In an `AggregateDistributedGenerationA`, `:θ_freq` replaces the state `:Fmeas`.
In the others, it is the last state of the device.
A plant with `Freq_Flag = 1` and both droops at zero has no filter, because the frequency has no effect on it.
[`get_frequency_series`](@ref) gives the frequency of its bus as for any other bus.

The state ``\psi`` follows the angle of the bus voltage ``v_r + jv_i``:

```math
\begin{align}
\varepsilon &= \text{angle}\left((v_r + jv_i) e^{-j\psi}\right), \quad -\pi < \varepsilon \le \pi \tag{3a} \\
\dot{\psi} &= \frac{\varepsilon}{T} - \Omega_b (\omega_{\text{sys}} - 1) \tag{3b} \\
\omega &= 1 + \frac{\varepsilon}{T \Omega_b} \tag{3c}
\end{align}
```

With the speed ``\omega_b`` of the voltage angle, this is a first-order lag, ``T \dot{\omega} = \omega_b - \omega``.
It does not depend on the speed of the network frame, so [the results are the same in all frames](@ref "Speed of the Network Frame").
The state ``\psi`` is an angle in the frame and turns with it, so its participation factors depend on the frame.

A jump of the voltage angle by ``\Delta\theta`` is an impulse of its speed.
The output then jumps by ``\Delta\theta / (T \Omega_b)``: with 0.02 s at 60 Hz, 1 degree gives 0.0023 per unit, or 0.14 Hz.

The filter measures at most ``1 / (2 T f)`` per unit above or below nominal, with the nominal frequency ``f`` in Hz.
With 0.02 s at 60 Hz this is 0.42 per unit.
The build gives a warning for a `Trf` with a range below 0.05 per unit, which is above 0.167 s at 60 Hz.
A `Trf` of zero is an error with `Freq_Flag = 1`, unless `D_dn` and `D_up` are both zero and the frequency has no effect.
An `IEEEST` with input code 2 and `A5` above zero needs a lag, a value above zero for one of `A1` to `A4`, because the output has no derivative at a jump.

### Hold at a Low Voltage

A very low voltage has no useful angle.
When the voltage of the bus falls below 0.3 per unit, the output holds its last value.
At an event, this is the value before the event.
The hold ends when the voltage stayed above 0.33 per unit for 0.05 s, and the output continues from the held value without a jump.
If the voltage falls below 0.33 per unit in this delay, the same hold goes on with its first value.

The NERC guideline for the DER_A model also gives 0.3 per unit, for units that follow IEEE 1547-2018, and 0.8 per unit for older units.
The other two values are a choice of this package.

The hold has consequences:

  - It has no limit in time.
  - The controls see the frequency 0.05 s later after a deep fault.
  - The filter does not know that a fault comes. A jump of the angle shortly before the fault stays in the held value.
  - A fault that leaves the voltage above the limit gives a peak of the output, because the angle jumps.

A run that starts at a low voltage holds 1.0.
Saved states do not contain the hold.
A run that starts from states saved in the delay has no hold: its output starts at the value of the filter, which can have the peak of the next section.
Do not start from states saved while the voltage is between 0.3 and 0.33 per unit in a hold: the filter does not have the angle of the bus, and the output is wrong by some Hz for some time constants of the filter.

### Peak after a Fault

When a fault clears, the stator current of a machine with stator fluxes cannot jump.
In a model with static lines, all of it must flow through the network at once.
The voltage then starts high, and its angle turns fast for some milliseconds.
This is a property of the model, because a real fault current ends near a zero of its wave.

The delay of the hold keeps most of this peak from the controls.
In a system with three buses, two machines and a fault of 0.1 s at the bus of the control, the largest differences from the speed of a machine were:

| Machines and lines             | ``T``  | Filter in the delay | Output, from the clearing | Output, later than 0.1 s after it |
|:------------------------------ |:------ |:------------------- |:------------------------- |:--------------------------------- |
| Stator fluxes, static lines    | 0.02 s | 6.6 Hz              | 0.9 Hz                    | 0.5 Hz                            |
| Stator fluxes, static lines    | 0.05 s | 2.4 Hz              | 0.8 Hz                    | 0.6 Hz                            |
| Stator fluxes, static lines    | 0.1 s  | 0.9 Hz              | 0.8 Hz                    | 0.7 Hz                            |
| No stator fluxes, static lines | 0.02 s | 0.6 Hz              | 0.9 Hz                    | 0.3 Hz                            |

The last row has no fast peak, so the delay only makes the output late.
A fault that leaves the voltage above 0.33 per unit has no hold at its clearing, so the controls get the peak.

With dynamic lines, a bolted fault can start a resonance of the lines with their charging.
In one such case it was at about 2 kHz, and the voltage crossed the limits of the hold more than 100 times.
This is a property of the line models and not a movement of the frequency.
The filter then had peaks above 20 Hz in the delay, and the hold ended 0.14 s after the clearing.
