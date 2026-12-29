# Converter

This component can be used to model the dynamics of the switching process.

## Average Model [`PowerSystems.AverageConverter`](@extref)

The average model outputs the desired reference signal since:

```math
\begin{align}
v_{d}^{\text{cv}} \approx m_{d} v_{\text{dc}} \approx \frac{v_{d}^{\text{ref-signal}}}{v_{\text{dc}}} v_{\text{dc}} \approx v_{d}^{\text{ref-signal}} \tag{1a} \\
v_{q}^{\text{cv}} \approx m_{q} v_{\text{dc}} \approx \frac{v_{q}^{\text{ref-signal}}}{v_{\text{dc}}} v_{\text{dc}} \approx v_{q}^{\text{ref-signal}} \tag{1b}
\end{align}
```

where ``m_{dq}`` is the modulation signal, and ``v_{dq}^{\text{ref-signal}}`` is the voltage reference signal from the inner loop control.

## Generic Renewable Converter Type A [`PowerSystems.RenewableEnergyConverterTypeA`](@extref)

This block represents the [REGCA](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGC_A.htm) model. The equations (without the limiters) are:

```math
\begin{align}
    \dot{I}_p &= \frac{1}{T_g} (I_\text{pcmd} - I_p) \tag{2a} \\
    \dot{I}_q &= \frac{1}{T_g} (I_\text{qcmd} - I_q) \tag{2b} \\
    \dot{V}_\text{meas} &= \frac{1}{T_{fltr}} (V_t - V_\text{meas} \tag{2c})
\end{align}
```

The parameters `Rrpwr` and `Iqr_lims` limit ``\dot{I}_p`` and ``\dot{I}_q`` in per unit per second, for the recovery after a fault:

  - `Rrpwr` limits an active current that goes away from zero, also for a battery that charges.
  - With `Lvpl_sw = 1`, the low voltage power logic LVPL is the upper limit of ``I_p``: the current follows it down in a fault and returns with `Rrpwr`.
  - `Iqr_lims.max` limits the increase of ``I_q`` if the reactive power at the start is above zero. `Iqr_lims.min` limits its decrease if it is below zero.
  - If the reactive power at the start is zero, within 1e-6 pu, ``I_q`` has no rate limit. The documents of the model name only "above" and "below" zero.

In these equations, ``I_\text{pcmd}`` and ``I_\text{qcmd}`` are the current commands from the inner control and ``V_t`` is the bus voltage magnitude. The additional terms and output current are computed as:

```math
\begin{align}
    I_q^\text{cv} &= -I_q - I_\text{q,extra} \tag{2d} \\
    I_\text{q,extra} &= \max(K_{hv} (V_t - V_\text{olim})) \tag{2e} \\
    I_p^\text{cv} &= G_{lv} I_p \tag{2f} 
\end{align}
```

on which ``G_{lv}`` is the gain used for Low Voltage Active Current Management and ``I_\text{q,extra}`` is the additional current for High Voltage Reactive Current Management.

It is important to note that both current commands coming from the inner control were obtained by dividing the active (or reactive) power by the magnitude voltage instead of using the correct phasor formula ``I = (S/V)^*``. For that purpose, a correction factor must be applied to obtain the correct output currents in the network reference frame:

```math
\begin{align*}
    I_r + jI_i &= (I_p + jI_q) \cdot V_t \cdot \frac{1}{V_r + jV_i} \\
    &= (I_p + jI_q) \cdot \frac{V_t}{V_t e^{j\theta}} \\
    &= (I_p + jI_q) \cdot e^{-j\theta}
\end{align*}
```

This correction factor looks like a reference transformation that must be used to properly inject current into the grid.
The angle ``\theta`` and the voltage of the gain ``G_{lv}`` come from a [lag of the voltage](@ref "Lag of the Voltage"), and not from the voltage itself.
With that the output current is computed as:

```math
\begin{align}
    I_r &= I_p^\text{cv} \cos(\theta) - I_q^\text{cv} \sin(\theta) \tag{2g} \\
    I_i &= I_p^\text{cv} \sin(\theta) + I_q^\text{cv} \cos(\theta) \tag{2h}
\end{align}
```

This current source is usually modeled as a Norton equivalent using a parallel impedance with values ``R_{sorce}`` and ``X_{sorce}`` provided in the `.raw` file. If an RL filter is used, a Voltage Source behind that RL filter (i.e. the converter output voltage) can be computed as:

```math
\begin{align*}
    Z_f &= r_f + jl_f \\
    Z_{sorce} &= R_{sorce} + jX_{sorce} \\
    I_{cv} &= I_r + jI_i \\
    v_r^\text{cv} + jv_i^\text{cv} &= \frac{I_{cv} + \frac{v^\text{grid}}{Z_f}}{\frac{1}{Z_{sorce}} + \frac{1}{Z_f}} \tag{2i}
\end{align*}
```

## Generic Renewable Converter Type C (REGC_C) `PowerSystems.RenewableEnergyConverterTypeC`

WECC generic converter of a grid-following inverter in a weak grid: a voltage source behind an impedance, with a phase-locked loop and inner current loops.

Equations: Figure 2 of P. Pourbeik, *RES Modeling Updates*, WECC memo, Rev27b, February 2023, [https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf](https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf).

  - Status: "not approved" in that memo of February 2023, and not in the WECC Approved Dynamic Model Library of January 2024.
    The memo says that all the major programs have it.
  - The source impedance `re + j Xe` is the `RLFilter` of the inverter.
  - The model has its own phase-locked loop.
    The frequency estimator of the inverter is only for a plant control that needs a frequency, else use `FixedFrequency`.
  - It is for static lines.
    With dynamic lines it can be unstable, with a mode at 1.2 to 1.4 kHz in our cases: the current that sets the source voltage follows the network with a time constant of 1 ms, and this excites the resonance of the lines with their charging.

Choices where the memo is open or other documents differ:

  - Current limit at the network: the memo has no equations.
    They are from the page *Machine Model REGC_C* of PowerWorld, the only public source.
  - The current of the source impedance follows its limited value with a time constant of 1 ms, so it never exceeds `I_max`.
    As an algebraic limit, the equation can have no continuous solution in a recovery.
    With `PQ_Flag = false` and a deep fault it can have three solutions for less than 1 ms after the clearing, and the time constant decides which one the run takes.
  - An `I_max` below the current limit of the electrical control gives a warning: the current loops can stay at their limit, and the active and reactive power can then swing slowly.
  - Below `V_frz` only the integrator `ξ_pll` stops, as at PowerWorld, and the solver stops at the time when the filtered voltage passes it.
    The memo and EPRI (3002027129, 2023) say "the PLL state".
  - The rate limits have a time constant of 1 ms.
    The memo has none, and PowerWorld uses four time steps.
  - The reactive current has the sign -1 in the source voltage, as at PowerWorld.
    The memo leaves it out.

## Grid-Forming Converter (REGFM_A1 and REGFM_B1) `PowerSystems.GridFormingConverter`

A voltage source behind the impedance of its `RLFilter`, with a transient limit of the current.
See [Grid-Forming Inverters](@ref).

## Lag of the Voltage

Two models are current sources that follow the voltage of their bus:

  - `RenewableEnergyConverterTypeA`, the REGCA. Its form as a voltage source, `RenewableEnergyVoltageConverterTypeA`, has no lag.
  - `AggregateDistributedGenerationA`, the DERA.

The simulation adds a first-order lag (a low-pass filter) with the time constant ``T`` to them.
Its states come after those of the data:

| Model                             | New states           | The lag sets                                                     |
|:--------------------------------- |:-------------------- |:---------------------------------------------------------------- |
| `RenewableEnergyConverterTypeA`   | `:Vr_lag`, `:Vi_lag` | The angle of the current, and the voltage of the gain ``G_{lv}`` |
| `AggregateDistributedGenerationA` | `:θ_lag`             | The angle of the current                                         |

With the slip ``s = \Omega_b (\omega_{\text{sys}} - 1)`` of the network frame, the equations are:

```math
\begin{align}
    T \dot{V}_{r,\text{lag}} &= V_r - V_{r,\text{lag}} + T s V_{i,\text{lag}} \tag{3a} \\
    T \dot{V}_{i,\text{lag}} &= V_i - V_{i,\text{lag}} - T s V_{r,\text{lag}} \tag{3b} \\
    T \dot{\theta}_{\text{lag}} &= \text{angle}\left((V_r + jV_i) e^{-j\theta_{\text{lag}}}\right) - T s \tag{3c}
\end{align}
```

The REGCA has (3a) and (3b), and the DERA has (3c).
The terms with ``s`` keep the results [the same in all frames](@ref "Speed of the Network Frame").
At the start, the states are equal to the voltage of the bus, so the operating point does not change.

**Time constant.** It is the field `T_vlag` of the converter or of the DERA, in seconds, with a default of 1 ms:

```julia
import PowerSystems as PSY

PSY.set_T_vlag!(PSY.get_converter(inverter), 0.002)
PSY.set_T_vlag!(dera, 0.0)
```

Set the value before you make the `Simulation`, because a `Simulation` copies the System and reads the value when it is built.
A value that is negative or not finite is an error.

**Zero gives the published model.** Equations (3) are then algebraic, and the lag states are equal to the voltage.
Use it to compare with another program that has no lag.
The run can then stop after a fault, because the network equations can have no solution, and the start can be unstable with dynamic lines.

**Reason for the lag.** Without it, the current turns with the voltage at once, and the voltage depends on this current.
After a fault, the states of the unit can ask for a current for which these equations have no solution, and the run stops.
The low voltage gain ``G_{lv}`` has the same effect, because the active current falls with the voltage at once.
With the lag, the angle and the gain are states, so they do not change with the voltage at once.
The high voltage current ``I_\text{q,extra}`` has no lag.

**Error away from the nominal frequency.** When the frequency differs by ``\Delta f`` in Hz, the angle of the current is late by ``2\pi \Delta f T``.
With 1 ms, this is 0.36 degrees for 1 Hz, and it moves the reactive power by about 0.6 % of the active power.

**Other programs.** The published REGC_A and DER_A have no such lag, so small differences from other programs are normal.

  - The [WECC documents of REGC_A](https://transmission.bpa.gov/business/operations/GridModeling/WECC%20Second%20Generation%20Wind%20Turbine%20Models%20012314.pdf) (January 2014, page A-2) slow the voltage of ``G_{lv}`` in the iterations of the network solution. This is not a state.
  - The [EPRI guide 3002014083](https://restservice.epri.com/publicdownload/000000003002014083/0/Product) (2018, page 2-13) says that a current source is numerically unstable at a bus with a low short circuit level.
  - The [WECC specification of DER_A](https://www.wecc.org/sites/default/files/documents/meeting/2024/DER_A_Model_Spec_Final_061919.pdf) (June 2019, page 4) puts the current behind a reactance, without a delay.
  - REGC_B has a lag ``T_e`` of 0 to 0.02 s on both components of its internal voltage: see the [WECC memo Rev27b](https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf) (February 2023, pages 3 to 5).

These models are for static lines. For dynamic lines, see [Converters with Dynamic Lines](@ref).
