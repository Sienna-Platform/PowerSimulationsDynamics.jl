# Inner Loop Controls

This component defines voltage and current controllers to generate the reference signal
for the converter. Although in many controls the current and voltage control are separate blocks
we propose a more general control approach that considers them as a joint control logic.

## Integrated Virtual Impedance, Voltage and Current Controller [`PowerSystems.VoltageModeControl`](@extref)

The following model receives both the outer loop control frequency and reference voltage
signal to generate the reference signal for the converters. The virtual impedance plays a
similar role of the impedance of a synchronous generator. A PI voltage controller is used
to generate the current signal that is used in the PI current controller to finally generate
the voltage reference signal for the converters.

```math
\begin{align*}
    \dot{\xi}_d &= v_{d,\text{vi}}^{\text{ref}} - v_d \tag{1a} \\
    \dot{\xi}_q &= v_{q,\text{vi}}^{\text{ref}} - v_q \tag{1b} \\
    \dot{\gamma}_d &= i_{d,\text{cv}}^{\text{ref}} - i_{d,\text{cv}} \tag{1c} \\
    \dot{\gamma}_q &= i_{q,\text{cv}}^{\text{ref}} - i_{q,\text{cv}} \tag{1d} \\
    \dot{\phi}_d &= \omega_{\text{ad}}(v_d - \phi_d) \tag{1e} \\
    \dot{\phi}_q &= \omega_{\text{ad}}(v_q - \phi_q) \tag{1f}
\end{align*}
```

with

```math
\begin{align}
    v_{d,\text{vi}}^{\text{ref}} &= v_{\text{olc}}^{\text{ref}} - r_v i_d + \omega_{\text{olc}} l_v i_q \tag{1g} \\
    v_{q,\text{vi}}^{\text{ref}} &= - r_v i_q - \omega_{\text{olc}} l_v i_d \tag{1h} \\
    i_{d,\text{cv}}^{\text{ref}} &= k_{pv}\left(v_{d,\text{vi}}^{\text{ref}} - v_d\right) + k_{iv} \xi_d - c_f \omega_{\text{olc}} v_q + k_{\text{ffi}}i_d \tag{1i} \\
    i_{q,\text{cv}}^{\text{ref}} &= k_{pv}\left(v_{q,\text{vi}}^{\text{ref}} - v_q\right) + k_{iv} \xi_q + c_f \omega_{\text{olc}} v_d + k_{\text{ffi}}i_q \tag{1j} \\
    v_d^{\text{ref-signal}} &= k_{pc} \left(i_{d,\text{cv}}^{\text{ref}} - i_{d,\text{cv}}\right) + k_{ic} \gamma_d - \omega_{\text{olc}} l_f i_{q,\text{cv}} + k_{\text{ffv}}v_d - k_{\text{ad}}(v_d - \phi_d) \tag{1k} \\
    v_q^{\text{ref-signal}} &= k_{pc} \left(i_{q,\text{cv}}^{\text{ref}} - i_{q,\text{cv}}\right) + k_{ic} \gamma_q + \omega_{\text{olc}} l_f i_{d,\text{cv}} + k_{\text{ffv}}v_q - k_{\text{ad}}(v_q - \phi_q) \tag{1l}
\end{align}
```

In here the transformation to the ``dq`` reference frame is using the outer-loop reference angle as:

```math
\begin{align*}
v_d + jv_q = (v_r + jv_i)e^{-j\delta\theta_{olc}} \\
i_d + ji_q = (i_r + ji_i)e^{-j\delta\theta_{olc}}
\end{align*}
```

that again ``v_r + jv_i`` could be in the capacitor or the last branch of the filter (i.e.
the point of common coupling). For LCL filters it is considered in the capacitor. In the case
of the converter, the transformation is directly

```math
\begin{align*}
i_{d,\text{cv}} + ji_{q,\text{cv}} = (i_{r,\text{cv}} + ji_{i,\text{cv}})e^{-j\delta\theta_{olc}}
\end{align*}
```

### Output Current Limiters

The `current_limitation` of a `DynamicInverter` acts on the current reference (1i)-(1j), before the current controller.
In these equations ``i^\text{ref} = i_{d,\text{cv}}^{\text{ref}} + ji_{q,\text{cv}}^{\text{ref}}`` is the reference of the voltage controller, and ``i^\text{lim}`` is the one that the current controller follows.

| Limiter                                                     | Limited reference ``i^\text{lim}``                                                                             | Term that (1a)-(1b) subtract                                    |
|:----------------------------------------------------------- |:-------------------------------------------------------------------------------------------------------------- |:--------------------------------------------------------------- |
| [`PowerSystems.InstantaneousOutputCurrentLimiter`](@extref) | ``\text{clamp}(i_d^\text{ref}, \pm I_{d,\text{max}}) + j\,\text{clamp}(i_q^\text{ref}, \pm I_{q,\text{max}})`` | None                                                            |
| [`PowerSystems.MagnitudeOutputCurrentLimiter`](@extref)     | ``\rho\, i^\text{ref}``, with ``\rho = \min(1, I_\text{max} / \lvert i^\text{ref} \rvert)``                    | None                                                            |
| [`PowerSystems.SaturationOutputCurrentLimiter`](@extref)    | ``\rho\, i^\text{ref}``                                                                                        | ``k_w (i^\text{ref} - i^\text{lim})``                           |
| [`PowerSystems.HybridOutputCurrentLimiter`](@extref)        | ``\rho\, i^\text{ref}``                                                                                        | ``(r_v + j\omega_\text{olc} l_v)(i^\text{ref} - i^\text{lim})`` |
| [`PowerSystems.PriorityOutputCurrentLimiter`](@extref)      | ``I_\text{max} e^{j\phi_I}`` at the limit                                                                      | At the limit, the integrators stop: see equation (1o)           |

The real part of the last column goes to ``\dot{\xi}_d`` and the imaginary part to ``\dot{\xi}_q``.

  - The limiters without a term have no anti-windup: the integrators ``\xi_d`` and ``\xi_q`` grow during a fault, and the inverter can stay at its limit after it.
  - ``r_v`` and ``l_v`` here are fields of the limiter, and not those of `VoltageModeControl`.
    At the limit they act as a virtual impedance for the part of the current that the limiter cuts.
    `SaturationOutputCurrentLimiter` is the case with a resistance ``k_w`` only.
  - The limit holds for the reference.
    The current of the converter follows it through the current controller, so it can pass the limit for a short time.
  - The build fails if the current at the power flow solution is above the limit.
  - Only `VoltageModeControl` uses a limiter.
    With a `CurrentModeControl` or a `RECurrentControlB`, the build gives a warning and the simulation ignores it.

[Current Limiters of a Grid-Forming Inverter](@ref) compares them in a fault.

### Priority Output Current Limiter [`PowerSystems.PriorityOutputCurrentLimiter`](@extref)

This limiter keeps the magnitude ``I_\text{max}`` and takes a fixed angle ``\phi_I``, measured from the ``d`` axis ([arXiv 2607.09058](https://arxiv.org/pdf/2607.09058), equation 5).
At the limit it also stops the integrators ``\xi_d`` and ``\xi_q``:

```math
\begin{align}
    \lambda &= \text{clamp}\left(1 + \frac{\left|i_{d,\text{cv}}^{\text{ref}} + ji_{q,\text{cv}}^{\text{ref}}\right| - I_\text{max}}{0.001 I_\text{max}}, 0, 1\right) \tag{1m} \\
    i_{d}^{\text{lim}} + ji_{q}^{\text{lim}} &= (1 - \lambda) \left(i_{d,\text{cv}}^{\text{ref}} + ji_{q,\text{cv}}^{\text{ref}}\right) + \lambda I_\text{max} e^{j\phi_I} \tag{1n} \\
    \dot{\xi}_d + j\dot{\xi}_q &= (1 - \lambda) \left(v_{d,\text{vi}}^{\text{ref}} - v_d + j\left(v_{q,\text{vi}}^{\text{ref}} - v_q\right)\right) \tag{1o}
\end{align}
```

  - The ``d`` axis is on the voltage reference, so the reactive power is about ``-v_d i_q``.
    A positive ``\phi_I`` absorbs reactive power, and a negative one supports the voltage in a fault.
  - The band of ``0.001 I_\text{max}`` is a choice of `PowerSimulationsDynamics.jl`.
    In the paper, ``\lambda`` changes from 0 to 1 at once when the reference passes ``I_\text{max}``.
    The reference can then move to the limit from both sides, and a solver with a variable step cannot continue.
    In the band, the reference stays where the two sides are in balance.
    At ``I_\text{max}`` and above it, the equations are those of the paper.
  - The inverter can stay at the limit after a fault, with a high voltage, although the integrators stop.
    The paper reports this too.
  - **A fast oscillation around the limit can continue for seconds after the fault.**
    It comes from the rule that stops the integrators, and not from the band or the solver, and the paper reports it too.
    In a test with the 240 bus system, one inverter passed the limit some hundred times each second, more than two seconds after a severe fault.
    The run is then slow, and can stop with the return code `MaxIters`.
    A larger `maxiters` in [`execute!`](@ref) lets the run finish, but the oscillation stays.
    Another ``\phi_I`` can remove it: in this test, it was gone with ``\phi_I = 0``.
    But with ``\phi_I = 0`` the inverter gives no reactive power at its limit, so it does not support the voltage in the fault.
    With ``\phi_I = -\pi/2`` it moved to other inverters, so look at the result of each inverter.
  - In some faults, a small change of the data gives a very different result.
  - The build fails if the current at the power flow solution is not below ``0.999 I_\text{max}``.
  - The build fails if the filter has no state for the capacitor voltage: with a ``c_f`` of zero, or with `is_filter_differential` set to zero in the `ext` of the `LCLFilter`.

## Current Mode Controller [`PowerSystems.CurrentModeControl`](@extref)

The following model receives the current reference (in ``dq`` axis) from an outer loop controller
that outputs current references such as the PI outer controller used for grid following inverters.
A PI current controller is used to generate the voltage reference signal for the converters.

```math
\begin{align*}
    \dot{\gamma}_d &= i_{d,\text{cv}}^{\text{ref}} - i_{d,\text{cv}} \tag{2a} \\
    \dot{\gamma}_q &= i_{q,\text{cv}}^{\text{ref}} - i_{q,\text{cv}} \tag{2b} \\
\end{align*}
```

with

```math
\begin{align}
    v_d^{\text{ref-signal}} &= k_{pc} \left(i_{d,\text{cv}}^{\text{ref}} - i_{d,\text{cv}}\right) + k_{ic} \gamma_d - \omega_{\text{olc}} l_f i_{q,\text{cv}} + k_{\text{ffv}}v_d \tag{2b} \\
    v_q^{\text{ref-signal}} &= k_{pc} \left(i_{q,\text{cv}}^{\text{ref}} - i_{q,\text{cv}}\right) + k_{ic} \gamma_q + \omega_{\text{olc}} l_f i_{d,\text{cv}} + k_{\text{ffv}}v_q \tag{2c}
\end{align}
```

The transformation for the converter current is computed as:

```math
\begin{align*}
i_{d,\text{cv}} + ji_{q,\text{cv}} = (i_{r,\text{cv}} + ji_{i,\text{cv}})e^{-j\theta_{olc}}
\end{align*}
```

In here ``\theta_{olc}`` is the outer-loop angle. In the case of grid-following models, this angle is equal to the angle provided from the PLL.

## Generic Renewable Inner Controller Type B [`PowerSystems.RECurrentControlB`](@extref)

This models the inner control part of the [REECB](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REEC_B.htm) model. The equations (without limiters) when `Q_Flag = 1` are:

```math
\begin{align}
    T_{rv} \dot{V}_\text{t,flt} &= V_t - \dot{V}_\text{t,flt} \tag{3a} \\
    \dot{\xi}_{icv} &= V_\text{oc,qcmd} \tag{3b}
\end{align}
```

on which ``V_\text{oc,qcmd}`` comes from the Outer Controller and the output current commands ``I_\text{pcmd}`` and ``I_\text{qcmd}`` are computed as:

```math
\begin{align}
    I_\text{pcmd} &= I_\text{oc, pcmd} \tag{3c} \\
    I_\text{qcmd} &= I_{icv} + I_\text{qinj} \tag{3d} \\
    I_{icv} &= K_{vp} V_\text{oc,qcmd} + K_{vi} \xi_{icv} \tag{3e} \\
    I_{\text{qinj}} &= K_{qv} (V_\text{ref0} - V_\text{t,flt}) \tag{3f}
\end{align}
```

The equations when `Q_Flag = 0` are:

```math
\begin{align}
    T_{rv} \dot{V}_\text{t,flt} &= V_t - \dot{V}_\text{t,flt} \tag{3g} \\
    T_{iq} \dot{I}_{icv} &= I_\text{oc,qcmd} - I_{icv} \tag{3h}
\end{align}
```

on which ``I_\text{oc,qcmd}`` comes from the Outer Controller and the output current commands ``I_\text{pcmd}`` and ``I_\text{qcmd}`` are computed as:

```math
\begin{align}
    I_\text{pcmd} &= I_\text{oc, pcmd} \tag{3i} \\
    I_\text{qcmd} &= I_{icv} + I_\text{qinj} \tag{3j} \\
    I_{\text{qinj}} &= K_{qv} (V_\text{ref0} - V_\text{t,flt}) \tag{3k}
\end{align}
```

While the terminal voltage ``V_t`` is outside `Vdip_lim`, these states stop, and they go on from their values after the dip:

  - the power order ``p_\text{ord}`` and the integrator ``\xi_Q`` of the outer control,
  - the integrator ``\xi_{icv}`` with `Q_Flag = 1`, or the lag ``I_{icv}`` with `Q_Flag = 0`.

The proportional gains, the injection ``I_\text{qinj}`` and the current limits still act.
The limits -1 and 2 disable this logic.
A start in a dip is an error.
REEC_B compares the voltage before its filter, as in Figure D-2 of [EPRI 3002014083](https://www.epri.com/research/products/3002014083), and REEC_D the one after it.

The lower limit of ``I_\text{pcmd}`` is ``-K_e`` times its upper limit.
With the default ``K_e = 0`` this control cannot take active power from the network, for example to charge a battery:
the build stops with an error if the operating point has negative active power, a negative `P_ref` during a simulation gives zero active power,
and the build gives a warning for a [`ControlReferenceChange`](@ref) to a negative `P_ref`.
With ``K_e > 0`` the unit can charge.

## Generic Renewable Inner Controller Type D (REEC_D) `PowerSystems.RECurrentControlD`

Current control of the WECC electrical control REEC_D for wind, solar and battery units.
With an `ActiveRenewableControllerAD` and a `ReactiveRenewableControllerAD` it has the full record, and turns a reference of active power and one of reactive power or voltage into the current commands.

Equations: section 3 and Figure 3 of P. Pourbeik, *RES Modeling Updates*, WECC memo, Rev27b, February 2023, [https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf](https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf).
The parts that it takes from REEC_A are from EPRI 3002027129, 2023, section 4.2.

  - The parts of the outer control read the voltage dip and the state of the voltage control, which stop their integrators and their lags.
  - It has no state of charge.
    EPRI left it out of REEC_D on purpose.
  - `P_Flag = true` needs the speed of a wind turbine, which an inverter does not have: an error.
  - The input `Paux` and the baseload flag are not here.
    For a baseload unit, set `P_lim`.
  - A run can change `P_ref`, and `Q_ref` or the `V_ref` of a voltage reference.
    The memo also asks for steps of `Vref0`, `Vref1` and `pfaref`: `V_ref0`, `V_ref1` and the power factor stay fixed here.
    With `PF_Flag = true` the control does not use `Q_ref`, so a change of it is an error.

Choices where the memo is open or other documents differ:

  - PI limits: the memo gives one form as an example and leaves it to each program.
    This is that form, with a time constant of 1 ms where an integrator comes to its limit.
    The reactive power integrator also rests while the limit of the current moves.
  - The rate limit of the reference has a time constant of 1 ms.
    The memo has none.
  - Tables: linear between the points and constant outside.
    An empty table is no limit.
  - `PF_Flag = true` with `Q_Flag = true` and `V_Flag = false` makes a voltage from a power factor.
    No document has a use for it: an error.
  - Voltage dip: it stops the integrators and the lags of `P_ord` and `I_icv`, also if a limit comes below them.
    The proportional gains still act, as in the text of the memo.
  - A new dip ends the holds of the last commands.
    The hold of `Iq_frz` goes on until its time ends, because its step can start the new dip, and the two could then switch without an end.
    A block wins over all.
    The memo gives no order for these cases.
  - `T_hld2` holds the active command and its limit, as the memo says.
    REEC_A holds only the limit.
    If the dip ends in a block, the command that it holds is zero, so the power stays at zero.
    With priority of the reactive current, that current can still grow in the hold, so the two commands can pass `I_max`.
    `RenewableEnergyConverterTypeC` limits its own current, and the REGCA converters do not.
  - A block takes the current of a `RenewableEnergyConverterTypeC` to zero at once, and its integrators go to zero, so the current comes back at the rate `Rrpwr`.
    Another converter only gets commands of zero.
  - The dip logic and the block need `T_rv > 0`.
    Without it, the current that they change steps the voltage that they measure.
  - A run from saved states can start in a dip.
    A hold or a delay that ran at that time is lost.

## Grid-Forming Voltage Controller (REGFM_A1) `PowerSystems.GridFormingVoltageControllerA`

It sets the magnitude of the internal voltage of a `GridFormingConverter`.
See [Droop Control (REGFM_A1)](@ref).

## Grid-Forming Voltage Controller with Current Limits (REGFM_B1) `PowerSystems.GridFormingVoltageControllerB`

It sets the magnitude of the internal voltage of a `GridFormingConverter`, and limits its angle to hold the active current.
See [Virtual Synchronous Machine Control (REGFM_B1)](@ref).
