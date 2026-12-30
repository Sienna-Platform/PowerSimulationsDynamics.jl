# Prime Movers and Turbine Governors (TG)

This section describes how mechanical power is modified to provide primary frequency control with synchronous generators. It is assumed that ``\tau_{\text{ref}} = P_{\text{ref}}`` since they are decided at nominal frequency ``ω = 1``.

## Fixed TG [`PowerSystems.TGFixed`](@extref)

This a simple model that set the mechanical torque to be equal to a proportion of the desired reference ``\tau_m = \eta P_{\text{ref}}``. To set the mechanical torque to be equal to the desired power, the value of ``\eta`` is set to 1.

## TG Type I [`PowerSystems.TGTypeI`](@extref)

This turbine governor is described by a droop controller and a low-pass filter to model the governor and two lead-lag blocks to model the servo and reheat of the turbine governor.

```math
\begin{align}
\dot{x}_{g1} &= \frac{1}{T_s}(p_{\text{in}} - x_{g1}) \tag{1a} \\
\dot{x}_{g2} &= \frac{1}{T_c} \left[ \left(1- \frac{t_3}{T_c}\right)x_{g1} - x_{g2} \right] \tag{1b} \\
\dot{x}_{g3} &= \frac{1}{T_5} \left[\left(1 - \frac{T_4}{T_5}\right)\left(x_{g2} + \frac{T_3}{T_c}x_{g1}\right) - x_{g3}  \right] \tag{1c} \\
\tau_m &= x_{g3} + \frac{T_4}{T_5}\left(x_{g2} + \frac{T_3}{T_c}x_{g1}\right) \tag{1d}
\end{align}
```

with

```math
\begin{align*}
p_{\text{in}} = P_{\text{ref}} + \frac{1}{R}(\omega_s - 1.0)
\end{align*}
```

## TG Type II [`PowerSystems.TGTypeII`](@extref)

This turbine governor is a simplified model of the Type I.

```math
\begin{align}
\dot{x}_g &= \frac{1}{T_2}\left[\frac{1}{R}\left(1 - \frac{T_1}{T_2}\right) (\omega_s - \omega) - x_g\right] \tag{2a} \\
\tau_m &= P_{\text{ref}} + x_g + \frac{1}{R}\frac{T_1}{T_2}(\omega_s - \omega) \tag{2b}
\end{align}
```

## TG Simple [`PowerSystems.TGSimple`](@extref)

This turbine governor represents a simple first-order model with droop control. It's a 1-state model suitable for basic frequency response studies.

```math
\begin{align}
T_m \dot{\tau}_m &= \left(P_{\text{ref}} + d_t (\omega_{\text{ref}} - \omega)\right) - \tau_m \tag{3a}
\end{align}
```

The `TGSimple` uses a linear relationship between frequency deviation and power output and a first order lag response with time constant ``T_m``. It is suitable for studies where detailed turbine dynamics are not critical since provides basic primary frequency response through droop control.

## TGOV1 [`PowerSystems.SteamTurbineGov1`](@extref)

This represents a classical Steam-Turbine Governor, known as TGOV1.

```math
\begin{align}
\dot{x}_{g1} &= \frac{1}{T_1} (\text{ref}_{in} - x_{g1}) \tag{4a} \\
\dot{x}_{g2} &= \frac{1}{T_3} \left(x_{g1}^\text{sat} \left(1 - \frac{T_2}{T_3}\right) - x_{g2}\right) \tag{4b}
\end{align}
```

with

```math
\begin{align}
\text{ref}_{in} &= \frac{1}{R} (P_{ref} - (\omega - 1.0)) \tag{4c} \\
x_{g1}^\text{sat} &= \left\{ \begin{array}{cl}
                        x_{g1} & \text{ if } V_{min} \le x_{g1} \le V_{max}\\
                        V_{max} & \text{ if } x_{g1} > V_{max} \\
                        V_{min} & \text{ if } x_{g1} < V_{min}
                    \end{array} \right. \tag{4d} \\
\tau_m &= x_{g2} + \frac{T_2}{T_3} x_{g1} - D_T(\omega - 1.0) \tag{4e}
\end{align}
```

## GAST [`PowerSystems.GasTG`](@extref)

This turbine governor represents the Gas Turbine representation, known as GAST.

```math
\begin{align}
\dot{x}_{g1} &= \frac{1}{T_1} (x_{in} - x_{g1}) \tag{5a} \\
\dot{x}_{g2} &= \frac{1}{T_2} \left(x_{g1}^\text{sat} - x_{g2}\right) \tag{5b} \\
\dot{x}_{g3} &= \frac{1}{T_3} (x_{g2} - x_{g3}) \tag{5c}
\end{align}
```

with

```math
\begin{align}
x_{in} &= \min\left\{P_{ref} - \frac{1}{R}(\omega - 1.0), A_T + K_T (A_T - x_{g3}) \right\} \tag{5d} \\
x_{g1}^\text{sat} &= \left\{ \begin{array}{cl}
                        x_{g1} & \text{ if } V_{min} \le x_{g1} \le V_{max}\\
                        V_{max} & \text{ if } x_{g1} > V_{max} \\
                        V_{min} & \text{ if } x_{g1} < V_{min}
                    \end{array} \right. \tag{5e} \\
\tau_m &= x_{g2}  - D_T(\omega - 1.0) \tag{5f}
\end{align}
```

## HYGOV [`PowerSystems.HydroTurbineGov`](@extref)

This represents a classical hydro governor, known as HYGOV.

```math
\begin{align}
T_f\dot{x}_{g1} &= P_{in} - x_{g1} \tag{6a} \\
\dot{x}_{g2} &= x_{g1} \tag{6b}\\
T_g \dot{x}_{g3} &= c - x_{g3} \tag{6c}\\
\dot{x}_{g4} &= \frac{1 - h}{T_w} \tag{6d}
\end{align}
```

with

```math
\begin{align}
P_{in} &= P_{ref} - \Delta \omega - R x_{g2} \tag{6e} \\
c &= \frac{x_{g1}}{r} + \frac{x_{g2}}{rT_r} \tag{6f} \\
h &= \left(\frac{x_{g4}}{x_{g3}}\right)^2 \tag{6g}\\
\tau_m &= h\cdot A_t(x_{g4} - q_{NL}) - D_{turb} \Delta\omega \cdot x_{g3} \tag{6h}
\end{align}
```

## DEGOV [`PowerSystems.DEGOV`](@extref)

This turbine governor represents the IEEE Type DEGOV Diesel Engine Governor Model. It's a 5-state model commonly used for diesel generators.

```math
\begin{align}
T_1 \dot{x}_{ecb1} &= -\Delta\omega - T_1 x_{ecb1} - x_{ecb2} \tag{7a} \\
\dot{x}_{ecb2} &= x_{ecb1} \tag{7b} \\
(T_5 + T_6) \dot{x}_{act1} &= y_1 - (T_5 + T_6) x_{act1} - x_{act2} \tag{7c} \\
\dot{x}_{act2} &= x_{act1} \tag{7d} \\
\dot{x}_{act3} &= K y_2 \tag{7e}
\end{align}
```

with

```math
\begin{align*}
\Delta\omega &= \omega - 1.0 \\
y_1 &= \frac{T_4}{T_1 T_2} (-\Delta\omega) + \frac{T_3 - T_1 T_4 / (T_1 T_2)}{T_1 T_2} x_{ecb1} + \frac{1 - T_4 / (T_1 T_2)}{T_1 T_2} x_{ecb2} \\
y_2 &= \frac{0}{T_5 T_6} y_1 + \frac{T_4 - (T_5 + T_6) \cdot 0 / (T_5 T_6)}{T_5 T_6} x_{act1} + \frac{1 - 0 / (T_5 T_6)}{T_5 T_6} x_{act2} \\
y_{delay} = e^{-s T_d} x_{act3}
P_m &= T_d y_{delay} \cdot \omega \\
\tau_m &= \frac{P_m}{\omega}
\end{align*}
```

Note that the model includes a time delay ``T_d`` applied to the final actuator output `x_{act3}`.

## DEGOV1 [`PowerSystems.DEGOV1`](@extref)

This is an enhanced version of the DEGOV model with optional droop control. It's a 5-state or 6-state model depending on the droop flag.

```math
\begin{align}
T_1 \dot{x}_{g1} &= \text{ll\_in} - T_1 x_{g1} - x_{g2} \tag{8a} \\
\dot{x}_{g2} &= x_{g1} \tag{8b} \\
(T_5 + T_6) \dot{x}_{g3} &= y_1 - (T_5 + T_6) x_{g3} - x_{g4} \tag{8c} \\
\dot{x}_{g4} &= x_{g3} \tag{8d} \\
\dot{x}_{g5} &= K y_2 \tag{8e}
\end{align}
```

If droop flag = 1, an additional state is added:

```math
\begin{align}
T_e \dot{x}_{g6} &= P_e - x_{g6} \tag{8f}
\end{align}
```

with

```math
\begin{align*}
\text{ll\_in} &= P_{ref} - (\omega - 1.0) - \text{feedback} \cdot R \\
\text{feedback} &= \begin{cases}
x_{g5} & \text{if droop\_flag} = 0 \\
x_{g6} & \text{if droop\_flag} = 1
\end{cases} \\
y_1 &= \frac{0}{T_1 T_2} \text{ll\_in} + \frac{T_3}{T_1 T_2} x_{g1} + \frac{1}{T_1 T_2} x_{g2} \\
y_2 &= \frac{0}{T_5 T_6} y_1 + \frac{T_4}{T_5 T_6} x_{g3} + \frac{1}{T_5 T_6} x_{g4} \\
P_m &= x_{g5}(T_d) \cdot \omega \\
\tau_m &= \frac{P_m}{\omega}
\end{align*}
```

### Notes

  - When droop flag = 0: feedback comes from actuator output (speed droop)
  - When droop flag = 1: feedback comes from electrical power (load droop)
  - ``P_e`` is the electrical power at the terminals, per unit of the machine

## WPIDHY [`PowerSystems.WPIDHY`](@extref)

This model represents a Woodward PID Hydro Turbine Governor, a 7-state model designed for hydro turbine control.

```math
\begin{align}
T_{reg} \dot{x}_{g1} &= \text{reg} \cdot x_{in} - x_{g1} \tag{9a} \\
\dot{x}_{g2} &= K_i' \cdot \text{pid\_input} + \frac{K_p'}{K_i'} x_{g2} \tag{9b} \\
T_a \dot{x}_{g3} &= \text{pid\_out} - x_{g3} \tag{9c} \\
T_a \dot{x}_{g4} &= -\frac{K_d'}{T_a} \text{pid\_input} - x_{g4} \tag{9d} \\
T_b \dot{x}_{g5} &= x_{g3} - x_{g5} \tag{9e} \\
\dot{x}_{g6} &= \text{clamp}(x_{g5}, V_{min}, V_{max}) \quad \text{with windup protection} \tag{9f} \\
\frac{T_w}{2} \dot{x}_{g7} &= \text{power\_at\_gate} + T_w x_{g7} - x_{g7} \tag{9g}
\end{align}
```

with

```math
\begin{align*}
x_{in} &= P_e - P_{ref} \\
\text{pid\_input} &= x_{g1} - (\omega - \omega_\text{ref}) \\
K_p' &= (-T_a K_i) + K_p \\
K_d' &= (T_a^2 K_i) - (T_a K_p) + K_d \\
K_i' &= K_i \\
\text{pi\_out} &= \text{pid\_input} \cdot K_p' + x_{g2} \\
\text{pd\_out} &= x_{g4} + \frac{K_d'}{T_a} \text{pid\_input} \\
\text{pid\_out} &= \text{pi\_out} + \text{pd\_out} \\
\text{power\_at\_gate} &= f(\text{clamp}(x_{g6}, G_{min}, G_{max})) \\
P_m &= \text{clamp}(x_{g7}, P_{min}, P_{max}) - D(\omega - \omega_\text{ref}) \\
\tau_m &= \frac{P_m}{\omega}
\end{align*}
```

Note that this model includes:

  - Includes nonlinear gate-to-power mapping function
  - ``P_e`` is the electrical power at the terminals, per unit of the machine
  - Water inertia modeled with lead-lag compensation

## PIDGOV [`PowerSystems.PIDGOV`](@extref)

This model represents a PID Turbine Governor, typically used for hydro applications. It's a 7-state model with configurable feedback.

```math
\begin{align}
T_{reg} \dot{x}_{g1} &= R_{perm} \cdot x_{in} - x_{g1} \tag{10a} \\
\dot{x}_{g2} &= K_i \cdot \text{pid\_input} \tag{10b} \\
T_a \dot{x}_{g3} &= \text{pi\_out} - x_{g3} \tag{10c} \\
T_a \dot{x}_{g4} &= -\frac{K_d}{T_a} \text{pid\_input} - x_{g4} \tag{10d} \\
T_a \dot{x}_{g5} &= (x_{g3} + \text{pd\_out}) - x_{g5} \tag{10e} \\
\dot{x}_{g6} &= \text{clamp}\left(\frac{x_{g5} - x_{g6}}{T_b}, V_{min}, V_{max}\right) \quad \text{with windup protection} \tag{10f} \\
\frac{T_z}{2} \dot{x}_{g7} &= \text{power\_at\_gate} + T_z x_{g7} - x_{g7} \tag{10g}
\end{align}
```

with

```math
\begin{align*}
x_{in} &= \begin{cases}
P_{ref} - P_e & \text{if feedback\_flag} = 0 \\
P_{ref} - x_{g6} & \text{if feedback\_flag} = 1
\end{cases} \\
\text{pid\_input} &= x_{g1} - (\omega - \omega_\text{ref}) \\
\text{pi\_out} &= K_p \cdot \text{pid\_input} + x_{g2} \\
\text{pd\_out} &= x_{g4} + \frac{K_d}{T_a} \text{pid\_input} \\
T_z &= A_{tw} \cdot T_w \\
\text{power\_at\_gate} &= f(\text{clamp}(x_{g6}, G_{min}, G_{max})) \\
P_m &= x_{g7} - D_{turb}(\omega - \omega_\text{ref}) \\
\tau_m &= \frac{P_m}{\omega}
\end{align*}
```

Note that this model includes:

  - Configurable feedback: electrical power at the terminals, per unit of the machine, or gate position
  - Modified integrator with rate limiting for gate servo
  - Water column dynamics with surge tank effects
  - Nonlinear gate-to-power characteristic curve

## IEEEG1 [`PowerSystems.IEEETurbineGov1`](@extref)

The IEEE Type 1 speed governor with a steam turbine of four stages, with 6 states.
Equations checked against public block diagrams.

```math
\begin{align}
T_1 \dot{x}_{g1} &= K \left(1 - \frac{T_2}{T_1}\right) \Delta\omega - x_{g1} \tag{11a} \\
\dot{x}_{g2} &= \text{clamp}\left(\frac{P_{ref} - y - x_{g2}}{T_3}, U_c, U_0\right) \tag{11b} \\
T_4 \dot{x}_{g3} &= x_{g2} - x_{g3} \tag{11c} \\
T_5 \dot{x}_{g4} &= x_{g3} - x_{g4} \tag{11d} \\
T_6 \dot{x}_{g5} &= x_{g4} - x_{g5} \tag{11e} \\
T_7 \dot{x}_{g6} &= x_{g5} - x_{g6} \tag{11f}
\end{align}
```

with

```math
\begin{align*}
\Delta\omega &= \omega - 1.0 \\
y &= x_{g1} + K \frac{T_2}{T_1} \Delta\omega \\
P_m &= K_1 x_{g3} + K_3 x_{g4} + K_5 x_{g5} + K_7 x_{g6} \\
\tau_m &= \frac{P_m}{\omega}
\end{align*}
```

The valve position ``x_{g2}`` has the non-windup limits `valve_position_limits`, in per unit on the base power of the machine.
There is no dead band and no valve curve, as in the PSS/E model.

  - ``P_{ref}`` is a valve position: the mechanical power divided by ``K_1 + K_3 + K_5 + K_7``. The initialization sets it.
  - `T3` must be positive. `T1`, `T4`, `T5`, `T6` and `T7` can be zero, and `T1 = 0` needs `T2 = 0`.
  - `U_c` is the closing rate, so it is zero or negative.
  - The model has one unit, on the high pressure shaft. `K2`, `K4`, `K6` and `K8` drive a second unit, so the build stops if one of them is not zero.

## GGOV1 [`PowerSystems.GeneralGovModel`](@extref)

The General Electric general governor and turbine, with nine states, and one more for its acceleration limiter.
A low value select takes the smallest of the speed control, the load limiter and the acceleration limiter.
Equations checked against public block diagrams.

```math
\begin{align}
T_{pelec} \dot{P}_e &= c \, P_{\text{elec}} - P_e \tag{12a} \\
T_{d,gov} \dot{x}_{g1} &= -\left(\frac{K_{d,gov}}{T_{d,gov}} e + x_{g1}\right) \tag{12b} \\
\dot{x}_{g2} &= \frac{K_{i,gov}}{K_{p,gov}} (f_{sr} - x_{g2}) \tag{12c} \\
\dot{x}_{g3} &= \text{clamp}\left(\frac{f_{sr} - x_{g3}}{T_{act}}, R_{close}, R_{open}\right) \tag{12d} \\
T_b \dot{x}_{g4} &= \left(1 - \frac{T_c}{T_b}\right) K_{turb} (W_f(t - T_{eng}) - W_{fnl}) - x_{g4} \tag{12e} \\
T_{f,load} \dot{x}_{g5} &= x_{g9} + \frac{T_{sa}}{T_{sb}} W_h - x_{g5} \tag{12f} \\
\dot{x}_{g6} &= \frac{K_{i,load}}{K_{p,load}} (f_{sr} - x_{g6}) \tag{12g} \\
T_a \dot{x}_{g8} &= \Delta\omega - x_{g8} \tag{12h} \\
T_{sb} \dot{x}_{g9} &= \left(1 - \frac{T_{sa}}{T_{sb}}\right) W_h - x_{g9} \tag{12i} \\
T_l \dot{x}_{g10} &= f_{sel} - x_{g10} \tag{12j}
\end{align}
```

with

```math
\begin{align*}
\Delta\omega &= \omega - 1.0 \\
c &= \frac{S_{machine}}{T_{rate}} \\
e &= \text{clamp}\left(\text{deadband}(P_{ref} - \Delta\omega - R \, s, -db, db), e_{min}, e_{max}\right) \\
s &= \begin{cases} P_e & R_{select} = 1 \\ x_{g3} & R_{select} = -1 \\ 0 & R_{select} = 0 \end{cases} \\
f_{srn} &= K_{p,gov} e + \frac{K_{d,gov}}{T_{d,gov}} e + x_{g1} + x_{g2} \\
f_{srt} &= \min\left(1, K_{p,load} \left(\frac{L_{dref}}{K_{turb}} + W_{fnl} - x_{g5}\right) + x_{g6}\right) \\
a &= \frac{\Delta\omega - x_{g8}}{T_a} \\
f_{sra} &= \begin{cases} x_{g10} + K_a T_l (A_{set} - a) & K_a > 0 \text{ and } A_{set} > 0 \\ \infty & \text{otherwise} \end{cases} \\
f_{sel} &= \min(f_{srn}, f_{srt}, f_{sra}) \\
f_{sr} &= \text{clamp}(f_{sel}, V_{min}, V_{max}) \\
W_f &= \begin{cases} x_{g3} & fuel\_flag = 0 \\ x_{g3} \, \omega & fuel\_flag = 1 \end{cases} \\
W_h &= \begin{cases} W_f \, \omega^{D_m} & D_m < 0 \\ W_f & D_m \ge 0 \end{cases} \\
P_m &= x_{g4} + \frac{T_c}{T_b} K_{turb} (W_f(t - T_{eng}) - W_{fnl}) - \max(D_m, 0) \Delta\omega \\
\tau_m &= \frac{P_m}{c \, \omega}
\end{align*}
```

The governor is in per unit of the turbine rating `T_rate`, in MW. With `T_rate = 0` it uses the base power of the machine, so ``c = 1``.

  - The integrators (12c) and (12g) follow the selected signal ``f_{sr}``, which prevents windup. With a proportional gain of zero, the integrator takes the error times the integral gain, inside the valve limits.
  - ``P_{ref}`` is the droop signal ``s`` times ``R``. The initialization sets it.
  - ``P_{\text{elec}}`` is the electrical power at the terminals, per unit of the machine.
  - The acceleration limiter does not act at rest. See [Acceleration Limiter](@ref).
  - The model has no supervisory control, so `Ki_mw` must be zero. The control is a [disabled block](@ref "Disabled Blocks"), so there is no state ``x_{g7}``.
  - `Rselect = -2`, the droop from the governor output, is not available.
  - `R_lim` has no effect.
  - `T_act`, `K_turb` and `Ta` must be positive. `Tpelec` and `Tf_load` can be zero. `Td_gov`, `Tb` and `Tsb` can be zero if `Kd_gov`, `Tc` and `Tsa` are zero.
  - A delay `T_eng` larger than zero needs a solver for [time delays](@ref "Delays").

### Acceleration Limiter

While the acceleration limiter acts, the fuel signal rises by ``K_a (A_{set} - a)`` per second, and falls if the acceleration ``a`` of the shaft is above ``A_{set}``.
The published diagram writes this with the time step ``\Delta t`` of the simulator:

```math
f_{sra}(t) = f_{sel}(t - \Delta t) + K_a \Delta t (A_{set} - a(t))
```

A solver with a variable step has no such ``\Delta t``.
Here the lag ``x_{g10}`` takes the place of the signal one step ago, with the time constant ``T_l`` = 1 ms in the place of ``\Delta t``.
While the limiter acts, ``f_{sel} = f_{sra}``, so equation (12j) gives ``\dot{x}_{g10} = K_a (A_{set} - a)`` for each ``T_l``, and the result does not depend on the steps of the solver.

  - The state `:x_g10` comes after the states of the data. Without the limiter, for `Ka = 0` or `A_set = 0`, the simulation does not add it. Neither of them can be negative.
  - The lag makes the limiter late by about 1 ms. Against the exact limiter this changes the power by up to 0.0001 pu after a step of the reference and 0.0025 pu after a fault next to the unit.
  - At rest the limiter has a margin of only ``K_a T_l A_{set}``, 0.0001 pu with the usual data. So it acts in each event that raises the fuel signal faster than ``K_a (A_{set} - a)``, also a small one. With the usual data, a step of 0.02 of ``P_{ref}`` with ``R_{open} = 1`` gives up to 0.16 pu less power than without the limiter.
  - The linear model leaves the limiter out, because it does not act at rest. The state adds one eigenvalue of ``-1 / T_l`` = -1000, which moves no other state.

## GGOV3 `PowerSystems.GGOV3`

GGOV1 with more blocks: a filter for the speed, a second lead-lag in the turbine, and the supervisory control.
Equations (12a) to (12j) apply, with these changes:

```math
\begin{align}
\dot{x}_{g7} &= K_{i,mw} (P_{mw,set} - P_e) \tag{13a} \\
T_{bd} \dot{x}_{g11} &= \left(1 - \frac{T_{cd}}{T_{bd}}\right) (W_f - W_{fnl}) - x_{g11} \tag{13b} \\
T_b \dot{x}_{g4} &= \left(1 - \frac{T_c}{T_b}\right) K_{turb} y_{11} - x_{g4} \tag{13c}
\end{align}
```

with

```math
\begin{align*}
e &= \text{clamp}\left(\text{deadband}(P_{ref} + x_{g7} - \Delta\omega - R \, s, -db, db), e_{min}, e_{max}\right) \\
y_{11} &= x_{g11} + \frac{T_{cd}}{T_{bd}} (W_f - W_{fnl}) \\
P_m &= x_{g4} + \frac{T_c}{T_b} K_{turb} y_{11} - \max(D_m, 0) \Delta\omega \\
\Delta\omega &= \text{clamp}\left(\omega - 1 - (1 - k_{band}) \, \text{clamp}(\omega - 1, b_{min}, b_{max}), \omega_{min}, \omega_{max}\right)
\end{align*}
```

``k_{band}`` is `band_gain`, the limits ``b`` are `speed_band`, and the limits of ``\Delta\omega`` are `speed_lim`.
``x_{g7}`` has the non-windup limits ``\pm 1.1 R``. With `Ki_mw = 0` the supervisory control is a [disabled block](@ref "Disabled Blocks"), so there is no state ``x_{g7}``.

  - With `speed_lim = (0, 0)`, the speed has no limits.
  - The initialization sets `P_mw_set` to the electric power at the start.
  - The model has no delay, so `T_eng` must be zero.
  - The model always has the state ``x_{g10}`` of the [Acceleration Limiter](@ref).
  - `speed_band` must be around zero, and `Tcd > 0` needs `Tbd > 0`.

## Hydro Governors with a Gate Servo

`PowerSystems.HYG3`, `PowerSystems.HYGOV4` and `PowerSystems.HYGOVR` have the same servo and turbine, and different controls:

```math
\begin{align}
T_p \dot{x}_{servo} &= K_g u_g - x_{servo} \tag{14a} \\
\dot{x}_{gate} &= x_{servo} \tag{14b} \\
T_w \dot{x}_{flow} &= h_0 - h \tag{14c}
\end{align}
```

with

```math
\begin{align*}
h &= \left(\frac{x_{flow}}{g(x_{gate})}\right)^2 \\
P_m &= A_t h (x_{flow} - q_{nl}) - D_{turb} \Delta\omega \, x_{gate} \\
\Delta\omega &= \omega - \omega_{ref} \\
\tau_m &= \frac{P_m}{c \, \omega}, \quad c = \frac{S_{machine}}{T_{rate}}
\end{align*}
```

``x_{servo}`` has the non-windup limits `V_lim`, and ``x_{gate}`` the non-windup limits `G_lim`.
``g`` is the line through the points of `gate_curve`, from the gate to the power.

  - The points (0, 0) and (1, 1) are added if they are not in the curve. An empty curve is a straight line.
  - The governor is in per unit of `T_rate`, in MW. With `T_rate = 0`, it uses the base power of the machine, so ``c = 1``.
  - ``P_{\text{elec}}`` in the controls below is the electrical power at the terminals, per unit of the machine.
  - `Tw`, `At`, `h0` and the gain of the servo must be positive.
  - The dead band `db` applies to ``\Delta\omega`` in the controls below. The dead band of the gate is not in the models.

### HYG3 `PowerSystems.HYG3`

With `PID_Flag = true`, a PID control acts on the error of the speed and the droop:

```math
\begin{align}
T_t \dot{x}_{pe} &= c \, P_{\text{elec}} - x_{pe} \tag{15a} \\
T_d \dot{x}_{in} &= P_{ref} - \Delta\omega - R_{gate} y - R_{elec} x_{pe} - x_{in} \tag{15b} \\
\dot{x}_{int} &= K_i x_{in} \tag{15c} \\
T_f \dot{x}_{der} &= x_{in} - x_{der} \tag{15d} \\
y &= K_2 x_{in} + x_{int} + \frac{K_1}{T_f} (x_{in} - x_{der}), \quad u_g = y - x_{gate} \tag{15e}
\end{align}
```

With `PID_Flag = false`, the control has the first and the second derivative of the speed, with two more states:

```math
\begin{align}
T_d \dot{x}_{in} &= \Delta\omega - x_{in} \tag{16a} \\
\dot{x}_{int} &= K_i \left(P_{ref} - x_{in} - \frac{K_1}{T_f} (x_{in} - x_{der}) - \frac{K_2}{T_f^2} (x_{in} - x_{dd1} - x_{dd2}) - R_{gate} x_{int} - R_{elec} x_{pe}\right) \tag{16b} \\
T_f \dot{x}_{dd1} &= x_{in} - x_{dd1} \tag{16c} \\
T_f \dot{x}_{dd2} &= x_{in} - x_{dd1} - x_{dd2} \tag{16d}
\end{align}
```

Equations (15a) and (15d) stay, and ``u_g = x_{int} - x_{gate}``.

### HYGOV4 `PowerSystems.HYGOV4`

A control with a permanent and a temporary droop, where ``K_g = 1 / T_g``:

```math
\begin{align}
T_r \dot{x}_{temp} &= x_{gate} - x_{temp} \tag{17a} \\
u_g &= P_{ref} - \Delta\omega - R_{perm} x_{gate} - R_{temp} (x_{gate} - x_{temp}) \tag{17b}
\end{align}
```

### HYGOVR `PowerSystems.HYGOVR`

A control with four lead-lags in series and an integrator:

```math
\begin{align}
T_t \dot{x}_{pe} &= c \, P_{\text{elec}} - x_{pe} \tag{18a} \\
T_d \dot{x}_{in} &= \Delta\omega - x_{in} \tag{18b} \\
\dot{x}_{int} &= K_i (P_{ref} - y_4 - R \, s) \tag{18c} \\
T_{2k} \dot{x}_{ll,k} &= \left(1 - \frac{T_{2k-1}}{T_{2k}}\right) y_{k-1} - x_{ll,k} \tag{18d} \\
y_k &= x_{ll,k} + \frac{T_{2k-1}}{T_{2k}} y_{k-1}, \quad y_0 = x_{in}, \quad k = 1, \dots, 4 \tag{18e}
\end{align}
```

``x_{int}`` has the non-windup limits `P_lim`, and ``u_g = x_{int} - x_{gate}``.
The droop signal ``s`` is ``x_{pe}`` for `Tt > 0`, and ``x_{int}`` for `Tt = 0`.
