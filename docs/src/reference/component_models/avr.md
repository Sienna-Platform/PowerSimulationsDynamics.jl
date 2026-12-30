# Automatic Voltage Regulators (AVR)

AVR are used to determine the voltage in the field winding ``v_f`` (or ``V_f``) in the model.

## Voltage Compensation

An exciter controls the voltage of its terminal.
With the fields `R_comp` and `X_comp` of a [`PowerSystems.DynamicGenerator`](@extref), it controls the voltage

```math
V_c = \left| V_{RI} - (R_{comp} + j X_{comp}) I_{RI} \right|
```

with the current ``I_{RI}`` out of the generator, in per unit of the machine.
A positive `X_comp` controls the voltage at a point in the network, such as the high side of the transformer of the unit.
A negative `X_comp` lets parallel units at one bus share the reactive power.

  - The values can be zero, and then the exciter controls the voltage of the terminal.
  - `V_ref` is the reference of the compensated voltage. The start calculates it, and the field voltage at the start does not change.
  - An `AVRFixed` does not control a voltage, so it does not use the compensation.
  - The time constant `Tr` of the exciter does not act on the change of the compensation.

## Fixed AVR [`PowerSystems.AVRFixed`](@extref)

This is a simple model that set the field voltage to be equal to a desired constant value ``v_f = v_{\text{fix}}``.

## Simple AVR [`PowerSystems.AVRSimple`](@extref)

This depicts the most basic AVR, on which the field voltage is an integrator over the difference of the measured voltage and a reference:

```math
\begin{align}
\dot{v}_f = K_v(v_{\text{ref}} - v_h) \tag{1a}
\end{align}
```

## AVR Type I [`PowerSystems.AVRTypeI`](@extref)

This AVR is a simplified version of the IEEE DC1 AVR model:

```math
\begin{align}
\dot{v}_f &= -\frac{1}{T_e} \left[ V_f(K_e + S_e(v_f))-v_{r1} \right] \tag{2a} \\
\dot{v}_{r1} &= \frac{1}{T_a} \left[ K_a\left(v_{\text{ref}} - v_m - v_{r2} - \frac{K_f}{T_f}v_f\right) - v_{r1} \right]   \tag{2b} \\
\dot{v}_{r2} &=  -\frac{1}{T_f} \left[ \frac{K_f}{T_f}v_f + v_{r2} \right]  \tag{2c} \\
\dot{v}_m &= \frac{1}{T_r} (v_h - v_m) \tag{2d}
\end{align}
```

with the ceiling function:

```math
\begin{align*}
S_e(v_f) = A_e \exp(B_e|v_f|)
\end{align*}
```

## AVR Type II [`PowerSystems.AVRTypeII`](@extref)

This model represents a static exciter with higher gains and faster response than the Type I:

```math
\begin{align}
\dot{v}_f &= -\frac{1}{T_e} \left[ V_f(1 + S_e(v_f))-v_{r} \right] \tag{3a} \\
\dot{v}_{r1} &= \frac{1}{T_1} \left[ K_0\left(1 - \frac{T_2}{T_1} \right)(v_{\text{ref}} - v_m) - v_{r1}  \right] \tag{3b} \\
\dot{v}_{r2} &=  \frac{1}{K_0 T_3} \left[ \left( 1 - \frac{T_4}{T_3} \right) \left( v_{r1} + K_0\frac{T_2}{T_1}(v_{\text{ref}} - v_m)\right) - K_0 v_{r2} \right]  \tag{3c} \\
\dot{v}_m &= \frac{1}{T_r} (v_h - v_m) \tag{3d}
\end{align}
```

with

```math
\begin{align*}
v_r &= K_0v_{r2} + \frac{T_4}{T_3} \left( v_{r1} + K_0\frac{T_2}{T_1}(v_{\text{ref}} - v_m)\right) \\
S_e(v_f) &= A_e \exp(B_e|v_f|)
\end{align*}
```

## Excitation System AC1A [`PowerSystems.ESAC1A`](@extref)

The model represents the 5-states IEEE Type AC1A Excitation System Model:

```math
\begin{align}
\dot{V}_m &= \frac{1}{T_r} (V_{h} - V_m) \tag{4a} \\
\dot{V}_{r1} &= \frac{1}{T_b} \left(V_{in} \left(1 - \frac{T_c}{T_b}\right) - V_{r1}\right) \tag{4b} \\
\dot{V}_{r2} &= \frac{1}{T_a} (K_a V_{out} - V_{r2}) \tag{4c} \\
\dot{V}_e &= \frac{1}{T_e} (V_r - V_{FE}) \tag{4d} \\
\dot{V}_{r3} &= \frac{1}{T_f} \left( - \frac{K_f}{T_f}V_{FE} - V_{r3} \right) \tag{4e} \\
\end{align}
```

with

```math
\begin{align*}
I_N &= \frac{K_c}{V_e} X_{ad}I_{fd} \\
V_{FE} &= K_d X_{ad}I_{fd} + K_e V_e + S_e V_e \\
S_e &= \left\{\begin{array}{cl} B\frac{(V_e-A)^2}{V_e} & \text{ if } V_e > A \\ 0 & \text{otherwise} \end{array} \right. \\
V_{F1} &= V_{r3} + \frac{K_f}{T_f} V_{FE} \\
V_{in} &= V_{ref} - V_m - V_{F1} \\
V_{out} &= V_{r1} + \frac{T_c}{T_b} V_{in} \\
V_f &= V_e f(I_N) \\
f(I_N) &= \left\{\begin{array}{cl}
    1 & \text{ if }I_N \le 0 \\
    1 - 0.577 I_N & \text{ if } 0 < I_N \le 0.433 \\
    \sqrt{0.75 - I_N^2} & \text{ if } 0.433 < I_N \le 0.75 \\
    1.732(1-I_N) & \text{ if } 0.75 <  I_N \le 1 \\
    0 & \text{ if } I_N > 1 \end{array} \right.
\end{align*}
```

on which ``X_{ad}I_{fd}`` is the field current coming from the generator and ``V_{h}`` is the terminal voltage, and ``A,B`` are the saturation coefficients computed using the ``E_1, E_2, S_e(E_1), S_e(E_2)`` data.

`Tr`, `Tb` and `Ta` can be zero, and the block then has no lag.
`Tb = 0` needs `Tc = 0`; other values give an error at the build.

## Simplified Excitation System [`PowerSystems.SEXS`](@extref)

The model for the 2 states excitation system SEXS:

```math
\begin{align}
\dot{V}_f &= \frac{1}{T_e} (V_{LL} - V_f) \tag{5a} \\
\dot{V}_r &= \frac{1}{T_b} \left[\left(1 - \frac{T_a}{T_b}\right) V_{in} - V_r \right] \tag{5b}
\end{align}
```

with

```math
\begin{align*}
V_{in} &= V_{ref} + V_s - V_h \\
V_{LL} &= V_r + \frac{T_a}{T_b}V_{in} \\
\end{align*}
```

on which ``V_h`` is the terminal voltage and ``V_s`` is the PSS output signal.

## Excitation System ST1 [`PowerSystems.EXST1`](@extref)

The model represents the 4-states IEEE Type ST1 Excitation System Model:

```math
\begin{align}
\dot{V}_m &= \frac{1}{T_r} (V_{h} - V_m) \tag{6a} \\
\dot{V}_{rll} &= \frac{1}{T_b} \left(V_{in} \left(1 - \frac{T_c}{T_b}\right) - V_{rll}\right) \tag{6b} \\
\dot{V}_{r} &= \frac{1}{T_a} (V_{LL} - V_{r}) \tag{6c} \\
\dot{V}_{fb} &= \frac{1}{T_f} \left( - \frac{K_f}{T_f}V_{r} - V_{fb} \right) \tag{6d} \\
\end{align}
```

with

```math
\begin{align*}
V_{in} &= V_{ref} - V_m - y_{hp} \\
V_{LL} &= V_{r} + \frac{T_c}{T_b} V_{in} \\
y_{hp} &= V_{fb} + \frac{K_f}{T_f} V_r \\
V_f &= V_r \\
\end{align*}
```

on which ``V_h`` is the terminal voltage.

## Excitation System EXAC1 [`PowerSystems.EXAC1`](@extref)

The model represents the 5-states IEEE Type EXAC1 Excitation System Model:

```math
\begin{align}
\dot{V}_m &= \frac{1}{T_r} (V_{h} - V_m) \tag{7a} \\
\dot{V}_{r1} &= \frac{1}{T_b} \left(V_{in} \left(1 - \frac{T_c}{T_b}\right) - V_{r1}\right) \tag{7b} \\
\dot{V}_{r2} &= \frac{1}{T_a} (K_a V_{out} - V_{r2}) \tag{7c} \\
\dot{V}_e &= \frac{1}{T_e} (V_r - V_{FE}) \tag{7d} \\
\dot{V}_{r3} &= \frac{1}{T_f} \left( - \frac{K_f}{T_f}V_{FE} - V_{r3} \right) \tag{7e} \\
\end{align}
```

with

```math
\begin{align*}
I_N &= \frac{K_c}{V_e} X_{ad}I_{fd} \\
V_{FE} &= K_d X_{ad}I_{fd} + K_e V_e + S_e V_e \\
S_e &= \left\{\begin{array}{cl} B\frac{(V_e-A)^2}{V_e} & \text{ if } V_e > A \\ 0 & \text{otherwise} \end{array} \right. \\
V_{F1} &= V_{r3} + \frac{K_f}{T_f} V_{FE} \\
V_{in} &= V_{ref} - V_m - V_{F1} \\
V_{out} &= V_{r1} + \frac{T_c}{T_b} V_{in} \\
V_f &= V_e f(I_N) \\
f(I_N) &= \left\{\begin{array}{cl}
    1 & \text{ if }I_N \le 0 \\
    1 - 0.577 I_N & \text{ if } 0 < I_N \le 0.433 \\
    \sqrt{0.75 - I_N^2} & \text{ if } 0.433 < I_N \le 0.75 \\
    1.732(1-I_N) & \text{ if } 0.75 <  I_N \le 1 \\
    0 & \text{ if } I_N > 1 \end{array} \right.
\end{align*}
```

on which ``X_{ad}I_{fd}`` is the field current coming from the generator and ``V_{h}`` is the terminal voltage, and ``A,B`` are the saturation coefficients computed using the ``E_1, E_2, S_e(E_1), S_e(E_2)`` data.

## Excitation System ST8C [`PowerSystems.ST8C`](@extref)

The model represents the 5-states IEEE Type ST8C Excitation System Model:

```math
\begin{align}
T_r \dot{V}_m &= V_{h} - V_m \tag{8a} \\
\dot{x}_{a1} &= \begin{cases}
V_{\pi_{in}} & \text{if } V_{\pi_{min}} < K_{pr} V_{\pi_{in}} + K_{ir} x_{a1} < V_{\pi_{max}} \\
0 & \text{otherwise}
\end{cases} \tag{8b} \\
\dot{x}_{a2} &= \begin{cases}
I_{fd_{diff}} & \text{if } V_{a_{min}} < K_{pa} I_{fd_{diff}} + K_{ia} x_{a2} < V_{a_{max}} \\
0 & \text{otherwise}
\end{cases} \tag{8c} \\
T_a \dot{x}_{a3} &= \begin{cases}
K_a \pi_{out} - x_{a3} & \text{if } V_{r_{min}} < x_{a3} < V_{r_{max}} \\
0 & \text{otherwise}
\end{cases} \tag{8d} \\
T_f \dot{x}_{a4} &= K_f I_{fd} - x_{a4} \tag{8e} \\
\end{align}
```

with

```math
\begin{align*}
V_e &= \begin{cases}
\left|\bar{K}_p \bar{V} + j \left(K_{i1} + \bar{K}_p X_l\right) \bar{I}\right| & \text{if SW1\_Flag} < 2 \\
K_p & \text{otherwise}
\end{cases} \\
V_{\pi_{in}} &= V_{ref} + V_s - V_m \\
I_{fd_{ref}} &= \text{clamp}(K_{pr} V_{\pi_{in}} + K_{ir} x_{a1}, V_{\pi_{min}}, V_{\pi_{max}}) \\
I_{fd_{diff}} &= I_{fd_{ref}} - x_{a4} \\
\pi_{out} &= \text{clamp}(K_{pa} I_{fd_{diff}} + K_{ia} x_{a2}, V_{a_{min}}, V_{a_{max}}) \\
I_{N1} &= \frac{K_{c1} I_{fd}}{V_e} \\
F_{ex} &= f(I_{N1}) \\
V_{b1} &= \min(F_{ex} V_e, V_{B1_{max}}) \\
V_{e2} &= K_{i2} |\bar{I}| \\
V_{b2} &= \begin{cases}
\min\left(V_{e2} f\left(\frac{K_{c2} I_{fd}}{V_{e2}}\right), V_{B2_{max}}\right) & \text{if } V_{e2} > 0 \\
0 & \text{otherwise}
\end{cases} \\
E_{fd} &= V_{b1} x_{a3} + V_{b2} \\
f(I_N) &= \left\{\begin{array}{cl}
    1 & \text{ if }I_N \le 0 \\
    1 - 0.577 I_N & \text{ if } 0 < I_N \le 0.433 \\
    \sqrt{0.75 - I_N^2} & \text{ if } 0.433 < I_N \le 0.75 \\
    1.732(1-I_N) & \text{ if } 0.75 <  I_N \le 1 \\
    0 & \text{ if } I_N > 1 \end{array} \right.
\end{align*}
```

on which ``I_{fd}`` is the field current from the generator, ``V_{h}`` is the terminal voltage, and ``V_s`` is the PSS output signal.

### Notes

  - The rectifier function ``f(I_N)`` models the characteristic of a three-phase full-wave rectifier
  - ``\bar{I}`` is the phasor of the current that the machine gives, per unit of the machine. With ``K_{i2} = 0``, ``V_{b2}`` is zero
  - ``\bar{V}`` is the phasor of the terminal voltage, and ``\bar{K}_p = K_p e^{j \theta_p}``
  - `SW1_Flag = 1` selects the source from the terminal, and `SW1_Flag = 2` the constant source. The model defines only these two values. A value of 0 is the same as 1 and gives a warning, and any other value is an error

## Excitation System ST6B [`PowerSystems.ST6B`](@extref)

The model represents the 4-states IEEE Type ST6B Excitation System Model:

```math
\begin{align}
T_r \dot{V}_m &= V_{h} - V_m \tag{9a} \\
\dot{x}_{i} &= \begin{cases}
V_{\pi_{in}} & \text{if } V_{a_{min}} < K_{pa} V_{\pi_{in}} + K_{ia} x_{i} < V_{a_{max}} \\
0 & \text{otherwise}
\end{cases} \tag{9b} \\
T_{da} \dot{x}_{d} &= -K_{da} V_{\pi_{in}} - x_{d} \tag{9c} \\
\dot{V}_{g} &= \frac{1}{T_g} (K_g E_{fd} - V_g) \tag{9d} \\
\end{align}
```

with

```math
\begin{align*}
V_{\pi_{in}} &= V_{ref} + V_s - V_m \\
\text{PI output} &= \text{clamp}(K_{pa} V_{\pi_{in}} + K_{ia} x_{i}, V_{a_{min}}, V_{a_{max}}) \\
\text{PD output} &= x_{d} + \frac{K_{da}}{T_{da}} V_{\pi_{in}} \\
V_a &= \text{PI output} + \text{PD output} \\
\text{FF output} &= (V_a - V_g) K_m + K_{ff} V_a \\
V_{r1} &= \max((I_{lr} K_{ci} - X_{ad} I_{fd}) K_{lr}, V_{r_{min}}) \\
V_{r2} &= \text{clamp}(\text{FF output}, V_{r_{min}}, V_{r_{max}}) \\
V_r &= \min(V_{r1}, V_{r2}) \\
E_{fd} &= V_r V_m \\
\end{align*}
```

on which ``X_{ad} I_{fd}`` is the field current from the generator, ``V_{h}`` is the terminal voltage, and ``V_s`` is the PSS output signal. Finally, the derivative block implements a high-pass filter:

```math
\text{PD output} = x_d + \frac{K_{da}}{T_{da}} u, \quad T_{da} \dot{x}_d = -\frac{K_{da}}{T_{da}} u - x_d
```

while the current limiter ensures:

```math
V_{r1} = \max((I_{lr} K_{ci} - X_{ad} I_{fd}) K_{lr}, V_{r_{min}})
```

### Notes

  - The derivative term uses a high-pass filter implementation
  - Current limiting is active when field current exceeds the reference value ``I_{lr}``
  - The exciter output is the minimum of voltage-limited and current-limited values
  - If the current limiter is active at the operating point, the simulation uses ten times the field current as ``I_{lr}``, with a warning. The data of the user does not change

## Excitation System IEEET1 [`PowerSystems.IEEET1`](@extref)

The IEEE Type 1 DC exciter of 1968, with 4 states.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_t &= V_h - V_t \tag{10a} \\
T_a \dot{V}_{r1} &= K_a (V_{ref} + V_s - V_t - V_F) - V_{r1} \tag{10b} \\
T_e \dot{V}_f &= V_r - K_e V_f - S(V_f) \tag{10c} \\
T_f \dot{V}_{r2} &= -V_F \tag{10d}
\end{align}
```

with

```math
\begin{align*}
V_F &= V_{r2} + \frac{K_f}{T_f} V_f \\
V_r &= \text{clamp}(V_{r1}, V_{r_{min}}, V_{r_{max}}) \\
S(V_f) &= \left\{\begin{array}{cl} B (V_f - A)^2 & \text{ if } V_f > A \\ 0 & \text{otherwise} \end{array} \right.
\end{align*}
```

``V_{r1}`` has a non-windup limit, ``V_h`` is the terminal voltage, ``V_s`` is the PSS output and ``A, B`` are the saturation coefficients.

  - `Te`, `Tf` and `Ka` must be positive.
  - `Ke = 0` selects the PSS/E automatic setting: ``K_e = V_{r_{max}}/(10 V_{f0}) - S(V_{f0})/V_{f0}``. The simulation keeps the computed value to itself, so your system keeps `Ke = 0`, and each simulation computes it again.
  - `Vr_lim.max = 0` (PSS/E automatic limit) is not supported.
  - Set both `Se` to zero for no saturation. A single zero gives an error.
  - `switch` has no effect.

## Excitation System ESDC1A [`PowerSystems.ESDC1A`](@extref)

The IEEE Type DC1A exciter, with 5 states: IEEET1 with a lead-lag before the regulator.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_t &= V_h - V_t \tag{11a} \\
T_b \dot{V}_{r1} &= \left(1 - \frac{T_c}{T_b}\right) V_{in} - V_{r1} \tag{11b} \\
T_a \dot{V}_{r2} &= K_a \left(V_{r1} + \frac{T_c}{T_b} V_{in}\right) - V_{r2} \tag{11c} \\
T_e \dot{V}_f &= V_r - K_e V_f - S(V_f) \tag{11d} \\
T_f \dot{V}_{r3} &= -V_F \tag{11e}
\end{align}
```

with ``V_{in} = V_{ref} + V_s - V_t - V_F``, ``V_F = V_{r3} + \frac{K_f}{T_f} V_f``, ``V_r = \text{clamp}(V_{r2}, V_{r_{min}}, V_{r_{max}})`` and ``S`` as in IEEET1.

``V_{r2}`` has a non-windup limit and ``V_f`` has a non-windup lower limit of 0.
The notes of IEEET1 apply, and `Tb = 0` needs `Tc = 0`.
The underexcitation limiter input of the standard is not modeled.

## Excitation System ESDC2A [`PowerSystems.ESDC2A`](@extref)

The IEEE Type DC2A exciter.
It is ESDC1A, equations (11a) to (11e), with regulator limits proportional to the terminal voltage ``V_h`` (not the sensed ``V_t``):

```math
V_r = \text{clamp}(V_{r2}, V_h V_{r_{min}}, V_h V_{r_{max}})
```

Equations checked against public block diagrams.
``V_{r2}`` follows its limits when the terminal voltage changes.

## Excitation System ESAC6A [`PowerSystems.ESAC6A`](@extref)

The IEEE Type AC6A exciter, an alternator with a rectifier, with 5 states.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_m &= V_h - V_m \tag{12a} \\
T_a \dot{V}_{r1} &= K_a \left(1 - \frac{T_k}{T_a}\right) V_{in} - V_{r1} \tag{12b} \\
T_b \dot{V}_{r2} &= \left(1 - \frac{T_c}{T_b}\right) y_1 - V_{r2} \tag{12c} \\
T_e \dot{V}_e &= V_R - V_{FE} \tag{12d} \\
T_h \dot{V}_{r3} &= \left(1 - \frac{T_j}{T_h}\right) V_H - V_{r3} \tag{12e}
\end{align}
```

with

```math
\begin{align*}
V_{in} &= V_{ref} + V_s - V_m \\
y_1 &= V_{r1} + K_a \frac{T_k}{T_a} V_{in} \\
V_A &= \text{clamp}\left(V_{r2} + \frac{T_c}{T_b} y_1, V_{a_{min}}, V_{a_{max}}\right) \\
V_{FE} &= K_d X_{ad}I_{fd} + K_e V_e + S(V_e) \\
V_H &= \text{clamp}(K_h (V_{FE} - V_{FE_{lim}}), 0, V_{H_{max}}) \\
V_R &= \text{clamp}\left(V_A - V_{r3} - \frac{T_j}{T_h} V_H, V_h V_{r_{min}}, V_h V_{r_{max}}\right) \\
V_f &= V_e f\left(\frac{K_c X_{ad}I_{fd}}{V_e}\right)
\end{align*}
```

``S`` is as in IEEET1, and ``f`` is the rectifier function of ESAC1A.
``f`` jumps by 1.5e-4 at ``I_N = 0.433``, so a start at that point is not exact, and the states drift.
In one case, the residual of the start was 4e-5, and the states drifted by 1e-4.
Other data give other values.

The limits of ``V_A`` are non-windup limits of a lead-lag block, with the rule of [Limiters](@ref).
They hold ``V_{r2}`` only while ``y_1`` is outside the limits.
``V_e`` has a non-windup lower limit of 0.
The limits of ``V_R`` follow the terminal voltage ``V_h``, not the sensed ``V_m``.
`Ta = 0`, `Tb = 0` and `Th = 0` need a zero lead time constant in the same block.

ESAC6A reads the field current of the machine, like the other exciters with a rectifier or a field current limiter.
See [Field Current](@ref) for its equation in each machine model.

## Excitation System ESAC8B [`PowerSystems.ESAC8B`](@extref)

The IEEE Type AC8B exciter in its PTI form, a PID controller with a simple exciter, with 5 states.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_m &= V_h - V_m \tag{13a} \\
\dot{x}_i &= V_{in} \tag{13b} \\
T_d \dot{x}_d &= -\left(\frac{K_d}{T_d} V_{in} + x_d\right) \tag{13c} \\
T_a \dot{V}_r &= K_a \left(K_p V_{in} + K_i x_i + \frac{K_d}{T_d} V_{in} + x_d\right) - V_r \tag{13d} \\
T_e \dot{E}_{fd} &= \text{clamp}(V_r, V_{r_{min}}, V_{r_{max}}) - K_e E_{fd} - S(E_{fd}) \tag{13e}
\end{align}
```

with ``V_{in} = V_{ref} + V_s - V_m``, ``V_f = E_{fd}`` and ``S`` as in IEEET1.

``V_r`` has a non-windup limit and ``E_{fd}`` has a non-windup lower limit of 0.
``x_i`` has no limit in this form, so it winds up while ``V_r`` is at a limit.

  - `Kd > 0` needs `Td > 0`, and `Ki = 0` needs `Kp > 0`.
  - With `Ki = 0` the integrator is a [disabled block](@ref "Disabled Blocks"), so there is no state ``x_i``.
  - The GE and IEEE forms of this exciter use the same parameter names with another diagram. Their data does not fit this model.

## Excitation System ESST4B [`PowerSystems.ESST4B`](@extref)

The IEEE Type ST4B exciter, a static exciter with a voltage regulator and an inner field voltage regulator, with 4 states.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_t &= V_h - V_t \tag{14a} \\
\dot{V}_{r1} &= V_{in} \tag{14b} \\
T_a \dot{V}_{r2} &= \text{clamp}(K_{pr} V_{in} + K_{ir} V_{r1}, V_{r_{min}}, V_{r_{max}}) - V_{r2} \tag{14c} \\
\dot{V}_m &= V_{r2} - K_g V_f \tag{14d}
\end{align}
```

with

```math
\begin{align*}
V_{in} &= V_{ref} + V_s - V_t \\
V_E &= \left|\bar{K}_p \bar{V} + j (K_i + \bar{K}_p X_l) \bar{I}\right|, \quad \bar{K}_p = K_p e^{j \theta_p} \\
V_B &= \min\left(V_E f\left(\frac{K_c X_{ad}I_{fd}}{V_E}\right), V_{B_{max}}\right) \\
V_f &= V_B \, \text{clamp}\left(\frac{K_{pm} V_{r2} + K_{im} V_m}{1 + K_{pm} K_g V_B}, V_{m_{min}}, V_{m_{max}}\right)
\end{align*}
```

``f`` is the rectifier function of ESAC1A.
The division in ``V_f`` solves the algebraic loop of the inner regulator with the feedback ``K_g V_f``.

``\bar{V}`` and ``\bar{I}`` are the phasors of the terminal voltage and of the current that the machine gives, per unit of the machine.

``V_{r1}`` and ``V_m`` hold while the output of their regulator is at a limit and their input pushes it out.

  - `K_ir = 0` needs `K_pr > 0`, and `K_im = 0` needs `K_pm > 0`. An integrator without a gain is a [disabled block](@ref "Disabled Blocks"), so it has no state.
  - ``K_g V_f`` has no upper limit.

## Excitation System EXAC1A [`PowerSystems.EXAC1A`](@extref)

The modified IEEE Type AC1 exciter, an alternator with a rectifier, with 5 states.
It is EXAC1 with the rate feedback from the field voltage.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_m &= V_h - V_m \tag{15a} \\
T_b \dot{V}_{r1} &= \left(1 - \frac{T_c}{T_b}\right) V_{in} - V_{r1} \tag{15b} \\
T_a \dot{V}_{r2} &= K_a \left(V_{r1} + \frac{T_c}{T_b} V_{in}\right) - V_{r2} \tag{15c} \\
T_e \dot{V}_e &= V_R - V_{FE} \tag{15d} \\
T_f \dot{V}_{r3} &= -V_F \tag{15e}
\end{align}
```

with

```math
\begin{align*}
V_{in} &= V_{ref} + V_s - V_m - V_F \\
V_F &= V_{r3} + \frac{K_f}{T_f} V_f \\
V_A &= \text{clamp}(V_{r2}, V_{a_{min}}, V_{a_{max}}) \\
V_R &= \text{clamp}(V_A, V_{r_{min}}, V_{r_{max}}) \\
V_{FE} &= K_d X_{ad}I_{fd} + K_e V_e + S(V_e) \\
V_f &= V_e f\left(\frac{K_c X_{ad}I_{fd}}{V_e}\right)
\end{align*}
```

``S`` is as in IEEET1, and ``f`` is the rectifier function of ESAC1A.
``V_{r2}`` has a non-windup limit, and ``V_e`` has a non-windup lower limit of 0.

  - The public diagrams have one pair of limits, on the amplifier. Set `Va_lim` and `Vr_lim` to this pair.
  - `Ka`, `Te` and `Tf` must be positive, and `Tb = 0` needs `Tc = 0`.
  - The note of ESAC6A on the start applies.

## Excitation System EXAC2 [`PowerSystems.EXAC2`](@extref)

The IEEE Type AC2 exciter of 1981, an alternator with a rectifier and a field current limiter, with 5 states.
Equations checked against public block diagrams.

It has equations (15a) to (15e) of EXAC1A, with another rate feedback and another path to the exciter:

```math
\begin{align*}
V_F &= V_{r3} + \frac{K_f}{T_f} V_{FE} \\
V_L &= K_l (V_{lr} - V_{FE}) \\
V_R &= \text{clamp}\left(K_b \min(V_A - K_h V_{FE}, V_L), V_{r_{min}}, V_{r_{max}}\right)
\end{align*}
```

``V_L`` limits the field current of the exciter: it takes the control when it is lower than ``V_A - K_h V_{FE}``.
The limit of ``V_R`` acts only on the output.

  - `Ka`, `Kb`, `Te` and `Tf` must be positive, and `Tb = 0` needs `Tc = 0`.
  - The build fails if the field current limiter is active at the operating point, because the voltage reference then has no effect.
  - The note of ESAC6A on the start applies.

## Excitation System EXPIC1 [`PowerSystems.EXPIC1`](@extref)

A proportional-integral exciter with a filter, an optional source voltage and an optional rotating exciter, with 6 states.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_m &= V_h - V_m \tag{16a} \\
\dot{V}_{r1} &= V_{in} \tag{16b} \\
T_d \dot{V}_{r2} &= \left(1 - \frac{T_{a3}}{T_d}\right) V_A - V_{r2} \tag{16c} \\
T_e \dot{V}_f &= E_0 - K_e V_f - S(V_f) \tag{16d} \\
T_{f1} \dot{V}_{r3} &= V_R - V_{r3} \tag{16e} \\
T_{f2} \dot{V}_{r4} &= -V_F \tag{16f}
\end{align}
```

with

```math
\begin{align*}
V_F &= V_{r4} + \frac{K_f}{T_{f2}} V_{r3} \\
V_{in} &= V_{ref} + V_s - V_m - V_F \\
V_A &= \text{clamp}(K_a T_a V_{in} + K_a V_{r1}, V_{a_{min}}, V_{a_{max}}) \\
V_R &= \text{clamp}\left(V_{r2} + \frac{T_{a3}}{T_d} V_A, V_{r_{min}}, V_{r_{max}}\right) \\
V_E &= \left|K_p \bar{V} + j K_i \bar{I}\right| \\
V_B &= V_E f\left(\frac{K_c X_{ad}I_{fd}}{V_E}\right) \\
E_0 &= \text{clamp}(V_B V_R, E_{fd_{min}}, E_{fd_{max}})
\end{align*}
```

``T_d`` is the one of `Ta_2` and `Ta_4` that is not zero.
``\bar{V}`` and ``\bar{I}`` are as in ESST4B.
``S`` is as in IEEET1, and ``f`` is the rectifier function of ESAC1A.
``V_{r1}`` holds while the output of the regulator is at a limit and its input pushes it out.
The limits of ``V_R`` and ``E_0`` act only on the output, as in the diagram.
They do not stop the integrator, so ``V_{r1}`` continues until ``V_A`` is at its limit, and the exciter can leave a limit of ``V_R`` or ``E_0`` seconds late.
A `Va_lim` near `Vr_lim` makes this time shorter.

  - `Ta` is the lead time constant of the regulator, not a lag.
  - `Ta_2` or `Ta_4` must be zero, because the data type has one state for the two lags. Other values give an error at the build.
  - With `Te = 0` the field voltage is ``E_0``, and `Ke` and the saturation have no effect.
  - With `Kp = 0` and `Ki = 0` the source voltage ``V_B`` is 1.
  - `Ka` must be positive, `Ta_2 = Ta_4 = 0` needs `Ta_3 = 0`, and `Kf > 0` needs one of `Tf_1` and `Tf_2` above zero. With `Tf_2 = 0`, the two feedback time constants change places.

## Excitation System EX4VSA [`PowerSystems.EX4VSA`](@extref)

A simple exciter for voltage stability studies, with 3 states: a lead-lag regulator, a first-order exciter, and a limiter that takes over the regulator input after a delay when the field current is too high.
No public document describes a model with this name.
The equations are those of the model [GENERIC1](https://stepss.sps-lab.org/models/exciters/generic/) of the STEPSS documentation (CC BY 4.0), which has the same list of parameters, without its stabilizer.
The [slides of T. Van Cutsem on the Nordic test system](https://orbi.uliege.be/bitstream/2268/171162/2/14PESGM0110.pdf) have a similar limiter.
Its timer has no upper limit, so it lets go later, and it acts from ``x_{oel} = 0`` and not only above it.

```math
\begin{align}
T_b \dot{V}_{ll} &= G \left(1 - \frac{T_a}{T_b}\right) V_{in} - V_{ll} \tag{17a} \\
T_e \dot{V}_{ex} &= V_{ll} + G \frac{T_a}{T_b} V_{in} - V_{ex} \tag{17b} \\
\dot{x}_{oel} &= \begin{cases}
-1 & \Delta I < d \\
0 & d \le \Delta I < 0 \\
f + S_{par} \Delta I & \Delta I \ge 0
\end{cases} \tag{17c}
\end{align}
```

with

```math
\begin{align*}
\Delta I &= X_{ad}I_{fd} - I_{flim} \\
V_{err} &= V_{ref} + V_s - V_h \\
V_{in} &= \begin{cases}
V_{err} & x_{oel} \le 0 \\
\min(V_{err}, K_2 \Delta I) & x_{oel} > 0
\end{cases} \\
V_f &= V_{ex}
\end{align*}
```

``V_{ex}`` has the non-windup limits `E_lim`, and the timer ``x_{oel}`` has the non-windup limits `Oel_lim`.
The timer starts at its lower limit, so a constant ``\Delta I \ge 0`` gives the delay ``-O_{el_{min}} / (f + S_{par} \Delta I)``: a fixed one for ``S_{par} = 0``, and an inverse-time one for ``S_{par} > 0``.
The solver stops at each change of the rate of the timer, and when the limiter starts and stops to act.

  - `d` and `K2` must be negative, and `f` and `Spar` cannot be negative or both zero. The limits need `Oel_min < 0 < Oel_max`.
  - `K1` is not used, and the build warns if it is not zero.
  - `Iflim` is in the base of the field current ``X_{ad}I_{fd}``.
  - In the steady state, the limiter gives ``\Delta I = V_f / (G K_2)``. If this is below `d`, the timer runs down and the limiter lets go and acts again in a cycle.
  - If the field current is above `Iflim` at the start, the build warns. The start is then not steady, because the timer runs from the start.
  - `G` must be positive, and `Tb = 0` needs `Ta = 0`.

## Excitation System ESST3A `PowerSystems.ESST3A`

IEEE Type ST3A static exciter: a voltage regulator, an inner field voltage regulator, and a controlled rectifier with a compound source, which uses the voltage and the current of the terminal.

Diagram: [https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST3A.htm](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST3A.htm).
The gate for an underexcitation limiter is not in the model.

## Excitation System ESAC7C `PowerSystems.ESAC7C`

IEEE Type AC7C exciter: an alternator with a rectifier, a PID voltage regulator and a regulator of the exciter field current.
It covers AC7B, which has no compound source.
Equations from IEEE Std 421.5-2016.

```math
\begin{align}
T_r \dot{V}_t &= V_h - V_t \tag{18a} \\
\dot{V}_r &= K_{ir} u \tag{18b} \\
T_{dr} \dot{V}_d &= u - V_d \tag{18c} \\
\dot{V}_a &= K_{ia} u_a \tag{18d} \\
T_e \dot{V}_e &= \max(V_B y_a, -K_l V_{FE}) - V_{FE} \tag{18e} \\
T_{f3} \dot{V}_f &= V_{FE} - V_f \tag{18f}
\end{align}
```

with

```math
\begin{align*}
u &= V_{ref} + V_s - V_t - \frac{K_{f3}}{T_{f3}} (V_{FE} - V_f) \\
y_r &= \text{clamp}\left(K_{pr} u + V_r + \frac{K_{dr}}{T_{dr}} (u - V_d), V_{r,min}, V_{r,max}\right) \\
u_a &= y_r - K_{f1} E_{fd} - K_{f2} V_{FE} \\
y_a &= \text{clamp}(K_{pa} u_a + V_a, V_{a,min}, V_{a,max}) \\
V_{FE} &= K_e V_e + V_e S_e(V_e) + K_d X_{ad}I_{fd} \\
E_{fd} &= V_e F_{EX}\left(\frac{K_c X_{ad}I_{fd}}{V_e}\right) \\
V_B &= \begin{cases}
\min\left(V_E F_{EX}\left(\frac{K_{c1} V_{FE}}{V_E}\right), V_{B,max}\right) & SW2 = 1 \\
K_r E_{fd} & SW2 = 2
\end{cases} \\
V_E &= \begin{cases}
\left| K_p e^{j\theta_p} V_{RI} + j (K_i + K_p e^{j\theta_p} X_l) I_{RI} \right| & SW1 = 1 \\
K_p & SW1 = 2
\end{cases}
\end{align*}
```

``F_{EX}`` is the function of the rectifier.
The integrators ``V_r`` and ``V_a`` stop when the output of their regulator is at a limit.
``V_e`` stays between `VE_min` and the voltage where ``V_{FE}`` is `VFE_max`.

  - With `Kp = 0` and `Ki = 0`, ``V_B`` is 1. With `VB_max = 0`, it has no limit.
  - The model has no inputs for overexcitation, underexcitation and stator current limiters.
  - `K_f3 > 0` needs `T_f3 > 0`, and `K_dr > 0` needs `T_dr > 0`.

## Excitation System ESST4C `PowerSystems.ESST4C`

IEEE Type ST4C static exciter: ESST4B with a lag in the feedback of the field voltage, a limit for this feedback, and separate limits for the rectifier.
Equations from IEEE Std 421.5-2016.

```math
\begin{align}
T_r \dot{V}_t &= V_h - V_t \tag{19a} \\
\dot{V}_r &= K_{ir} u \tag{19b} \\
\dot{V}_m &= K_{im} u_m \tag{19c} \\
T_a \dot{V}_a &= y_m - V_a \tag{19d} \\
T_g \dot{V}_g &= K_g E_{fd} - V_g \tag{19e}
\end{align}
```

with

```math
\begin{align*}
u &= V_{ref} + V_s - V_t \\
y_r &= \text{clamp}(K_{pr} u + V_r, V_{r,min}, V_{r,max}) \\
u_m &= y_r - \min(V_g, V_{G,max}) \\
y_m &= \text{clamp}(K_{pm} u_m + V_m, V_{m,min}, V_{m,max}) \\
E_{fd} &= V_a \min\left(V_E F_{EX}\left(\frac{K_c X_{ad}I_{fd}}{V_E}\right), V_{B,max}\right)
\end{align*}
```

``V_a`` has the non-windup limits `Va_lim`, and ``V_E`` is the source voltage of ESAC7C, with the same `SW1_Flag`.

  - The model has no inputs for overexcitation, underexcitation and stator current limiters.
  - One of `K_pm` and `K_im` must be above zero.

## Excitation System REXS `PowerSystems.REXS`

General rotating exciter, with 10 states: a voltage regulator, a regulator of the exciter field current, and an alternator with a rectifier.
It covers the records REXSYS and REXSY1.
Equations checked against public block diagrams.

```math
\begin{align}
T_r \dot{V}_t &= V_h - V_t \tag{20a} \\
\dot{V}_i &= K_{vi} u \tag{20b} \\
T_{b1} \dot{V}_{l1} &= \left(1 - \frac{T_{c1}}{T_{b1}}\right) y_i - V_{l1} \tag{20c} \\
T_{b2} \dot{V}_{l2} &= \left(1 - \frac{T_{c2}}{T_{b2}}\right) y_1 - V_{l2} \tag{20d} \\
T_a \dot{V}_r &= y_2 - V_r \tag{20e} \\
\dot{I}_f &= K_{ii} (V_r - K_h V_{FE}) \tag{20f} \\
T_p \dot{V}_f &= K_{ip} (V_r - K_h V_{FE}) + I_f - V_f \tag{20g} \\
T_e \dot{V}_e &= V_f + \min(X_c |I_{RI}|, V_{C,max}) - V_{FE} \tag{20h} \\
T_{f2} \dot{V}_{l3} &= \left(1 - \frac{T_{f1}}{T_{f2}}\right) s - V_{l3} \tag{20i} \\
T_f \dot{V}_w &= -\left(\frac{K_f}{T_f} y_3 + V_w\right) \tag{20j}
\end{align}
```

with

```math
\begin{align*}
u &= \text{clamp}(V_{ref} + V_s - V_t - y_w, -V_{i,max}, V_{i,max}) \\
y_i &= K_{vp} u + V_i \\
y_1 &= V_{l1} + \frac{T_{c1}}{T_{b1}} y_i, \quad y_2 = V_{l2} + \frac{T_{c2}}{T_{b2}} y_1, \quad y_3 = V_{l3} + \frac{T_{f1}}{T_{f2}} s \\
y_w &= V_w + \frac{K_f}{T_f} y_3 \\
s &= V_r, \; V_{FE} \; \text{or} \; E_{fd} \quad \text{for} \; feedback\_flag = 0, 1, 2 \\
V_{FE} &= K_e V_e + V_e S_e(V_e) + K_d X_{ad}I_{fd} \\
E_{fd} &= V_e F_{EX}\left(\frac{K_c X_{ad}I_{fd}}{V_e}\right)
\end{align*}
```

``V_r`` and ``V_f`` have the non-windup limits `Vr_lim` and `Vf_lim`, times ``1 + F_{1imf} (V_h - 1)``.
With `limit_flag = 1`, the limits are also multiplied by ``K_e + K_d + S_e(V_e)``.

  - With `speed_flag = true`, the speed of the machine multiplies ``E_{fd}``.
  - With `Vi_max = 0`, the input ``u`` has no limits.
