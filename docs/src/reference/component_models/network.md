# Network model

Here we discuss the models used to describe the network in `PowerSimulationsDynamics.jl`.
This is based on a standard current injection model as defined in [Power System Modelling and Scripting](https://www.springer.com/gp/book/9783642136689).
The numerical advantages of current injection models outweigh the complexities of
implementing constant power loads for longer-term transient stability analysis.
The network is defined in a synchronous reference frame (SRF), named the RI (real-imaginary)
reference frame, rotating at ``\omega_{\text{sys}} \Omega_b``, where ``\Omega_b`` is the base frequency.
The speed ``\omega_{\text{sys}}`` is 1.0 with [`ConstantFrequency`](@ref) or with an infinite source at
any bus.
Otherwise, it is the speed of the device at the reference bus with [`ReferenceBus`](@ref), or the one of the center of inertia with [`CenterOfInertia`](@ref): see [Speed of the Network Frame](@ref).

The controls that need the frequency of their bus measure it, and do not use ``\omega_{\text{sys}}``: see [Measured Frequency of a Bus](@ref).

With `Freq_Flag = 1`, an `AggregateDistributedGenerationA` applies its ramp limits `dP_lim` to a lag of 1 ms after its PI controller, so `small_signal_analysis` gives an eigenvalue near -1000 for this lag.
Its current follows a [lag of the voltage](@ref "Lag of the Voltage") with a default of 1 ms, which gives an eigenvalue near -1000 for both values of `Freq_Flag`.
With `Freq_Flag = 0`, it ignores `Tpord`, `dP_lim` and `P_lim`, and the build gives a warning with the ignored values.

In simple terms, `PowerSimulationsDynamics.jl` internally tracks the current-injection
balances at the nodal level from all the devices on the system. Based on the buses and
branches information, the system constructor computes the admittance matrix ``\boldsymbol{Y}``
assuming nominal frequency and this is used for static branch modeling. The algebraic equations
for the static portions of the network are as follows:

```math
 \begin{align}
 0 = \boldsymbol{i}(\boldsymbol{x}, \boldsymbol{v}) - \boldsymbol{Y}\boldsymbol{v}
 \end{align}
```

where ``\boldsymbol{i} = i_r + ji_i`` is the vector of the sum of complex current injections from devices
, ``\boldsymbol{x}`` is the vector of states and ``\boldsymbol{v} = v_r + jv_i`` is the vector of complex
bus voltages. Equations (1) connect all the port variables, i.e., currents, defined for each
injection device. Components that contribute to (1) by modifying the current ``\boldsymbol{i}``
are (i) static injection devices, (ii) dynamic injection devices, and (iii) dynamic network
branches. Components that contribute to modify the admittance matrix ``\boldsymbol{Y}``
are static branches.

## Static Branches (or Algebraic Branches)

### Lines

Each line is defined using a ``\pi`` model connecting two buses ``(n,m)``, with a series
resistance ``r`` and reactance ``x``, and a shunt capacitance at both ends ``(c_n, c_m)``.
The values are already in system per unit. Then each branch contributes to the admittance matrix as follows:

```math
\begin{align}
Y_{nn} &+\!= \frac{1}{r+jx} + jc_n \\
Y_{nm} &+\!= \frac{-1}{r+jx} \\
Y_{mm} &+\!= \frac{1}{r+jx} + jc_m \\
Y_{mn} &+\!= \frac{-1}{r+jx} \\
\end{align}
```

### Two-Winding Transformers

A two-winding transformer has a series resistance ``r`` and reactance ``x``, a complex tap
``a = \tau e^{j\alpha}`` at the from bus ``n``, and the magnetizing admittance ``g + jb``.
It contributes to the admittance matrix as follows:

```math
\begin{align}
Y_{nn} &+\!= \frac{1}{|a|^2} \frac{1}{r+jx} + g_n + jb_n \\
Y_{nm} &+\!= \frac{-1}{a^*} \frac{1}{r+jx} \\
Y_{mm} &+\!= \frac{1}{r+jx} + g_m + jb_m \\
Y_{mn} &+\!= \frac{-1}{a} \frac{1}{r+jx}
\end{align}
```

The shunt location of the transformer divides ``g + jb`` between the two ends.

## Merged Buses

A line with `r = 0` and a series admittance of 1e4 per unit or more joins its two buses into one bus of the network.
A closed switch, `DiscreteControlledACBranch`, with these values does the same, and a transformer never does.
The merge is exact: the bus keeps the shunts of the branch, and each device keeps its place in the `System`.
All buses keep their number in the results, in a [`BusFault`](@ref) and in the frequency measurement, and the merged buses have the same voltage.

Such a branch has no current of its own.
So an event on the branch, or a request for its flow, gives an error, and `all_lines_dynamic` keeps it static.
To keep the buses apart, give the branch a reactance larger than 1e-4 per unit.

## Dynamic Branches

A dynamic branch models the current of a branch with differential equations.
The keyword `dynamic_branches` of [`Simulation`](@ref) takes the names of these branches:

```julia
sim = Simulation(
    ResidualModel,
    sys,
    pwd(),
    (0.0, 20.0);
    dynamic_branches = ["BUS 1-BUS 2-i_1"],
)
```

`all_lines_dynamic = true` selects all lines, and `all_branches_dynamic = true` selects all AC
branches.
Lines and two-winding transformers have a dynamic model; the other branch types give an error.
The system does not change, so the same system can be used with and without dynamic branches.
A dynamic branch leaves the admittance matrix ``\boldsymbol{Y}`` and modifies the vector of
complex currents in (1).

In a frame that rotates at ``\omega_{\text{sys}} \Omega_b``, the voltage of an inductance has the term
``j\omega_{\text{sys}} x \boldsymbol{i}``, and the current of a capacitance has the term
``j\omega_{\text{sys}} c \boldsymbol{v}``.
The static branches keep the admittances of the nominal frequency.

### Series Current

For a branch ``\ell`` with a series resistance ``r`` and reactance ``x``, the real and imaginary
parts of the current are the states `Il_R` and `Il_I`:

```math
\begin{align}
    \frac{x}{\Omega_b} \frac{d\boldsymbol{i}_{\ell}}{dt} &= \left(\frac{\boldsymbol{v}_n}{a} - \boldsymbol{v}_m\right) - (r+j\omega_{\text{sys}}x) \boldsymbol{i}_{\ell}
\end{align}
```

where ``a = 1`` for a line.
The branch takes the current ``\boldsymbol{i}_{\ell} / a^*`` from bus ``n`` and injects
``\boldsymbol{i}_{\ell}`` into bus ``m``.

### Capacitive Shunts

The capacitive shunts of the dynamic branches add up at each bus.
For a bus ``n`` with a total shunt ``c_n`` larger than zero, the voltage is a differential state:

```math
\begin{align}
     \frac{c_n}{\Omega_b} \frac{d\boldsymbol{v}_n}{dt} &=  \boldsymbol{i}_n^{\text{cap}} - j\omega_{\text{sys}}c_n\boldsymbol{v}_n
\end{align}
```

where ``\boldsymbol{i}_n^{\text{cap}}`` is the sum of all other currents into the bus.
For a bus without such a shunt, the voltage is an algebraic variable: see [Buses without Capacitance](@ref).

### Magnetizing Shunts

An inductive shunt ``b_n < 0`` of a transformer adds a current with the states `Im_from_R` and
`Im_from_I` (`Im_to_R` and `Im_to_I` at bus ``m``):

```math
\begin{align}
     \frac{1}{\Omega_b} \frac{d\boldsymbol{i}_{\mu}}{dt} &= -b_n \boldsymbol{v}_n - j\omega_{\text{sys}}\boldsymbol{i}_{\mu}
\end{align}
```

Since all the values are in per unit, the reactance is equal to the inductance.

### Buses without Capacitance

The terminal bus between a step-up transformer and a machine or an inverter has no line charging, so its voltage is not a state.
The simulation gives the voltage of each bus in one of these ways:

| Bus                                                                         | Equation                                            |
|:--------------------------------------------------------------------------- |:--------------------------------------------------- |
| It has a capacitive shunt of a dynamic branch                               | The voltage is a differential state, as above       |
| It has a conductance, a static branch or a device with an algebraic current | The current balance (1), which contains the voltage |
| All currents are states with a known derivative, and it has no conductance  | The derivative of the current balance               |

In the third kind of bus, no term of ``\sum \boldsymbol{i} = 0`` contains the voltage, so the balance cannot give it.
The derivative of the balance does, because the voltage sets the rate of each inductive current:

```math
\begin{align}
     0 &= \frac{1}{\Omega_b} \sum \frac{d\boldsymbol{i}}{dt} + k \sum \boldsymbol{i}, \qquad k = 1
\end{align}
```

The voltage stays an algebraic variable, and the transformer and its terminal bus stay in the network and in the results.
Two buses of this kind can be neighbors.

The method is the index reduction of F. Majeau, J. D. Lara, E. Corona and B.-M. Hodge, [DAE Index Reduction for Electromagnetic Transient Models](https://arxiv.org/abs/2604.06582), applied here at the network bus.

**Extra eigenvalues.** The term with ``k`` removes any imbalance of the currents, such as a rounding error of the start, with the time constant ``1 / (k \Omega_b)``, 2.7 ms at 60 Hz.
It adds two real eigenvalues at ``-k \Omega_b``, -377 1/s at 60 Hz, for each of these buses.
They belong to the method and not to the power system, so ignore them in a small signal analysis.

**Devices.** The derivative of the current is available for:

  - dynamic branches, with their tap, phase shift and magnetizing shunt
  - generators with a `SauerPaiMachine`, a `MarconatoMachine` or an `AndersonFouadMachine`
  - inverters with an `LCLFilter` that is differential and has a grid side inductance

An induction machine has the capacitor `B_shunt` at its terminals, and that current is algebraic, so its bus keeps the current balance.
An `ActiveConstantPowerLoad` has no derivative in the model yet.

**Perturbations.** An inductive current cannot stop at once, so these perturbations give an error with the number of the bus:

  - at a bus of the third kind: a [`GeneratorTrip`](@ref), a [`BranchTrip`](@ref), a [`BranchImpedanceChange`](@ref), a [`LoadChange`](@ref), a [`BusFault`](@ref), and a [`NetworkSwitch`](@ref) whose static network has entries at the bus. Entries below 5e-7 of the total admittance of the dynamic branches at the bus are rounding errors, and the simulation sets them to zero
  - at a bus of the second kind: any perturbation that removes its last conductance or static device, such as a [`LoadTrip`](@ref). A device whose current does not depend on the magnitude of the voltage, such as an `ActiveConstantPowerLoad`, a `RenewableEnergyConverterTypeA` with a large source impedance or a constant current load, does not count. This error comes at the time of the perturbation

A fault at the other side of the transformer has no such limit.

A callback of your own has no such check.
It must not add a load at a bus of the third kind: the run finishes without a message, but the current of the load appears with the time constant of 2.7 ms, and not at once.

A detail discussion about the effects of different line models in the modeling of inverters
is presented in [Grid Forming Inverter Small Signal Stability: Examining Role of Line and Voltage Dynamics](https://ieeexplore.ieee.org/document/9255030)

### Converters with Dynamic Lines

These models are phasor models for static lines:

  - `RenewableEnergyConverterTypeA` and `RenewableEnergyVoltageConverterTypeA`, the two forms of the REGCA
  - `AggregateDistributedGenerationA`
  - Other WECC converter models of this kind, such as REGC_C

Their currents or voltages follow commands without the fast controls of a real converter, so they can excite a resonance of the lines with their charging.
With dynamic lines, use an inverter with an inner control, a filter and a phase-locked loop:

| Part              | Types                                                                                                                                                             |
|:----------------- |:----------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Inner control     | [`VoltageModeControl`](@extref PowerSystems.VoltageModeControl), [`CurrentModeControl`](@extref PowerSystems.CurrentModeControl): see [Inner Loop Controls](@ref) |
| Filter            | [`LCLFilter`](@extref PowerSystems.LCLFilter): see [Filters](@ref)                                                                                                |
| Phase-locked loop | [`KauraPLL`](@extref PowerSystems.KauraPLL), [`ReducedOrderPLL`](@extref PowerSystems.ReducedOrderPLL): see [Frequency Estimators](@ref)                          |

If you still use a phasor model with dynamic lines, check the start with [`small_signal_analysis`](@ref) for each network.
A stable start in one network says nothing about a weaker one.
The table gives an example: two machines and one unit on three buses, with all lines dynamic.
The values are the real part of the rightmost eigenvalue at the start in 1/s, with the frequency of its mode.
The [lag of the voltage](@ref "Lag of the Voltage") has its default of 1 ms. Without it, the REGCA and the DERA are unstable in more cases.

| Model of the unit                               | Power            | Line impedance x1 | x2            | x3           | x4            |
|:----------------------------------------------- |:---------------- |:----------------- |:------------- |:------------ |:------------- |
| REGCA as a current source, or DERA              | 0.2 p.u.         | Stable            | Stable        | Stable       | +5.9, 1015 Hz |
|                                                 | 0.8 p.u.         | Stable            | +3.4, 1215 Hz | +17, 1078 Hz | +34, 1003 Hz  |
| REGCA as a voltage source                       | 0.2 p.u.         | Stable            | Stable        | Stable       | +1.3, 325 Hz  |
|                                                 | 0.8 p.u.         | Stable            | +38, 339 Hz   | +74, 326 Hz  | +89, 314 Hz   |
| Inner control, phase-locked loop and LCL filter | 0.2 and 0.8 p.u. | Stable            | Stable        | Stable       | Stable        |
