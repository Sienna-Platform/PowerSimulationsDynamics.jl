# Small Signal Analysis

Here we discuss the method used to do a small signal analysis on the DAE system defined in
`PowerSimulationsDynamics.jl`. The package defines algebraic variables for both real and
imaginary voltages on all buses (except if they have a dynamic line connected, on which
the voltage of those buses are treated as differential variables). In addition, each dynamic
device can add differential variables (or states) that are concatenated to construct the
system of differential algebraic equations.

**Note:** The validation of small signal results is still work in progress due to the differences
in the way that different software packages perform the calculations.

## Automatic Differentiation

Once an equilibrium point is found, the complete jacobian of the non-linear system can be
obtained using [automatic differentiation](https://en.wikipedia.org/wiki/Automatic_differentiation)
in [Julia](https://www.juliadiff.org). In particular, the package `ForwardDiff.jl` is used to
obtain the jacobian of the non-linear algebraic system of equations. `PowerSimulationsDynamics.jl`
handles the resulting jacobian and reports the reduced jacobian and the corresponding eigenvalues and eigenvectors.

## Jacobian Reduction

We define ``y`` as the vector of algebraic variables, ``x`` as the vector of differential
variables (states) and ``p`` the parameters of the system, we can define ``g(y,x,p)`` as the
vector of algebraic equations and ``f(y,x,p)`` as the vector of differential equations.
With that, the non-linear differential algebraic system of equations can be written as:

```math
\begin{align}
\left[\begin{array}{c}
 0 \\
  \dot{x}
  \end{array}\right] = \left[\begin{array}{c}
  g(y,x,p) \\
   f(y,x,p) \end{array}\right]
\end{align}
```

For small signal analysis, we are interested in the stability around an equilbrium point
``y_{eq},x_{eq}`` that satisfies ``\dot{x} = 0`` or equivalently ``f(y_{eq},x_{eq},p) = 0``,
while obviously satisfying ``g(y_{eq}, x_{eq}, p) = 0``. To do that we use a first order
approximation:

```math
\begin{align}
\left[\begin{array}{c}
 0 \\
  \Delta\dot{x}
  \end{array}\right] = \underbrace{\left[\begin{array}{c}
  g(y_{eq},x_{eq},p) \\
   f(y_{eq},x_{eq},p) \end{array}\right]}_{= 0}
 + J[y_{eq}, x_{eq}, p] \left[\begin{array}{c}
 \Delta y \\
  \Delta x
  \end{array}\right]
  \end{align}
```

The first to note is that the jacobian matrix can be splitted in 4 blocks depending on the
specific variables we are taking the partial derivatives:

```math
\begin{align}
J[y_{eq}, x_{eq}, p] =
\left[\begin{array}{cc}
 g_y & g_x \\
 f_y & f_x \\
  \end{array}\right]
\end{align}
```

For small signal analyses, we are interested in the stability of the differential states,
while still considering that those need to evolve in the manifold defined by the linearized
algebraic equations. Assuming that ``g_y`` is not singular (see chapter 7 of Federico
Milano's book: [Power System Modelling and Scripting](https://www.springer.com/gp/book/9783642136689)
or [the following paper](https://ieeexplore.ieee.org/stamp/stamp.jsp?arnumber=1323205))
we can eliminate the algebraic variables to obtain the reduced jacobian:

```math
\begin{align}
J_{\text{red}} = f_x - f_y g_y^{-1} g_x
\end{align}
```

that defines our reduced system for the differential variables

```math
\begin{align}
\Delta \dot{x} = J_{\text{red}} \Delta x
\end{align}
```

on which we can compute its eigenvalues to analyze local stability.

A block with a numerator and no lag can make ``g_y`` singular.
An example is the stabilizer `IEEEST` with `A1 = A2 = 0` and `A5` above zero: it has the equation ``0 = u - x``, so its state ``x`` is equal to its input ``u``, and ``\dot{x}`` gives another variable.
The state ``x`` is then algebraic too, with the equation ``0 = \dot{x} - \dot{u}``, and it is not in the reduced jacobian.
If ``g_y`` is still singular, the analysis throws an error that names the variables that the equations do not determine.
[`linearize`](@ref) uses the same reduction.

Each bus whose voltage comes from the derivative of the current balance adds two real eigenvalues at ``-\Omega_b``, -377 1/s at 60 Hz.
They belong to the method and not to the power system: see [Buses without Capacitance](@ref).

## Damping, participation factors and mode shapes

[`small_signal_analysis`](@ref) returns the results of the reduced system:

```julia
sm = small_signal_analysis(sim)
get_damping(sm)
summary_eigenvalues(sm)
summary_participation_factors(sm)
summary_mode_shape(sm, 39)
```

An eigenvalue ``\lambda`` and its conjugate are one mode, with the damping ratio

```math
\zeta = -\frac{\text{Re}(\lambda)}{|\lambda|}
```

The field `damping` has one entry for each mode: the eigenvalue, the damping ratio, and the state that takes part the most in it.
An eigenvalue below 1e-6 1/s counts as zero.
It has no damping ratio, so it is not in `damping`, and `stable` ignores it.
[`summary_eigenvalues`](@ref) has one row for each eigenvalue.

The participation factor of the state ``k`` in the eigenvalue ``i`` comes from the right eigenvector ``v_i`` and the left eigenvector ``w_i``:

```math
p_{ki} = \frac{|w_{ik}| |v_{ki}|}{\sum_j |w_{ij}| |v_{ji}|}
```

So the factors of one eigenvalue sum to one.
The factors of angles, and of currents and voltages in the network frame, depend on the [speed of the network frame](@ref "Speed of the Network Frame"), and the eigenvalues do not.
If two eigenvalues are equal, their eigenvectors are not unique, and neither are their participation factors and mode shapes.

[`summary_mode_shape`](@ref) compares the entries of ``v_i`` for the same state of each device, by default the rotor speed.
The largest entry is one with an angle of zero.
Without an infinite source, the shape of `:δ` is relative to the reference machine.
Generators with angles 180 degrees apart swing against each other.
The number of the mode is its row in [`summary_eigenvalues`](@ref).

See [Tuning a Power System Stabilizer](@ref) for an example.

## After a Run

A run changes the simulation: a trip or a load change stays after it.
The start is then not an equilibrium any more, and [`small_signal_analysis`](@ref) and [`linearize`](@ref) give an error for it.
For the modes before the run, build a new simulation.
For the modes after it, let the run end at rest and use its last states from [`get_final_operating_point`](@ref):

```julia
sim = Simulation(
    ResidualModel,
    sys,
    mktempdir(),
    (0.0, 100.0),
    BranchTrip(1.0, Line, "line-1"),
)
execute!(sim, IDA())
small_signal_analysis(sim; operating_point = get_final_operating_point(sim))
```

If the system still moves at these states, [`small_signal_analysis`](@ref) gives a warning, because the eigenvalues are only an approximation, and [`linearize`](@ref) gives an error.
Both give the largest residual and the equation that has it.

A system without an infinite source can settle at another frequency than the nominal one, for example after the trip of a unit.
Its angles then turn for ever in the frame of [`ConstantFrequency`](@ref), so the end of the run is not at rest.
Build the simulation with `frequency_reference = ReferenceBus()` or `CenterOfInertia()`, whose frame turns with the system.
After the trip of the unit at the reference bus, use `CenterOfInertia()`, because the frame of `ReferenceBus()` then stands still.
`CenterOfInertia()` needs a unit with inertia, because without one its frame has constant speed.
After a split, each island can have its own frequency, and then no frame is at rest for all of them.
See [Speed of the Network Frame](@ref).

The analysis uses the network and the devices at the end of the run.
So states from the middle of the run do not fit if a later event changed the system.
A unit that tripped has no inputs and outputs in [`linearize`](@ref), and an output of it is an error.
Its states stay in the model without a connection to the others: each one adds a mode that decays.

## Modes of a Large System

All the eigenvalues of a system with many thousands of states need too much memory and time.
With `frequencies` in Hz, [`small_signal_analysis`](@ref) uses the sparse Jacobian, and it gives only the modes near these frequencies:

```julia
sm = small_signal_analysis(sim; frequencies = 0.0:0.1:3.0)
summary_eigenvalues(sm)
```

The search can miss a mode between two frequencies.
`stable` is then only about the modes in the result.
A state that depends on others at each instant, such as the derivative of the speed in a stabilizer, keeps its own participation factor here, and the analysis of all the modes removes it.

## Accessing the Jacobian function

You can retrieve the Jacobian function for a simulation using the [`get_jacobian`](@ref) function as follows:

```julia
jacobian = get_jacobian(ResidualModel, system)
```

By default, it is a sparse matrix.
Its stored entries come from the structure of the system: each device, branch and load has a block with its states and the voltages of its buses.
They are the same for all states, and an entry can have the value zero.

With `sparse_jacobian = false`, the function uses a full matrix with the same values:

```julia
jacobian = get_jacobian(ResidualModel, system; sparse_jacobian = false)
```

The methods of [`get_jacobian`](@ref) and [`small_signal_analysis`](@ref) that take a `System` hold all loads at constant power in the power flow.
To use the load models in the power flow, build a [`Simulation`](@ref) with `use_constant_power_loads_in_pf = false` and give it to [`small_signal_analysis`](@ref).
See [Loads in the power flow](@ref).

The return of [`get_jacobian`](@ref) is known as a functor in Julia and can be used to make evaluations.
Currently, any function can be evaluated with the following inputs:

```julia
jacobian(x)
```

This version of the function is type unstable should only be used for non-critial ops. It works
to get the eigenvalues given an operating point `x`

```julia
jacobian(JM, x)
```

This version evaluates in place the value of the jacobian for an operating point `x` and writes
to the matrix `JM`

```julia
jacobian(JM, x, p, t)
```

This version complied with the requirements to be used in DiffEq for ODE solvers.
p and t aren't used they just mean to match the interfaces. See [DiffEqDocs](https://diffeq.sciml.ai/stable/features/performance_overloads/#Examples)

```julia
jacobian(JM, dx, x, p, gamma, t)
```

This version complied with the requirements to be used in DiffEq for DAE solvers.
p and t aren't used they just mean to match the interfaces. It assumes that the jacobian has
the form:

```math
\begin{align}
  JM = \gamma * I + J(x)
\end{align}
```

See [DiffEqDocs](https://diffeq.sciml.ai/stable/features/performance_overloads/#Examples) for
additional details.
