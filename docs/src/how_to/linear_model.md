# Build a Linear Model

[`linearize`](@ref) gives the linear model of a system around an equilibrium:

```math
\begin{align}
\Delta \dot{x} &= A \Delta x + B \Delta u \\
\Delta y &= C \Delta x + D \Delta u
\end{align}
```

Use it to design controls: read the modes from ``A``, and the transfer function from any control input to any output.

## Build the model

Name the inputs with [`ControlInput`](@ref) and the outputs with [`ControlOutput`](@ref):

```julia
using PowerSimulationsDynamics
using PowerSystemCaseBuilder

sys = build_system(PSIDTestSystems, "psid_psse_test_avr")
sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 20.0))
inputs = [ControlInput("generator-102-1", :V_ref)]
outputs = [ControlOutput("BUS 2", :Vm), ControlOutput("generator-102-1", :ω)]
model = linearize(sim; inputs, outputs)
```

The rows of `get_input_matrix(model)` follow `get_states(model)`, and its columns follow `get_inputs(model)`.
The rows of `get_output_matrix(model)` follow `get_outputs(model)`.
`get_operating_point(model)` has the values `x` of the states and `y` of the outputs, to which the changes ``\Delta x`` and ``\Delta y`` add.

For several devices, make the lists from tuples of a name and a signal.
This model of another system has the voltage reference and the speed of every generator:

```julia
using PowerSystems

multimachine = build_system(PSIDTestSystems, "psid_test_threebus_multimachine_dynlines")
names = get_name.(get_components(DynamicGenerator, multimachine))
multimachine_model = linearize(
    Simulation(ResidualModel, multimachine, mktempdir(), (0.0, 20.0));
    inputs = ControlInput.([(name, :V_ref) for name in names]),
    outputs = ControlOutput.([(name, :ω) for name in names]),
)
```

If you ask for a signal that a component does not have, or an input that its controls do not use, the error lists the valid ones.

By default, the equilibrium is the start of the simulation.
For the model of the system after a trip or another change, run the simulation until it is at rest and give its last states:

```julia
new_model =
    linearize(sim; inputs, outputs, operating_point = get_final_operating_point(sim))
```

States that are not at rest are an error.
The model uses the network and the devices at the end of the run, so states from the middle of the run do not fit if a later event changed the system.
See [After a Run](@ref).

[Signals and Units](@ref) has the unit of each input and output, and [Limits of the Linear Model](@ref) explains when the model holds.

## Eigenvalues

```julia
using LinearAlgebra
eigvals(get_state_matrix(model))
```

```raw
11-element Vector{ComplexF64}:
  -100.00021842764765 + 0.0im
   -39.23707777930498 - 0.3095897238552012im
   -39.23707777930498 + 0.3095897238552012im
  -22.649793101333895 + 0.0im
    -8.54325596749918 + 0.0im
   -4.268315662384167 - 5.271829748839363im
   -4.268315662384167 + 5.271829748839363im
  -0.6848864138995459 - 8.581511991885312im
  -0.6848864138995459 + 8.581511991885312im
 -0.31296329998692585 - 0.5454321331093176im
 -0.31296329998692585 + 0.5454321331093176im
```

These are the eigenvalues of [`small_signal_analysis`](@ref), which also gives the participation factors.
The pair at 8.58 rad/s is the swing of the generator against the infinite source.
A system without an infinite source has one zero eigenvalue, because only the angle differences matter.
Each state that never moves, such as that of a bypassed block, adds one more.

## Frequency response

[`frequency_response`](@ref) evaluates the transfer functions without other packages.
The element `[i, j, k]` goes from input `j` to output `i` at the frequency `k`:

```julia
ω = exp10.(range(-2, 3; length = 400))   # rad/s
H = frequency_response(model, ω)
```

For margins, step responses or LQR, load `ControlSystemsBase` and convert the model with `ss`.
This draws the Bode plot from the voltage reference to the voltage of the bus:

```julia
using ControlSystemsBase, Plots

G = ss(model)
gain, phase, _ = bode(G[1, 1], ω)
plot(
    plot(ω, 20 .* log10.(gain[1, 1, :]); ylabel = "Gain (dB)"),
    plot(ω, phase[1, 1, :]; ylabel = "Phase (degrees)", xlabel = "Frequency (rad/s)");
    layout = (2, 1),
    xscale = :log10,
    legend = false,
)
```

![Bode plot from the voltage reference to the bus voltage](../assets/linear_model_bode.svg)

The gain is 0.91 at 0.01 rad/s, 1.13 at 0.5 rad/s and 0.54 at 1 rad/s.
The small peak near 8.6 rad/s is the swing mode.

## Check a design in the nonlinear simulation

[`InputSignal`](@ref) adds a function of time to the same inputs during a simulation:

```julia
using Sundials

input = ControlInput("generator-102-1", :V_ref)
step = InputSignal(input, t -> t >= 1.0 ? 0.01 : 0.0, [1.0])
sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 20.0), step)
execute!(sim, IDA())
```

The last argument has the times where the function jumps, so the solver stops there.
The saved series, such as [`get_field_voltage_series`](@ref), include the signal.
