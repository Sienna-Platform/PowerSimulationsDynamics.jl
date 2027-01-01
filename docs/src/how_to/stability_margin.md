# Find the Transfer Margin for Stability

A continuation power flow gives the largest power that the network can move from a source to a sink.
The system can become unstable long before it.
[`continuation_small_signal_analysis`](@ref) finds both transfers with one call:

```@example stability_margin
using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using Plots
import Logging # hide
Logging.disable_logging(Logging.Warn) # hide

sys = build_system(PSIDSystems, "psid_11bus_andes")
result = continuation_small_signal_analysis(
    MassMatrixModel,
    sys;
    source = get_components(Generator, sys),
    sink = get_components(StaticLoad, sys),
)
(margin = get_margin(result), nose = get_nose_transfer(result))
```

Both are in MW on top of the base case.
Here the power flow has a solution up to `nose`, but the system is stable only up to `margin`.

## Select the Source and the Sink

In the source the generators give more and the loads draw less.
In the sink the generators give less and the loads draw more.
Each component takes a part in proportion to its active power at the base case, and the reference bus supplies the change of the losses.

With one generator and one load:

```@example stability_margin
unit = get_component(ThermalStandard, sys, "generator-2-1")
load = first(get_components(StandardLoad, sys))
transfer = continuation_small_signal_analysis(
    MassMatrixModel,
    sys;
    source = [unit],
    sink = [load],
)
(
    stop_reason = get_stop_reason(transfer),
    margin = has_margin(transfer) ? get_margin(transfer) : "none",
)
```

A filter selects an area, such as `get_components(x -> get_name(get_area(get_bus(x))) == "1", Generator, sys)`.
Leave out the units that are already at their largest power, such as many wind and solar units.
With more power they do not start, and the path ends there.

## See the Critical Mode

[`get_critical_mode`](@ref) gives the mode that becomes unstable, with the state that participates the most in it:

```@example stability_margin
get_critical_mode(result)
```

[`get_modes`](@ref) gives the path of each mode.
The one with the least damping at the base case comes first:

```@example stability_margin
mode = first(get_modes(result))
plot(
    mode.transfers,
    100 .* mode.damping;
    xlabel = "Transfer [MW]",
    ylabel = "Damping ratio [%]",
    label = "least damped mode",
)
vline!([get_margin(result)]; label = "margin")
```

[`get_small_signal_outputs`](@ref) gives the complete result of [`small_signal_analysis`](@ref) at each of the [`get_transfers`](@ref).
For example, this is the participation of the states at the last one:

```@example stability_margin
summary_participation_factors(last(get_small_signal_outputs(result)))[1:3, 1:3]
```

## Ask for More Damping

With `min_damping`, the margin is the transfer at which a mode has less than this damping ratio.
`target` ends the path at a transfer in MW:

```@example stability_margin
early = continuation_small_signal_analysis(
    MassMatrixModel,
    sys;
    source = get_components(Generator, sys),
    sink = get_components(StaticLoad, sys),
    min_damping = 0.015,
    target = 500.0,
)
get_margin(early)
```

## When the Path Ends Early

[`get_stop_reason`](@ref) says why the points end:

| Stop reason     | Meaning                                                                                                             |
|:--------------- |:------------------------------------------------------------------------------------------------------------------- |
| `:nose`         | The power flow has its largest transfer                                                                             |
| `:target`       | The path is at `target`                                                                                             |
| `:device_start` | A device does not start, most often because it is at a limit. [`get_stop_message`](@ref) has its name and the limit |
| `:linear_model` | A point has no linear state model. [`get_stop_message`](@ref) has the states                                        |
| `:power_flow`   | The power flow does not go on. [`get_stop_message`](@ref) has the transfer                                          |

[`has_margin`](@ref) is `false` if no mode loses its damping before the path ends.
The margin is `0.0` if the base case is unstable.

## What the Result Depends On

  - **The load model.** The power flow holds all the loads at constant power, but the dynamics use the model of each load. The same system can be stable with constant impedance and unstable with constant power.
  - **The limits of the units.** The power flow does not have them. A warning names the first units that pass one, and larger transfers can then be too high.
  - **The points.** A mode that loses its damping and has it again between two points is not found, and the nose itself has no eigenvalues. Use more `steps`.
  - **The size.** Each point needs all the eigenvalues of the system.
