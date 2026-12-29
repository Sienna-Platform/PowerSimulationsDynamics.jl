# Start a Perturbation from a Condition

A [`StateEvent`](@ref) acts when a condition becomes true, at a time that is not known before the run.
It has three parts:

  - The condition: a [`ControlOutput`](@ref) with a limit, `below` or `above`. An output is a bus voltage, a state or the power of a dynamic device, or the current of a branch.
  - The action: a function that receives the time and returns the perturbation to start, or a vector of them.
  - The `delay`: the condition must be true for this time without a break. If it ends earlier, the timer goes back to zero.

See [State Events](@ref) for the details of when an event acts, and its limits.

## Trip a Unit at a Low Voltage

This system has two machines and a source. The machine at bus 103 trips when its voltage is below 0.8 per unit for 0.2 seconds:

```@example state_event
using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using Sundials
import Logging # hide
Logging.disable_logging(Logging.Warn) # hide

sys = build_system(PSIDTestSystems, "psid_test_threebus_marconato")
set_voltage_setpoint!(get_bus(sys, 101), 1.02) # The power flow needs the voltage of the source
Logging.disable_logging(Logging.BelowMinLevel) # hide
machine = get_component(DynamicGenerator, sys, "generator-103-1")
undervoltage = StateEvent(
    ControlOutput("BUS 3", :Vm),
    t -> GeneratorTrip(t, machine);
    below = 0.8,
    delay = 0.2,
)
nothing # hide
```

A fault of 0.15 seconds is shorter than the delay, and one of 0.3 seconds is longer:

```@example state_event
function trip_times(clearing_time)
    fault = BusFault(1.0, clearing_time, 103; r = 1e-3)
    sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 3.0), [fault, undervoltage])
    execute!(sim, IDA(); abstol = 1e-8, reltol = 1e-8)
    return last.(get_state_event_times(read_results(sim)))
end
trip_times(1.15), trip_times(1.3)
```

[`get_state_event_times`](@ref) gives a pair `event => time` for each event that acted.

## Use Other Conditions and Actions

```julia
# Overcurrent of a line, with a trip 0.05 seconds after the event
StateEvent(
    ControlOutput("line", :Im),
    t -> BranchTrip(t + 0.05, Line, "line");
    above = 2.0,
    delay = 0.1,
)

# Underfrequency load shedding
StateEvent(ControlOutput("generator-102-1", :ω), t -> LoadTrip(t, load); below = 0.99)

# A fault that starts at a high voltage and lasts 0.1 seconds
StateEvent(
    ControlOutput("BUS 3", :Vm),
    t -> BusFault(t, t + 0.1, 103; r = 1e-3);
    above = 1.1,
)
```

The action can also read the state vector `x`, and it can return more than one perturbation:

```julia
# The index of the speed in `x`, from a simulation `sim` of the same system with the same options
ω = get_state_index(sim, "generator-102-1", :ω)

# Undervoltage load shedding, with a second load if the speed is also low
StateEvent(
    ControlOutput("BUS 3", :Vm),
    (t, x) ->
        x[ω] < 0.99 ? [LoadTrip(t, load), LoadTrip(t, second_load)] : LoadTrip(t, load);
    below = 0.8,
)
```

`x` has the order of the solver, and it is a copy, so a change of `x` has no effect.
