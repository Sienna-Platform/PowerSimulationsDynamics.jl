# Find the Critical Clearing Time

## Stop a Run at a Loss of Synchronism

With `angle_limit`, a run stops when the largest difference of the angles in an island passes this limit, in rad:

```julia
execute!(sim, IDA(); angle_limit = π)
get_loss_of_synchronism(read_results(sim)) # nothing, or (time = 1.42, units = ("machine-1", "machine-2"))
```

[Loss of Synchronism](@ref) explains which units count.

## Search the Longest Fault

[`critical_clearing_time`](@ref) finds the longest fault without a loss of synchronism.
It needs a function that returns the perturbations for a clearing time, and an interval that starts stable and ends unstable.
This fault at bus 102 clears alone, or with the trip of a line:

```@example clearing_time
using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using Sundials
import Logging # hide
Logging.disable_logging(Logging.Warn) # hide

sys = build_system(PSIDTestSystems, "psid_test_threebus_marconato")
set_voltage_setpoint!(get_bus(sys, 101), 1.02) # The power flow needs the voltage of the source
Logging.disable_logging(Logging.BelowMinLevel) # hide
fault(t) = BusFault(0.5, 0.5 + t, 102; r = 1e-4)
fault_and_trip(t) = [fault(t), BranchTrip(0.5 + t, Line, "BUS 1-BUS 2-i_1")]
clearing_time(perturbations) = critical_clearing_time(
    perturbations,
    ResidualModel,
    sys,
    IDA(),
    (0.0, 8.0),
    (0.02, 1.5),
)
clearing_time(fault)
```

```@example clearing_time
clearing_time(fault_and_trip)
```

The critical clearing time is between `stable` and `unstable`, in seconds.
The keyword `tolerance` sets their largest difference.
"Stable" means that no loss of synchronism happened until the end of the run.
A longer run can find a later one, and the search does not see a voltage collapse.
