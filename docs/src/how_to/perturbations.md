# Apply Perturbations

Pass one perturbation, or a vector of them, to the [`Simulation`](@ref).
This guide has one section for each kind.
See [Perturbations](@ref) for the complete list, and [Events during a Simulation](@ref) for what the simulation does with them.

## Trip a Branch

This network has two buses and a line with two circuits.
A simulation also needs the units and loads of your case:

```julia
using PowerSimulationsDynamics
using PowerSystems
using PowerSystems: @u_str
using Sundials

buses = [
    ACBus(;
        number = number,
        name = name,
        available = true,
        bustype = bustype,
        voltage_limits = (min = 0.9, max = 1.05),
        base_voltage = 230.0,
        voltage_setpoint = 1.0,
        input_basis = u"CU",
    ) for (number, name, bustype) in
    ((1, "nodeA", ACBusTypes.REF), (2, "nodeB", ACBusTypes.PV))
]

arc = Arc(; from = buses[1], to = buses[2])
lines = [
    Line(;
        name = name,
        available = true,
        arc = arc,
        r = 0.0,
        x = 0.1,
        b = (from = 0.0, to = 0.0),
        rating = 2.0,
        angle_limits = (min = -0.7, max = 0.7),
        input_basis = u"CU",
    ) for name in ("Circuit1", "Circuit2")
]

sys = System(100.0, buses, lines)
```

This trips Circuit 2 at ``t = 1.0`` seconds:

```julia
b_trip = BranchTrip(1.0, Line, "Circuit2")
```

**Note:** [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref) work on static branches between two AC buses, and give an error for [Dynamic Branches](@ref) and three-winding transformers.

**Note:** A trip can split the network. See [Islands](@ref) for what the simulation does then.

## Change the Impedance of a Branch

The multiplier scales the series resistance and reactance of the branch.
The shunts, such as the line charging, stay the same.

With the system of [Trip a Branch](@ref), this perturbation doubles the impedance of Circuit 2:

```julia
b_change = BranchImpedanceChange(1.0, Line, "Circuit2", 2.0)
```

A multiplier of 0.5 halves the impedance, as if Circuit 2 became two equal circuits in parallel.
The multiplier must be larger than zero.

## Connect a Branch Again

The multiplier of a [`BranchImpedanceChange`](@ref) always refers to the impedance in the `System`.
For example, a change with multiplier 2.0 and a later change with multiplier 1.0 restore the branch.

A trip removes the branch as it is at that time, with its shunts.
A second trip of the same branch changes nothing.

An impedance change after a trip connects the branch again, with its shunts.
A multiplier of 1.0 therefore models reclosing:

```julia
trip = BranchTrip(1.0, Line, "Circuit2")
reclose = BranchImpedanceChange(1.5, Line, "Circuit2", 1.0)
```

Pass both as the vector `[trip, reclose]`.
Perturbations at the same time act in the order of the vector.

## Apply a Fault

In the system of [Trip a Branch](@ref), a three-phase fault starts on Circuit 2, next to bus 2, at ``t = 1.0`` seconds.
The protection trips the circuit at ``t = 1.05`` seconds, so the fault and the circuit leave the network at the same time:

```julia
fault = BusFault(1.0, 1.05, 2; r = 1e-4)
trip = BranchTrip(1.05, Line, "Circuit2")
sim = Simulation(ResidualModel, sys, pwd(), (0.0, 10.0), [fault, trip])
```

The fault is a shunt of impedance `r + jx`, in per unit on the system base.
Its impedance cannot be zero, because a bolted fault has no finite admittance.
A value of `1e-4` gives almost the same currents.
The fault is an event between phasors: its current stops at the clearing time.

**Note:** At a bus with [Dynamic Branches](@ref), use a fault with resistance.
A fault with only reactance adds a fast oscillation with little damping, and the solver needs many more steps.
If the return code is `MaxIters`, pass a larger `maxiters` to [`execute!`](@ref).

## Trip a Generator

From here on, `sys` is a system with dynamic devices.
Replace the names of the devices in the examples with those of your system.

This disconnects the generator `"generator-102-1"` at ``t = 1.0`` seconds:

```julia
g = get_component(DynamicGenerator, sys, "generator-102-1")
g_trip = GeneratorTrip(1.0, g)
```

If the generator is at the reference bus, build the simulation with `frequency_reference = CenterOfInertia()`.
The solver then needs far fewer steps after the trip: see [Speed of the Network Frame](@ref).

## Change a Reference of a Control

This changes the active power reference of a generator to `0.5`:

```julia
g = get_component(DynamicGenerator, sys, "generator-102-1")
crc = ControlReferenceChange(1.0, g, :P_ref, 0.5)
```

## Change a Load

This changes the active power at constant impedance of a `StandardLoad` to `0.8` per unit:

```julia
l_device = get_component(StandardLoad, sys, "load-103-1")
l_change = LoadChange(1.0, l_device, :P_ref_impedance, 0.8)
```

[Signals of a Load](@ref) lists the signals of each type of load.

## Trip a Load

This disconnects a load:

```julia
l_device = get_component(ElectricLoad, sys, "load-103-1")
l_trip = LoadTrip(1.0, l_device)
```

A second trip of the same load changes nothing.
A `LoadChange` after a trip connects the load again, with the new value and its other terms from before the trip.

## Change the Voltage of a Source

This changes the voltage magnitude of a source to `1.02` per unit:

```julia
s_device = get_component(Source, sys, "source-101-1")
s_change = SourceBusVoltageChange(1.0, s_device, :V_ref, 1.02)
```

## Add a Signal to a Control

This adds a sine of 0.01 per unit and 0.5 Hz to the field voltage of a generator:

```julia
signal = InputSignal(ControlInput("generator-102-1", :Vf), t -> 0.01 * sin(2π * 0.5 * t))
```

See [Signals and Units](@ref) for the inputs.
The function works during the whole simulation, so it has no event time.
If it jumps, give the times of the jumps:

```julia
input = ControlInput("generator-102-1", :V_ref)
step = InputSignal(input, t -> t >= 1.0 ? 0.01 : 0.0, [1.0])
sim = Simulation(ResidualModel, sys, pwd(), (0.0, 20.0), step)
execute!(sim, IDA())
```

## Replace the Admittance Matrix

In a system of two buses, each circuit of the line has `r = 0.0`, `x = 0.1` and `b = 0.0` per unit.
The admittance matrix is:

```julia
yb = [0.0-20.0im 0.0+20.0im
    0.0+20.0im 0.0-20.0im]
```

The trip of one circuit halves the admittance:

```julia
new_yb = [0.0-10.0im 0.0+10.0im
    0.0+10.0im 0.0-10.0im]
```

A [`NetworkSwitch`](@ref) takes any complex matrix, dense or sparse, or a `Ybus` of `PowerNetworkMatrices.jl`.
Its rows and columns follow the bus numbers in ascending order.
[Merged Buses](@ref) have one row, with the number of the bus that stays in `PowerNetworkMatrices.Ybus(sys)`.
This changes the matrix at ``t = 1.0`` seconds:

```julia
ns1 = NetworkSwitch(1.0, new_yb)
```

### Model a Fault with Admittance Matrices

A [`BusFault`](@ref) needs no matrix.
With matrices, a three-phase fault at bus 1 with a resistance of `0.0001` per unit adds its admittance to the diagonal:

```julia
new_yb2 = [10000.0-20.0im 0.0+20.0im
    0.0+20.0im 0.0-20.0im]
```

The trip of Circuit 2 clears the fault, so the matrix after it is that of one circuit:

```julia
new_yb3 = [0.0-10.0im 0.0+10.0im
    0.0+10.0im 0.0-10.0im]
```

The fault starts at ``t = 1.0`` seconds and clears at ``t = 1.05`` seconds:

```julia
three_fault = [NetworkSwitch(1.0, new_yb2), NetworkSwitch(1.05, new_yb3)]
```

### Rules for a New Matrix

The new admittance matrix replaces the whole network, with all earlier changes.
A later [`BranchTrip`](@ref) or [`BranchImpedanceChange`](@ref) starts from the branch as it is in the new matrix, also if the branch is out or has another impedance there.
A [`BranchImpedanceChange`](@ref) keeps the tap ratio, the phase shift and the shunts of the new matrix, and its multiplier refers to the impedance in the `System`.
So a multiplier of 1.0 puts the impedance of the `System` back, also after a `Ybus` with a new `r` or `x`.
A matrix does not tell a new line charging: a later trip leaves the difference in the network, without a warning.
If a matrix does not tell the state of that branch, the trip or the change is an error: see [Branches After a NetworkSwitch](@ref).

If the simulation uses [Dynamic Branches](@ref), a new admittance matrix must leave them out.
A `Ybus` of `PowerNetworkMatrices.jl` is the complete network, so it must contain them, and the simulation takes them out.

Build a `Ybus` of `PowerNetworkMatrices.jl` with `include_constant_impedance_loads = false`.
The simulation has its own model of the loads, so with the default they count twice, and the build gives a warning.
