# Guidelines for Developers

In order to contribute to `PowerSimulationsDynamics.jl` repository please read the following
sections of [`InfrastructureSystems.jl`](https://github.com/Sienna-Platform/InfrastructureSystems.jl)
documentation in detail:

 1. [Style Guide](https://sienna-platform.github.io/InfrastructureSystems.jl/stable/style/)
 2. [Contributing Guidelines](https://github.com/Sienna-Platform/PowerSystems.jl/blob/master/CONTRIBUTING.md)

Pull requests are always welcome to fix bugs or add additional modeling capabilities.

**All the code contributions need to include tests with a minimum coverage of 70%**

## Precompile Workload

`PowerSimulationsDynamics.jl` runs two small simulations when it precompiles, and one more with `IDA` if Sundials is there.
Julia stores the compiled code, so the first simulation of each session starts in seconds in place of about 100 seconds.
The code is in `src/precompile.jl`.

Each change of the source precompiles the package again, and the workload adds about 70 seconds to it.
The stored code takes about 130 MB on the disk.
To turn the workload off, add this to the file `LocalPreferences.toml` next to the `Project.toml` of your environment:

```toml
[PowerSimulationsDynamics]
precompile_workload = false
```

The environment must have `PowerSimulationsDynamics` as a direct dependency.
Do not commit this file.
An error in the workload gives a warning, and the package still works.
