# PowerSimulationsDynamics.jl - Claude Guide

This file is repo-specific.
The shared Sienna rules load from the import below.
The `sienna-dev` skill holds the cross-package context, and the `sienna-dev` and `sienna-reviewer` subagents implement and review.

@Sienna.md

## Purpose and place in the stack

PowerSimulationsDynamics.jl (PSID) runs **time-domain dynamic simulations** of power systems.
It builds and solves the differential-algebraic equations of generators, inverters, loads and the network with the SciML stack.
It also gives the small-signal analysis and a linear model of the same equations.
It is **not** a JuMP package: it has no optimization container and no constraint layer.

| Package | What PSID takes from it |
|---|---|
| PowerSystems (PSY) | The `System`, the dynamic components, their parameters and state names |
| PowerFlows (PF) | The operating point that the simulation starts from |
| PowerNetworkMatrices (PNM) | The Ybus and the equivalent branches |
| InfrastructureSystems (IS) | Logging, exceptions and `IS.@assert_op` |

PSID is not in the stack table of `Sienna.md`.
It is above PF, and no package of the table depends on it.

## Versions and pins

- `[sources]` in `Project.toml`, `test/Project.toml` and `docs/Project.toml` select the psy6 line: IS at `IS4`; PSY, PNM and PF at `psy6`. The test and docs environments also pin PowerSystemCaseBuilder (PSB) and the two parsers at `psy6`.
- The compat entries stay as they are until the release, also where they show a psy5 number.
- PSID has no solver in `[deps]`. The caller loads `Sundials`, `OrdinaryDiffEq` or `DelayDiffEq`.
- `ext/` has two extensions. `Sundials` adds checks of the linear solver of `IDA`. `ControlSystemsBase` adds `ss(::LinearModel)`. PSID must work without both.
- PSY reads no files. Tests read PSS/E files with PowerFlowFileParser, through `load_case` in `test/utils/data_utils.jl`.

## Source layout

The include order in `src/PowerSimulationsDynamics.jl` is authoritative: a type must come before its uses.

`src/base/`, the simulation:

- `definitions.jl`, `ports.jl`, `global_variables.jl`: constants, inner variables, status enum, and the states that each component reads.
- `operating_point.jl`: `OperatingPoint`, the solved power flow with voltages by bus and powers by unit, and the checks of the dynamic models before a build.
- `device_wrapper.jl`, `branch_wrapper.jl`: wrappers of PSY components with their indexes in the state vector.
- `simulation_inputs.jl`: `SimulationInputs`, with the wrappers, the Ybus, the mass matrix and the index ranges. The bus lookup has every bus number, and merged buses share an index: count with `_count_buses` and name an index with `_get_first_numbers`, never with `length` or `findfirst`.
- `simulation_model.jl`, `system_model.jl`: the formulations, and `SystemModel`, the function that the solver calls, with its inputs and its cache.
- `frequency_reference.jl`: `ReferenceBus`, `ConstantFrequency` and `CenterOfInertia`, which give the speed of the network frame.
- `algebraic_bus.jl`: buses without capacitance that connect dynamic branches.
- `frequency_measurement.jl`, `voltage_lag.jl`: extra states for the measured frequency of a bus and for the lag of its voltage.
- `voltage_compensation.jl`: the exciter controls the voltage behind `R_comp` and `X_comp` of the generator.
- `switched_blocks.jl`: blocks that change their equations at a limit. Only events change their side.
- `perturbations.jl`, `network_perturbations.jl`, `load_perturbations.jl`: perturbation types and their effect on the inputs. The network file also has the entries of the Ybus.
- `event_queue.jl`, `events.jl`, `state_events.jl`: the events that a run still has to do, their callbacks, and the events that start at a condition on the states.
- `event_solve.jl`, `failure_diagnosis.jl`: the algebraic equations after an event, and the causes of a run that fails.
- `device_evaluation.jl`, `output_functions.jl`: one device on its own with its inputs and outputs, and the outputs as functions of the state vector.
- `branch_state.jl`: which static branches are in service during a run, for the events and for the results.
- `islands.jl`: the parts of the network without a connection between them, and the parts without a source.
- `synchronism.jl`: loss of synchronism and `critical_clearing_time`.
- `simulation.jl`, `simulation_initialization.jl`, `initial_condition_refinement.jl`: build, start values and `execute!`.
- `trust_region.jl`: the nonlinear solver of the refinement and of the events. The start of each device is a closed form.
- `caches.jl`, `jacobian.jl`: buffers for `Float64` and dual numbers, and the Jacobian.
- `small_signal.jl`, `sparse_modes.jl`, `linear_model.jl`: eigenvalues, participation factors, `linearize` and `frequency_response`.
- `continuation_small_signal.jl`: `continuation_small_signal_analysis` with its accessors (`has_margin`, `get_margin`, ...), the eigenvalues along the continuation power flow of PowerFlows. It sets the loads and units of one copy of the `System`, and finds the unstable loading without a match of modes.
- `run_recorder.jl`: the model after each event of a run and the cause of the event. Only the sensitivities use it.
- `model_validation.jl`: `is_valid`, the checks of the data of one device.
- `simulation_results.jl`: `SimulationResults` and the public series getters.

The other folders:

- `src/models/`: the equations. `system.jl` has the functions of the whole model, `device.jl` one `device!` for each type of injector, and `generator_models/` and `inverter_models/` one file for each kind of component. `common_controls.jl` has the control blocks.
- `src/initialization/`: the start values, with the same division as `src/models/`.
- `src/post_processing/`: currents, powers and frequencies from the saved states.
- `src/sensitivity/`: derivatives of a finished run. `recorded_run.jl` has its phases between events, `device_parameters.jl` and `power_flow_parameters.jl` the parameters, `operating_point_slope.jl` the slopes of the power flow, `point_columns.jl` and `network_columns.jl` the parts of the equations that contain the operating point, a load or a branch, `step_method.jl` the steps, `moving_events.jl` the events that move with a parameter, `output_sensitivity.jl` the forward direction and `loss_gradient.jl` its transpose. A change of a forward step also needs its transpose. `get_loss_gradient` of a vector of simulations runs them in threads, so a run and its gradient write nothing that two simulations share. A build is not safe for threads: it copies the SQLite store of the `System`. A new event that holds a value of the state needs a method of `_holds_state`.
- `src/utils/`: functions for PSY and PF data, printing and logging.

## Public API

All exports are in the main module file.

- Build and run: `Simulation`, `Simulation!`, `execute!`, `read_results`, `SimulationResults`, `critical_clearing_time`.
- Formulations: `ResidualModel`, `MassMatrixModel`.
- Frequency references: `ReferenceBus`, `ConstantFrequency`, `CenterOfInertia`.
- Perturbations of the network: `NetworkSwitch`, `BusFault`, `BranchTrip`, `BranchImpedanceChange`.
- Perturbations of devices: `ControlReferenceChange`, `SourceBusVoltageChange`, `GeneratorTrip`, `LoadTrip`, `LoadChange`, `PerturbState`.
- Signals and state events: `InputSignal` with a `ControlInput`, and `StateEvent`.
- Sensitivities: `get_output_sensitivity`, `OutputSensitivity`, `get_loss_gradient`, the subtypes of `AbstractSensitivityParameter` (`DeviceSensitivityParameter`, `PowerFlowSensitivityParameter`, `EventTimeSensitivityParameter`), `get_device_parameters`, `get_parameter_values`, `set_parameter_values!`.
- Analysis: `small_signal_analysis`, `continuation_small_signal_analysis`, `summary_eigenvalues`, `summary_participation_factors`, `summary_mode_shape`, `linearize`, `LinearModel`, the accessors of both results (`get_eigenvalues`, `get_state_matrix`, ...), `ControlOutput`, `frequency_response`, `get_final_operating_point`, `get_jacobian`.
- Results: the `get_*_series` functions, the `get_*_branch_flow` functions, `get_state_event_times`, `get_loss_of_synchronism`, `get_setpoints`, `get_solution`, `read_initial_conditions`, `show_states_initial_value`, `show_states_final_value`.
- Loads: `transform_load_to_constant_impedance`, `transform_load_to_constant_current`, `transform_load_to_constant_power`.

## Formulations and Jacobian

Both formulations use the same equations, `M dx/dt = f(x, t)`.
A zero on the diagonal of `M` makes an equation algebraic: the network without dynamic branches, and states with a time constant of zero.

| | `ResidualModel` | `MassMatrixModel` |
|---|---|---|
| Function | `system_residual!`, which is `f - M dx/dt` | `system_mass_matrix!`, which is `f` |
| Solvers | `IDA()` | Rosenbrock methods, such as `Rodas5P()` |
| Delays | Not supported, an error | `MethodOfSteps(...)` |
| Default Jacobian | Sparse | Dense |

- `sparse_jacobian = true` or `false` in `Simulation` selects the matrix. The values are the same.
- `jacobian.jl` makes the Jacobian from a small ForwardDiff Jacobian of each element: a device, a load or a branch. The network adds its Ybus directly.
- `get_element_ix` gives the entries of an element: its own states, the voltage of its bus and the speed of the frame. The equations of an element must read nothing else.
- For a large system with `IDA`, use `IDA(; linear_solver = :KLU)`.

## Invariants and gotchas

- **One start point.** The simulation solves the power flow and keeps it in `OperatingPoint`. Take start powers and voltages with `get_power(op, device)` and `get_voltage(op, bus)`, never from the setpoints of the `System`.
- **Units.** Pass the unit to each PSY getter of a convertible field: `u"SU"` for the network and static loads, `u"CU"` for the data of a device on its own base. `device!` converts the current of a device to the system base.
- **Dual numbers.** ForwardDiff differentiates the model equations. Do not type a buffer as `Float64`, do not convert a state to `Float64`, and take buffers from the caches.
- **Hot path.** `device!`, `mdl_*` and `network_model` run at each step of the solver. Keep them type stable, and do not allocate a buffer there.
- **State indexes.** Find a state with `get_global_index`, `get_local_state_ix` or `get_input_port_ix`, never with a fixed offset in the global vector.
- **Frame speed.** `ω_sys` is only for the change of frame. A control reads a physical speed, such as that of its machine or PLL. The results must be the same in all frames.
- **Start values must converge.** A failed start gives `BUILD_FAILED` with the cause in the log. Do not hide it with a default value or a looser tolerance.
- **Errors name the device.** Data that a user can give needs an `IS.ConflictingInputsError` or an `error` with the name of the device, the value and the remedy. `IS.@assert_op` is only for internal conditions.
- **Order of components.** A `System` stores its components in a `Dict`. Use `_sort_by_name` where the order gives indexes.
- **Type piracy.** The wrappers and `src/utils/psy_utils.jl` add methods to PSY functions. Do not add one for a type that PSID does not own.

## Recipe: add a device model

`docs/src/how_to/adding_a_model.md` has a complete example of an exciter.

1. **PSY first.** Add the parameters and states to the JSON descriptor of PSY and regenerate the struct. Never write a generated struct by hand.
2. **Mass matrix.** Add a method of `mass_matrix_<kind>_entries!` with the time constant of each state. A state without an entry has 1.
3. **Equations.** Add a method of `mdl_<kind>_ode!` in the file of the kind, such as `avr_models.jl`. Use the blocks of `common_controls.jl`. Mirror the closest model: a difference must have a reason.
4. **Start values.** Add a method of `initialize_<kind>!`. Use the closed solution if there is one. Give an error with the name of the device if the start point is outside a limit.
5. **Validation.** Add a method of `is_valid` or of its checks for data that the model does not support.
6. **A new type of injector** also needs `DynamicWrapper`, `get_inner_vars_count`, `device_mass_matrix_entries!`, `device!` and `initialize_dynamic_device!`. Add `_get_frequency_state`, `_is_infinite_source` or `_inertias` where the default is wrong. The sparse Jacobian needs no method.
7. **Tests.** Add the model to `FRAME_CASES` in `test/test_equations.jl`, which compares the frames and tests the Jacobian. Test the start values, the eigenvalues and a transient against a transfer function, a closed formula or an independent solution of the equations.
8. **Docs.** Describe the model in `docs/src/reference/component_models/`, then run the formatter, the full suite and the docs build.

## Commands

```sh
julia --project=test -e 'using Pkg; Pkg.instantiate()'   # first time, or after a change of the dependencies
julia --project=test test/runtests.jl                    # full suite
julia --project=test test/runtests.jl test_case_OMIB test_jacobian   # the files whose names start with these
julia --project=scripts/formatter -e 'include("scripts/formatter/formatter_code.jl")'
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # first time
julia --project=docs docs/make.jl
```

- ParallelTestRunner runs each `test/test_*.jl` in a worker process, in its own module with only `test/includes.jl`. A new file needs no entry, and must define or include all that it uses. `DISABLED_TEST_FILES` in `test/runtests.jl` lists the ones that do not run.
- `--jobs=N` sets the number of workers, and `--list` shows the names. `PARTS` divides the testsets of a long file. `test_aqua.jl` runs Aqua.
- The suite fails if a test writes a log event at the `Error` level. Test an expected failure with `console_level = Logging.AboveMaxLevel`, and read the log file of the simulation.
- `load_case` gives the voltages of the bus records to the `System`. State `base_frequency = 60.0` for a file with another frequency in its header if the reference results are for 60 Hz.
- PSB caches its systems. Build with `force_build = true` after a change of PSY, and `deepcopy` a system before a test changes it.
