# Signals and Units

These are the units of a [`ControlInput`](@ref), a [`ControlOutput`](@ref) and the model of [`linearize`](@ref).

| Quantity                                  | Unit                                                                |
|:----------------------------------------- |:------------------------------------------------------------------- |
| Time, eigenvalues                         | s, 1/s                                                              |
| Frequency in [`frequency_response`](@ref) | rad/s                                                               |
| Inputs `:P_ref`, `:Q_ref`, `:τm`          | per unit on the base power of the device                            |
| Inputs `:V_ref`, `:V_pss`, `:Vf`          | per unit                                                            |
| Input `:ω_ref`                            | per unit of the system frequency                                    |
| Outputs `:P`, `:Q`                        | per unit on the base power of the system, positive into the network |
| Output `:Vm`                              | per unit                                                            |
| Output `:Im`                              | per unit on the base power of the system                            |
| Output `:θ`                               | rad                                                                 |
| Outputs `:Vf`, `:ω`                       | per unit                                                            |
| Output `:τm`                              | per unit on the base power of the device                            |
| States                                    | units of the device model                                           |

`DEGOV1`, `SteamTurbineGov1` and `HydroTurbineGov` compare `:P_ref` with the speed, so there it is the power times the droop.
For `IEEETurbineGov1` it is a valve position: the power divided by `K1 + K3 + K5 + K7`.
`GeneralGovModel` compares it with the speed too: it is the droop signal of `Rselect` times the droop `R`, on the rating of the turbine.
Its [Acceleration Limiter](@ref) is not in the linear model, but a simulation with a small step of `:P_ref` has it.
The angle `:θ` is in the network frame, which turns at the speed that `frequency_reference` gives.
See [Speed of the Network Frame](@ref).
