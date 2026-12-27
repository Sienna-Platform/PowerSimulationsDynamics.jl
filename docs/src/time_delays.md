# Delays

PowerSimulationsDynamics supports models with constant delays in a mass matrix formulation:

```math
\begin{align}
M\frac{dx(t)}{dt} = f(x(t), x(t-\tau_1), ... , x(t-\tau_N))   
\end{align}
```

For more information on solving such models, refer to the documentation for [DelayDiffEq.jl](https://github.com/SciML/DelayDiffEq.jl) package.

The following models include time delays:

  - `DEGOV`
  - `DEGOV1` with a delay `Td` larger than zero
  - `GeneralGovModel` (GGOV1) with a delay `T_eng` larger than zero

There is currently limited support for including models with time delays. The following limitations apply:

  - Only constant delays are supported (state dependent delays are not).
  - System models with delays must use [`MassMatrixModel`](@ref) formulation ([`ResidualModel`](@ref) is not currently compatible).
  - System models with delays are not compatible with small signal analysis tools.
  - If a [`StateEvent`](@ref) acts at the start of the simulation, the solver also stops at the multiples of the delay. The simulation then fails with `DtLessThanMin` if the time of another perturbation differs from one of these multiples only by the rounding error. Move this perturbation by 1e-6 s.

Pass the solver inside `MethodOfSteps`, for example `MethodOfSteps(Rodas4())`.
Its default automatic differentiation works with delays.
