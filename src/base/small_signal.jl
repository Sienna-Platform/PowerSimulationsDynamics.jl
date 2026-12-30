
"""
    struct SmallSignalOutput

Result of [`small_signal_analysis`](@ref). Read it with its accessors:
[`get_eigenvalues`](@ref), [`get_eigenvectors`](@ref), [`get_damping`](@ref), [`is_stable`](@ref),
[`get_participation_factors`](@ref), [`get_reduced_jacobian`](@ref), [`get_state_index`](@ref) and
[`get_operating_point`](@ref). The mode `k` is the eigenvalue `k`.

- `reduced_jacobian` : Matrix of the linear system of the states
- `eigenvalues` : Eigenvalues in 1/s
- `eigenvectors` : Right eigenvectors, one column for each eigenvalue
- `index` : Row of `reduced_jacobian` and `eigenvectors` of each state, by device. It has no
  algebraic states: those with a time constant of zero, and those that a block without a lag
  ties to its input, such as `:x_p4` of `IEEEST` with `A1 = A2 = 0` and `A5 > 0`. They are not
  in `participation_factors` either.
- `stable` : True if no eigenvalue has a positive real part. Eigenvalues of zero do not count.
- `operating_point` : Values of all the variables of the system.
- `damping` : Damping ratio of each mode, `-real(λ) / abs(λ)`, with the `(device, state)` that
  participates the most in it. A complex pair is one mode, listed with its positive imaginary
  part. Eigenvalues of zero have no damping ratio and are not listed, so
  `argmin(mode -> mode.damping, get_damping(sm))` is the mode with the least damping.
- `participation_factors` : Participation of each state in each eigenvalue, by device and state.
  See [`summary_participation_factors`](@ref).

An eigenvalue of zero is one with `abs(λ) < 1e-6` 1/s. The angle reference of a system without an
infinite source gives one, with a rounding error.
"""
struct SmallSignalOutput
    reduced_jacobian::Matrix{Float64}
    eigenvalues::Vector{Complex{Float64}}
    eigenvectors::Matrix{Complex{Float64}}
    index::Dict{String, Dict{Symbol, Int}}
    stable::Bool
    operating_point::Vector{Float64}
    damping::Vector{
        @NamedTuple{
            eigenvalue::ComplexF64,
            damping::Float64,
            state::Tuple{String, Symbol},
        }
    }
    participation_factors::Dict{String, Dict{Symbol, Array{Float64}}}
end

"""
    get_eigenvalues(sm::SmallSignalOutput)

The eigenvalues in 1/s.
"""
get_eigenvalues(sm::SmallSignalOutput) = sm.eigenvalues

"""
    get_eigenvectors(sm::SmallSignalOutput)

The right eigenvectors, one column for each eigenvalue.
"""
get_eigenvectors(sm::SmallSignalOutput) = sm.eigenvectors

"""
    get_damping(sm::SmallSignalOutput)

One entry `(eigenvalue, damping, state)` for each mode, with its damping ratio and the
`(device, state)` that takes the largest part in it. A complex pair is one mode.
"""
get_damping(sm::SmallSignalOutput) = sm.damping

"""
    get_participation_factors(sm::SmallSignalOutput)

The participation factors of each device and state, with one value for each eigenvalue.
"""
get_participation_factors(sm::SmallSignalOutput) = sm.participation_factors

"""
    get_reduced_jacobian(sm::SmallSignalOutput)

The Jacobian without the algebraic variables. It is empty for an analysis near given frequencies.
"""
get_reduced_jacobian(sm::SmallSignalOutput) = sm.reduced_jacobian

"""
    is_stable(sm::SmallSignalOutput)

Whether no eigenvalue has a positive real part.
"""
is_stable(sm::SmallSignalOutput) = sm.stable

"""
    get_operating_point(sm::SmallSignalOutput)

The values of the variables of the system at the analysis.
"""
get_operating_point(sm::SmallSignalOutput) = sm.operating_point

"""
    get_state_index(sm::SmallSignalOutput, name::String, state::Symbol)

The row of a state in the reduced Jacobian and in the eigenvectors.
"""
function get_state_index(sm::SmallSignalOutput, name::String, state::Symbol)
    states = get(sm.index, name, Dict{Symbol, Int}())
    return get(states, state) do
        throw(
            IS.ConflictingInputsError(
                "The small signal analysis has no state $state of $name.",
            ),
        )
    end
end

_is_zero_eigenvalue(λ::ComplexF64) = abs(λ) < 1e-6

_determine_stability(vals::Vector{Complex{Float64}}) =
    all(λ -> _is_zero_eigenvalue(λ) || real(λ) <= 0.0, vals)

"""
Position of the states of each device in the reduced Jacobian, which keeps the variables `diff`.
"""
function _make_reduced_jacobian_index(global_index, diff::Vector{Int})
    positions = Dict(ix => k for (k, ix) in enumerate(diff))
    return Dict{String, Dict{Symbol, Int}}(
        device_name => Dict{Symbol, Int}(
            state => positions[ix] for (state, ix) in device_index if haskey(positions, ix)
        ) for (device_name, device_index) in global_index
    )
end

function _throw_undetermined(names)
    throw(
        IS.ConflictingInputsError(
            "The algebraic equations do not determine $(join(names, ", ")), so the system has no linear state model. Look for a time constant of zero in a block that is at a limit or is bypassed.",
        ),
    )
end

_pivot_tolerance(pivots) = length(pivots) * eps() * maximum(pivots; init = 0.0)

function _is_singular(factors::LinearAlgebra.LU)
    pivots = abs.(LinearAlgebra.diag(factors.U))
    return any(<=(_pivot_tolerance(pivots)), pivots)
end

"""
Make algebraic the states that a singular `gy` ties to other states, and return their indices.

A block with a numerator and no lag outputs the derivative of its input: its equation `0 = u - x`
ties the state `x` to `u`, and `dx/dt` gives the output. The equation of `x` in `J` and `F`
becomes `0 = dx/dt - du/dt`.
"""
function _eliminate_tied_states!(
    J::Matrix{Float64},
    F::Matrix{Float64},
    diff::Vector{Int},
    alg::Vector{Int},
    names,
)
    U, pivots, V = LinearAlgebra.svd(J[alg, alg])
    null = findall(<=(_pivot_tolerance(pivots)), pivots)
    # The LU can find a singular matrix where the SVD does not; then name the closest variables
    isempty(null) && _throw_undetermined(_get_undetermined(V[:, end:end], names[alg]))
    return _eliminate_tied_states!(J, F, diff, alg, names, U[:, null], V[:, null])
end

_get_undetermined(directions::Matrix{Float64}, names) =
    names[vec(any(>(1e-6), abs.(directions); dims = 2))]

# The columns of `left` and `right` are the vectors `l` and `r` with `l' * gy = 0` and `gy * r = 0`
function _eliminate_tied_states!(
    J::AbstractMatrix{Float64},
    F::Matrix{Float64},
    diff::Vector{Int},
    alg::Vector{Int},
    names,
    left::Matrix{Float64},
    right::Matrix{Float64},
)
    undetermined = _get_undetermined(right, names[alg])
    n_tied = size(right, 2)
    constraints = left' * J[alg, diff]
    # A tie needs the derivative of an input, or there are not enough states to eliminate
    if n_tied > length(diff) || any(>(1e-9), abs.(left' * F[alg, :]))
        _throw_undetermined(undetermined)
    end
    # Eliminate the states that the undetermined variables drive, not the ones they follow
    drives = J[diff, alg] * right
    weights =
        LinearAlgebra.norm.(eachcol(constraints)) .* LinearAlgebra.norm.(eachrow(drives))
    order =
        LinearAlgebra.qr(
            constraints * LinearAlgebra.Diagonal(weights),
            LinearAlgebra.ColumnNorm(),
        ).p
    tied, free = order[1:n_tied], order[(n_tied + 1):end]
    factors = LinearAlgebra.lu(constraints[:, tied]; check = false)
    _is_singular(factors) && _throw_undetermined(undetermined)
    slopes = -(factors \ constraints[:, free])
    _subtract_rows!(J, diff[tied], slopes * J[diff[free], :])
    _subtract_rows!(F, diff[tied], slopes * F[diff[free], :])
    return diff[tied]
end

_subtract_rows!(J::Matrix{Float64}, rows::Vector{Int}, values) = J[rows, :] .-= values

"""
Warn if the algebraic equations almost do not determine some variables. The scaling removes
the effect of units and of small time constants, which do not lose accuracy.
"""
function _warn_ill_conditioned(gy::Matrix{Float64}, names)
    isempty(gy) && return
    scaled = gy ./ maximum(abs, gy; dims = 2)
    scaled ./= maximum(abs, scaled; dims = 1)
    _estimate_condition(scaled) < MAXIMAL_ALGEBRAIC_CONDITION && return
    direction = abs.(LinearAlgebra.svd(scaled).V[:, end])
    variables = names[direction .> 0.1 * maximum(direction)]
    @warn "The algebraic equations almost do not determine $(join(variables, ", ")), so the linear model can be inaccurate. Look for a time constant or an impedance close to zero."
    return
end

"""
Eliminate the algebraic variables `y` of `mass * dz/dt = J * z + F * u`, where `z` has the states
`x` and `y`. `H` has the outputs of the model, and `names` the names of `z`.

Return the indices `diff` of `x` and `alg` of `y`, and the matrices of `dx/dt = A * x + B * u` and
`y = dy_dx * x + dy_du * u`.
"""
function _reduce_linear_system(
    J::Matrix{Float64},
    F::Matrix{Float64},
    H::Matrix{Float64},
    mass::Vector{Float64},
    names,
)
    # A variable that nothing uses has no equation, so it is not part of the model
    is_used(ix) =
        any(!iszero, @view(J[ix, :])) || any(!iszero, @view(J[:, ix])) ||
        any(!iszero, @view(H[:, ix]))
    diff = findall(!iszero, mass)
    alg = filter(is_used, findall(iszero, mass))
    scale = [iszero(m) ? 1.0 : 1.0 / m for m in mass]
    J, F = scale .* J, scale .* F
    gy = LinearAlgebra.lu(J[alg, alg]; check = false)
    while _is_singular(gy)
        tied = _eliminate_tied_states!(J, F, diff, alg, names)
        diff = setdiff(diff, tied)
        alg = sort(vcat(alg, tied))
        gy = LinearAlgebra.lu(J[alg, alg]; check = false)
    end
    _warn_ill_conditioned(J[alg, alg], names[alg])
    dy_dx = -(gy \ J[alg, diff])
    dy_du = -(gy \ F[alg, :])
    A = J[diff, diff] + J[diff, alg] * dy_dx
    B = F[diff, :] + J[diff, alg] * dy_du
    return (; diff, alg, A, B, dy_dx, dy_du)
end

function _get_eigenvalues(reduced_jacobian::AbstractArray{Float64}, multimachine::Bool)
    eigen_vals, R_eigen_vect = LinearAlgebra.eigen(Matrix(reduced_jacobian))
    if multimachine
        @warn(
            "No Infinite Bus found. Confirm stability directly checking eigenvalues.\nOne eigenvalue is zero because only the angle differences matter, and each state that never moves, such as that of a bypassed block, adds one more. If all the others are on the left-half plane, the system is small signal stable."
        )
        @debug(eigen_vals)
    end
    return ComplexF64.(eigen_vals), ComplexF64.(R_eigen_vect)
end

function _get_participation_factors(
    R_eigen_vect::Matrix{Complex{Float64}},
    jac_index::Dict{String, Dict{Symbol, Int}},
)
    factors = abs.(transpose(inv(R_eigen_vect))) .* abs.(R_eigen_vect)
    factors ./= sum(factors; dims = 1)
    return _get_factors_by_state(factors, jac_index)
end

_get_factors_by_state(factors::Matrix{Float64}, index) =
    Dict{String, Dict{Symbol, Array{Float64}}}(
        device_name => Dict{Symbol, Array{Float64}}(
            state => factors[ix, :] for (state, ix) in device_index
        ) for (device_name, device_index) in index
    )

"""
State with the largest participation in each mode. The rounding makes the first name win a tie.
"""
function _get_dominant_states(
    pf::Dict{String, Dict{Symbol, Array{Float64}}},
    n_modes::Int,
)
    states =
        sort!([(device, state) for (device, factors) in pf for state in keys(factors)])
    return map(1:n_modes) do k
        argmax(((device, state),) -> round(pf[device][state][k]; digits = 8), states)
    end
end

_damping_ratio(λ::ComplexF64) = _is_zero_eigenvalue(λ) ? NaN : -real(λ) / abs(λ)

function _get_damping(
    eigen_vals::Vector{Complex{Float64}},
    pf::Dict{String, Dict{Symbol, Array{Float64}}},
)
    return [
        (eigenvalue = λ, damping = _damping_ratio(λ), state = state) for
        (λ, state) in zip(eigen_vals, _get_dominant_states(pf, length(eigen_vals))) if
        imag(λ) >= 0 && !_is_zero_eigenvalue(λ)
    ]
end

"""
Throw an error for a bus where only currents that are states meet, such as dynamic branches
without charging and an inverter filter. No equation there gives the voltage as a function of
the states, so the Jacobian has no reduced form.
"""
function _check_voltage_equations(jacobian::Matrix{Float64}, inputs::SimulationInputs)
    has_dyn_lines(inputs) || return
    algebraic = .!get_DAE_vector(inputs)
    n_buses = get_bus_count(inputs)
    for (ix, number) in enumerate(_get_first_numbers(get_lookup(inputs)))
        algebraic[ix] || continue
        # Admittances below this are the rounding of the single precision Ybus.
        if maximum(abs, view(jacobian, [ix, ix + n_buses], algebraic)) < 1e-5
            throw(
                IS.ConflictingInputsError(
                    "Bus $number connects only dynamic branches without line charging and devices with current states, so its voltage has no algebraic equation. Give one of the branches a shunt susceptance, or keep one static.",
                ),
            )
        end
    end
    return
end

function _small_signal_analysis(
    jacobian::Matrix{Float64},
    x_eval::Vector{Float64},
    inputs::SimulationInputs,
    multimachine::Bool,
)
    _check_voltage_equations(jacobian, inputs)
    n = size(jacobian, 1)
    system = _reduce_linear_system(
        jacobian,
        zeros(n, 0),
        zeros(0, n),
        LinearAlgebra.diag(get_mass_matrix(inputs)),
        _variable_names(inputs),
    )
    reduced_jacobian = system.A
    jac_index = _make_reduced_jacobian_index(make_global_state_map(inputs), system.diff)
    delete!(jac_index, INERTIA_CENTER_NAME)
    eigen_vals, R_eigen_vect = _get_eigenvalues(reduced_jacobian, multimachine)
    stable = _determine_stability(eigen_vals)
    participation_factors = _get_participation_factors(R_eigen_vect, jac_index)
    damping = _get_damping(eigen_vals, participation_factors)
    return SmallSignalOutput(
        reduced_jacobian,
        eigen_vals,
        R_eigen_vect,
        jac_index,
        stable,
        x_eval,
        damping,
        participation_factors,
    )
end

# Only the acceleration limiter of GGOV1 changes the equations of a unit with a lag between the time
# at rest and a run
function _warn_active_acceleration_limiter(inputs::SimulationInputs, x::Vector{Float64})
    for wrapper in get_dynamic_injectors(inputs)
        isempty(_get_lag_states(get_device(wrapper))) && continue
        rates(t) = _evaluate_device(wrapper, inputs, x; t).ode
        rates(REST_TIME) == rates(0.0) && continue
        @warn "The acceleration limiter of $(PSY.get_name(wrapper)) acts at the given states, but the small-signal analysis leaves it out. The eigenvalues are those without this limiter."
    end
    return
end

# What moves in the system at the states `x`, or `nothing` at an equilibrium
function _describe_motion(inputs::SimulationInputs, x::Vector{Float64})
    dx = zeros(length(x))
    cache = SimCache(system_mass_matrix!, inputs)
    system_mass_matrix!(dx, x, nothing, inputs, cache, REST_TIME)
    residual, ix = findmax(abs, dx)
    residual <= MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE && return nothing
    return "The largest residual is $(round(residual; sigdigits = 2)), at $(_describe_equation(inputs, ix)), and the limit is $MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE."
end

# Neither analysis has a result for these simulations.
function _check_analysis(sim::Simulation)
    # A failed run keeps its problem, and a failed build has none.
    isnothing(sim.problem) &&
        error("The simulation failed to build, so it has no operating point.")
    inputs = get_simulation_inputs(sim)
    isempty(inputs.delays) ||
        error("The analysis is not compatible with a system model with delays.")
    return
end

"""
Call `f()` without the offsets of each [`InputSignal`](@ref), as at the start of the simulation.
"""
function _without_input_signals(f, inputs::SimulationInputs)
    signals = inputs.input_signals
    values = [getproperty(active.offsets, active.signal) for active in signals]
    set!(active, value) = setproperty!(active.offsets, active.signal, value)
    foreach(active -> set!(active, 0.0), signals)
    try
        return f()
    finally
        foreach(set!, signals, values)
    end
end

"""
Call `f(x, motion)` for the states `x` at which an analysis evaluates the system: the start of the
simulation, which must be at rest, or the states that the user gives. `motion` tells what moves at
the given states, or is `nothing`.
"""
function _at_operating_point(f, sim::Simulation, ::Nothing)
    inputs, x0 = get_simulation_inputs(sim), get_initial_conditions(sim)
    function analyze()
        motion = _describe_motion(inputs, x0)
        # A run changes the network and the devices of the simulation, and its start stays the same.
        isnothing(motion) || throw(
            IS.ConflictingInputsError(
                "The start of the simulation is not an equilibrium of the system. $motion If a run with perturbations changed this simulation, build a new one. For the system at the end of a run that ends at rest, use `operating_point = get_final_operating_point(sim)`.",
            ),
        )
        return f(x0, nothing)
    end
    return _without_input_signals(() -> _with_start_sides(analyze, inputs, x0), inputs)
end

function _at_operating_point(f, sim::Simulation, x::Vector{Float64})
    inputs = get_simulation_inputs(sim)
    n_given, n_model = length(x), get_variable_count(inputs)
    n_given == n_model || throw(
        IS.ConflictingInputsError(
            "The given `operating_point` has $n_given values, and the model has $n_model.",
        ),
    )
    return _with_end_sides(() -> f(x, _describe_motion(inputs, x)), inputs, x)
end

function _small_signal_analysis(
    ::Type{T},
    inputs::SimulationInputs,
    x_eval::Vector{Float64},
    multimachine = true,
) where {T <: SimulationModel}
    _warn_active_acceleration_limiter(inputs, x_eval)
    jacwrapper = get_jacobian(T, inputs, x_eval, false)
    return _small_signal_analysis(jacwrapper.Jv, jacwrapper.x, inputs, multimachine)
end

"""
    small_signal_analysis(
            sim::Simulation;
            operating_point = nothing,
            frequencies = nothing,
    )

Returns the [`SmallSignalOutput`](@ref PowerSimulationsDynamics.SmallSignalOutput) with the
eigenvalues, the damping of each mode, the eigenvectors and the participation factors.

The analysis is for a steady state. The acceleration limiter of `GeneralGovModel` does not act there,
so the analysis leaves it out, and warns if it acts at the given `operating_point`.

A run changes the simulation: a trip or a load change stays after it, and the start of the simulation
is then not an equilibrium any more, which is an error. Build a new simulation for the eigenvalues
before the run. For those after it, give the end of a run that ends at rest:

```julia
small_signal_analysis(sim; operating_point = get_final_operating_point(sim))
```

A large system needs too much memory for all its eigenvalues. Give `frequencies` to get only the modes
near them, from the sparse Jacobian:

```julia
small_signal_analysis(sim; frequencies = 0.0:0.1:3.0)
```

This can miss a mode between two frequencies, so `stable` is then only about the modes in the result,
and a repeated eigenvalue can be there one time. A complex pair is one eigenvalue, with its positive
imaginary part, and `reduced_jacobian` is empty.

The analysis always uses the network and the devices at the end of the run. So states from the middle
of a run do not fit if a later event changed the system.

# Arguments
- **`sim`**: [`Simulation`](@ref) for a system **without** time delays
- `operating_point` : Default `nothing`, which is the start of the simulation, without an [`InputSignal`](@ref). Values of all the variables of the system, in the order of the solution, at which to linearize. A warning says if they are not at rest
- `frequencies` : Default `nothing`, which gives all the eigenvalues. Frequencies in Hz to search near them
"""
function small_signal_analysis(
    sim::Simulation{T};
    operating_point::Union{Nothing, Vector{Float64}} = nothing,
    frequencies = nothing,
) where {T <: SimulationModel}
    _check_analysis(sim)
    inputs = get_simulation_inputs(sim)
    return _at_operating_point(sim, operating_point) do x_eval, motion
        isnothing(motion) ||
            @warn "The given `operating_point` is not an equilibrium of the system, so the eigenvalues are only an approximation. $motion"
        isnothing(frequencies) ||
            return _small_signal_analysis_near(T, inputs, x_eval, frequencies)
        return _small_signal_analysis(T, inputs, x_eval, sim.multimachine)
    end
end

function small_signal_analysis(::Type{T}, system::PSY.System) where {T <: SimulationModel}
    simulation_system = deepcopy(system)
    inputs = SimulationInputs(T, simulation_system, ReferenceBus())
    x0_init = get_flat_start(inputs)
    set_operating_point!(x0_init, inputs, system)
    return _with_start_sides(inputs, x0_init) do
        return _small_signal_analysis(T, inputs, x0_init)
    end
end

function summary_participation_factors(
    pf::Dict{String, Dict{Symbol, Array{Float64}}},
    eigs::Vector{ComplexF64},
)
    pf_ord = sort(OrderedDict(pf))
    names = ["λ_$(k)" for k in 1:length(eigs)]
    names = vcat(["Name"], names)
    df = DataFrame([name => [] for name in names])

    for (device, dict_pfs) in pf_ord
        ord_dict_pfs = sort(OrderedDict(dict_pfs))
        for (state, state_pf) in ord_dict_pfs
            row = vcat(device * " " * String(state), round.(state_pf, digits = 8))
            push!(df, row)
        end
    end
    return df
end

"""
    summary_participation_factors(
            sm::SmallSignalOutput,
    )

Function to obtain the participation factor of each state to each eigenvalue.
It returns a DataFrame with the participation factors of each state to all eigenvalues.

The factor of the state `k` in the eigenvalue `i` is `|w_ik| |v_ki|`, from the left eigenvector `w_i`
and the right eigenvector `v_i`, divided by the sum over the states. So the factors of each
eigenvalue (a column) sum to one, and the largest one is the state that takes part the most.
The factors of a state (a row) do not sum to one.

Equal eigenvalues have no unique eigenvectors, so their factors are not unique either.

# Arguments

- `sm::SmallSignalOutput` : Small Signal Output object that contains the eigenvalues and participation factors
"""
function summary_participation_factors(sm::SmallSignalOutput)
    eigs = sm.eigenvalues
    pf = sm.participation_factors
    return summary_participation_factors(pf, eigs)
end

function summary_eigenvalues(
    pf::Dict{String, Dict{Symbol, Array{Float64}}},
    eigs::Vector{ComplexF64},
)
    col_names = [
        "Most Associated",
        "Part. Factor",
        "Real Part",
        "Imag. Part",
        "Damping [%]",
        "Freq [Hz]",
    ]
    df_summary = DataFrame([name => [] for name in col_names])
    dominant_states = _get_dominant_states(pf, length(eigs))
    for (ix, (eig, (device, state))) in enumerate(zip(eigs, dominant_states))
        row = [
            device * " " * String(state),
            round(pf[device][state][ix]; digits = 8),
            real(eig),
            imag(eig),
            100 * _damping_ratio(eig),
            abs(eig) / (2pi),
        ]
        push!(df_summary, row)
    end
    return df_summary
end

"""
    summary_eigenvalues(
            sm::SmallSignalOutput,
    )

Function to obtain a summary of the eigenvalues of the Jacobian at the operating point.
It returns a DataFrame with the most associated state for each eigenvalue, its real and imaginary part, damping and frequency.
The row `k` is the eigenvalue `k`, so a complex pair takes two rows.

"Part. Factor" is the factor of the most associated state, as a share of all the states in that
eigenvalue. "Damping [%]" is `-100 real(λ) / abs(λ)`, and `NaN` for an eigenvalue of zero, which is one
below 1e-6 1/s; [`get_damping`](@ref) leaves these out. "Freq [Hz]" is the natural frequency `abs(λ) / 2π`, so a real eigenvalue has one too.

# Arguments

- `sm::SmallSignalOutput` : Small Signal Output object that contains the eigenvalues and participation factors
"""
function summary_eigenvalues(sm::SmallSignalOutput)
    eigs = sm.eigenvalues
    pf = sm.participation_factors
    return summary_eigenvalues(pf, eigs)
end

"""
    summary_mode_shape(
            sm::SmallSignalOutput,
            mode::Int;
            state::Symbol = :ω,
    )

Function to obtain the mode shape of an eigenvalue: how much, and in which direction, the same state of
each device moves when only that mode is active. It returns a DataFrame with the magnitude and the
angle in degrees of the entries of the right eigenvector, divided by the largest one. Devices with
angles 180 degrees apart swing against each other.

Without an infinite source, `:δ` is the angle relative to the reference machine. The shape of `:δ`
then depends on that machine, which does not move in it. The shape of `:ω` does not.

Devices without the state are not in the table. The shape of a repeated eigenvalue is not unique.

# Arguments

- `sm::SmallSignalOutput` : Small Signal Output object that contains the eigenvalues and eigenvectors
- `mode::Int` : Index of the eigenvalue, which is its row in [`summary_eigenvalues`](@ref)
- `state::Symbol` : State to compare. Default: the rotor speed `:ω`
"""
function summary_mode_shape(sm::SmallSignalOutput, mode::Int; state::Symbol = :ω)
    checkbounds(sm.eigenvalues, mode)
    devices = sort!([name for (name, states) in sm.index if haskey(states, state)])
    isempty(devices) && throw(
        IS.ConflictingInputsError("No device of the system has the state $(repr(state))."),
    )
    entries = [sm.eigenvectors[sm.index[name][state], mode] for name in devices]
    largest = argmax(abs, entries)
    # The eigenvector has length one, so a smaller entry is the rounding of the solver
    abs(largest) < 1e-10 && throw(
        IS.ConflictingInputsError(
            "The mode $mode, with the eigenvalue $(sm.eigenvalues[mode]), does not move the state $(repr(state)) of any device.",
        ),
    )
    shape = entries ./ largest
    order = sortperm(abs.(shape); rev = true)
    return DataFrame(
        "Name" => devices[order],
        "Magnitude" => abs.(shape[order]),
        "Angle [deg]" => rad2deg.(angle.(shape[order])),
    )
end
