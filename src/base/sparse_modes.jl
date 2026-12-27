# Modes near given frequencies, from the sparse Jacobian. The dense analysis needs the matrix of all
# the states, which does not fit in the memory for a large system.

# Real part of the points where the search starts, in 1/s. No undamped mode is there, so the matrix is
# regular, and the modes with the least damping are the nearest ones.
const MODE_SEARCH_OFFSET = 0.3
const MODE_SEARCH_DIMENSION = 60
const MODE_TOLERANCE = 1e-8

# A vector with a part of all the modes, also of a system with equal units, and the same in each run
_get_start_vector(n) = ComplexF64[cispi(k * MathConstants.golden) for k in 1:n]

"""
Eigenvalues `λ` of `J v = λ M v` nearest to `σ`, with the Arnoldi method on `(J - σ M)⁻¹ M`.
"""
function _find_eigenvalues_near(J, M, σ::ComplexF64)
    factors = LinearAlgebra.lu(J - σ * M)
    n = size(J, 1)
    m = min(MODE_SEARCH_DIMENSION, SparseArrays.nnz(M))
    v = factors \ (M * _get_start_vector(n))
    V = zeros(ComplexF64, n, m + 1)
    H = zeros(ComplexF64, m + 1, m)
    V[:, 1] = v / LinearAlgebra.norm(v)
    for j in 1:m
        basis = view(V, :, 1:j)
        w = factors \ (M * view(V, :, j))
        scale = LinearAlgebra.norm(w)
        for _ in 1:2
            h = basis' * w
            w .-= basis * h
            H[1:j, j] .+= h
        end
        H[j + 1, j] = LinearAlgebra.norm(w)
        # The basis has all the modes of the start
        if abs(H[j + 1, j]) <= 1e-12 * scale
            m = j
            break
        end
        V[:, j + 1] = w / H[j + 1, j]
    end
    μ, Y = LinearAlgebra.eigen(H[1:m, 1:m])
    is_exact(k) = abs(H[m + 1, m] * Y[m, k]) <= MODE_TOLERANCE * abs(μ[k])
    return [σ + 1 / μ[k] for k in eachindex(μ) if is_exact(k)]
end

"""
Eigenvalue nearest to `λ` with its right and left vectors, from two steps of inverse iteration.
"""
function _refine_mode(J, M, λ::ComplexF64)
    # A small distance keeps the matrix regular
    σ = λ + 1e-6 * (1 + abs(λ))
    factors = LinearAlgebra.lu(J - σ * M)
    v = w = _get_start_vector(size(J, 1))
    for _ in 1:3
        v = LinearAlgebra.normalize!(factors \ (M * v))
        w = LinearAlgebra.normalize!(transpose(factors) \ (M * w))
    end
    Mv = M * v
    return sum(w .* (J * v)) / sum(w .* Mv), v, w
end

function _find_modes(J, M, frequencies)
    found = ComplexF64[]
    is_new(λ) = all(other -> abs(other - λ) > 1e-6 * (1 + abs(λ)), found)
    for frequency in frequencies
        σ = complex(MODE_SEARCH_OFFSET, 2π * frequency)
        for λ in _find_eigenvalues_near(J, M, σ)
            # A complex pair is in the result with its positive imaginary part
            λ = abs(imag(λ)) < 1e-8 * (1 + abs(λ)) ? complex(real(λ)) : λ
            imag(λ) >= 0 && is_new(λ) && push!(found, λ)
        end
    end
    return sort!(found; by = λ -> (real(λ), imag(λ)))
end

function _subtract_rows!(J::SparseArrays.SparseMatrixCSC, rows::Vector{Int}, values)
    block = SparseArrays.sparse(J[rows, :] - values)
    # The rounding errors would fill the rows
    J[rows, :] = SparseArrays.droptol!(block, 1e-12 * maximum(abs, block; init = 0.0))
    return
end

# Orthonormal columns `l` with `l' * A = 0`. The factor `R` of a sparse QR shows the rank of `A`.
function _get_left_null_space(A::SparseArrays.SparseMatrixCSC)
    n = size(A, 1)
    factors = LinearAlgebra.qr(A)
    rank = LinearAlgebra.rank(factors)
    null = zeros(n, n - rank)
    null[LinearAlgebra.diagind(null, -rank)] .= 1.0
    null[factors.prow, :] = factors.Q * null
    return null
end

_get_row_scale(A) =
    LinearAlgebra.Diagonal([
        iszero(a) ? 1.0 : 1.0 / a for a in maximum(abs, A; dims = 2)[:]
    ])

"""
Jacobian for states with a mass of one, where the equations of the states that a block ties to its
input are algebraic, and the indices of the other states. See [`_eliminate_tied_states!`](@ref).
"""
function _remove_tied_states(
    J::SparseArrays.SparseMatrixCSC,
    mass::Vector{Float64},
    names,
)
    J = LinearAlgebra.Diagonal([iszero(m) ? 1.0 : 1.0 / m for m in mass]) * J
    diff, alg = findall(!iszero, mass), findall(iszero, mass)
    while true
        # Rows and columns of size one keep the units of the equations out of the rank
        gy = J[alg, alg]
        rows = _get_row_scale(gy)
        columns = _get_row_scale((rows * gy)')
        gy = rows * gy * columns
        right = columns * _get_left_null_space(SparseArrays.sparse(gy'))
        isempty(right) && return J, diff
        left = rows * _get_left_null_space(gy)
        F = zeros(length(mass), 0)
        tied = _eliminate_tied_states!(J, F, diff, alg, names, left, right)
        diff, alg = setdiff(diff, tied), sort(vcat(alg, tied))
    end
end

function _check_frequencies(frequencies)
    !isempty(frequencies) && all(f -> isfinite(f) && f >= 0, frequencies) && return
    throw(
        IS.ConflictingInputsError(
            "The `frequencies` of the analysis must be one or more values in Hz, and not negative.",
        ),
    )
end

function _small_signal_analysis_near(
    ::Type{T},
    inputs::SimulationInputs,
    x_eval::Vector{Float64},
    frequencies,
) where {T <: SimulationModel}
    _check_frequencies(frequencies)
    _warn_active_acceleration_limiter(inputs, x_eval)
    mass = Vector(LinearAlgebra.diag(get_mass_matrix(inputs)))
    J, diff = _remove_tied_states(
        get_jacobian(T, inputs, x_eval, true).Jv,
        mass,
        _variable_names(inputs),
    )
    M = SparseArrays.sparse(diff, diff, 1.0, length(mass), length(mass))
    modes = [_refine_mode(J, M, λ) for λ in _find_modes(J, M, frequencies)]
    index = _make_reduced_jacobian_index(make_global_state_map(inputs), diff)
    delete!(index, INERTIA_CENTER_NAME)
    eigenvalues = ComplexF64[λ for (λ, _, _) in modes]
    eigenvectors = zeros(ComplexF64, length(diff), length(modes))
    factors = zeros(length(diff), length(modes))
    for (k, (_, v, w)) in enumerate(modes)
        eigenvectors[:, k] = LinearAlgebra.normalize(v[diff])
        factors[:, k] = LinearAlgebra.normalize(abs.(w[diff] .* v[diff]), 1)
    end
    participation_factors = _get_factors_by_state(factors, index)
    return SmallSignalOutput(
        zeros(0, 0),
        eigenvalues,
        eigenvectors,
        index,
        _determine_stability(eigenvalues),
        x_eval,
        _get_damping(eigenvalues, participation_factors),
        participation_factors,
    )
end
