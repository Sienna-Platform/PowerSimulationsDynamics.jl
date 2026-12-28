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
    J = get_jacobian(T, inputs, x_eval, true).Jv
    mass = Vector(LinearAlgebra.diag(get_mass_matrix(inputs)))
    M = SparseArrays.dropzeros!(SparseArrays.spdiagm(mass))
    modes = [_refine_mode(J, M, λ) for λ in _find_modes(J, M, frequencies)]
    diff = findall(!iszero, mass)
    index = _make_reduced_jacobian_index(make_global_state_map(inputs), diff)
    eigenvalues = ComplexF64[λ for (λ, _, _) in modes]
    eigenvectors = zeros(ComplexF64, length(diff), length(modes))
    factors = zeros(length(diff), length(modes))
    for (k, (_, v, w)) in enumerate(modes)
        eigenvectors[:, k] = LinearAlgebra.normalize(v[diff])
        factors[:, k] = LinearAlgebra.normalize(abs.(w[diff] .* mass[diff] .* v[diff]), 1)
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
