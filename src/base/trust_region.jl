struct NonlinearSolution
    zero::Vector{Float64}
    residual_norm::Float64
    f_converged::Bool
    x_converged::Bool
    iterations::Int
end

# Limits to accept a step from the LU factors: the condition number and the relative error
const MAX_LU_CONDITION = 1e14
const MAX_LU_ERROR = 1e-6
# Damping of a least-squares step, relative to the squares of the column norms of the Jacobian
const LEAST_SQUARES_DAMPING = 1e-12
# Smallest part of the predicted decrease of the squared error that accepts a step
const SMALLEST_GAIN = 1e-4
# A step this small, relative to the solution, is only rounding error
const SMALLEST_STEP = 1e-14
# Near a solution, the solve ends after this number of steps in a row that lower the error by less than 1 %.
# With a larger error, slow steps can lead to a limit of a control, and the solution is behind it.
const MAX_SLOW_STEPS = 3
const LARGEST_SLOW_ERROR = 1e-3

function _get_column_norms(J::SparseArrays.SparseMatrixCSC)
    norms = [
        LinearAlgebra.norm(view(SparseArrays.nonzeros(J), SparseArrays.nzrange(J, k)))
        for
        k in axes(J, 2)
    ]
    return replace!(norms, 0.0 => 1.0)
end

# Newton step, or `nothing` with a singular or almost singular matrix. Rows and columns of size one
# keep the units of the equations and states out of the condition number.
function _get_lu_step(J::SparseArrays.SparseMatrixCSC, residual)
    rows = LinearAlgebra.Diagonal(1 ./ _get_column_norms(SparseArrays.sparse(J')))
    A = rows * J
    columns = LinearAlgebra.Diagonal(1 ./ _get_column_norms(A))
    A = A * columns
    b = rows * residual
    factors = PNM.LinearSolverCache(PNM.linear_solver_backend("KLU"), A)
    try
        PNM.factor!(factors, A)
    catch e
        e isa LinearAlgebra.SingularException || rethrow()
        return nothing
    end
    PNM.condest!(factors, A) <= MAX_LU_CONDITION || return nothing
    step = PNM.solve!(factors, copy(b))
    step .+= PNM.solve!(factors, b .- A * step)
    error = LinearAlgebra.norm(A * step .- b)
    return error <= MAX_LU_ERROR * LinearAlgebra.norm(b) ? columns * step : nothing
end

# Sparse QR factors for all matrices with one pattern
_make_qr_cache(A) = PNM.LinearSolverCache(PNM.linear_solver_backend("SparseQR"), A)

# QR factors of the last matrix. The order of the columns stays while the pattern stays.
mutable struct LeastSquaresFactors
    qr_cache::PNM.LinearSolverCache
    matrix::SparseArrays.SparseMatrixCSC{Float64, Int}
end

LeastSquaresFactors(A::SparseArrays.SparseMatrixCSC) =
    LeastSquaresFactors(_make_qr_cache(A), A)
LeastSquaresFactors() = LeastSquaresFactors(SparseArrays.spzeros(0, 0))

# A dense Jacobian can change its zeros, and then it needs a new cache.
function _factorize!(factors::LeastSquaresFactors, A::SparseArrays.SparseMatrixCSC)
    has_same_pattern =
        SparseArrays.getcolptr(factors.matrix) == SparseArrays.getcolptr(A) &&
        SparseArrays.rowvals(factors.matrix) == SparseArrays.rowvals(A)
    has_same_pattern || (factors.qr_cache = _make_qr_cache(A))
    factors.matrix = A
    PNM.factor!(factors.qr_cache, A)
    return factors.qr_cache
end

# The damping selects a short step among all that solve a singular system. The QR factors keep the
# condition number of `J`, and `J'J` would square it.
function _get_least_squares_step(J::SparseArrays.SparseMatrixCSC, residual, qr_factors)
    norms = _get_column_norms(J)
    damping = SparseArrays.spdiagm(fill(sqrt(LEAST_SQUARES_DAMPING), length(norms)))
    qr_cache = _factorize!(qr_factors, [J * LinearAlgebra.Diagonal(1 ./ norms); damping])
    step = PNM.solve!(similar(norms), qr_cache, [residual; zeros(length(norms))])
    return step ./ norms
end

# Newton step, and if it is a least-squares step
function _get_newton_step(
    J::SparseArrays.SparseMatrixCSC,
    residual,
    qr_factors = LeastSquaresFactors(),
)
    step = _get_lu_step(J, residual)
    isnothing(step) || return step, false
    return _get_least_squares_step(J, residual, qr_factors), true
end

# Powell's dogleg: the Newton step, or the point at the border of the trust region on the path from
# the best step along the gradient to the Newton step
function _get_dogleg_step(newton_step, gradient, J, scale, radius)
    LinearAlgebra.norm(scale .* newton_step) <= radius && return newton_step
    descent = gradient ./ scale .^ 2
    descent_size = LinearAlgebra.norm(scale .* descent)
    best = (descent_size^2 / sum(abs2, J * descent)) .* descent
    best_size = LinearAlgebra.norm(scale .* best)
    best_size < radius || return (radius / descent_size) .* descent
    rest = newton_step .- best
    a = sum(abs2, scale .* rest)
    b = 2 * sum(scale .^ 2 .* best .* rest)
    c = best_size^2 - radius^2
    return best .+ ((-b + sqrt(b^2 - 4 * a * c)) / (2 * a)) .* rest
end

function _get_next_radius(radius, step_size, gain)
    gain >= 0.9 && return 2 * step_size
    gain >= 0.5 && return max(radius, 2 * step_size)
    return gain >= 0.1 ? radius : min(radius, step_size) / 2
end

"""
Solve `f!(residual, x) = 0` from `x0` with a trust region method. `jacobian!(J, x)` writes the
Jacobian in a matrix like `J`, dense or sparse.

A step is a Newton step, or a shorter step when the Newton step leaves the region in which the
linear equations describe the residual well. The Jacobian can be singular: the Newton step is then a
least-squares step, from sparse QR factors. Each accepted step lowers the 2-norm of the residual, so
the result is never worse than `x0`.

The solve converges when the largest residual is at most `ftol`, or when a Newton step is at most
`xtol`. The second can also occur far from a solution, so then look at `residual_norm`. The solve
also ends, without convergence, when its steps no longer lower the residual.
"""
function solve_trust_region(
    f!,
    jacobian!,
    x0::Vector{Float64},
    J::AbstractMatrix{Float64};
    ftol::Float64,
    xtol::Float64 = 0.0,
    iterations::Int = 100,
)
    x = copy(x0)
    J = copy(J)
    residual = similar(x)
    trial = similar(x)
    scale = zeros(length(x))
    qr_factors = LeastSquaresFactors()
    radius = 0.0
    slow_steps = 0
    f!(residual, x)
    old_error = LinearAlgebra.norm(residual)
    function finish(x_converged, count)
        residual_norm = LinearAlgebra.norm(residual, Inf)
        f_converged = residual_norm <= ftol
        return NonlinearSolution(x, residual_norm, f_converged, x_converged, count)
    end
    for count in 1:iterations
        isfinite(old_error) || return finish(false, count - 1)
        LinearAlgebra.norm(residual, Inf) <= ftol && return finish(false, count - 1)
        jacobian!(J, x)
        J_sparse = SparseArrays.sparse(J)
        all(isfinite, SparseArrays.nonzeros(J_sparse)) || return finish(false, count - 1)
        newton_step, is_least_squares = _get_newton_step(J_sparse, residual, qr_factors)
        if LinearAlgebra.norm(newton_step, Inf) <= xtol
            f!(trial, x .- newton_step)
            if LinearAlgebra.norm(trial) <= old_error
                x .-= newton_step
                copyto!(residual, trial)
            end
            return finish(true, count)
        end
        gradient = J_sparse' * residual
        scale .= max.(0.1 .* scale, _get_column_norms(J_sparse))
        if count == 1
            radius = LinearAlgebra.norm(scale .* x)
            iszero(radius) && (radius = 1.0)
        end
        while true
            step = _get_dogleg_step(newton_step, gradient, J_sparse, scale, radius)
            # A step that is not finite has no direction that lowers the error.
            all(isfinite, step) || return finish(false, count)
            LinearAlgebra.norm(step, Inf) >
            SMALLEST_STEP * (1.0 + LinearAlgebra.norm(x, Inf)) ||
                return finish(false, count)
            step_size = LinearAlgebra.norm(scale .* step)
            predicted_error = LinearAlgebra.norm(residual .- J_sparse * step)
            new_x = x .- step
            f!(trial, new_x)
            new_error = LinearAlgebra.norm(trial)
            gain = (old_error^2 - new_error^2) / (old_error^2 - predicted_error^2)
            isfinite(gain) || (gain = -Inf)
            radius = _get_next_radius(radius, step_size, gain)
            if gain <= SMALLEST_GAIN
                # The matrix can be almost singular, and its Newton step then far too long.
                if !is_least_squares
                    newton_step = _get_least_squares_step(J_sparse, residual, qr_factors)
                    is_least_squares = true
                end
                continue
            end
            copyto!(x, new_x)
            copyto!(residual, trial)
            is_slow = 0.99 * old_error < new_error < LARGEST_SLOW_ERROR
            slow_steps = is_slow ? slow_steps + 1 : 0
            slow_steps == MAX_SLOW_STEPS && return finish(false, count)
            old_error = new_error
            break
        end
    end
    return finish(false, iterations)
end
