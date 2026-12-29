# The nonlinear solver of the start and of the events
import SparseArrays

"A chain of `n` equations with one that reads `0 = 0`, and its solution `x_k = 1`"
function chain_with_empty_equation(n)
    function f!(residual, x)
        for k in 1:n
            left = k == 1 ? 1.0 : x[k - 1]
            residual[k] = x[k]^3 + x[k] - 2.0 * left
        end
        residual[n] = 0.0
        return
    end
    function jacobian!(J, x)
        for k in 1:(n - 1)
            J[k, k] = 3.0 * x[k]^2 + 1.0
            k > 1 && (J[k, k - 1] = -2.0)
        end
        return
    end
    J = SparseArrays.spdiagm(0 => ones(n), -1 => ones(n - 1))
    J[n, :] .= 0.0
    return f!, jacobian!, J
end

@testset "A step at a regular, almost singular or singular matrix" begin
    b = [1.0, 2.0, 3.0]
    regular = SparseArrays.sparse([4.0 1.0 0.0; 1.0 3.0 1.0; 0.0 1.0 2.0])
    @test PSID._get_lu_step(regular, b) ≈ regular \ b
    @test first(PSID._get_newton_step(regular, b)) ≈ regular \ b
    # Rows and columns with very different units are not a singular matrix.
    units = LinearAlgebra.Diagonal([1e-10, 1.0, 1e8])
    @test first(PSID._get_newton_step(units * regular, units * b)) ≈ regular \ b
    @test first(PSID._get_newton_step(regular * units, b)) ≈ units \ (regular \ b)

    angles = [2.0 -1.0 -1.0; -1.0 2.0 -1.0; -1.0 -1.0 2.0]
    almost = copy(angles)
    almost[3, 3] += 1e-15
    zero_row = [1.0 2.0 0.0; 0.0 1.0 1.0; 0.0 0.0 0.0]
    zero_column = [1.0 0.0 1.0; 2.0 0.0 1.0; 3.0 0.0 0.0]
    for matrix in (angles, almost, zero_row, zero_column, zeros(3, 3))
        J = SparseArrays.sparse(matrix)
        residual = J * b
        @test isnothing(PSID._get_lu_step(J, residual))
        step = first(PSID._get_newton_step(J, residual))
        @test LinearAlgebra.norm(J * step .- residual) < 1e-6
        # `b` solves the system too, and the step is not longer.
        sizes = PSID._get_column_norms(J)
        @test LinearAlgebra.norm(sizes .* step) <=
              LinearAlgebra.norm(sizes .* b) * (1 + 1e-6)
    end
    # Without a solution, the step still lowers the error as much as possible.
    J = SparseArrays.sparse(angles)
    step = first(PSID._get_newton_step(J, b))
    @test LinearAlgebra.norm(J' * (J * step .- b)) < 1e-6
    # A solve keeps the factors for all its matrices, with the same or another pattern.
    qr_factors = PSID.LeastSquaresFactors()
    for matrix in (angles, 2 .* angles, zero_row, zero_column, angles)
        J = SparseArrays.sparse(matrix)
        step = first(PSID._get_newton_step(J, J * b, qr_factors))
        @test step ≈ first(PSID._get_newton_step(J, J * b))
    end
end

@testset "A singular sparse Jacobian does not become dense" begin
    n = 8000
    f!, jacobian!, J = chain_with_empty_equation(n)
    solve() = PSID.solve_trust_region(f!, jacobian!, fill(1.1, n), J; ftol = 1e-9)
    solve()
    solution, _, bytes, _, _ = @timed solve()
    @test solution.f_converged
    @test maximum(abs, solution.zero[1:(n - 1)] .- 1.0) < 1e-8
    # The last unknown is free, and stays at its start.
    @test solution.zero[n] ≈ 1.1 atol = 1e-6
    @test bytes < sizeof(Float64) * n^2 / 2
end

# Standard problems of the MINPACK collection, with their usual start
const NONLINEAR_PROBLEMS = (
    ("Rosenbrock", x -> [1 - x[1], 10 * (x[2] - x[1]^2)], [-1.2, 1.0], [1.0, 1.0]),
    (
        "Powell singular",
        x -> [
            x[1] + 10 * x[2],
            sqrt(5) * (x[3] - x[4]),
            (x[2] - 2 * x[3])^2,
            sqrt(10) * (x[1] - x[4])^2,
        ],
        [3.0, -1.0, 0.0, 1.0],
        zeros(4),
    ),
    (
        "Powell badly scaled",
        x -> [1e4 * x[1] * x[2] - 1, exp(-x[1]) + exp(-x[2]) - 1.0001],
        [0.0, 1.0],
        [1.098159329699759e-5, 9.106146739867318],
    ),
    (
        "Helical valley",
        x -> [
            10 * (x[3] - 10 * atan(x[2], x[1]) / (2 * pi)),
            10 * (hypot(x[1], x[2]) - 1),
            x[3],
        ],
        [-1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    ),
)

@testset "The solver finds the solution of $(first(problem)), $make_matrix" for problem in
                                                                                NONLINEAR_PROBLEMS,
    make_matrix in (Matrix, SparseArrays.sparse)

    _, f, x0, solution = problem
    result = PSID.solve_trust_region(
        (residual, x) -> residual .= f(x),
        (J, x) -> J .= PSID.ForwardDiff.jacobian(f, x),
        x0,
        make_matrix(ones(length(x0), length(x0)));
        ftol = 1e-10,
    )
    @test result.f_converged
    @test result.zero ≈ solution atol = 1e-4
end

@testset "A solve goes on after it refuses a full step of Newton" begin
    # The first step is inside the trust region, and goes past the solution to a larger error.
    A = [1.0 1.0; 1.0 1.1]
    f!(residual, x) = residual .= atan.(A * (x .- 50.0))
    jacobian!(J, x) = J .= A ./ (1.0 .+ (A * (x .- 50.0)) .^ 2)
    solution =
        PSID.solve_trust_region(f!, jacobian!, [47.0, 54.0], zeros(2, 2); ftol = 1e-9)
    @test solution.f_converged
    @test solution.zero ≈ [50.0, 50.0]
    @test solution.iterations < 10
end

@testset "A solve does not follow the Newton step of an almost singular matrix" begin
    # The last part of `y` is almost free, and no value of it makes the residual zero. The best point
    # is next to the start, but the Newton step moves this part by 100.
    mix = LinearAlgebra.I - fill(0.5, 4, 4)
    function f!(residual, x)
        y = mix * x
        residual .= [1e3, 10.0, 0.1, 1e-7] .* y .- 0.1 * y[4]^2 .- 1e-5
        return
    end
    solution = PSID.solve_trust_region(
        f!,
        (J, x) -> PSID.ForwardDiff.jacobian!(J, f!, zeros(4), x),
        zeros(4),
        zeros(4, 4);
        ftol = 1e-9,
        xtol = 1e-9,
    )
    @test abs(last(mix * solution.zero)) < 1e-5
    @test solution.residual_norm < 1.01e-5
end

@testset "A solve ends at a point without a slope" begin
    # The start is beyond a limit, where the equation does not change.
    f!(residual, x) = residual .= clamp.(x, -1.0, 1.0)
    jacobian!(J, x) = J .= abs(x[1]) < 1.0 ? 1.0 : 0.0
    solution = PSID.solve_trust_region(f!, jacobian!, [2.0], zeros(1, 1); ftol = 1e-9)
    @test !solution.f_converged
    @test solution.zero == [2.0] && solution.residual_norm == 1.0
end

@testset "A small step of Newton is not a solution" begin
    # The function jumps over zero, so its steps are small and it has no root.
    f!(residual, x) = residual .= 1e10 .* x .+ ifelse.(x .>= 0.0, 1.0, -1.0)
    jacobian!(J, x) = J .= 1e10
    solution =
        PSID.solve_trust_region(f!, jacobian!, [0.0], zeros(1, 1); ftol = 1e-9)
    @test !solution.f_converged
    @test solution.residual_norm >= 1.0
    solution = find_root((r, x) -> r .= x .- 1.0, [0.0])
    @test solution.f_converged
    @test solution.iterations == 1
end

@testset "The last step of a solve does not raise the residual" begin
    # The slope at the start gives a short step to the other side of a very steep part.
    f!(residual, x) = (residual[1] = x[1] > -5e-10 ? 1e-3 + x[1] * 1e6 : 1.0)
    jacobian!(J, _) = (J[1, 1] = 1e6)
    solution =
        PSID.solve_trust_region(f!, jacobian!, [0.0], ones(1, 1); ftol = 1e-9, xtol = 1e-8)
    @test solution.x_converged && !solution.f_converged
    @test solution.zero == [0.0] && solution.residual_norm == 1e-3
end

@testset "A solve finds the solution behind a limit" begin
    # A regulator without a lag: the first step of Newton goes past its limit and has a larger error
    function f!(residual, x)
        residual[1] = 0.3 - x[1]
        residual[2] = min(100.0 * x[1], 8.0) - x[2]
        return
    end
    jacobian!(J, x) = J .= [-1.0 0.0; (100.0 * x[1] < 8.0 ? 100.0 : 0.0) -1.0]
    solution = PSID.solve_trust_region(
        f!,
        jacobian!,
        [0.01, 1.0],
        zeros(2, 2);
        ftol = 1e-9,
    )
    @test solution.f_converged
    @test solution.zero ≈ [0.3, 8.0]
end

@testset "A solve ends when its steps no longer lower the residual" begin
    f!(residual, x) = residual .= 1e-4 .* (1.0 .+ exp.(x))
    jacobian!(J, x) = J .= 0.1
    solution =
        PSID.solve_trust_region(f!, jacobian!, [0.0], zeros(1, 1); ftol = 1e-9)
    @test !solution.f_converged && !solution.x_converged
    @test solution.iterations == PSID.MAX_SLOW_STEPS
end
