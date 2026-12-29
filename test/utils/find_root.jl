"""
Solve `f!(residual, x) = 0` from `x0` with the solver of the package and central differences.
"""
function find_root(f!, x0; ftol = 1e-9)
    f(x) = (residual = similar(x); f!(residual, x); residual)
    function jacobian!(J, x)
        for k in eachindex(x)
            h = 1e-6 * max(1.0, abs(x[k]))
            step = [j == k ? h : 0.0 for j in eachindex(x)]
            J[:, k] .= (f(x .+ step) .- f(x .- step)) ./ (2 * h)
        end
        return
    end
    J = zeros(length(x0), length(x0))
    return PSID.solve_trust_region(f!, jacobian!, collect(x0), J; ftol)
end
