# Comparison of the sparse Jacobian with the dense one

import SparseArrays

# A limiter with a narrow band is only active from close by, and others only from far away.
const JACOBIAN_DISTANCES = (1e-3, 1e-2, 0.1, 1.0)

"""
ForwardDiff Jacobian of the function of the whole model at the time `t`.
"""
function forward_diff_jacobian(sim::Simulation{T}, x, t = 0.0) where {T}
    model = T(sim.inputs, x, PSID.JacobianCache)
    h(p, t; idxs = nothing) = typeof(idxs) <: Number ? x[idxs] : x
    f!(out, x) = PSID.system_mass_matrix!(out, x, h, sim.inputs, model.cache, t)
    # The dual numbers of the package, so the equations compile once for both
    U = PSID._get_jacobian_dual()
    N = PSID.ForwardDiff.npartials(U)
    x_dual, out, D = U.(x), zeros(U, length(x)), zeros(length(x), length(x))
    for start in 1:N:length(x)
        chunk = start:min(start + N - 1, length(x))
        for (k, ix) in enumerate(chunk)
            x_dual[ix] =
                U(x[ix], PSID.ForwardDiff.Partials(ntuple(n -> Float64(n == k), N)))
        end
        f!(out, x_dual)
        for (k, ix) in enumerate(chunk)
            D[:, ix] = PSID.ForwardDiff.partials.(out, k)
        end
        x_dual[chunk] = U.(x[chunk])
    end
    return D
end

# `IDA` also needs the derivative for `dx/dt`, times `gamma`. The residual is linear in `dx/dt`.
test_rate_derivative(::Simulation{MassMatrixModel}, jacobian, x, v) = nothing
function test_rate_derivative(sim::Simulation{ResidualModel}, jacobian, x, v)
    gamma = 100.0
    model = ResidualModel(sim.inputs, x, PSID.SimCache)
    out, still = similar(x), similar(x)
    model(out, gamma .* v, x, sim.inputs, 0.0)
    model(still, zero(x), x, sim.inputs, 0.0)
    J, J_rate = copy(jacobian.Jv), copy(jacobian.Jv)
    jacobian(J, x)
    jacobian(J_rate, zero(x), x, sim.inputs, gamma, 0.0)
    @test J_rate * v ≈ J * v .+ out .- still rtol = 1e-9
    return
end

# The call of the solver of each model at the start of a run
function solver_jacobian!(J, jacobian, sim::Simulation{MassMatrixModel}, x)
    h(p, t; idxs = nothing) = isnothing(idxs) ? x : x[idxs]
    history = isempty(sim.inputs.delays) ? () : (h,)
    return jacobian(J, x, history..., sim.inputs, 0.0)
end
solver_jacobian!(J, jacobian, sim::Simulation{ResidualModel}, x) =
    jacobian(J, zero(x), x, sim.inputs, 0.0, 0.0)

"""
Test that a new sparse and a new dense Jacobian of the simulation, and the one that its solver uses,
are the ForwardDiff Jacobian of the whole model at random states, at rest and in a run, and that no
other entry has a value.
"""
function test_jacobians(sim::Simulation{T}; distances = JACOBIAN_DISTANCES) where {T}
    x0 = PSID.get_initial_conditions(sim)
    sparse, dense = map((true, false)) do is_sparse
        return PSID.JacobianFunctionWrapper(
            T(sim.inputs, x0, PSID.JacobianCache),
            x0;
            is_sparse,
            perturbations = PSID._get_possible_perturbations(sim),
        )
    end
    @test SparseArrays.issparse(sparse.Jv)
    @test dense.Jv isa Matrix
    rows, columns, _ = SparseArrays.findnz(sparse.Jv)
    is_outside = trues(size(sparse.Jv))
    is_outside[CartesianIndex.(rows, columns)] .= false
    rng = PSID.Random.Xoshiro(1)
    v = PSID.Random.randn(PSID.Random.Xoshiro(2), length(x0))
    foreach(J -> test_rate_derivative(sim, J, x0, v), (sparse, dense))
    at_rest!(J, jacobian, _, x) = jacobian(J, x)
    states = [x0 .+ d .* PSID.Random.randn(rng, length(x0)) for d in distances]
    for x in states,
        (t, evaluate!) in ((PSID.REST_TIME, at_rest!), (0.0, solver_jacobian!))

        S, from_dense = copy(sparse.Jv), copy(dense.Jv)
        evaluate!(S, sparse, sim, x)
        evaluate!(from_dense, dense, sim, x)
        D = forward_diff_jacobian(sim, x, t)
        @test SparseArrays.findnz(S)[1:2] == (rows, columns)
        @test from_dense == S
        solver = sim.problem.f.jac
        from_solver = copy(solver.Jv)
        evaluate!(from_solver, solver, sim, x)
        @test from_solver == S
        @test all(iszero, D[is_outside])
        scale = maximum(abs, D; dims = 2) .+ eps()
        @test isapprox(S ./ scale, D ./ scale; atol = 1e-10, norm = v -> maximum(abs, v))
    end
    return
end

# Types of the components in a type or in the signature of a method
component_types(::Any) = Set{Type}()
component_types(x::TypeVar) = component_types(x.ub)
component_types(x::UnionAll) = component_types(Base.unwrap_unionall(x))
component_types(x::Union) = union(component_types(x.a), component_types(x.b))
component_types(::Type{T}) where {T <: PSY.DynamicComponent} =
    Set{Type}(filter(!isabstracttype, Base.uniontypes(T)))
component_types(x::DataType) =
    mapreduce(component_types, union, x.parameters; init = injector_types(x))

injector_types(::Type) = Set{Type}()
injector_types(x::Type{<:DynamicInjection}) =
    Set{Type}(isabstracttype(x) ? [] : [Base.typename(x).wrapper])

# Without the methods that other test files add for their own devices
package_methods(f) = filter(method -> parentmodule(method) === PSID, collect(methods(f)))

const EQUATION_FUNCTIONS = (
    PSID.device!,
    PSID.mdl_machine_ode!,
    PSID.mdl_shaft_ode!,
    PSID.mdl_avr_ode!,
    PSID.mdl_tg_ode!,
    PSID.mdl_pss_ode!,
    PSID.mdl_DCside_ode!,
    PSID.mdl_freq_estimator_ode!,
    PSID.mdl_outer_ode!,
    PSID.mdl_inner_ode!,
    PSID.mdl_converter_ode!,
    PSID.mdl_filter_ode!,
    PSID.limit_output_current,
)

"""
Types of the components with equations, from the methods that `select` takes of each function.
"""
types_with_equations(select) =
    mapreduce(union, EQUATION_FUNCTIONS) do f
        return mapreduce(m -> component_types(m.sig), union, select(f); init = Set{Type}())
    end
