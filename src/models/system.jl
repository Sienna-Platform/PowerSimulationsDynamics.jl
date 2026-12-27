struct JacobianTag end

# One type for all systems and both models, so the Jacobian of a model compiles once.
_get_jacobian_dual() =
    ForwardDiff.Dual{typeof(ForwardDiff.Tag(JacobianTag(), Float64)), Float64, 12}

"""
Instantiate an ResidualModel for ForwardDiff calculations
"""
function ResidualModel(
    inputs::SimulationInputs,
    ::Vector{Float64},
    ::Type{Ctype},
) where {Ctype <: JacobianCache}
    U = _get_jacobian_dual()
    if isempty(inputs.delays)
        return SystemModel{ResidualModel, NoDelays}(
            inputs,
            Ctype{U}(system_mass_matrix!, inputs),
        )
    else
        error(
            "Cannot use ResidualModel for a system model with delays. Remove delays or use MassMatrixModel",
        )
    end
end

"""
Instantiate an ResidualModel for ODE inputs.
"""
function ResidualModel(inputs, ::Vector{Float64}, ::Type{Ctype}) where {Ctype <: SimCache}
    if isempty(inputs.delays)
        return SystemModel{ResidualModel, NoDelays}(inputs, Ctype(system_residual!, inputs))
    else
        error(
            "Cannot use ResidualModel for a system model with delays. Remove delays or use MassMatrixModel",
        )
    end
end

function (m::SystemModel{ResidualModel, NoDelays, C})(
    out::AbstractArray{T},
    du::AbstractArray{U},
    u::AbstractArray{V},
    p,
    t,
) where {
    C <: Cache,
    T <: ACCEPTED_REAL_TYPES,
    U <: ACCEPTED_REAL_TYPES,
    V <: ACCEPTED_REAL_TYPES,
}
    update_input_signals!(m.cache, m.inputs, t)
    system_residual!(out, du, u, m.inputs, m.cache, t)
    return
end

function system_residual!(
    out::AbstractVector{T},
    dx::AbstractVector{U},
    x::AbstractVector{V},
    inputs::SimulationInputs,
    cache::Cache,
    t::Float64,
) where {T <: ACCEPTED_REAL_TYPES, U <: ACCEPTED_REAL_TYPES, V <: ACCEPTED_REAL_TYPES}
    system_mass_matrix!(out, x, nothing, inputs, cache, t)
    out .-= get_mass_matrix(inputs).diag .* dx
    return
end

"""
Instantiate a MassMatrixModel for ODE inputs.
"""
function MassMatrixModel(inputs, ::Vector{Float64}, ::Type{Ctype}) where {Ctype <: SimCache}
    if isempty(inputs.delays)
        return SystemModel{MassMatrixModel, NoDelays}(
            inputs,
            Ctype(system_mass_matrix!, inputs),
        )
    else
        return SystemModel{MassMatrixModel, HasDelays}(
            inputs,
            Ctype(system_mass_matrix!, inputs),
        )
    end
end

"""
Instantiate a MassMatrixModel for ForwardDiff calculations
"""
function MassMatrixModel(
    inputs::SimulationInputs,
    ::Vector{Float64},
    ::Type{Ctype},
) where {Ctype <: JacobianCache}
    U = _get_jacobian_dual()
    if isempty(inputs.delays)
        return SystemModel{MassMatrixModel, NoDelays}(
            inputs,
            Ctype{U}(system_mass_matrix!, inputs),
        )
    else
        return SystemModel{MassMatrixModel, HasDelays}(
            inputs,
            Ctype{U}(system_mass_matrix!, inputs),
        )
    end
end

function (m::SystemModel{MassMatrixModel, NoDelays, C})(
    du::AbstractArray{T},
    u::AbstractArray{U},
    p,
    t,
) where {C <: Cache, U <: ACCEPTED_REAL_TYPES, T <: ACCEPTED_REAL_TYPES}
    update_input_signals!(m.cache, m.inputs, t)
    system_mass_matrix!(du, u, nothing, m.inputs, m.cache, t)
end

function (m::SystemModel{MassMatrixModel, HasDelays, C})(
    du::AbstractArray{T},
    u::AbstractArray{U},
    h,
    p,
    t,
) where {C <: Cache, U <: ACCEPTED_REAL_TYPES, T <: ACCEPTED_REAL_TYPES}
    update_input_signals!(m.cache, m.inputs, t)
    system_mass_matrix!(du, u, h, m.inputs, m.cache, t)
end

# Rosenbrock solvers differentiate a delay model with respect to time, so here only `du` and
# `t` hold dual numbers. The delayed states need a cache that can store them.
function (m::SystemModel{MassMatrixModel, HasDelays, C})(
    du::AbstractArray{T},
    u::AbstractArray{Float64},
    h,
    p,
    t,
) where {C <: Cache, T <: ForwardDiff.Dual}
    update_input_signals!(m.inputs, ForwardDiff.value(t))
    cache = JacobianCache{T}(system_mass_matrix!, m.inputs)
    system_mass_matrix!(du, convert(Vector{T}, u), h, m.inputs, cache, t)
    _add_signal_slopes!(du, m, u, h, t)
    return
end

# Step of the forward difference with respect to time
_get_time_step(t::Float64) = 1e-6 * max(1.0, abs(t))

# The offsets of the signals hold no dual numbers, so their slopes come from a difference.
function _add_signal_slopes!(du, m::SystemModel{MassMatrixModel, HasDelays}, u, h, t)
    isempty(m.inputs.input_signals) && return
    t0 = ForwardDiff.value(t)
    step = _get_time_step(t0)
    before, after = similar(u), similar(u)
    system_mass_matrix!(before, u, h, m.inputs, m.cache, t0)
    update_input_signals!(m.inputs, t0 + step)
    system_mass_matrix!(after, u, h, m.inputs, m.cache, t0)
    update_input_signals!(m.inputs, t0)
    du .+= (after .- before) ./ step .* (t - t0)
    return
end

"""
Add one element of the system: the balance of its states in `output`, and its currents in the
current balance of the cache.
"""
function mdl_element!(output, x, device::DynamicWrapper, inputs, cache, h, t)
    V = eltype(x)
    ix_r, ix_i = _get_voltage_ix(inputs, get_bus_ix(device))
    current_balance = get_current_balance(cache, V)
    device_ode_output = @view get_ode_output(cache, V)[get_ode_ouput_range(device)]
    device!(
        view(x, get_ix_range(device)),
        device_ode_output,
        x[ix_r],
        x[ix_i],
        view(current_balance, ix_r),
        view(current_balance, ix_i),
        get_global_vars(cache, V),
        view(get_inner_vars(cache, V), get_inner_vars_index(device)),
        device,
        h,
        t,
    )
    output[get_ix_range(device)] .= device_ode_output
    return
end

function mdl_element!(
    output,
    x,
    device::Union{StaticWrapper, StaticLoadWrapper},
    inputs,
    cache,
    h,
    t,
)
    V = eltype(x)
    ix_r, ix_i = _get_voltage_ix(inputs, get_bus_ix(device))
    current_balance = get_current_balance(cache, V)
    device!(
        x[ix_r],
        x[ix_i],
        view(current_balance, ix_r),
        view(current_balance, ix_i),
        get_global_vars(cache, V),
        get_inner_vars(cache, V),
        device,
        t,
    )
    return
end

function mdl_element!(output, x, branch::BranchWrapper, inputs, cache, h, t)
    V = eltype(x)
    from_r, from_i = _get_voltage_ix(inputs, get_bus_ix_from(branch))
    to_r, to_i = _get_voltage_ix(inputs, get_bus_ix_to(branch))
    current_balance = get_current_balance(cache, V)
    branch_output_ode = @view get_branches_ode(cache, V)[get_ode_ouput_range(branch)]
    mdl_branch_ode!(
        view(x, get_ix_range(branch)),
        branch_output_ode,
        #Get Voltage data
        x[from_r],
        x[from_i],
        x[to_r],
        x[to_i],
        #Get Current data
        view(current_balance, from_r),
        view(current_balance, from_i),
        view(current_balance, to_r),
        view(current_balance, to_i),
        get_ω_sys(cache, V),
        branch,
    )
    output[get_ix_range(branch)] .= branch_output_ode
    return
end

mdl_element!(output, x, center::InertiaCenter, inputs, cache, h, t) =
    output[center.ix] = _get_center_speed(center, x) - x[center.ix]

function system_mass_matrix!(
    dx::AbstractVector{T},
    x::AbstractVector{V},
    h,
    inputs::SimulationInputs,
    cache::Cache,
    t,
) where {T <: ACCEPTED_REAL_TYPES, V <: ACCEPTED_REAL_TYPES}
    update_global_vars!(cache, inputs, x)
    current_balance = get_current_balance(cache, V)
    fill!(current_balance, zero(V))

    for device in get_dynamic_injectors(inputs)
        mdl_element!(dx, x, device, inputs, cache, h, t)
    end
    for load in get_static_loads(inputs)
        mdl_element!(dx, x, load, inputs, cache, h, t)
    end
    for device in get_static_injectors(inputs)
        mdl_element!(dx, x, device, inputs, cache, h, t)
    end
    for branch in get_dynamic_branches(inputs)
        mdl_element!(dx, x, branch, inputs, cache, h, t)
    end
    center = get_inertia_center(inputs)
    isnothing(center) || mdl_element!(dx, x, center, inputs, cache, h, t)
    _differentiate_balances!(current_balance, inputs, cache, x, V, V)
    bus_range = get_bus_range(inputs)
    dx[bus_range] .= network_model(inputs, current_balance, view(x, bus_range))
    _hold_values!(dx, x, get_network_islands(inputs).held)
    return
end
