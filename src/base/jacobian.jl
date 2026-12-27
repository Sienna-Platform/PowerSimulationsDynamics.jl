# The implementation of caches is influenced by the SparseDiffTools.jl. We implement this
# custom code since the structure of the system models is not compatible with the functionalities
# in SparseDiffTools

struct JacobianFunctionWrapper{
    D <: DelayModel,
    F,
    T <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}},
} <: Function
    Jf::F
    Jv::T
    x::Vector{Float64}
    mass_matrix::LinearAlgebra.Diagonal{Float64}
end

# Without a time, this is the Jacobian at rest, for the steady state and the linear model
# This version of the function is type unstable should only be used for non-critial ops
function (J::JacobianFunctionWrapper{NoDelays})(x::AbstractVector{Float64})
    J.x .= x
    J.Jf(J.Jv, x, nothing, REST_TIME)
    return J.Jv
end

function (J::JacobianFunctionWrapper{NoDelays})(
    JM::U,
    x::AbstractVector{Float64},
) where {U <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}}}
    J.x .= x
    J.Jf(JM, x, nothing, REST_TIME)
    return
end

function (J::JacobianFunctionWrapper{HasDelays})(
    JM::U,
    x::AbstractVector{Float64},
) where {U <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}}}
    J.x .= x
    J.Jf(JM, x, RestHistory(), REST_TIME)
    return
end

function (J::JacobianFunctionWrapper{NoDelays})(
    JM::U,
    x::AbstractVector{Float64},
    p,
    t,
) where {U <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}}}
    update_input_signals!(p, t)
    J.x .= x
    J.Jf(JM, x, nothing, t)
    return
end

function (J::JacobianFunctionWrapper{HasDelays})(
    JM::U,
    x::AbstractVector{Float64},
    h,
    p,
    t,
) where {U <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}}}
    update_input_signals!(p, t)
    J.Jf(JM, x, h, t)
    return
end

function (J::JacobianFunctionWrapper{NoDelays})(
    JM::U,
    x::AbstractVector{Float64},
    h,
    p,
    t,
) where {U <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}}}
    update_input_signals!(p, t)
    J.Jf(JM, x, h, t)
    return
end

function (J::JacobianFunctionWrapper{NoDelays})(
    JM::U,
    dx::AbstractVector{Float64},
    x::AbstractVector{Float64},
    p,
    gamma::Float64,
    t,
) where {U <: Union{Matrix{Float64}, SparseArrays.SparseMatrixCSC{Float64, Int64}}}
    update_input_signals!(p, t)
    J.x .= x
    J.Jf(JM, x, nothing, t)
    for i in 1:length(x)
        JM[i, i] -= gamma * J.mass_matrix[i, i]
    end
    return
end

"""
One element of the system, such as a device or a branch, with its entries in the sparse Jacobian.
"""
struct JacobianElement{E}
    element::E
    rows::Vector{Int}
    columns::Vector{Int}
    # Index of each row and column in the stored values of the matrix
    positions::Matrix{Int}
    # The differentiated buses of the element, each with no other element
    buses::Vector{AlgebraicBus}
end

"""
Indexes of the states and bus voltages of an element. Its equations read only these and the
frequency of the system, and it adds only to their balances. A new device model needs no method.
"""
get_element_ix(device::DynamicWrapper, inputs::SimulationInputs) =
    [get_ix_range(device); _get_voltage_ix(inputs, get_bus_ix(device))...]
get_element_ix(
    device::Union{StaticWrapper, StaticLoadWrapper},
    inputs::SimulationInputs,
) = collect(_get_voltage_ix(inputs, get_bus_ix(device)))
get_element_ix(branch::BranchWrapper, inputs::SimulationInputs) = [
    get_ix_range(branch)
    _get_voltage_ix(inputs, get_bus_ix_from(branch))...
    _get_voltage_ix(inputs, get_bus_ix_to(branch))...
]

get_element_ix(center::InertiaCenter, ::SimulationInputs) = [center.ix]

# Variables that an element reads, in addition to those of its equations
_get_other_columns(::Any) = Int[]
_get_other_columns(center::InertiaCenter) = [speed.ix for speed in center.speeds]

function _get_elements(inputs::SimulationInputs)
    elements = Any[
        get_dynamic_injectors(inputs)
        get_static_loads(inputs)
        get_static_injectors(inputs)
        get_dynamic_branches(inputs)
    ]
    center = get_inertia_center(inputs)
    isnothing(center) || push!(elements, center)
    return elements
end

_changes_current(element, wrapper) = element === wrapper

# The derivative of the current balance is linear, so each element adds its own part.
function _get_differentiated_buses(element, ix::Vector{Int}, inputs::SimulationInputs)
    buses = AlgebraicBus[]
    for (; number, bus_ix, injectors, branches) in get_differentiated_buses(inputs)
        own_injectors = filter(injector -> _changes_current(element, injector), injectors)
        own_branches = filter(branch -> _changes_current(element, branch), branches)
        bus_ix in ix || !isempty(own_branches) || continue
        push!(buses, AlgebraicBus(number, bus_ix, own_injectors, own_branches, [], []))
    end
    return buses
end

_get_new_networks(::Perturbation) = ()
_get_new_networks(switch::NetworkSwitch) = (switch.ybus_rectangular,)

"""
Matrix of zeros with the entries that the Jacobian can have at any state, from the structure of
the system, and its elements. It has the entries of all `perturbations`.
"""
function _get_jacobian_structure(inputs::SimulationInputs, perturbations)
    n, n_buses = get_variable_count(inputs), get_bus_count(inputs)
    frequency_ix =
        filter!(!iszero, collect(values(get_global_vars_update_pointers(inputs))))
    blocks = map(_get_elements(inputs)) do element
        ix = get_element_ix(element, inputs)
        buses = _get_differentiated_buses(element, ix, inputs)
        for bus in buses
            union!(ix, _get_voltage_ix(inputs, bus.bus_ix))
        end
        return element, ix, union(ix, _get_other_columns(element), frequency_ix), buses
    end

    # The diagonal, and both axes of each bus, where an event can connect a load or a fault
    buses_r, buses_i = 1:n_buses, (n_buses + 1):(2 * n_buses)
    all_rows, all_columns = [1:n; buses_r; buses_i], [1:n; buses_i; buses_r]
    for (_, rows, columns, _) in blocks, column in columns
        append!(all_rows, rows)
        append!(all_columns, fill(column, length(rows)))
    end
    networks = Any[get_ybus(inputs), get_total_shunts(inputs)]
    foreach(pert -> append!(networks, _get_new_networks(pert)), perturbations)
    # `get_affect` gives the error for a network of another size.
    filter!(ybus -> size(ybus) == size(get_ybus(inputs)), networks)
    for ybus in networks
        # Column n of the Ybus has the equation n.
        columns, rows, _ = SparseArrays.findnz(ybus)
        append!(all_rows, rows)
        append!(all_columns, columns)
    end
    structure =
        SparseArrays.sparse(all_rows, all_columns, zeros(length(all_rows)), n, n)

    elements = map(blocks) do (element, rows, columns, buses)
        positions =
            [_get_position(structure, row, column) for row in rows, column in columns]
        return JacobianElement(element, rows, columns, positions, buses)
    end
    return structure, elements
end

function _get_position(matrix::SparseArrays.SparseMatrixCSC, row::Int, column::Int)
    range = SparseArrays.nzrange(matrix, column)
    return first(range) - 1 +
           searchsortedfirst(view(SparseArrays.rowvals(matrix), range), row)
end

"""
Add the derivatives of one element to the stored values of the sparse Jacobian. `x` has the state
in dual numbers with zero derivatives, and `output` is a buffer.
"""
function _add_element!(
    values::Vector{Float64},
    (; element, rows, columns, positions, buses)::JacobianElement,
    x::Vector{U},
    output::Vector{U},
    inputs::SimulationInputs,
    cache::JacobianCache,
    h,
    t,
) where {Tag, N, U <: ForwardDiff.Dual{Tag, Float64, N}}
    current_balance = get_current_balance(cache, U)
    branches_ode = get_branches_ode(cache, U)
    n_balances = length(current_balance)
    for start in 1:N:length(columns)
        chunk = start:min(start + N - 1, length(columns))
        for (k, ix) in enumerate(chunk)
            seed = ForwardDiff.Partials(ntuple(n -> Float64(n == k), Val(N)))
            x[columns[ix]] = U(ForwardDiff.value(x[columns[ix]]), seed)
        end
        update_global_vars!(cache, inputs, x)
        for row in rows
            output[row] = zero(U)
            row <= n_balances && (current_balance[row] = zero(U))
        end
        for bus in buses, branch in bus.branches
            branches_ode[get_ode_ouput_range(branch)] .= zero(U)
        end
        mdl_element!(output, x, element, inputs, cache, h, t)
        _differentiate_balances!(current_balance, inputs, cache, x, U, U, buses)
        for (row_ix, row) in enumerate(rows)
            balance = row <= n_balances ? current_balance[row] : output[row]
            for (k, ix) in enumerate(chunk)
                values[positions[row_ix, ix]] += ForwardDiff.partials(balance, k)
            end
        end
        for ix in chunk
            x[columns[ix]] = U(ForwardDiff.value(x[columns[ix]]))
        end
    end
    return
end

# With ForwardDiff, the cost of this row grows with the square of the number of speeds.
function _add_element!(
    values::Vector{Float64},
    (; element, positions)::JacobianElement{InertiaCenter},
    ::Vector{U},
    ::Vector{U},
    ::SimulationInputs,
    ::JacobianCache,
    h,
    t,
) where {Tag, N, U <: ForwardDiff.Dual{Tag, Float64, N}}
    values[positions[1, 1]] -= 1.0
    total = _get_connected_inertia(element)
    iszero(total) && return
    for (k, speed) in enumerate(element.speeds)
        values[positions[1, k + 1]] += _get_connected_inertia(speed) / total
    end
    return
end

# Column n of the Ybus has the equation n. A new entry is added to `J`, and KLU then stops.
function _subtract_network!(J, ybus::SparseArrays.SparseMatrixCSC)
    rows, values = SparseArrays.rowvals(ybus), SparseArrays.nonzeros(ybus)
    for n in axes(ybus, 2), k in SparseArrays.nzrange(ybus, n)
        J[n, rows[k]] -= values[k]
    end
    return
end

_clear_rows!(J::Matrix, is_cleared::BitVector) = J[is_cleared, :] .= 0.0
function _clear_rows!(J::SparseArrays.SparseMatrixCSC, is_cleared::BitVector)
    values = SparseArrays.nonzeros(J)
    for (k, row) in enumerate(SparseArrays.rowvals(J))
        is_cleared[row] && (values[k] = 0.0)
    end
    return
end

# The derivatives of `_hold_values!`. The other terms of these rows can be `NaN` at zero voltage.
function _hold_rows!(J, held::Vector{Pair{Int, Float64}})
    isempty(held) && return
    is_held = falses(size(J, 1))
    is_held[first.(held)] .= true
    _clear_rows!(J, is_held)
    for (ix, _) in held
        J[ix, ix] = -1.0
    end
    return
end

"""
Function that writes the Jacobian in a sparse or dense matrix, from a small ForwardDiff Jacobian of
each element, and a sparse matrix with its entries.
"""
function _make_jacobian(
    inputs::SimulationInputs,
    cache::JacobianCache{F, U},
    perturbations,
) where {F, U}
    structure, elements = _get_jacobian_structure(inputs, perturbations)
    x_dual, output =
        zeros(U, get_variable_count(inputs)), zeros(U, get_variable_count(inputs))
    function Jf(J, x, h, t)
        values = fill!(SparseArrays.nonzeros(structure), 0.0)
        x_dual .= x
        for element in elements
            _add_element!(values, element, x_dual, output, inputs, cache, h, t)
        end
        copyto!(J, structure)
        _subtract_network!(J, get_ybus(inputs))
        _subtract_network!(J, get_total_shunts(inputs))
        _hold_rows!(J, get_network_islands(inputs).held)
        return
    end
    return Jf, structure
end

"""
Jacobian of the balances of a model, which is the same for both types of model. The matrix is dense,
or it is sparse and has the entries of all `perturbations`. Both have the same values.
"""
function JacobianFunctionWrapper(
    model::SystemModel{<:SimulationModel, D},
    x0_guess::Vector{Float64};
    is_sparse::Bool = true,
    perturbations = (),
) where {D <: DelayModel}
    (; inputs, cache) = model
    x0 = copy(x0_guess)
    Jf, structure = _make_jacobian(inputs, cache, perturbations)
    Jv = is_sparse ? copy(structure) : Matrix(structure)
    jacobian = JacobianFunctionWrapper{D, typeof(Jf), typeof(Jv)}(
        Jf,
        Jv,
        x0,
        get_mass_matrix(inputs),
    )
    jacobian(Jv, x0)
    return jacobian
end

function get_jacobian(
    ::Type{T},
    inputs::SimulationInputs,
    x0_init::Vector{Float64},
    sparse_jacobian::Bool,
) where {T <: SimulationModel}
    return JacobianFunctionWrapper(
        T(inputs, x0_init, JacobianCache),
        x0_init;
        is_sparse = sparse_jacobian,
    )
end

"""
    function get_jacobian(
    ::Type{T},
    system::[`PowerSystems.System`](@extref);
    sparse_jacobian::Bool = true,
    ) where {T <: SimulationModel}

Returns the jacobian function of the system model resulting from the system data.
The power flow holds all loads at constant power, as the default of [`Simulation`](@ref) does.

# Arguments:
- `::SimulationModel` : Type of Simulation Model. [`ResidualModel`](@ref) or [`MassMatrixModel`](@ref).
- `system`: [`PowerSystems.System`](@extref) — power system data
- `sparse_jacobian::Bool` : Default `true`, a sparse matrix with all the entries that the model can have at any state. With `false`, the Jacobian is a dense matrix
"""
function get_jacobian(
    ::Type{T},
    system::PSY.System;
    sparse_jacobian::Bool = true,
) where {T <: SimulationModel}
    # Deepcopy avoid system modifications
    simulation_system = deepcopy(system)
    inputs = SimulationInputs(T, simulation_system, ReferenceBus())
    x0_init = get_flat_start(inputs)
    set_operating_point!(x0_init, inputs, system)
    return get_jacobian(T, inputs, x0_init, sparse_jacobian)
end
