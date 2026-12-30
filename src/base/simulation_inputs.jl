"""
Static branch or shunt with entries in the Ybus. A shunt has the same bus at its two ends.
"""
struct NetworkElement
    key::Tuple{DataType, String}
    from_ix::Int
    to_ix::Int
    entries::NTuple{4, ComplexF64}
end

function NetworkElement(
    branch::PSY.ACBranch,
    lookup::Dict{Int, Int},
    nr::PNM.NetworkReductionData,
)
    from, to = PNM.get_arc_tuple(branch, nr)
    key = (typeof(branch), PNM.get_name(branch))
    return NetworkElement(key, lookup[from], lookup[to], _branch_entries(branch, nr))
end

function NetworkElement(
    shunt::PSY.FixedAdmittance,
    lookup::Dict{Int, Int},
    ::PNM.NetworkReductionData,
)
    ix = lookup[PSY.get_number(PSY.get_bus(shunt))]
    key = (typeof(shunt), PSY.get_name(shunt))
    return NetworkElement(key, ix, ix, (PSY.get_Y(shunt), 0.0im, 0.0im, 0.0im))
end

"""
Part of the `entries` of an element that is at `row` and `col` of the admittance matrix.
"""
function _get_admittance(element::NetworkElement, entries, row::Int, col::Int)
    from, to = element.from_ix, element.to_ix
    positions = ((from, from), (from, to), (to, from), (to, to))
    return sum(entries .* (positions .== Ref((row, col))))
end

"""
Islands of the network during a run
"""
mutable struct NetworkIslands
    # Largest size that each entry between two buses had in the static Ybus
    largest::SparseArrays.SparseMatrixCSC{Float32, Int}
    # Time of each change, and the number of the island of each bus after it
    changes::Vector{Tuple{Float64, Vector{Int}}}
    # Buses of each present island without a frequency, which has a warning
    warned::Set{Vector{Int}}
    # Buses of the dead islands, which have no source and a voltage of zero
    dead_buses::Vector{Int}
    # Buses that the last event connected from a dead island to a source
    connected_buses::Vector{Int}
    # Index and value of each variable that does not move in a dead island
    held::Vector{Pair{Int, Float64}}
end

NetworkIslands(n_buses::Int) = NetworkIslands(
    SparseArrays.spzeros(Float32, n_buses, n_buses),
    Tuple{Float64, Vector{Int}}[],
    Set{Vector{Int}}(),
    Int[],
    Int[],
    Pair{Int, Float64}[],
)

# Mutable, so that each call with a device passes a reference and does not copy it.
mutable struct SimulationInputs
    dynamic_injectors::Vector{DynamicWrapper{<:PSY.DynamicInjection}}
    static_injectors::Vector
    static_loads::Vector
    dynamic_branches::Vector{BranchWrapper}
    injection_n_states::Int
    branches_n_states::Int
    variable_count::Int
    inner_vars_count::Int
    bus_count::Int
    ode_range::UnitRange{Int}
    ybus_rectangular::SparseArrays.SparseMatrixCSC{Float32, Int}
    network_reduction_data::PNM.NetworkReductionData
    # Entries in the Ybus of each branch that a perturbation changed, by type and name.
    changed_branches::Dict{Tuple{DataType, String}, NTuple{4, ComplexF64}}
    # Sum of these changes, with the rounding of each branch in the Ybus.
    ybus_changes::SparseArrays.SparseMatrixCSC{Float64, Int}
    # The Ybus before these changes, and its elements by bus. A NetworkSwitch has no elements.
    original_ybus::SparseArrays.SparseMatrixCSC{Float32, Int}
    network_elements::Dict{Int, Vector{NetworkElement}}
    # Perturbations that changed the static network, in the order of the run
    network_changes::Vector{Perturbation}
    # Terms of each load that a perturbation changed, by type and name.
    changed_loads::Dict{Tuple{DataType, String}, Dict{Symbol, Float64}}
    # Terms of each disconnected load before its trip, by type and name.
    tripped_loads::Dict{Tuple{DataType, String}, Dict{Symbol, Float64}}
    dyn_lines::Bool
    # Shunts of the dynamic branches and of the active faults, in double precision.
    total_shunts::SparseArrays.SparseMatrixCSC{Float64, Int}
    lookup::Dict{Int, Int}
    DAE_vector::Vector{Bool}
    mass_matrix::LinearAlgebra.Diagonal{Float64}
    global_vars_update_pointers::Dict{Int, Int}
    global_state_map::MAPPING_DICT
    delays::Vector
    operating_point::OperatingPoint
    input_signals::Vector{ActiveSignal}
    # Buses whose voltage comes from the derivative of the current balance.
    differentiated_buses::Vector{AlgebraicBus}
    # The other buses without capacitance that connect a dynamic branch.
    balanced_buses::Vector{AlgebraicBus}
    inertia_center::Union{Nothing, InertiaCenter}
    network_islands::NetworkIslands

    function SimulationInputs(
        sys::PSY.System,
        frequency_reference::T,
        op::OperatingPoint,
        requested_branches::Vector{PSY.ACTransmission},
    ) where {T <: FrequencyReference}
        Ybus, lookup, network_reduction_data, dynamic_branches, static_elements =
            _get_ybus(sys, requested_branches)
        n_buses = _count_buses(lookup)
        network_elements = Dict(
            ix => [NetworkElement(e, lookup, network_reduction_data) for e in elements]
            for (ix, elements) in static_elements
        )

        TimerOutputs.@timeit BUILD_TIMER "Wrap Branches" begin
            wrapped_branches = _wrap_dynamic_branches(
                sys,
                dynamic_branches,
                lookup,
                network_reduction_data,
            )
            has_dyn_lines = !isempty(wrapped_branches)
            aux_states = 0
            for br in wrapped_branches
                aux_states += PSY.get_n_states(br)
            end
            branch_state_counts = aux_states
            injection_start = 2 * n_buses + branch_state_counts + 1
        end

        TimerOutputs.@timeit BUILD_TIMER "Wrap Dynamic Injectors" begin
            wrapped_injectors =
                _wrap_dynamic_injector_data(sys, op, lookup, injection_start)
            delays = get_system_delays(sys)
            injection_end = wrapped_injectors[end].ix_range[end]
        end

        TimerOutputs.@timeit BUILD_TIMER "Wrap Static Injectors" begin
            wrapped_loads = _wrap_loads(sys, op, lookup)
            wrapped_static_injectors = _wrap_static_injectors(sys, op, lookup)
        end

        inertia_center = _make_inertia_center(
            frequency_reference,
            injection_end + 1,
            wrapped_injectors,
            wrapped_static_injectors,
        )
        var_count = isnothing(inertia_center) ? injection_end : inertia_center.ix

        TimerOutputs.@timeit BUILD_TIMER "Calculate MM, DAE_vector, Total Shunts" begin
            mass_matrix = _make_mass_matrix(wrapped_injectors, var_count, n_buses)
            _set_algebraic!(mass_matrix, inertia_center)
            DAE_vector = _make_DAE_vector(mass_matrix, n_buses)
            total_shunts = _make_total_shunts(wrapped_branches, n_buses)
        end

        _adjust_states!(
            DAE_vector,
            mass_matrix,
            total_shunts,
            n_buses,
            PSY.get_frequency(sys),
        )
        voltages = ["V_$ix" for ix in findall(view(DAE_vector, 1:n_buses))]
        _check_state_names(get_device.(wrapped_injectors), voltages)
        _check_state_names(dynamic_branches, voltages)

        differentiated_buses, balanced_buses = _make_algebraic_buses(
            lookup,
            DAE_vector,
            mass_matrix,
            static_elements,
            total_shunts,
            wrapped_branches,
            wrapped_injectors,
            Iterators.flatten((wrapped_static_injectors, wrapped_loads)),
        )

        global_vars =
            _make_global_variable_index(
                wrapped_injectors,
                wrapped_static_injectors,
                T,
                inertia_center,
            )

        inner_vars_count = 0
        for i in length(wrapped_injectors):-1:1
            if length(wrapped_injectors[i].inner_vars_index) > 0
                inner_vars_count = wrapped_injectors[i].inner_vars_index[end]
                break
            end
        end

        if !isempty(delays)
            @info "System has delays. Use the correct solver for delay differential equations."
        end

        new(
            wrapped_injectors,
            wrapped_static_injectors,
            wrapped_loads,
            wrapped_branches,
            injection_end - 2 * n_buses - branch_state_counts,
            branch_state_counts,
            var_count,
            inner_vars_count,
            n_buses,
            injection_start:injection_end,
            Ybus,
            network_reduction_data,
            Dict{Tuple{DataType, String}, NTuple{4, ComplexF64}}(),
            SparseArrays.spzeros(2 * n_buses, 2 * n_buses),
            copy(Ybus),
            network_elements,
            Perturbation[],
            Dict{Tuple{DataType, String}, Dict{Symbol, Float64}}(),
            Dict{Tuple{DataType, String}, Dict{Symbol, Float64}}(),
            has_dyn_lines,
            total_shunts,
            lookup,
            DAE_vector,
            mass_matrix,
            global_vars,
            MAPPING_DICT(),
            delays,
            op,
            ActiveSignal[],
            differentiated_buses,
            balanced_buses,
            inertia_center,
            NetworkIslands(n_buses),
        )
    end
end

get_operating_point(inputs::SimulationInputs) = inputs.operating_point
get_differentiated_buses(inputs::SimulationInputs) = inputs.differentiated_buses
get_balanced_buses(inputs::SimulationInputs) = inputs.balanced_buses
get_inertia_center(inputs::SimulationInputs) = inputs.inertia_center
get_network_islands(inputs::SimulationInputs) = inputs.network_islands
get_dynamic_injectors(inputs::SimulationInputs) = inputs.dynamic_injectors
get_dynamic_branches(inputs::SimulationInputs) = inputs.dynamic_branches
get_static_injectors(inputs::SimulationInputs) = inputs.static_injectors
get_static_loads(inputs::SimulationInputs) = inputs.static_loads
get_ybus(inputs::SimulationInputs) = inputs.ybus_rectangular
get_network_reduction_data(inputs::SimulationInputs) = inputs.network_reduction_data
get_changed_branches(inputs::SimulationInputs) = inputs.changed_branches
get_ybus_changes(inputs::SimulationInputs) = inputs.ybus_changes
get_original_ybus(inputs::SimulationInputs) = inputs.original_ybus
get_network_elements(inputs::SimulationInputs) = inputs.network_elements
get_network_changes(inputs::SimulationInputs) = inputs.network_changes
get_changed_loads(inputs::SimulationInputs) = inputs.changed_loads
get_tripped_loads(inputs::SimulationInputs) = inputs.tripped_loads
get_total_shunts(inputs::SimulationInputs) = inputs.total_shunts
get_lookup(inputs::SimulationInputs) = inputs.lookup
get_DAE_vector(inputs::SimulationInputs) = inputs.DAE_vector
get_mass_matrix(inputs::SimulationInputs) = inputs.mass_matrix
has_dyn_lines(inputs::SimulationInputs) = inputs.dyn_lines
get_global_vars_update_pointers(inputs::SimulationInputs) =
    inputs.global_vars_update_pointers

get_injection_n_states(inputs::SimulationInputs) = inputs.injection_n_states
get_branches_n_states(inputs::SimulationInputs) = inputs.branches_n_states
get_variable_count(inputs::SimulationInputs) = inputs.variable_count
get_inner_vars_count(inputs::SimulationInputs) = inputs.inner_vars_count
get_ode_ouput_range(inputs::SimulationInputs) = inputs.ode_range
get_bus_count(inputs::SimulationInputs) = inputs.bus_count
get_bus_range(inputs::SimulationInputs) = 1:(2 * inputs.bus_count)

# Indexes of the two axes of the voltage of a bus, which are also those of its current balance
_get_voltage_ix(inputs::SimulationInputs, bus_ix::Int) =
    (bus_ix, bus_ix + get_bus_count(inputs))

"""
Set the offset of every [`InputSignal`](@ref) to its value at time `t`.
"""
function update_input_signals!(inputs::SimulationInputs, t)
    for active in inputs.input_signals
        setproperty!(active.offsets, active.signal, _signal_value(active, t))
    end
    return
end

# The Jacobian can be called with any parameter object
update_input_signals!(::Any, t) = nothing

# Utility function not to be used for performance sensitive operations
function get_voltage_buses_ix(inputs::SimulationInputs)
    n_buses = get_bus_count(inputs::SimulationInputs)
    return findall(get_DAE_vector(inputs)[1:n_buses])
end

# Utility function not to be used for performance sensitive operations
function get_current_buses_ix(inputs::SimulationInputs)
    n_buses = get_bus_count(inputs::SimulationInputs)
    return findall(.!get_DAE_vector(inputs)[1:n_buses])
end

"""
SimulationInputs build function for MassMatrixModels
"""
function SimulationInputs(
    ::Type{MassMatrixModel},
    sys::PSY.System,
    frequency_reference::FrequencyReference,
    op::OperatingPoint,
    dynamic_branches::Vector{PSY.ACTransmission} = PSY.ACTransmission[],
)
    return SimulationInputs(
        sys,
        frequency_reference,
        op,
        dynamic_branches,
    )
end

"""
SimulationInputs build function for ResidualModels
"""
function SimulationInputs(
    ::Type{ResidualModel},
    sys::PSY.System,
    frequency_reference::FrequencyReference,
    op::OperatingPoint,
    dynamic_branches::Vector{PSY.ACTransmission} = PSY.ACTransmission[],
)
    return SimulationInputs(
        sys,
        frequency_reference,
        op,
        dynamic_branches,
    )
end

"""
SimulationInputs build function that solves the power flow of the system
"""
function SimulationInputs(
    ::Type{T},
    sys::PSY.System,
    frequency_reference::FrequencyReference,
) where {T <: SimulationModel}
    _check_dynamic_models(sys)
    _warn_ignored_models(sys)
    _warn_other_frequency(sys)
    _inform_other_base_powers(sys)
    _warn_constant_power_loads(sys)
    return SimulationInputs(T, sys, frequency_reference, OperatingPoint(nothing, sys))
end

# The results have states of the network under these names.
function _check_state_names(devices, names = (INERTIA_CENTER_NAME,))
    for device in devices
        name = PSY.get_name(device)
        name in names || continue
        throw(
            IS.ConflictingInputsError(
                "The results use the name $name for states of the network. Give the $(nameof(typeof(device))) $name another name.",
            ),
        )
    end
    return
end

function _wrap_dynamic_injector_data(
    sys::PSY.System,
    op::OperatingPoint,
    lookup,
    injection_start::Int,
)
    injector_data = get_injectors_with_dynamics(sys)
    isempty(injector_data) && error("System doesn't contain any DynamicInjection devices")
    # TODO: Needs a better container that isn't parametrized on an abstract type
    wrapped_injector = Vector(undef, length(injector_data))
    injection_count = 1
    inner_vars_count = 1
    sys_base_power = PSY.get_base_power(sys)
    sys_base_freq = PSY.get_frequency(sys)
    for (ix, device) in enumerate(injector_data)
        @debug "Wrapping $(PSY.get_name(device))"
        dynamic_device = PSY.get_dynamic_injector(device)
        n_states = length(_get_states(dynamic_device))
        ix_range = range(injection_start; length = n_states)
        ode_range = range(injection_count; length = n_states)
        bus_n = PSY.get_number(PSY.get_bus(device))
        bus_ix = lookup[bus_n]
        inner_vars_range =
            range(inner_vars_count; length = get_inner_vars_count(dynamic_device))
        @debug "ix_range=$ix_range ode_range=$ode_range inner_vars_range= $inner_vars_range"
        wrapped_injector[ix] = DynamicWrapper(
            device,
            dynamic_device,
            op,
            bus_ix,
            ix_range,
            ode_range,
            inner_vars_range,
            sys_base_power,
            sys_base_freq,
        )
        injection_count += n_states
        injection_start += n_states
        inner_vars_count =
            length(inner_vars_range) > 0 ? (inner_vars_range[end] + 1) : inner_vars_count
    end
    return wrapped_injector
end

function get_system_delays(sys::PSY.System)
    delays = []
    for injector in get_injectors_with_dynamics(sys)
        device_delays = get_delays(PSY.get_dynamic_injector(injector))
        if !isnothing(device_delays)
            delays = vcat(delays, device_delays)
        end
    end
    return delays
end

function _wrap_dynamic_branches(
    sys::PSY.System,
    dynamic_branches::Vector{PSY.ACTransmission},
    lookup::Dict{Int, Int},
    network_reduction_data::PNM.NetworkReductionData,
)
    branches_start = 2 * _count_buses(lookup) + 1
    branches_count = 1
    sys_base_power = PSY.get_base_power(sys)
    sys_base_freq = PSY.get_frequency(sys)
    wrapped_branches = BranchWrapper[]
    for br in dynamic_branches
        @debug "Wrapping Branch $(PSY.get_name(br))"
        arc = PSY.get_arc(br)
        wrapper = BranchWrapper(
            br,
            PNM.equivalent_branch(br, network_reduction_data),
            lookup[PSY.get_number(PSY.get_from(arc))],
            lookup[PSY.get_number(PSY.get_to(arc))],
            branches_start,
            branches_count,
            sys_base_power,
            sys_base_freq,
        )
        push!(wrapped_branches, wrapper)
        n_states = PSY.get_n_states(wrapper)
        branches_start += n_states
        branches_count += n_states
    end
    return wrapped_branches
end

function _wrap_static_injectors(
    sys::PSY.System,
    op::OperatingPoint,
    lookup::Dict{Int, Int},
)
    static_injection_data = get_injection_without_dynamics(sys)
    container = Vector{StaticWrapper}(undef, length(static_injection_data))
    sys_base_power = PSY.get_base_power(sys)
    for (ix, ld) in enumerate(static_injection_data)
        bus_n = PSY.get_number(PSY.get_bus(ld))
        bus_ix = lookup[bus_n]
        container[ix] = StaticWrapper(ld, op, bus_ix, sys_base_power)
    end
    return container
end

_is_in_static_ybus(::PSY.ElectricLoad) = false
_is_in_static_ybus(::PSY.FixedAdmittance) = true

function _wrap_loads(sys::PSY.System, op::OperatingPoint, lookup::Dict{Int, Int})
    # This needs to change if we implement dynamic load models
    static_loads = _sort_by_name(
        PSY.get_components(!_is_in_static_ybus, PSY.ElectricLoad, sys),
    )
    map_bus_load = Dict{PSY.Bus, Vector{PSY.ElectricLoad}}()
    for ld in static_loads
        if !isnothing(PSY.get_dynamic_injector(ld)) || !_is_in_service(ld)
            continue
        end
        bus = PSY.get_bus(ld)
        push!(get!(() -> PSY.ElectricLoad[], map_bus_load, bus), ld)
    end
    return _construct_load_wrapper(op, lookup, map_bus_load)
end

function _construct_load_wrapper(
    op::OperatingPoint,
    lookup::Dict{Int, Int},
    map_bus_load::Dict{PSY.Bus, Vector{PSY.ElectricLoad}},
)
    container = Vector{StaticLoadWrapper}(undef, length(map_bus_load))
    sorted_loads = sort!(collect(map_bus_load); by = x -> PSY.get_number(first(x)))
    for (ix, (bus, loads)) in enumerate(sorted_loads)
        bus_n = PSY.get_number(bus)
        bus_ix = lookup[bus_n]
        container[ix] = StaticLoadWrapper(bus, loads, op, bus_ix)
    end
    return container
end

"""
Static branches and shunts with entries in the Ybus, by the index of each of their buses.
"""
function _get_static_elements(
    sys::PSY.System,
    dynamic_branches::Vector{PSY.ACTransmission},
    lookup::Dict{Int, Int},
    nr::PNM.NetworkReductionData,
)
    elements = Dict{Int, Vector{Any}}()
    add!(element, number) = push!(get!(Vector{Any}, elements, lookup[number]), element)
    dynamic = Set(dynamic_branches)
    arcs = (PNM.get_reverse_direct_branch_map(nr), PNM.get_reverse_parallel_branch_map(nr))
    for (branch, arc) in Iterators.flatten(arcs)
        branch in dynamic || foreach(number -> add!(branch, number), arc)
    end
    # The network has only the shunts of a merged branch, as the sum of its entries.
    for branch in PSY.get_components(_is_connected, PSY.ACTransmission, sys)
        _is_merged(branch, lookup) || continue
        iszero(sum(_branch_entries(branch, nr))) ||
            add!(branch, first(PNM.get_arc_tuple(branch, nr)))
    end
    for shunt in PSY.get_components(PSY.get_available, PSY.FixedAdmittance, sys)
        number = PSY.get_number(PSY.get_bus(shunt))
        haskey(lookup, number) && !iszero(PSY.get_Y(shunt)) && add!(shunt, number)
    end
    return elements
end

"""
Set to zero the entries where only dynamic branches were. The subtraction in single precision
leaves rounding errors of about 1e-6 there.
"""
function _clear_rounding!(
    ybus::SparseArrays.SparseMatrixCSC{Float32, Int},
    dynamic_branches::Vector{PSY.ACTransmission},
    lookup::Dict{Int, Int},
    static_elements::Dict{Int, Vector{Any}},
)
    n = _count_buses(lookup)
    for branch in dynamic_branches
        arc = PSY.get_arc(branch)
        buses =
            [lookup[PSY.get_number(bus)] for bus in (PSY.get_from(arc), PSY.get_to(arc))]
        for row in buses, col in buses
            isdisjoint(get(static_elements, row, []), get(static_elements, col, [])) &&
                (ybus[[row, row + n], [col, col + n]] .= 0)
        end
    end
    return
end

"""
Add to `lookup` the buses that a branch without impedance joins to another bus. The network has
one bus for them, so they have the index of that bus.
"""
function _complete_lookup(lookup::Dict{Int, Int}, nr::PNM.NetworkReductionData)
    joined = Dict(
        number => lookup[kept] for (number, kept) in PNM.get_reverse_bus_search_map(nr)
    )
    return merge(lookup, joined)
end

_count_buses(lookup::Dict{Int, Int}) = maximum(values(lookup))

"""
The smallest number of the buses at each index
"""
function _get_first_numbers(lookup::Dict{Int, Int})
    numbers = fill(typemax(Int), _count_buses(lookup))
    for (number, ix) in lookup
        numbers[ix] = min(numbers[ix], number)
    end
    return numbers
end

"""
Whether both ends of `branch` are at one bus of the network
"""
function _is_merged(branch::PSY.ACTransmission, lookup::Dict{Int, Int})
    from, to = PNM.get_arc_tuple(branch)
    return haskey(lookup, from) && haskey(lookup, to) && lookup[from] == lookup[to]
end
_is_merged(::PSY.ThreeWindingTransformer, ::Dict{Int, Int}) = false
_is_merged(::PSY.ACBranch, ::Dict{Int, Int}) = false

# The current of a merged branch has no equation.
function _keep_merged_static(branches::Vector{PSY.ACTransmission}, lookup::Dict{Int, Int})
    merged = filter(branch -> _is_merged(branch, lookup), branches)
    isempty(merged) && return branches
    @warn "The branches $(join(PSY.get_name.(merged), ", ")) stay static, because both ends of each are at one bus of the network. $MERGED_BUSES_ADVICE"
    return filter(branch -> !_is_merged(branch, lookup), branches)
end

const MERGED_BUSES_ADVICE = "A line or a closed switch without impedance joins its buses into one. To keep the buses apart, give it a reactance larger than 1e-4 per unit."

# Dynamic branches leave the static Ybus here, and nowhere else.
function _get_ybus(sys::PSY.System, requested_branches::Vector{PSY.ACTransmission})
    Ybus_ = PNM.Ybus(sys; include_constant_impedance_loads = false)
    network_reduction_data = PNM.get_network_reduction_data(Ybus_)
    lookup = _complete_lookup(Ybus_.lookup[1], network_reduction_data)
    dynamic_branches = _keep_merged_static(requested_branches, lookup)
    static_elements =
        _get_static_elements(sys, dynamic_branches, lookup, network_reduction_data)
    if isempty(PSY.get_components(PSY.ACBranch, sys))
        n_buses = _count_buses(lookup)
        ybus_rectangular =
            SparseArrays.SparseMatrixCSC{Float32, Int}(zeros(2 * n_buses, 2 * n_buses))
    else
        ybus_rectangular = transform_ybus_to_rectangular(Ybus_[:, :])
        for br in dynamic_branches
            entries = _branch_entries(br, network_reduction_data)
            ybus_update!(ybus_rectangular, br, lookup, .-entries)
        end
        _clear_rounding!(ybus_rectangular, dynamic_branches, lookup, static_elements)
    end
    return ybus_rectangular,
    lookup,
    network_reduction_data,
    dynamic_branches,
    static_elements
end

function _make_mass_matrix(wrapped_injectors, var_count::Int, n_buses::Int)
    mass_matrix = LinearAlgebra.Diagonal(ones(var_count))
    # Only the diagonal: a range of rows and columns visits all pairs of buses
    mass_matrix.diag[1:(2 * n_buses)] .= 0.0
    for d in wrapped_injectors
        device_mass_matrix_entries!(mass_matrix, d)
    end
    return mass_matrix
end

_set_algebraic!(mass_matrix, ::Nothing) = nothing
_set_algebraic!(mass_matrix, center::InertiaCenter) =
    mass_matrix[center.ix, center.ix] = 0.0

function _make_DAE_vector(mass_matrix::LinearAlgebra.Diagonal, n_buses::Int)
    DAE_vector = mass_matrix.diag .> 0.0
    IS.@assert_op !any(view(DAE_vector, 1:(2 * n_buses)))
    return DAE_vector
end

function _make_total_shunts(wrapped_branches, n_buses::Int)
    shunts = SparseArrays.spzeros(2 * n_buses, 2 * n_buses)
    for br in wrapped_branches
        y_from, y_to = get_bus_shunts(br)
        ybus_update!(shunts, get_bus_ix_from(br), ComplexF64(y_from))
        ybus_update!(shunts, get_bus_ix_to(br), ComplexF64(y_to))
    end
    return shunts
end

function _adjust_states!(
    DAE_vector::BitVector,
    mass_matrix::LinearAlgebra.Diagonal{Float64},
    total_shunts::SparseArrays.SparseMatrixCSC{Float64, Int},
    n_buses::Int,
    sys_f::Float64,
)
    # Not `iszero.`, which stores all the zeros of a sparse matrix
    iszero(total_shunts) && return
    line_constant = 1 / (2.0 * π * sys_f)
    # Takes the upper quadrant of the rectangular shunts matrix
    shunts = LinearAlgebra.diag(total_shunts[1:n_buses, (n_buses + 1):end])
    for (ix, val) in enumerate(shunts)
        if val > 0
            @debug "Found shunt with value $val in bus index $ix"
            mass_matrix[ix, ix] =
                mass_matrix[ix + n_buses, ix + n_buses] = val * line_constant
            DAE_vector[ix] = DAE_vector[ix + n_buses] = true
        end
    end
    return
end

function _make_global_variable_index(
    wrapped_injectors::Vector,
    static_injection_data::Vector,
    frequency_reference::Type{T},
    ::Nothing,
) where {T <: FrequencyReference}
    global_vars_dict = get_vars_ix()
    global_vars_dict[GLOBAL_VAR_SYS_FREQ_INDEX] = get_frequency_reference!(
        frequency_reference,
        wrapped_injectors,
        static_injection_data,
    )
    return global_vars_dict
end

_make_global_variable_index(
    ::Vector,
    ::Vector,
    ::Type{CenterOfInertia},
    center::InertiaCenter,
) = Dict{Int, Int}(GLOBAL_VAR_SYS_FREQ_INDEX => center.ix)

function get_dynamic_wrapper(inputs::SimulationInputs, name::AbstractString)
    for w in get_dynamic_injectors(inputs)
        if PSY.get_name(w) == name
            return w
        end
    end
    println("DynamicWrapper with name $(name) was not found.")
    return nothing
end

function get_setpoints(inputs::SimulationInputs)
    dic = Dict{String, Dict{String, Float64}}()
    for w in get_dynamic_injectors(inputs)
        dic_w = Dict{String, Float64}()
        # Without the offset of an InputSignal, which changes with time
        dic_w["P_ref"] = w.P_ref[]
        dic_w["Q_ref"] = w.Q_ref[]
        dic_w["ω_ref"] = w.ω_ref[]
        dic_w["V_ref"] = w.V_ref[]
        for name in ("I_lr", "Ke")
            haskey(get_ext(w), name) && (dic_w[name] = get_ext(w)[name])
        end
        dic[PSY.get_name(w)] = dic_w
    end
    return dic
end
