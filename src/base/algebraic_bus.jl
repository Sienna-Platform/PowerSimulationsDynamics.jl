# Weight of the current balance in the equation of a differentiated bus, in per unit. An
# imbalance decays with the time constant 1 / (BALANCE_GAIN * base speed), 2.7 ms at 60 Hz.
const BALANCE_GAIN = 1.0

"""
Bus without capacitance that connects at least one dynamic branch.

`injectors` and `branches` give the derivative of their current. `others` has the rest of the
devices and loads, and `static_elements` the branches and shunts with entries in the Ybus. If
nothing in these two has a current, no term of the current balance contains the voltage, and the
derivative of the balance gives it: the bus is differentiated. See "Buses without Capacitance" in
the documentation.
"""
struct AlgebraicBus
    number::Int
    bus_ix::Int
    injectors::Vector{DynamicWrapper}
    branches::Vector{BranchWrapper}
    others::Vector{Any}
    static_elements::Vector{Any}
end

const StatorFluxMachine =
    Union{PSY.SauerPaiMachine, PSY.MarconatoMachine, PSY.AndersonFouadMachine}

"""
Whether the current of a device is a linear map of its differential states, so
`mdl_current_derivative!` has a method for it.
"""
_gives_current_derivative(::DynamicWrapper, mass_matrix) = false
_gives_current_derivative(
    ::DynamicWrapper{<:PSY.DynamicGenerator{<:StatorFluxMachine}},
    mass_matrix,
) = true
_gives_current_derivative(
    inverter::DynamicWrapper{<:PSY.DynamicInverter},
    mass_matrix,
) = _gives_current_derivative(PSY.get_filter(inverter), inverter, mass_matrix)
_gives_current_derivative(::PSY.Filter, ::DynamicWrapper, mass_matrix) = false

# The mass matrix must hold the full inductance.
function _gives_current_derivative(
    filter::PSY.LCLFilter,
    inverter::DynamicWrapper,
    mass_matrix,
)
    lg = PSY.get_lg(filter)
    ωb = 2 * π * get_system_base_frequency(inverter)
    ix = get_global_index(inverter)[:ir_filter]
    return lg > 0.0 && mass_matrix[ix, ix] ≈ lg / ωb
end

# Rounding that load perturbations can leave in the sum of the loads of a bus, in per unit.
const LOAD_TERM_TOLERANCE = 1e-9

_is_zero_term(value::Float64) = abs(value) <= LOAD_TERM_TOLERANCE

_has_current(::StaticWrapper) = true
_has_current(wrapper::DynamicWrapper) = get_connection_status(wrapper) > 0.0
_has_current(load::ExpLoadParams) =
    !(_is_zero_term(load.P_exp) && _is_zero_term(load.Q_exp))
function _has_current(load::StaticLoadWrapper)
    terms = (
        get_P_power(load),
        get_P_current(load),
        get_P_impedance(load),
        get_Q_power(load),
        get_Q_current(load),
        get_Q_impedance(load),
    )
    return !all(_is_zero_term, terms) || any(_has_current, get_exp_params(load))
end

"""
Whether the current of a device does not contain the magnitude of its bus voltage: it is a state
of the device, or it follows only states and the angle.
"""
_hides_voltage(::Any, mass_matrix) = false
_hides_voltage(::DynamicWrapper{PSY.AggregateDistributedGenerationA}, mass_matrix) = true
_hides_voltage(motor::DynamicWrapper{PSY.SingleCageInductionMachine}, mass_matrix) =
    iszero(PSY.get_B_shunt(get_device(motor)))
_hides_voltage(load::DynamicWrapper{PSY.ActiveConstantPowerLoad}, mass_matrix) =
    _is_filter_current_state(load, mass_matrix)
# As in a static exponential load, the magnitude cancels with an exponent of 1.
function _hides_voltage(wrapper::DynamicWrapper{PSY.DynamicExponentialLoad}, mass_matrix)
    load = get_device(wrapper)
    return (PSY.get_alpha(load) == 1.0 || _is_zero_term(get_P_ref(wrapper))) &&
           (PSY.get_beta(load) == 1.0 || _is_zero_term(get_Q_ref(wrapper)))
end
_hides_voltage(inverter::DynamicWrapper{<:PSY.DynamicInverter}, mass_matrix) =
    _hides_voltage(PSY.get_filter(inverter), inverter, mass_matrix)
_hides_voltage(::PSY.Filter, ::DynamicWrapper, mass_matrix) = false
_hides_voltage(::PSY.LCLFilter, inverter::DynamicWrapper, mass_matrix) =
    _is_filter_current_state(inverter, mass_matrix)

# The converter is a current source that follows its states, in parallel with its source impedance.
# Above this impedance in per unit, the parallel path has no useful effect on the voltage.
const MAX_SOURCE_IMPEDANCE = 1e3

function _hides_voltage(filter::PSY.RLFilter, inverter::DynamicWrapper, mass_matrix)
    converter = PSY.get_converter(inverter)
    z_source = complex(PSY.get_R_source(converter), PSY.get_X_source(converter))
    return abs(z_source + complex(PSY.get_rf(filter), PSY.get_lf(filter))) >
           MAX_SOURCE_IMPEDANCE
end

function _is_filter_current_state(wrapper::DynamicWrapper, mass_matrix)
    ix = get_global_index(wrapper)[:ir_filter]
    return mass_matrix[ix, ix] > 0.0
end

# The magnitude cancels in the current of a load whose power is proportional to it.
_hides_voltage(load::ExpLoadParams) =
    (load.P_coeff == 1.0 || _is_zero_term(load.P_exp)) &&
    (load.Q_coeff == 1.0 || _is_zero_term(load.Q_exp))
function _hides_voltage(load::StaticLoadWrapper, mass_matrix)
    terms =
        (get_P_power(load), get_P_impedance(load), get_Q_power(load), get_Q_impedance(load))
    return all(_is_zero_term, terms) && all(_hides_voltage, get_exp_params(load))
end

_has_entries(matrix::SparseArrays.SparseMatrixCSC, ix::Int) = any(
    y -> !_is_zero_term(Float64(y)),
    view(SparseArrays.nonzeros(matrix), SparseArrays.nzrange(matrix, ix)),
)

# A trip sets all the entries of a branch to zero.
_is_in_ybus(::Any, ::AlgebraicBus, inputs) = true
_is_in_ybus(branch::PSY.ACBranch, ::AlgebraicBus, inputs) = any(
    !iszero,
    get(get_changed_branches(inputs), (typeof(branch), PSY.get_name(branch)), (1.0,)),
)

"""
Whether a static branch or a shunt has a current at the bus.
"""
_has_admittance(bus::AlgebraicBus, inputs) =
    any(element -> _is_in_ybus(element, bus, inputs), bus.static_elements) ||
    _has_entries(get_total_shunts(inputs), bus.bus_ix)

"""
Whether the current balance of a bus without capacitance contains its voltage.
"""
function _gives_voltage(bus::AlgebraicBus, inputs)
    _has_admittance(bus, inputs) && return true
    mass_matrix = get_mass_matrix(inputs)
    return any(bus.others) do device
        return _has_current(device) && !_hides_voltage(device, mass_matrix)
    end
end

_describe_device(wrapper::Union{DynamicWrapper, StaticWrapper}) =
    "$(nameof(typeof(get_device(wrapper)))) $(PSY.get_name(wrapper))"
_describe_device(wrapper::StaticLoadWrapper) = "the loads at $(PSY.get_name(wrapper))"

_name_devices(bus::AlgebraicBus) =
    join((_describe_device(device) for device in bus.others if _has_current(device)), ", ")

"""
Buses without capacitance and with a dynamic branch, in two groups: the ones that need the
derivative of the current balance, and the ones whose balance contains the voltage.
"""
function _make_algebraic_buses(
    lookup::Dict{Int, Int},
    DAE_vector,
    mass_matrix,
    static_elements::Dict{Int, Vector{Any}},
    total_shunts,
    dynamic_branches::Vector{BranchWrapper},
    dynamic_injectors,
    other_elements,
)
    # The indexes of the elements at each bus, so large systems need only one pass
    branches = Dict{Int, Vector{BranchWrapper}}()
    for branch in dynamic_branches,
        ix in unique((get_bus_ix_from(branch), get_bus_ix_to(branch)))

        DAE_vector[ix] || push!(get!(() -> BranchWrapper[], branches, ix), branch)
    end
    buses = AlgebraicBus[]
    numbers = _get_first_numbers(lookup)
    for ix in sortperm(numbers)
        haskey(branches, ix) || continue
        elements = get(static_elements, ix, [])
        push!(
            buses,
            AlgebraicBus(numbers[ix], ix, DynamicWrapper[], branches[ix], Any[], elements),
        )
    end
    by_index = Dict(bus.bus_ix => bus for bus in buses)
    for injector in dynamic_injectors
        haskey(by_index, get_bus_ix(injector)) || continue
        bus = by_index[get_bus_ix(injector)]
        gives_derivative = _gives_current_derivative(injector, mass_matrix)
        push!(gives_derivative ? bus.injectors : bus.others, injector)
    end
    for element in other_elements
        haskey(by_index, get_bus_ix(element)) || continue
        push!(by_index[get_bus_ix(element)].others, element)
    end
    is_differentiated = map(buses) do bus
        return !any(_has_current, bus.others) &&
               isempty(bus.static_elements) &&
               !_has_entries(total_shunts, bus.bus_ix)
    end
    return buses[is_differentiated], buses[.!is_differentiated]
end

# This converter is a voltage source behind its filter.
_hides_voltage(::PSY.RLFilter, ::DynamicWrapper{<:GridFormingSourceInverter}, mass_matrix) =
    false

# The current is a state, so it does not set the voltage of a bus without other elements.
_hides_voltage(::PSY.RLFilter, ::DynamicWrapper{<:REGCInverter}, mass_matrix) = true
