# Parameters of the devices, and one device with another value of a parameter

"""
Supertype of what [`get_output_sensitivity`](@ref) and [`get_loss_gradient`](@ref) take the derivative
with respect to.
"""
abstract type AbstractSensitivityParameter end

# Short names of the components of a device
const COMPONENT_SHORTCUTS = Dict(
    :machine => :synchronous_machine_dynamics,
    :avr => :excitation_system_dynamics,
    :exciter => :excitation_system_dynamics,
    :tg => :turbine_governor_dynamics,
    :governor => :turbine_governor_dynamics,
    :pss => :power_system_stabilizer_dynamics,
    :pll => :reference_frame_rotation,
    :freq_estimator => :reference_frame_rotation,
    :limiter => :current_limitation,
)

"""
    struct DeviceSensitivityParameter
        device::String
        component::Union{Nothing, Symbol}
        parameter::Symbol
    end

A parameter of a dynamic device, for [`get_output_sensitivity`](@ref) and [`get_loss_gradient`](@ref).
For a vector `v` of tuples `(device, component, parameter)`, `DeviceSensitivityParameter.(v)` gives the vector
of parameters. A device without components, such as a motor, takes a tuple `(device, parameter)`.

# Arguments:

- `device::String` : Name of the dynamic device
- `component::Union{Nothing, Symbol}` : Name of the field with the component, such as `:shaft` or
  `:inner_control`. It is `nothing` for a parameter of the device itself.
  These short names give the full one: `:machine`, `:avr` or `:exciter`, `:tg` or `:governor`, `:pss`,
  `:pll` or `:freq_estimator`, and `:limiter`.
- `parameter::Symbol` : Name of the parameter in PowerSystems, such as `:H`. It must be one number, so a
  pair of limits is not a parameter. A set point is not one either, because the start computes it.
"""
struct DeviceSensitivityParameter <: AbstractSensitivityParameter
    device::String
    component::Union{Nothing, Symbol}
    parameter::Symbol
    DeviceSensitivityParameter(device, component, parameter) =
        new(device, get(COMPONENT_SHORTCUTS, component, component), parameter)
end
DeviceSensitivityParameter(p::Tuple{AbstractString, Symbol, Symbol}) =
    DeviceSensitivityParameter(p...)
DeviceSensitivityParameter(p::Tuple{AbstractString, Symbol}) =
    DeviceSensitivityParameter(p[1], nothing, p[2])
Base.convert(::Type{DeviceSensitivityParameter}, p::Tuple) = DeviceSensitivityParameter(p)

_describe(p::DeviceSensitivityParameter) =
    join((repr(p.device), repr.(filter(!isnothing, (p.component, p.parameter)))...), ", ")

# Data that the constructors of PowerSystems compute from the other data
const DERIVED_DATA = (
    :states, :states_types, :n_states, :internal, :saturation_coeffs,
    :γ_d1, :γ_q1, :γ_d2, :γ_q2, :γ_qd, :γd, :γq, :inv_d_fluxlink, :inv_q_fluxlink,
    :C, :X_ad, :X_aq, :X_ss, :X_rr, :X_p, :thetap_rad,
)
_is_derived(name::Symbol) = name in DERIVED_DATA

# Set points that the start computes, and the bases of the data
const FIXED_DATA = (
    :base_power, :frequency_ref, :V_ref, :V_ref0, :V_ref1, :P_ref, :Q_ref, :ω_ref,
    :Pfa_ref, :Vdc_ref, :Ifd_ref, :Ld_ref, :torque_ref, :B_shunt, :eq_p, :Vf, :P_mw_set,
)

"""
Data of a device or component by the names that its keyword constructor accepts. A machine with
saturation keeps most of its data in a `base_machine`.
"""
function _get_data(component)
    data = Pair{Symbol, Any}[]
    for name in fieldnames(typeof(component))
        if name == :base_machine
            base = _get_data(getfield(component, name))
            append!(data, filter(!=(:ext) ∘ first, base))
        elseif !_is_derived(name)
            push!(data, name => getfield(component, name))
        end
    end
    return data
end

_is_component(::PSY.DynamicComponent) = true
_is_component(::Any) = false

_is_number(::Float64) = true
_is_number(::Any) = false

_get_component_names(device::PSY.DynamicInjection) = Symbol[
    name for name in fieldnames(typeof(device)) if _is_component(getfield(device, name))
]
_get_parameter_names(component) = Symbol[
    name for (name, value) in _get_data(component) if
    _is_number(value) && name ∉ FIXED_DATA
]

_throw_not_found(what, name, valid) = throw(
    IS.ConflictingInputsError(
        "$what $name not found. The valid names are: $(join(valid, ", "))",
    ),
)

function _find_parameter(device::PSY.DynamicInjection, p::DeviceSensitivityParameter)
    component = if isnothing(p.component)
        device
    else
        names = _get_component_names(device)
        p.component in names || _throw_not_found(
            "Component of $(p.device)", repr(p.component), repr.(names),
        )
        getfield(device, p.component)
    end
    names = _get_parameter_names(component)
    p.parameter in names ||
        _throw_not_found("Parameter", "($(_describe(p)))", repr.(names))
    return component
end

function _find_dynamic_device(sys::PSY.System, name::String)
    # A dynamic device is not always a component of the system, but its static one always is.
    devices = PSY.get_dynamic_injector.(PSY.get_components(PSY.StaticInjection, sys))
    filter!(!isnothing, devices)
    ix = findfirst(device -> PSY.get_name(device) == name, devices)
    isnothing(ix) && _throw_not_found("Dynamic device", name, PSY.get_name.(devices))
    return devices[ix]
end

function _get_value(device::PSY.DynamicInjection, p::DeviceSensitivityParameter)::Float64
    data = _get_data(_find_parameter(device, p))
    return last(data[findfirst(==(p.parameter) ∘ first, data)])
end

_get_ext_owner(component) = component
_get_ext_owner(
    machine::Union{
        PSY.RoundRotorExponential,
        PSY.RoundRotorQuadratic,
        PSY.SalientPoleExponential,
        PSY.SalientPoleQuadratic,
    },
) = PSY.get_base_machine(machine)

"""
A device or component of the same type with other `data`.
"""
function _rebuild(old, data)
    new = Base.typename(typeof(old)).wrapper(; data...)
    # The constructor of a machine with saturation does not take it.
    owner = _get_ext_owner(old)
    owner === old || PSY.set_ext!(_get_ext_owner(new), PSY.get_ext(owner))
    return new
end

"""
Set a parameter and the data that follow from it.
"""
function _set_value!(
    device::PSY.DynamicInjection,
    p::DeviceSensitivityParameter,
    value::Float64,
)
    old = _find_parameter(device, p)
    new = _rebuild(old, [_get_data(old); p.parameter => value])
    if isnothing(p.component)
        for name in fieldnames(typeof(device))
            name == :internal || setfield!(device, name, getfield(new, name))
        end
    else
        setfield!(device, p.component, new)
    end
    return
end

_find_owner(sys::PSY.System, p::DeviceSensitivityParameter) =
    _find_dynamic_device(sys, p.device)
_find_owner(::PSY.System, p::AbstractSensitivityParameter) = throw(
    IS.ConflictingInputsError("A $(nameof(typeof(p))) has no value in the System."),
)
_check_parameter(device::PSY.DynamicInjection, p::DeviceSensitivityParameter) =
    _find_parameter(device, p)

"""
    get_parameter_values(sys::PSY.System, parameters::AbstractVector)

Values in the `System` of a vector of [`DeviceSensitivityParameter`](@ref) and
[`PowerFlowSensitivityParameter`](@ref), in their order.
"""
get_parameter_values(
    sys::PSY.System,
    parameters::AbstractVector{<:AbstractSensitivityParameter},
) = Float64[_get_value(_find_owner(sys, p), p) for p in parameters]

"""
    set_parameter_values!(sys::PSY.System, parameters::AbstractVector, values)

Set the `parameters` of the `System`, and the data of their devices that follow from them. The parameters
are those of [`get_parameter_values`](@ref). Build a new [`Simulation`](@ref) after it.
"""
function set_parameter_values!(
    sys::PSY.System,
    parameters::AbstractVector{<:AbstractSensitivityParameter},
    values,
)
    length(parameters) == length(values) || throw(
        IS.ConflictingInputsError(
            "There are $(length(parameters)) parameters and $(length(values)) values.",
        ),
    )
    # All the names first, so that a wrong one changes nothing
    owners = [_find_owner(sys, p) for p in parameters]
    foreach(_check_parameter, owners, parameters)
    foreach((o, p, v) -> _set_value!(o, p, Float64(v)), owners, parameters, values)
    return
end

"""
Copy of a device and its components. Its `internal` leads to the whole system, so the copy shares it.
"""
function _copy_device(device::PSY.DynamicInjection)
    internal = PSY.get_internal(device)
    return Base.deepcopy_internal(device, IdDict{Any, Any}(internal => internal))
end

"""
One device of the simulation with another value of a parameter: its wrapper, with the set points of
its own start, its states at the start and the diagonal of its mass matrix.
"""
function _with_parameter(sim::Simulation, p::DeviceSensitivityParameter, value::Float64)
    inputs = get_simulation_inputs(sim)
    old = _find_wrapper(inputs, p.device)
    device = _copy_device(get_device(old))
    _set_value!(device, p, value)
    states = _get_states(device)
    states == _get_states(get_device(old)) || throw(
        IS.ConflictingInputsError(
            "The parameter ($(_describe(p))) has no derivative at its value: a small step changes the states of the device.",
        ),
    )
    return _start_device(sim, old, device, get_operating_point(inputs))
end

"""
A `device` in the place of the device of the wrapper `old`, with its start from an operating point: its
wrapper, its states and the diagonal of its mass matrix.
"""
function _start_device(
    sim::Simulation,
    old::DynamicWrapper,
    device::PSY.DynamicInjection,
    op::OperatingPoint,
)
    static = _get_static_device(sim, old)
    # The build of the simulation gave the warnings of this device
    return Logging.with_logger(Logging.NullLogger()) do
        wrapper = DynamicWrapper(
            static,
            device,
            op,
            get_bus_ix(old),
            get_ix_range(old),
            get_ode_ouput_range(old),
            get_inner_vars_index(old),
            get_system_base_power(old),
            get_system_base_frequency(old),
        )
        inner_vars = zeros(length(get_inner_vars_index(old)))
        x0 = initialize_dynamic_device!(wrapper, static, op, inner_vars)
        n_variables = get_variable_count(get_simulation_inputs(sim))
        mass = LinearAlgebra.Diagonal(ones(n_variables))
        device_mass_matrix_entries!(mass, wrapper)
        return wrapper, x0, mass.diag[get_ix_range(old)]
    end
end

_get_static_device(sim::Simulation, wrapper::DynamicWrapper) =
    PSY.get_component(wrapper.static_type, get_system(sim), PSY.get_name(wrapper))

function _find_wrapper(inputs::SimulationInputs, name::String)
    wrappers = get_dynamic_injectors(inputs)
    ix = findfirst(w -> PSY.get_name(w) == name, wrappers)
    isnothing(ix) && _throw_not_found("Dynamic device", name, PSY.get_name.(wrappers))
    return wrappers[ix]
end

# Relative step of the central differences of one device
const PARAMETER_DIFFERENCE_STEP = 1e-4

"""
A part of the equations or of the start of a run whose derivative has one entry for each equation in its
`rows`.
"""
abstract type SensitivityColumn end

"""
A device with a parameter a small step up and down, each with its own start. The central difference
of the two gives the derivative of the equations of the device. The parameter is `nothing` for a number
of the operating point.
"""
struct DeviceColumn <: SensitivityColumn
    parameter::Union{Nothing, DeviceSensitivityParameter}
    up::DynamicWrapper
    down::DynamicWrapper
    # Derivatives with respect to the parameter
    x0::Vector{Float64}
    mass::Vector{Float64}
    step::Float64
    # Place of the device in the list of dynamic injectors
    index::Int
    # Equations that contain the parameter: those of the states, the current balance of the bus, and
    # the one of the center of inertia if it is one of the inertias
    rows::Vector{Int}
end

function _make_column(sim::Simulation, p::DeviceSensitivityParameter)
    inputs = get_simulation_inputs(sim)
    value = _get_value(get_device(_find_wrapper(inputs, p.device)), p)
    (iszero(value) || !isfinite(value)) && throw(
        IS.ConflictingInputsError(
            "The parameter ($(_describe(p))) is $(iszero(value) ? "zero" : value). A sensitivity needs a value that is finite and not zero.",
        ),
    )
    step = PARAMETER_DIFFERENCE_STEP * abs(value)
    variants = map((value + step, value - step)) do v
        try
            _with_parameter(sim, p, v)
        catch e
            _rethrow_interrupt(e)
            throw(
                IS.ConflictingInputsError(
                    "The parameter ($(_describe(p))) has no derivative at its value $value. With $v, the device does not start: $(sprint(showerror, e))",
                ),
            )
        end
    end
    index = findfirst(w -> PSY.get_name(w) == p.device, get_dynamic_injectors(inputs))
    return _make_device_column(p, variants, step, index, inputs)
end

function _make_device_column(p, variants, step, index, inputs::SimulationInputs)
    (up, x_up, m_up), (down, x_down, m_down) = variants
    difference(a, b) = (a .- b) ./ 2step
    rows = get_element_ix(up, inputs)
    center = get_inertia_center(inputs)
    inertias(wrapper) = [speed.inertia for speed in _get_frame_speeds(wrapper)]
    isnothing(center) || inertias(up) == inertias(down) || push!(rows, center.ix)
    x0, mass = difference(x_up, x_down), difference(m_up, m_down)
    return DeviceColumn(p, up, down, x0, mass, step, index, rows)
end

"""
    get_device_parameters(sim::Simulation, [device::String])

All the parameters of a dynamic device, or of all of them, that have a sensitivity: the ones with a
value that is finite and not zero, and with which the device also starts a small step away.
"""
function get_device_parameters(sim::Simulation, name::String)
    device = get_device(_find_wrapper(get_simulation_inputs(sim), name))
    candidates = [
        DeviceSensitivityParameter(name, component, parameter) for
        component in [nothing; _get_component_names(device)] for parameter in
        _get_parameter_names(isnothing(component) ? device : getfield(device, component))
    ]
    return filter(p -> _has_derivative(sim, p), candidates)
end
get_device_parameters(sim::Simulation) = reduce(
    vcat,
    get_device_parameters(sim, PSY.get_name(w)) for
    w in get_dynamic_injectors(get_simulation_inputs(sim))
)

function _has_derivative(sim::Simulation, p::DeviceSensitivityParameter)
    try
        _make_column(sim, p)
        return true
    catch e
        _is_conflict(e) || rethrow()
        return false
    end
end
_is_conflict(::IS.ConflictingInputsError) = true
_is_conflict(::Any) = false
