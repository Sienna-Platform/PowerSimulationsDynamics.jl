# Parameters of the branches and loads, and set points, on which the power flow also depends

"""
    struct PowerFlowSensitivityParameter
        type::DataType
        name::String
        parameter::Symbol
    end

A parameter of a branch or a load, or a set point, for [`get_output_sensitivity`](@ref) and
[`get_loss_gradient`](@ref). The power flow depends on it, so the start of all the devices and their set
points follow it, as in a new [`Simulation`](@ref) with another value.

`PowerFlowSensitivityParameter(component, parameter)` gives the one of a component of the `System`.

# Arguments:

- `type::DataType` : Type of the component, such as `Line`
- `name::String` : Name of the component
- `parameter::Symbol` : Name of the parameter in PowerSystems. The value is in per unit on the base of the component, as PowerSystems stores it. The parameters are:
    - `Line`: `:r`, `:x`, and `:b`, which is the sum of the two ends. Their ratio stays.
    - `TwoWindingTransformer`: `:r`, `:x`, `:tap` and `:alpha`
    - `PowerLoad` and the other loads of constant power: `:active_power` and `:reactive_power`
    - `ExponentialLoad`: `:active_power`, `:reactive_power`, `:alpha` and `:beta`
    - `StandardLoad` and `InterruptibleStandardLoad`: `:constant_active_power`, `:current_active_power`, `:impedance_active_power` and the same three with `reactive`
    - Generators, storage and sources: `:active_power_setpoint`, if the power flow does not compute this power
    - `ACBus`: `:voltage_setpoint`, for a bus that holds its voltage
"""
struct PowerFlowSensitivityParameter <: AbstractSensitivityParameter
    type::DataType
    name::String
    parameter::Symbol
end
PowerFlowSensitivityParameter(component::PSY.Component, parameter::Symbol) =
    PowerFlowSensitivityParameter(typeof(component), PSY.get_name(component), parameter)

_get_power_flow_parameters(::PSY.Component) = ()
_get_power_flow_parameters(::PSY.Line) = (:r, :x, :b)
_get_power_flow_parameters(::PSY.TwoWindingTransformer) = (:r, :x, :tap, :alpha)
_get_power_flow_parameters(::ConstantPowerLoads) = (:active_power, :reactive_power)
_get_power_flow_parameters(::PSY.ExponentialLoad) =
    (:active_power, :reactive_power, :alpha, :beta)
_get_power_flow_parameters(::ZIPLoads) = (
    :constant_active_power, :constant_reactive_power,
    :current_active_power, :current_reactive_power,
    :impedance_active_power, :impedance_reactive_power,
)
_get_power_flow_parameters(::PSY.ACBus) = (:voltage_setpoint,)
_get_power_flow_parameters(::T) where {T <: PSY.StaticInjection} =
    hasfield(T, :active_power_setpoint) ? (:active_power_setpoint,) : ()

function _find_owner(sys::PSY.System, p::PowerFlowSensitivityParameter)
    component = PSY.get_component(p.type, sys, p.name)
    isnothing(component) && throw(
        IS.ConflictingInputsError("$(nameof(p.type)) $(p.name) not found in the System."),
    )
    return component
end

function _check_parameter(component::PSY.Component, p::PowerFlowSensitivityParameter)
    names = _get_power_flow_parameters(component)
    isempty(names) && throw(
        IS.ConflictingInputsError(
            "A $(nameof(p.type)) has no parameters for a PowerFlowSensitivityParameter.",
        ),
    )
    p.parameter in names || _throw_not_found(
        "Parameter", "$(repr(p.parameter)) of $(p.name)", repr.(names),
    )
    return
end

# Where PowerSystems keeps the data of a component
_get_data_owner(component::PSY.Component) = component
_get_data_owner(transformer::PSY.TwoWindingTransformer) = PSY.get_circuit(transformer)

# The susceptance of a line has a value at each end. The parameter is their sum.
_get_total(value::Float64) = value
_get_total((; from, to)::PSY.FromTo) = from + to
_set_total(::Union{Nothing, Float64}, total) = total
function _set_total(old::PSY.FromTo, total)
    iszero(_get_total(old)) && return (from = total / 2, to = total / 2)
    return map(value -> value * total / _get_total(old), old)
end

function _get_value(component::PSY.Component, p::PowerFlowSensitivityParameter)
    _check_parameter(component, p)
    value = getfield(_get_data_owner(component), p.parameter)
    isnothing(value) && throw(
        IS.ConflictingInputsError(
            "The $(p.parameter) of $(nameof(p.type)) $(p.name) has no value.",
        ),
    )
    return _get_total(value)
end

function _set_value!(component::PSY.Component, p::PowerFlowSensitivityParameter, value)
    owner = _get_data_owner(component)
    setfield!(owner, p.parameter, _set_total(getfield(owner, p.parameter), value))
    return
end

# Step for a parameter that is zero, in its unit
const ZERO_DIFFERENCE_STEP = 1e-6
_get_difference_step(value) =
    iszero(value) ? ZERO_DIFFERENCE_STEP : PARAMETER_DIFFERENCE_STEP * abs(value)

"""
Values of `f()` with a parameter of a component a small step up and down, and the step. The component
has its value again after it.
"""
function _get_variants(
    f,
    component::PSY.Component,
    p::PowerFlowSensitivityParameter;
    step = _get_difference_step(_get_value(component, p)),
)
    value = _get_value(component, p)
    owner = _get_data_owner(component)
    stored = getfield(owner, p.parameter)
    try
        up, down = map((value + step, value - step)) do new
            _set_value!(component, p, new)
            return f()
        end
        return up, down, step
    finally
        setfield!(owner, p.parameter, stored)
    end
end
