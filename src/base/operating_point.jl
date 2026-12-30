# Largest accepted difference between the voltages of an artifact and the solution, in per
# unit and in radians. Raw files round their voltages.
const ARTIFACT_VOLTAGE_TOLERANCE = 1e-3

"""
The solved power flow that a simulation starts from.
The voltages are `(magnitude, angle)` by bus number, in per unit and radians.
The powers are `(active, reactive)` by type and name, in per unit on the base of the unit.
With `constant_power_loads`, the power flow held all loads at their rated power.
"""
struct OperatingPoint
    voltages::Dict{Int, Tuple{Float64, Float64}}
    powers::Dict{Tuple{DataType, String}, Tuple{Float64, Float64}}
    constant_power_loads::Bool
end

"""
Read the operating point from the first time step of a solved AC power flow of `sys`.
With `use_constant_power_loads`, data with loads that depend on the voltage is solved again.
"""
function OperatingPoint(
    data::PF.PowerFlowData,
    sys::PSY.System,
    use_constant_power_loads::Bool = true,
)
    op = _read_operating_point(data, sys, use_constant_power_loads)
    if use_constant_power_loads && _scales_loads_with_voltage(data, sys)
        return _solve_at_constant_power(op, data, sys)
    end
    return op
end

function _solve_at_constant_power(
    op::OperatingPoint,
    data::PF.PowerFlowData,
    sys::PSY.System,
)
    # Data of another System is not a solution here, and the network equations refuse it later.
    same = _solve_again(data, _with_supported_exponents(sys), false)
    if !(_voltage_difference(same, data) < MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE)
        return op
    end
    solved = _solve_again(data, sys, true)
    if !first(PF.get_converged(solved))
        throw(
            IS.ConflictingInputsError(
                "The supplied power flow has loads that depend on the voltage. The simulation solved it again with these loads at constant power, and that power flow did not converge. $(_advise_load_models(sys))",
            ),
        )
    end
    new_op = _read_operating_point(solved, sys, true)
    difference = _voltage_difference(solved, data)
    @warn "The supplied power flow has loads that depend on the voltage. The simulation solved it again with these loads at constant power, and the voltages change by up to $difference (per unit or radians). $(_advise_load_models(sys))"
    return new_op
end

_get_tolerance(data::PF.PowerFlowData) =
    PF.get_solution_parameters(PF.get_pf(data)).tol

# Largest difference in the first time step, in per unit or radians.
_voltage_difference(data::PF.PowerFlowData, magnitudes, angles) = max(
    maximum(abs, PF.get_bus_magnitude(data)[:, 1] .- magnitudes[:, 1]),
    maximum(abs, PF.get_bus_angles(data)[:, 1] .- angles[:, 1]),
)
_voltage_difference(data::PF.PowerFlowData, other::PF.PowerFlowData) =
    _voltage_difference(data, PF.get_bus_magnitude(other), PF.get_bus_angles(other))

# Active power in per unit on the base of the unit that the power flow takes from the bus. The
# output of the unit does not include it.
_get_bus_withdrawal(::PSY.StaticInjection) = 0.0
_get_bus_withdrawal(unit::PSY.SynchronousCondenser) =
    PSY.get_active_power_losses(unit, u"CU")
_get_bus_withdrawal(unit::PSY.HydroPumpTurbine) =
    PSY.get_active_power_pump_setpoint(unit, u"CU")

function _read_operating_point(
    data::PF.PowerFlowData,
    sys::PSY.System,
    constant_power_loads::Bool,
)
    _check_power_flow(data)
    bus_lookup =
        _complete_lookup(PF.get_bus_lookup(data), PF.get_network_reduction_data(data))
    magnitudes = PF.get_bus_magnitude(data)
    angles = PF.get_bus_angles(data)
    voltages = Dict{Int, Tuple{Float64, Float64}}()
    for bus in PSY.get_components(PSY.get_available, PSY.ACBus, sys)
        number = PSY.get_number(bus)
        if !haskey(bus_lookup, number)
            throw(
                IS.ConflictingInputsError(
                    "The power flow has no voltage for bus $(PSY.get_name(bus)). Solve it for the same System and without a network reduction.",
                ),
            )
        end
        ix = bus_lookup[number]
        voltages[number] = (magnitudes[ix, 1], angles[ix, 1])
    end

    active_rows = PF.generator_output_rows(PF.PowerFlowGeneratorActivePower, data, sys)
    reactive_rows = PF.generator_output_rows(PF.PowerFlowGeneratorReactivePower, data, sys)
    sys_base_power = PSY.get_base_power(sys)
    powers = Dict{Tuple{DataType, String}, Tuple{Float64, Float64}}()
    for (T, rows) in active_rows
        active = PF.get_values(rows)
        reactive = PF.get_values(reactive_rows[T])
        for (ix, name) in enumerate(PF.get_names(rows))
            unit = PSY.get_component(T, sys, name)
            base_conversion = sys_base_power / PSY.get_base_power(unit)
            powers[(T, name)] = (
                active[ix, 1] * base_conversion - _get_bus_withdrawal(unit),
                reactive[ix, 1] * base_conversion,
            )
        end
    end
    return OperatingPoint(voltages, powers, constant_power_loads)
end

"""
Solve the power flow of `sys` and read the operating point from it.
"""
function OperatingPoint(
    ::Nothing,
    sys::PSY.System,
    use_constant_power_loads::Bool = true,
)
    data = _make_power_flow_data(sys, use_constant_power_loads)
    # `data` has one of two types. A call that inference does not follow compiles the solver only
    # for the present one, so the package precompiles 23 s faster.
    return Base.invokelatest(
        _solve_operating_point,
        data,
        sys,
        use_constant_power_loads,
    )::OperatingPoint
end

function _solve_operating_point(data, sys::PSY.System, use_constant_power_loads::Bool)
    PF.solve_power_flow!(data)
    return _read_operating_point(data, sys, use_constant_power_loads)
end

"""
Solve the power flow of `sys` from the start in the outputs artifact at `artifact`.
Warn when the solution moves away from the voltages of the artifact.
"""
function OperatingPoint(
    artifact::AbstractString,
    sys::PSY.System,
    use_constant_power_loads::Bool = true,
)
    data = _make_power_flow_data(sys, use_constant_power_loads)
    PF.load_outputs!(data, artifact, sys)
    start_magnitudes = _artifact_magnitudes(data, artifact, sys)
    start_angles = copy(PF.get_bus_angles(data))
    PF.solve_power_flow!(data)
    operating_point = _read_operating_point(data, sys, use_constant_power_loads)
    difference = _voltage_difference(data, start_magnitudes, start_angles)
    # With these loads, a small difference can come from the load model of the artifact.
    has_load_models = !isempty(_get_voltage_dependent_loads(sys))
    tolerance = has_load_models ? _get_tolerance(data) : ARTIFACT_VOLTAGE_TOLERANCE
    if difference > tolerance
        hint = if has_load_models
            " It has the loads that depend on the voltage as `use_constant_power_loads_in_pf = $use_constant_power_loads` gives them. The power flow of the artifact can have them the other way."
        else
            ""
        end
        @warn "The voltages of the artifact at $artifact differ from the new power flow solution by up to $difference (per unit or radians). The simulation starts from the new solution.$hint"
    end
    return operating_point
end

# Voltage magnitudes that the artifact holds, in the bus order of `data`. The load keeps the
# setpoints of the System, so `data` does not show them.
function _artifact_magnitudes(
    data::PF.PowerFlowData,
    artifact::AbstractString,
    sys::PSY.System,
)
    loaded = copy(PF.get_bus_magnitude(data))
    reader = IS.open_outputs_reader(artifact)
    # `load_outputs!` accepts only an artifact with one model
    model_name = only(IS.list_models(reader))
    model = IS.get_model(reader, model_name)
    ix = findfirst(
        entry -> PF._declares_entry(model, entry, PSY.ACBus),
        PF.VOLTAGE_MAGNITUDE_ENTRIES,
    )
    isnothing(ix) && return loaded
    magnitudes, labels = PF._read_bus_voltage(
        PF.BusAxisCache(),
        trues(size(loaded)),
        PF.VOLTAGE_MAGNITUDE_ENTRIES[ix],
        reader,
        model_name,
        data,
        sys,
        1,
    )
    return ifelse.(iszero.(labels), loaded, magnitudes)
end

"""
Voltage magnitude in per unit and angle in radians of `bus`.
"""
get_voltage(op::OperatingPoint, bus::PSY.ACBus) = op.voltages[PSY.get_number(bus)]

"""
Voltage magnitude in per unit at which the loads of `bus` take their rated power.
"""
get_load_V_ref(op::OperatingPoint, bus::PSY.ACBus) =
    op.constant_power_loads ? first(get_voltage(op, bus)) : 1.0

function _get_voltage_ratio(op::OperatingPoint, load::PSY.ElectricLoad)
    bus = PSY.get_bus(load)
    return first(get_voltage(op, bus)) / get_load_V_ref(op, bus)
end

"""
Active and reactive power of `device` in per unit on its own base, at the solved voltage.
"""
function get_power(op::OperatingPoint, device::T) where {T <: PSY.StaticInjection}
    return get(op.powers, (T, PSY.get_name(device))) do
        throw(
            ArgumentError(
                "The power flow holds no power for $T $(PSY.get_name(device)).",
            ),
        )
    end
end

get_power(::OperatingPoint, load::PSY.ElectricLoad) =
    (PSY.get_active_power(load, u"CU"), PSY.get_reactive_power(load, u"CU"))

function get_power(op::OperatingPoint, load::PSY.ExponentialLoad)
    ratio = _get_voltage_ratio(op, load)
    return (
        PSY.get_active_power(load, u"CU") * ratio^PSY.get_alpha(load),
        PSY.get_reactive_power(load, u"CU") * ratio^PSY.get_beta(load),
    )
end

function get_power(op::OperatingPoint, load::ZIPLoads)
    ratio = _get_voltage_ratio(op, load)
    active_power =
        PSY.get_constant_active_power(load, u"CU") +
        PSY.get_current_active_power(load, u"CU") * ratio +
        PSY.get_impedance_active_power(load, u"CU") * ratio^2
    reactive_power =
        PSY.get_constant_reactive_power(load, u"CU") +
        PSY.get_current_reactive_power(load, u"CU") * ratio +
        PSY.get_impedance_reactive_power(load, u"CU") * ratio^2
    return active_power, reactive_power
end

"""
Active and reactive power of `device` in per unit on the base of its dynamic model.
"""
function get_model_power(op::OperatingPoint, device::PSY.StaticInjection)
    model = PSY.get_dynamic_injector(device)
    return get_power(op, device) .*
           (PSY.get_base_power(device) / PSY.get_base_power(model))
end

_check_power_flow(::Nothing) = nothing

function _check_power_flow(artifact::AbstractString)
    if !isdir(artifact)
        throw(ArgumentError("There is no power flow outputs artifact at $artifact."))
    end
    return
end

_check_power_flow(::PF.PowerFlowData) =
    throw(IS.ConflictingInputsError("The simulation needs an AC power flow."))

function _check_power_flow(data::PF.ACPowerFlowData)
    if !first(PF.get_converged(data))
        throw(
            IS.ConflictingInputsError(
                "The power flow did not converge, so the simulation has no operating point to start from.",
            ),
        )
    end
    if !isempty(PF.get_network_reductions(data))
        throw(
            IS.ConflictingInputsError(
                "The power flow was solved with a network reduction, so it does not have the voltage of all buses. Solve it for the same System and without a network reduction.",
            ),
        )
    end
    if PF.get_device_control(PF.get_pf(data)) !== PF.LockedControl()
        throw(
            IS.ConflictingInputsError(
                "The power flow was solved with device control. Its solved taps and shunts can differ from the System, and the simulation builds its network from the System. Solve it with device_control = LockedControl().",
            ),
        )
    end
    return
end

const Transformers = Union{PSY.TwoWindingTransformer, PSY.ThreeWindingTransformer}

_has_base_power(component) = PSY.get_base_power(component) > 0.0
_has_base_power(transformer::Transformers) =
    all(_has_base_power, filter(PSY.get_available, PSY.get_circuits(transformer)))

"""
Throw an error for a base power that is not above zero. Without it, a load has no power and a
transformer is an open circuit.
"""
function _check_base_powers(sys::PSY.System)
    devices = _sort_by_name(PSY.get_components(PSY.get_available, PSY.StaticInjection, sys))
    models = filter(!isnothing, PSY.get_dynamic_injector.(devices))
    transformers =
        _sort_by_name(PSY.get_components(PSY.get_available, Transformers, sys))
    wrong = filter(!_has_base_power, [devices; models; transformers])
    isempty(wrong) && return
    names = join(["$(nameof(typeof(x))) $(PSY.get_name(x))" for x in wrong], ", ")
    throw(
        IS.ConflictingInputsError(
            "These components need a base power above zero: $names. Correct their base power, and the values that are in per unit of it.",
        ),
    )
end

# The simulation finds a state of a unit by its name
function _check_state_names(device::PSY.DynamicInjection)
    states = PSY.get_states(device)
    allunique(states) && return
    repeated = unique(filter(state -> count(==(state), states) > 1, states))
    parts = filter(
        part -> !isdisjoint(PSY.get_states(part), repeated),
        collect(_get_modeled_components(device)),
    )
    throw(
        IS.ConflictingInputsError(
            "In the unit $(PSY.get_name(device)), $(join(nameof.(typeof.(parts)), " and ")) have states with the same name: $(join(repeated, ", ")). The simulation finds a state by its name, so use another model for one of them.",
        ),
    )
end

"""
Throw an error when a unit has no dynamic model or a model that it cannot use, when two dynamic
models, or two states of one model, have the same name, and when a model has a reserved name.
"""
function _check_dynamic_models(sys::PSY.System)
    _check_base_powers(sys)
    models = PSY.get_dynamic_injector.(get_injectors_with_dynamics(sys))
    _check_state_names(models)
    names = PSY.get_name.(models)
    repeated = unique(filter(name -> count(==(name), names) > 1, names))
    if !isempty(repeated)
        throw(
            IS.ConflictingInputsError(
                "Two dynamic devices of different types have the same name: $(join(repeated, ", ")). The simulation finds the states of a device by its name, so rename one of them.",
            ),
        )
    end
    for device in get_injectors_with_dynamics(sys)
        _check_device_pair(device, PSY.get_dynamic_injector(device))
        _check_state_names(PSY.get_dynamic_injector(device))
    end
    without_model =
        filter(_needs_dynamic_model, collect(get_injection_without_dynamics(sys)))
    isempty(without_model) && return
    units = join(["$(nameof(typeof(d))) $(PSY.get_name(d))" for d in without_model], ", ")
    throw(
        IS.ConflictingInputsError(
            "The simulation needs a dynamic model for each available unit, and these have none: $units. Add a model with `add_component!(sys, dynamic_model, unit)`, or make the unit unavailable with `set_available!(unit, false)`.",
        ),
    )
end

"""
Warn about each dynamic model, current limiter or HVDC line that the simulation ignores.
"""
function _warn_ignored_models(sys::PSY.System)
    for device in get_injectors_with_dynamics(sys)
        _warn_unused_limiter(PSY.get_dynamic_injector(device))
    end
    _warn_offline_units(sys)
    _warn_buses_out_of_service(sys)
    _warn_hvdc_lines(sys)
    return
end

_has_flow(::PSY.TwoTerminalHVDC) = true
_has_flow(line::PSY.TwoTerminalGenericHVDCLine) =
    !iszero(PSY.get_active_power_setpoint(line, u"SU"))

# The power flow includes these lines
function _warn_hvdc_lines(sys::PSY.System)
    lines = PSY.get_components(PSY.TwoTerminalHVDC, sys) do line
        return PSY.get_available(line) && _has_flow(line)
    end
    isempty(lines) && return
    names = join(PSY.get_name.(_sort_by_name(lines)), ", ")
    @warn "The simulation has no model of HVDC lines, so it does not have the power of $names and starts away from the power flow. Set these lines to unavailable, and add their power as a load at each end."
    return
end

"""
Warn if the frequency reference or the fixed frequency of dynamic models is not the frequency of
the system.
"""
function _warn_other_frequency(sys::PSY.System)
    frequency = PSY.get_frequency(sys)
    models = [PSY.get_dynamic_injector(d) for d in get_injectors_with_dynamics(sys)]
    fixed = filter(_has_fixed_frequency, models)
    is_other(per_unit) = d -> abs(per_unit(d, frequency) - 1) > FREQUENCY_REF_TOLERANCE
    _warn_other_frequency(
        filter(is_other(_frequency_ref_pu), models),
        "frequency_ref",
        PSY.get_frequency_ref,
        frequency,
    )
    _warn_other_frequency(
        filter(is_other(_fixed_frequency_pu), fixed),
        "FixedFrequency.frequency",
        _get_fixed_frequency,
        frequency,
    )
    return
end

_has_fixed_frequency(::PSY.DynamicInjection) = false
_has_fixed_frequency(d::PSY.DynamicInverter) =
    _has_fixed_frequency(PSY.get_reference_frame_rotation(d))
_has_fixed_frequency(::PSY.ReferenceFrameRotation) = false
_has_fixed_frequency(::PSY.FixedFrequency) = true

function _warn_other_frequency(models, field, get_value, frequency)
    isempty(models) && return
    n = length(models)
    example = first(models)
    value = get_value(example)
    @warn "$n dynamic $(n == 1 ? "model has" : "models have") a `$field` other than the frequency of the System, $frequency Hz: for example, $(PSY.get_name(example)) has $value Hz. The simulation runs at the frequency of the System, and the reference of the model is $value / $frequency per unit. Build the System with the correct `frequency`, or set `$field` of the models to $frequency."
    return
end

_get_base_powers(unit::PSY.StaticInjection) =
    (PSY.get_base_power(PSY.get_dynamic_injector(unit)), PSY.get_base_power(unit))

"""
Name the dynamic models that have another base power than their units. This is valid, but it can
also be a base power that the user did not set.
"""
function _inform_other_base_powers(sys::PSY.System)
    units = filter(d -> !isapprox(_get_base_powers(d)...), get_injectors_with_dynamics(sys))
    isempty(units) && return
    names = map(units) do unit
        model_base, unit_base = _get_base_powers(unit)
        return "$(PSY.get_name(unit)) (model $model_base MVA, unit $unit_base MVA)"
    end
    @info "These dynamic models have another base power than their units: $(join(names, ", ")). The per unit values of a model are on the base power of the model."
    return
end

_needs_dynamic_model(::PSY.Source) = false
_needs_dynamic_model(::PSY.StaticInjection) = true

_check_device_pair(::PSY.StaticInjection, ::PSY.DynamicInjection) = nothing
_check_device_pair(::PSY.Source, ::Union{PSY.CSVGN1, PSY.PeriodicVariableSource}) = nothing
_check_device_pair(source::PSY.Source, model::PSY.DynamicInjection) = throw(
    IS.ConflictingInputsError(
        "Source $(PSY.get_name(source)) has a $(nameof(typeof(model))), but a Source accepts only a PeriodicVariableSource or a CSVGN1. Attach the $(nameof(typeof(model))) to a generator or a load.",
    ),
)

_warn_unused_limiter(::PSY.DynamicInjection) = nothing

# Only VoltageModeControl uses the limiter. RECurrentControlB has limits of its own.
function _warn_unused_limiter(
    device::PSY.DynamicInverter{
        <:PSY.Converter,
        <:PSY.ActivePowerControl,
        <:PSY.ReactivePowerControl,
        <:Union{PSY.CurrentModeControl, PSY.RECurrentControlB},
        <:PSY.DCSource,
        <:PSY.ReferenceFrameRotation,
        <:PSY.Filter,
        <:PSY.CurrentLimitation,
    },
)
    limiter = nameof(typeof(PSY.get_current_limitation(device)))
    inner_control = nameof(typeof(PSY.get_inner_control(device)))
    @warn "$(PSY.get_name(device)) has a $limiter, but the model of its $inner_control does not use it, so the simulation ignores it."
    return
end
