"""
Frequency-reference mode that keeps system frequency fixed at 1.0 p.u.

Use this mode when the network frequency should not track a dynamic device
state during simulation.
"""
struct ConstantFrequency end

"""
Frequency-reference mode that tracks the frequency state at the reference bus.

If a dynamic injector at the slack bus provides a compatible frequency state,
that state is used as the network frequency reference.

An infinite source, `Source` or `PeriodicVariableSource`, has constant frequency. A system with
one at any bus uses [`ConstantFrequency`](@ref) instead.
"""
struct ReferenceBus end

_is_infinite_source(::StaticWrapper) = false
_is_infinite_source(::DynamicWrapper) = false
_is_infinite_source(::StaticWrapper{PSY.Source}) = true
_is_infinite_source(::DynamicWrapper{PSY.PeriodicVariableSource}) = true

function _get_frequency_state(d::DynamicWrapper{T}) where {T <: PSY.DynamicGenerator}
    return get_global_index(d)[:ω]
end

function _get_frequency_state(d::DynamicWrapper{T}) where {T <: PSY.DynamicInverter}
    return get_global_index(d)[:ω_oc]
end

_has_droop(control) = !iszero(PSY.get_D_dn(control)) || !iszero(PSY.get_D_up(control))

# Devices with a control that takes `ω_sys` as the measured frequency of the network
_measures_frame_speed(::PSY.DynamicInjection) = false
_measures_frame_speed(dera::PSY.AggregateDistributedGenerationA) =
    PSY.get_Freq_Flag(dera) == 1 && _has_droop(dera)
_measures_frame_speed(generator::PSY.DynamicGenerator) =
    _measures_frame_speed(PSY.get_power_system_stabilizer_dynamics(generator))
_measures_frame_speed(inverter::PSY.DynamicInverter) =
    _measures_frame_speed(PSY.get_active_power_control(inverter))
_measures_frame_speed(::PSY.PowerSystemStabilizerDynamics) = false
_measures_frame_speed(pss::PSY.IEEEST) = PSY.get_input_code(pss) == 2
_measures_frame_speed(pss::Union{PSY.PSS2A, PSY.PSS2B, PSY.PSS2C}) =
    PSY.get_input_code_1(pss) == 2 || PSY.get_input_code_2(pss) == 2
_measures_frame_speed(::PSY.ActivePowerControl) = false
_measures_frame_speed(control::PSY.ActiveRenewableControllerAB) =
    PSY.get_Freq_Flag(control) == 1 && _has_droop(control)

function get_frequency_reference!(
    ::Type{ConstantFrequency},
    dynamic_injection_data::Vector,
    static_injection_data::Vector,
)
    ref_devices = filter(x -> get_bus_category(x) == SLACKBus, static_injection_data)
    if length(ref_devices) < 1
        dyn_devices = filter(x -> get_bus_category(x) == SLACKBus, dynamic_injection_data)
        if length(dyn_devices) < 1
            throw(
                IS.ConflictingInputsError(
                    "ConstantFrequency model requires at least one generation unit at the Bus ACBusTypes.REF",
                ),
            )
        end
    end
    measuring = filter(_measures_frame_speed ∘ get_device, dynamic_injection_data)
    if !isempty(measuring)
        @warn "The reference frame has constant frequency, and these devices use its frequency as their measured frequency: $(join(PSY.get_name.(measuring), ", ")). They do not respond to a change of the frequency."
    end
    return 0
end

function get_frequency_reference!(
    ::Type{ReferenceBus},
    dynamic_injection_data::Vector,
    static_injection_data::Vector,
)
    # The voltage of a source stands still only in a frame at constant speed.
    if any(_is_infinite_source, static_injection_data) ||
       any(_is_infinite_source, dynamic_injection_data)
        @info "The system has an infinite source. The frequency reference model will change to ConstantFrequency"
        return get_frequency_reference!(
            ConstantFrequency,
            dynamic_injection_data,
            static_injection_data,
        )
    end
    ref_devices = filter(x -> get_bus_category(x) == SLACKBus, dynamic_injection_data)
    if length(ref_devices) > 1
        ref_devices = filter(
            x ->
                (haskey(get_global_index(x), :ω_oc) || haskey(get_global_index(x), :ω)),
            ref_devices,
        )
        if isempty(ref_devices)
            throw(
                IS.ConflictingInputsError(
                    "ReferenceBus model requires at least one generator with frequency controls.",
                ),
            )
        end
        ref_devices = sort(ref_devices; by = x -> PSY.get_base_power(x))
    elseif length(ref_devices) < 1
        throw(
            IS.ConflictingInputsError(
                "ReferenceBus model requires at least one bus of type ACBusTypes.REF with a DynamicInjection or Source device connected to it",
            ),
        )
    end
    return _get_frequency_state(first(ref_devices))
end
