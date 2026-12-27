"""
Frequency-reference mode that keeps system frequency fixed at 1.0 p.u.

Use this mode when the network frequency should not track a dynamic device
state during simulation.
"""
struct ConstantFrequency end

"""
Frequency-reference mode that tracks the frequency state at the reference bus.

If a dynamic injector at the slack bus provides a compatible frequency state,
that state is used as the network frequency reference. With several of them, the one with the
largest base power is the reference, and the first name decides between equal ones.

An infinite source, `Source` or `PeriodicVariableSource`, has constant frequency. A system with
one at any bus uses [`ConstantFrequency`](@ref) instead.
"""
struct ReferenceBus end

"""
Frequency-reference mode that uses the speed of the center of inertia: the mean of the speeds of the
connected units, with the weights ``H S``, as in [`get_coi_frequency_series`](@ref).

The frame follows the network after the trip of any unit. After a split there is one frame for all
the islands, and after the trip of the last unit with inertia the frame has constant speed.

A system with an infinite source at any bus, or without a unit with inertia, uses
[`ConstantFrequency`](@ref) instead. A droop and an oscillator have no inertia in their data.
"""
struct CenterOfInertia end

const FrequencyReference = Union{ConstantFrequency, ReferenceBus, CenterOfInertia}

# One speed in the center of inertia: `x[ix] + offset`
struct FrameSpeed
    ix::Int
    offset::Float64
    inertia::Float64
    connection_status::Base.RefValue{Float64}
end

"""
The speed of the center of inertia, as the algebraic state `ix`
"""
struct InertiaCenter
    ix::Int
    speeds::Vector{FrameSpeed}
end

_is_infinite_source(::StaticWrapper) = false
_is_infinite_source(::DynamicWrapper) = false
_is_infinite_source(::StaticWrapper{PSY.Source}) = true
_is_infinite_source(::DynamicWrapper{PSY.PeriodicVariableSource}) = true

# Index of the speed of a machine or of a grid-forming inverter, or `nothing` without such a state.
# A model can return 0 to ask for a frame at constant speed.
_get_frequency_state(wrapper::DynamicWrapper) =
    get(get_global_index(wrapper), :ω, get(get_global_index(wrapper), :ω_oc, nothing))

# Index and offset of a state of `_inertias` for the center of inertia: the speed in per unit is
# `x[index] + offset`. The speed `nothing` is not a state, and without a method it does not count.
_get_frame_speed(wrapper::DynamicWrapper, state::Symbol) =
    (get_global_index(wrapper)[state], 0.0)
_get_frame_speed(::DynamicWrapper, ::Nothing) = nothing

function _get_frame_speeds(wrapper::DynamicWrapper)
    speeds = FrameSpeed[]
    for (state, H) in _inertias(get_device(wrapper))
        speed = _get_frame_speed(wrapper, state)
        isnothing(speed) && continue
        inertia = H * PSY.get_base_power(wrapper)
        inertia > 0.0 &&
            push!(speeds, FrameSpeed(speed..., inertia, wrapper.connection_status))
    end
    return speeds
end

_has_infinite_source(dynamic_injection_data, static_injection_data) =
    any(_is_infinite_source, static_injection_data) ||
    any(_is_infinite_source, dynamic_injection_data)

_make_inertia_center(::Union{ConstantFrequency, ReferenceBus}, ix, dynamic, static) =
    nothing

"""
The center of inertia with its state at `ix`, or `nothing` for a frame at constant speed.
"""
function _make_inertia_center(
    ::CenterOfInertia,
    ix::Int,
    dynamic_injection_data::Vector,
    static_injection_data::Vector,
)
    if _has_infinite_source(dynamic_injection_data, static_injection_data)
        @info "The system has an infinite source. The frequency reference model will change to ConstantFrequency"
        return nothing
    end
    speeds = mapreduce(_get_frame_speeds, vcat, dynamic_injection_data; init = FrameSpeed[])
    if isempty(speeds)
        @info "The system has no unit with inertia. The frequency reference model will change to ConstantFrequency"
        return nothing
    end
    return InertiaCenter(ix, speeds)
end

_get_connected_inertia(speed::FrameSpeed) = speed.inertia * speed.connection_status[]
_get_connected_inertia(center::InertiaCenter) =
    sum(_get_connected_inertia, center.speeds)

"""
Speed of the center of inertia at the state `x`, or 1.0 without a connected unit.
"""
function _get_center_speed(center::InertiaCenter, x::AbstractVector{T}) where {T}
    total = _get_connected_inertia(center)
    iszero(total) && return one(T)
    mean = zero(T)
    for speed in center.speeds
        # The states of a tripped unit are not a speed.
        inertia = _get_connected_inertia(speed)
        iszero(inertia) || (mean += inertia / total * (x[speed.ix] + speed.offset))
    end
    return mean
end

_is_at_reference_bus(wrapper) = get_bus_category(wrapper) == SLACKBus

# Without its state, the center of inertia is a frame at constant speed.
function get_frequency_reference!(
    ::Union{Type{ConstantFrequency}, Type{CenterOfInertia}},
    dynamic_injection_data::Vector,
    static_injection_data::Vector,
)
    if !any(_is_at_reference_bus, static_injection_data) &&
       !any(_is_at_reference_bus, dynamic_injection_data)
        throw(
            IS.ConflictingInputsError(
                "ConstantFrequency model requires at least one generation unit at the Bus ACBusTypes.REF",
            ),
        )
    end
    return 0
end

function get_frequency_reference!(
    ::Type{ReferenceBus},
    dynamic_injection_data::Vector,
    static_injection_data::Vector,
)
    constant_frame() = get_frequency_reference!(
        ConstantFrequency,
        dynamic_injection_data,
        static_injection_data,
    )
    # The voltage of a source stands still only in a frame at constant speed.
    if _has_infinite_source(dynamic_injection_data, static_injection_data)
        @info "The system has an infinite source. The frequency reference model will change to ConstantFrequency"
        return constant_frame()
    end
    at_reference = filter(_is_at_reference_bus, dynamic_injection_data)
    if isempty(at_reference)
        throw(
            IS.ConflictingInputsError(
                "ReferenceBus model requires at least one bus of type ACBusTypes.REF with a DynamicInjection or Source device connected to it",
            ),
        )
    end
    candidates = filter(!isnothing ∘ _get_frequency_state, at_reference)
    if isempty(candidates)
        throw(
            IS.ConflictingInputsError(
                "ReferenceBus model requires a unit with a frequency state at the bus of type ACBusTypes.REF, and $(join(PSY.get_name.(at_reference), ", ")) has none. Use ConstantFrequency, or set another bus as reference.",
            ),
        )
    end
    # Base powers are in MVA. The name decides between units of equal size.
    sort!(candidates; by = x -> (-PSY.get_base_power(x), PSY.get_name(x)))
    reference = first(candidates)
    state = _get_frequency_state(reference)
    if iszero(state)
        @info "$(PSY.get_name(reference)) at the reference bus has no frequency state. The frequency reference model will change to ConstantFrequency"
        return constant_frame()
    end
    return state
end
