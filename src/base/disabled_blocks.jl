"""
States of a block that the data of the component turns off, each with the data that does it. They
have no place in the simulation. The equations and the start of the component use `LocalStates`.
"""
_get_disabled_blocks(::PSY.DynamicComponent) = Pair{Symbol, String}[]
_get_disabled_blocks(device::PSY.DynamicInjection) = reduce(
    vcat,
    [_get_disabled_blocks(part) for part in _get_modeled_components(device)];
    init = Pair{Symbol, String}[],
)

# Each entry has a state and the data that turns its block off at zero
_select_disabled(blocks) =
    [state => "$name = 0" for (state, (name, value)) in blocks if iszero(value)]

_get_disabled_blocks(pss::PSY.STAB1) =
    _select_disabled((:x_p2 => ("T3", PSY.get_T3(pss)), :x_p3 => ("T4", PSY.get_T4(pss))))

function _get_disabled_blocks(pss::Union{PSY.PSS2A, PSY.PSS2B, PSY.PSS2C})
    order = PSY.get_M_rtf(pss) * PSY.get_N_rtf(pss)
    blocks = _select_disabled((
        :x_p2 => ("Tw2", PSY.get_Tw2(pss)),
        :x_p3 => ("T6", PSY.get_T6(pss)),
        :x_p5 => ("Tw4", PSY.get_Tw4(pss)),
        :x_p6 => ("T7", PSY.get_T7(pss)),
        _get_output_lags(pss)...,
    ))
    # The ramp tracking filter has eight states in the data
    filter_states = [Symbol(:x_p, 6 + i) => "M_rtf * N_rtf = $order" for i in 1:8]
    return [blocks; filter_states[(order + 1):end]; _get_missing_blocks(pss)]
end

_get_output_lags(pss::PSY.PSS2A) =
    (:x_p15 => ("T2", PSY.get_T2(pss)), :x_p16 => ("T4", PSY.get_T4(pss)))
_get_output_lags(pss::PSY.PSS2B) = (
    :x_p15 => ("T2", PSY.get_T2(pss)),
    :x_p16 => ("T4", PSY.get_T4(pss)),
    :x_p17 => ("T11", PSY.get_T11(pss)),
)
_get_output_lags(pss::PSY.PSS2C) = (
    :x_p15 => ("T2", PSY.get_T2(pss)),
    :x_p16 => ("T4", PSY.get_T4(pss)),
    :x_p17 => ("T11", PSY.get_T11(pss)),
    :x_p18 => ("T13", PSY.get_T13(pss)),
)

_get_missing_blocks(::Union{PSY.PSS2A, PSY.PSS2B}) = Pair{Symbol, String}[]
# TODO: the washout of the compensated frequency
_get_missing_blocks(::PSY.PSS2C) =
    [:x_p19 => "the model has no washout of the compensated frequency"]

_get_disabled_blocks(avr::PSY.ESAC8B) =
    _select_disabled((:x_i => ("Ki", PSY.get_Ki(avr)),))
_get_disabled_blocks(avr::PSY.ESST4B) = _select_disabled((
    :Vr1 => ("K_ir", PSY.get_K_ir(avr)),
    :Vm => ("K_im", PSY.get_K_im(avr)),
))
_get_disabled_blocks(avr::PSY.ESST4C) = _select_disabled((
    :Vr => ("K_ir", PSY.get_K_ir(avr)),
    :Vm => ("K_im", PSY.get_K_im(avr)),
))
_get_disabled_blocks(avr::PSY.ESAC7C) = _select_disabled((
    :Vr => ("K_ir", PSY.get_K_ir(avr)),
    :Va => ("K_ia", PSY.get_K_ia(avr)),
))
_get_disabled_blocks(avr::PSY.REXS) = _select_disabled((
    :Vi => ("K_vi", PSY.get_K_vi(avr)),
    :If => ("K_ii", PSY.get_K_ii(avr)),
))
_get_disabled_blocks(tg::GeneralGovernor) =
    _select_disabled((:x_g7 => ("Ki_mw", PSY.get_Ki_mw(tg)),))

function _explain_missing_state(device::PSY.DynamicInjection, state::Symbol)
    for (disabled, reason) in _get_disabled_blocks(device)
        disabled == state && return " The block of $state is disabled: $reason."
    end
    return ""
end

"""
States or rates of one component, by their position in its data. A state of a disabled block has
the index zero: it reads as zero, and it takes no other value.
"""
struct LocalStates{T, V <: AbstractVector{T}} <: AbstractVector{T}
    values::V
    index::Vector{Int}
end

Base.size(states::LocalStates) = size(states.index)
Base.IndexStyle(::Type{<:LocalStates}) = IndexLinear()

function Base.getindex(states::LocalStates{T}, i::Int) where {T}
    ix = states.index[i]
    return iszero(ix) ? zero(T) : states.values[ix]
end

function Base.setindex!(states::LocalStates, value, i::Int)
    ix = states.index[i]
    if iszero(ix)
        abs(value) > BOUNDS_TOLERANCE && _error_disabled_state(i, value)
    else
        states.values[ix] = value
    end
    return states
end

@noinline _error_disabled_state(i, value) = error(
    "State $i of a stabilizer, exciter or governor belongs to a disabled block, so it cannot have the value $(ForwardDiff.value(value)). If the data of the block changed after the build, make a new `Simulation`.",
)
