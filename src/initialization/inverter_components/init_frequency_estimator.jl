function initialize_frequency_estimator!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, IC, DC, PSY.KauraPLL, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    Vr_filter = inner_vars[Vr_filter_var]
    Vi_filter = inner_vars[Vi_filter_var]

    #Get parameters

    #Get initial guess
    θ0_pll = atan(Vi_filter, Vr_filter)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.KauraPLL)

    #Update guess of PLL states
    pll_states = @view device_states[local_ix]
    pll_states[1] = hypot(Vr_filter, Vi_filter)
    pll_states[2] = 0.0
    pll_states[3] = 0.0
    pll_states[4] = θ0_pll

    #Update guess of frequency estimator
    inner_vars[ω_freq_estimator_var] = get_ω_ref(dynamic_device)
    inner_vars[θ_freq_estimator_var] = θ0_pll
end

function initialize_frequency_estimator!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, IC, DC, PSY.ReducedOrderPLL, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    Vr_filter = inner_vars[Vr_filter_var]
    Vi_filter = inner_vars[Vi_filter_var]

    #Get parameters

    #Get initial guess
    θ0_pll = atan(Vi_filter, Vr_filter)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.ReducedOrderPLL)

    #Update guess of PLL states
    pll_states = @view device_states[local_ix]
    pll_states[1] = 0.0
    pll_states[2] = 0.0
    pll_states[3] = θ0_pll

    #Update guess of frequency estimator
    inner_vars[ω_freq_estimator_var] = get_ω_ref(dynamic_device)
    inner_vars[θ_freq_estimator_var] = θ0_pll
    return
end

function initialize_frequency_estimator!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, IC, DC, PSY.FixedFrequency, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Get parameters
    pll_control = PSY.get_reference_frame_rotation(dynamic_device)
    frequency = PSY.get_frequency(pll_control) / get_system_base_frequency(dynamic_device)

    #Update guess of frequency estimator
    inner_vars[ω_freq_estimator_var] = frequency
    return
end
