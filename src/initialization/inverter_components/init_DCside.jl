function initialize_DCside!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, IC, PSY.FixedDCSource, P, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Update inner_vars
    inner_vars[Vdc_var] = PSY.get_voltage(PSY.get_dc_source(dynamic_device))
    return
end
