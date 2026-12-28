function initialize_filter!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, IC, DC, P, PSY.LCLFilter, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #PowerFlow Data
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)
    Ir_filter = real(I)
    Ii_filter = imag(I)

    #Get Parameters
    filter = PSY.get_filter(dynamic_device)
    lf = PSY.get_lf(filter)
    rf = PSY.get_rf(filter)
    cf = PSY.get_cf(filter)
    lg = PSY.get_lg(filter)
    rg = PSY.get_rg(filter)

    #Set parameters
    ω_sys = get_ω_ref(dynamic_device)

    #To solve Vr_cnv, Vi_cnv, Ir_cnv, Ii_cnv, Vr_filter, Vi_filter
    V_filter = V + (rg + ω_sys * lg * 1im) * I
    I_cnv = I + ω_sys * cf * 1im * V_filter
    V_cnv = V_filter + (rf + ω_sys * lf * 1im) * I_cnv
    #Update terminal voltages
    inner_vars[Vr_inv_var] = V_R
    inner_vars[Vi_inv_var] = V_I
    #Update Converter voltages
    inner_vars[Vr_cnv_var] = real(V_cnv)
    inner_vars[Vi_cnv_var] = imag(V_cnv)
    inner_vars[Ir_cnv_var] = real(I_cnv)
    inner_vars[Ii_cnv_var] = imag(I_cnv)
    #Update filter voltages
    inner_vars[Vr_filter_var] = real(V_filter)
    inner_vars[Vi_filter_var] = imag(V_filter)
    #Update filter currents
    inner_vars[Ir_filter_var] = Ir_filter
    inner_vars[Ii_filter_var] = Ii_filter
    inner_vars[Ir_inv_var] = Ir_filter
    inner_vars[Ii_inv_var] = Ii_filter
    #Update states
    filter_ix = get_local_state_ix(dynamic_device, PSY.LCLFilter)
    filter_states = @view device_states[filter_ix]
    filter_states[1] = real(I_cnv) #Ir_cnv
    filter_states[2] = imag(I_cnv) #Ii_cnv
    filter_states[3] = real(V_filter) #Vr_filter
    filter_states[4] = imag(V_filter) #Vi_filter
    filter_states[5] = Ir_filter
    filter_states[6] = Ii_filter
    return
end

# Current in the parallel source impedance of the converter
_source_current(converter::PSY.Converter, V_cnv) =
    V_cnv / (PSY.get_R_source(converter) + PSY.get_X_source(converter) * 1im)

function initialize_filter!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, IC, DC, P, PSY.RLFilter, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #PowerFlow Data
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    # Doesn't match PSS/e initialization because PTI doesn't use the conjugate.
    I = conj(S0 / V)
    # PSS/e names I_R as Ip. But is calculated as P/Vt
    I_R = real(I)
    # PSS/e names I_I as Iq. But is calculated as Q/Vt
    I_I = imag(I)

    #Get Parameters
    filt = PSY.get_filter(dynamic_device)
    rf = PSY.get_rf(filt)
    lf = PSY.get_lf(filt)

    #Update terminal voltages
    inner_vars[Vr_inv_var] = V_R
    inner_vars[Vi_inv_var] = V_I
    #Update filter currents (output of converter)
    inner_vars[Ir_inv_var] = I_R
    inner_vars[Ii_inv_var] = I_I

    #Update converter currents
    V_cnv = V + (rf + lf * 1im) * I
    I_aux = _source_current(PSY.get_converter(dynamic_device), V_cnv)
    I_cnv = I + I_aux

    #Update converter currents and voltages
    inner_vars[Vr_cnv_var] = real(V_cnv)
    inner_vars[Vi_cnv_var] = imag(V_cnv)
    # The controls and the converter measure the terminal voltage.
    inner_vars[Vr_filter_var] = V_R
    inner_vars[Vi_filter_var] = V_I
    inner_vars[Ir_cnv_var] = real(I_cnv)
    inner_vars[Ii_cnv_var] = imag(I_cnv)
    inner_vars[Ir_filter_var] = real(I_cnv)
    inner_vars[Ii_filter_var] = imag(I_cnv)
    return
end

_source_current(
    ::Union{PSY.RenewableEnergyConverterTypeC, PSY.GridFormingConverter},
    V_cnv,
) = zero(V_cnv)
