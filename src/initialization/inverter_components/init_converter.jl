# This converter measures the voltage of its bus. An LCLFilter gives another voltage, and `atan` gives
# an angle between -π and π.
function _check_filter_angle(static::PSY.StaticInjection, θ, bus_angle)
    isapprox(θ, bus_angle) || throw(
        IS.ConflictingInputsError(
            "Device $(PSY.get_name(static)): its RenewableEnergyConverterTypeA starts at a voltage angle of $θ rad, and its bus has $bus_angle rad. Use an RLFilter, and a power flow with the angle of this bus between -π and π.",
        ),
    )
    return
end

# LVPL is the upper limit of the active current of a REGCA converter
function _check_active_current(dynamic_device, converter, V_t, Ip)
    iszero(PSY.get_Lvpl_sw(converter)) && return
    LVPL = get_LVPL_gain(
        V_t,
        PSY.get_Zerox(converter),
        PSY.get_Brkpt(converter),
        PSY.get_Lvpl1(converter),
    )
    check_start_limits(dynamic_device, "active current of the converter", Ip, (-Inf, LVPL))
    return
end

function initialize_converter!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{PSY.AverageConverter, AP, RP, IC, DC, P, F, L},
    },
    inner_vars::AbstractVector,
) where {
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
} end

function initialize_converter!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{PSY.RenewableEnergyConverterTypeA, AP, RP, IC, DC, P, F, L},
    },
    inner_vars::AbstractVector,
) where {
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Get inner vars
    V_R = inner_vars[Vr_filter_var]
    V_I = inner_vars[Vi_filter_var]
    θ = atan(V_I, V_R)
    bus = PSY.get_bus(static)
    _, bus_angle = get_voltage(op, bus)
    _check_filter_angle(static, θ, bus_angle)
    V_t = sqrt(V_R^2 + V_I^2)
    Iq_external = inner_vars[Ii_cnv_var]
    Ip_external = inner_vars[Ir_cnv_var]
    #Reference Transformation
    Ip = Ip_external * cos(-θ) - Iq_external * sin(-θ)
    Iq = Ip_external * sin(-θ) + Iq_external * cos(-θ)
    converter = PSY.get_converter(dynamic_device)
    Io_lim = PSY.get_Io_lim(converter)
    Vo_lim = PSY.get_Vo_lim(converter)

    # Lv_pnt0 is unused in the initialization
    _, Lv_pnt1 = PSY.get_Lv_pnts(converter)

    if (Iq < Io_lim) || (V_t > Vo_lim) || (V_t < Lv_pnt1)
        @error(
            "Power flow solution outside of inverter limits $(PSY.get_name(static)). Update parameters."
        )
    end

    _check_active_current(dynamic_device, converter, V_t, Ip)

    #Update converter states
    converter_ix = get_local_state_ix(dynamic_device, PSY.RenewableEnergyConverterTypeA)
    converter_states = @view device_states[converter_ix]
    converter_states[1] = Ip #Ip_cnv
    converter_states[2] = -Iq #Iq_cnv
    converter_states[3] = V_t #Vmeas

    #Update entry to converter currents (inner currents)
    inner_vars[Id_ic_var] = Ip
    # Multiplied by -1 because PSS/e doesn't do a conjugate.
    inner_vars[Iq_ic_var] = -Iq
    return
end

function initialize_converter!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            PSY.RenewableEnergyVoltageConverterTypeA,
            AP,
            RP,
            IC,
            DC,
            P,
            F,
            L,
        },
    },
    inner_vars::AbstractVector,
) where {
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Get inner vars
    Vr_filter = inner_vars[Vr_filter_var]
    Vi_filter = inner_vars[Vi_filter_var]
    θ = atan(Vi_filter, Vr_filter)
    V_t = sqrt(Vr_filter^2 + Vi_filter^2)
    Iq_external = inner_vars[Ii_cnv_var]
    Ip_external = inner_vars[Ir_cnv_var]
    #Reference Transformation
    Ip = Ip_external * cos(-θ) - Iq_external * sin(-θ)
    Iq = Ip_external * sin(-θ) + Iq_external * cos(-θ)
    converter = PSY.get_converter(dynamic_device)
    Io_lim = PSY.get_Io_lim(converter)
    Vo_lim = PSY.get_Vo_lim(converter)

    # Lv_pnt0 is unused in the initialization
    _, Lv_pnt1 = PSY.get_Lv_pnts(converter)

    if (Iq < Io_lim) || (V_t > Vo_lim) || (V_t < Lv_pnt1)
        @error(
            "Power flow solution outside of inverter limits $(PSY.get_name(static)). Update parameters."
        )
    end

    _check_active_current(dynamic_device, converter, V_t, Ip)

    #Update converter states
    converter_ix =
        get_local_state_ix(dynamic_device, PSY.RenewableEnergyVoltageConverterTypeA)
    converter_states = @view device_states[converter_ix]
    converter_states[1] = Ip #Ip_cnv
    converter_states[2] = -Iq #Iq_cnv
    converter_states[3] = V_t #Vmeas

    #Update entry to converter currents (inner currents)
    inner_vars[Id_ic_var] = Ip
    # Multiplied by -1 because PSS/e doesn't do a conjugate.
    inner_vars[Iq_ic_var] = -Iq
    return
end

function initialize_converter!(
    device_states,
    ::PSY.StaticInjection,
    ::OperatingPoint,
    dynamic_device::DynamicWrapper{<:REGCInverter},
    inner_vars::AbstractVector,
)
    converter = PSY.get_converter(dynamic_device)
    Z = _source_impedance(PSY.get_filter(dynamic_device))
    V0 = complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var])
    I0 = complex(inner_vars[Ir_cnv_var], inner_vars[Ii_cnv_var])
    Vm, δ = abs(V0), angle(V0)
    I = I0 * cis(-δ)
    E = Vm + Z * I
    check_start_limits(
        dynamic_device,
        "current of its RenewableEnergyConverterTypeC",
        abs(I),
        (0.0, PSY.get_I_max(converter)),
    )
    check_start_limits(
        dynamic_device,
        "terminal voltage of its RenewableEnergyConverterTypeC",
        Vm,
        (PSY.get_V_frz(converter), Inf),
    )

    start = Dict(
        :Vmeas => Vm,
        :ξ_Ip => real(I),
        :ξ_Iq => -imag(I),
        :Ed => real(E),
        :Eq => imag(E),
        :ξ_pll => 0.0,
        :δ_pll => δ,
        :Ip => real(I),
        :Iq => -imag(I),
        :Ip_rl => PSY.get_Rate_Flag(converter) ? real(I) * Vm : real(I),
        :Iq_rl => -imag(I),
    )
    local_ix = get_local_state_ix(dynamic_device, PSY.RenewableEnergyConverterTypeC)
    device_states[local_ix] .= getindex.(Ref(start), PSY.get_states(converter))
    inner_vars[Id_ic_var] = real(I)
    inner_vars[Iq_ic_var] = -imag(I)
    return
end
