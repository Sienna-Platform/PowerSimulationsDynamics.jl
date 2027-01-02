# By default all combinations are valid, if a combination of parameters can't be modeled
# needs to be added here to dispatch on the invalid dynamic component types.

is_valid(::PSY.SimplifiedSingleCageInductionMachine) = nothing
is_valid(::PSY.PeriodicVariableSource) = nothing
is_valid(::PSY.SingleCageInductionMachine) = nothing
is_valid(::PSY.ActiveConstantPowerLoad) = nothing
is_valid(::PSY.DynamicExponentialLoad) = nothing
is_valid(::PSY.CSVGN1) = nothing

# Error for the data of a machine that its model does not support
_check_machine_data(::PSY.SynchronousMachineDynamics, name) = nothing

function _check_machine_data(
    machine::Union{PSY.MarconatoMachine, PSY.SimpleMarconatoMachine},
    name,
)
    T_AA, Td0_p = PSY.get_T_AA(machine), PSY.get_Td0_p(machine)
    if T_AA >= Td0_p
        error(
            "Device $name: $(nameof(typeof(machine))) has T_AA = $T_AA and Td0_p = $Td0_p. Its field current needs a T_AA smaller than Td0_p.",
        )
    end
    return
end

# Error for the data of an exciter that its model does not support
_check_exciter_data(::PSY.ExcitationSystemDynamics, name) = nothing

function _check_exciter_data(avr::PSY.EXPIC1, name)
    if PSY.get_Ta_2(avr) > 0.0 && PSY.get_Ta_4(avr) > 0.0
        error(
            "Device $name: EXPIC1 has Ta_2 = $(PSY.get_Ta_2(avr)) and Ta_4 = $(PSY.get_Ta_4(avr)), but its data type has one state for the two lags. One of them must be zero.",
        )
    end
    return
end

function _check_exciter_data(avr::PSY.EX4VSA, name)
    # With `d = 0` the limiter can turn on and off without end, and with a positive `K2` it raises
    # the excitation
    for (field, value) in (("d", PSY.get_d(avr)), ("K2", PSY.get_K2(avr)))
        value >= 0.0 &&
            error("Device $name: EX4VSA has $field = $value, and it must be negative.")
    end
    f, Spar = PSY.get_f(avr), PSY.get_Spar(avr)
    if min(f, Spar) < 0.0 || f == Spar == 0.0
        error(
            "Device $name: EX4VSA has f = $f and Spar = $Spar. The timer of its limiter runs up with the rate f + Spar (Ifd - Iflim), so none can be negative and one must be positive.",
        )
    end
    oel_min, oel_max = PSY.get_Oel_lim(avr)
    if !(oel_min < 0.0 < oel_max)
        error(
            "Device $name: EX4VSA has Oel_lim = ($oel_min, $oel_max). The timer of its limiter starts at the lower limit, and the limiter acts above zero, so the limits need Oel_min < 0 < Oel_max.",
        )
    end
    if PSY.get_K1(avr) != 0.0
        @warn "Device $name: EX4VSA has K1 = $(PSY.get_K1(avr)), and the model does not use it."
    end
    return
end

function _check_exciter_data(avr::PSY.ST8C, name)
    flag = PSY.get_SW1_Flag(avr)
    0 <= flag <= 2 || error(
        "Device $name: ST8C has SW1_Flag = $flag. It must be 1 for the source from the terminal, or 2 for the constant one.",
    )
    if flag == 0
        @warn "Device $name: ST8C has SW1_Flag = 0, and the simulation uses the source from the terminal, as for 1. The model defines only 1 and 2, so set 1 or 2."
    end
    return
end

# Error for the data of a stabilizer that its model does not support
_check_stabilizer_data(::PSY.PowerSystemStabilizerDynamics, name) = nothing

function _check_stabilizer_data(pss::PSY.STAB1, name)
    PSY.get_T(pss) > 0.0 ||
        error("Device $name: STAB1 has T = $(PSY.get_T(pss)), and its washout needs T > 0.")
    return
end

# Fields of the lead-lag blocks, as pairs of the lead and the lag
_get_lead_lag_fields(::PSY.PSS2A) = ((:T1, :T2), (:T3, :T4))
_get_lead_lag_fields(::PSY.PSS2B) = ((:T1, :T2), (:T3, :T4), (:T10, :T11))
_get_lead_lag_fields(::PSY.PSS2C) = ((:T1, :T2), (:T3, :T4), (:T10, :T11), (:T12, :T13))

function _check_stabilizer_data(pss::Union{PSY.PSS2A, PSY.PSS2B, PSY.PSS2C}, name)
    type = nameof(typeof(pss))
    for (lead, lag) in _get_lead_lag_fields(pss)
        T_lead, T_lag = getproperty(pss, lead), getproperty(pss, lag)
        if iszero(T_lag) && !iszero(T_lead)
            error(
                "Device $name: $type has $lag = 0 with $lead = $T_lead. A lead needs its lag. Set both to zero to bypass the block.",
            )
        end
    end
    M, N, T8 = PSY.get_M_rtf(pss), PSY.get_N_rtf(pss), PSY.get_T8(pss)
    if iszero(M) && N > 0 && !iszero(T8)
        @warn "Device $name: $type has M_rtf = 0, which bypasses the ramp tracking filter. The model does not use N_rtf = $N and T8 = $T8."
    end
    return
end

# The measured frequency jumps with the angle of the voltage, so it has no derivative.
function _check_stabilizer_data(pss::PSY.IEEEST, name)
    lags = (PSY.get_A1(pss), PSY.get_A2(pss), PSY.get_A3(pss), PSY.get_A4(pss))
    if _measures_frequency(pss) && PSY.get_A5(pss) > 0.0 && all(iszero, lags)
        error(
            "Device $name: the IEEEST has A5 = $(PSY.get_A5(pss)) without a lag, and cannot take the derivative of the bus frequency (input code 2) at an event. Give a value above zero to A1 or A3, or set A5 to zero.",
        )
    end
    return
end

function is_valid(device::PSY.DynamicGenerator)
    name = PSY.get_name(device)
    _check_exciter_data(PSY.get_excitation_system_dynamics(device), name)
    _check_machine_data(PSY.get_synchronous_machine_dynamics(device), name)
    _check_stabilizer_data(PSY.get_power_system_stabilizer_dynamics(device), name)
    return
end

function is_valid(
    ::PSY.DynamicGenerator{
        PSY.BaseMachine,
        <:PSY.Shaft,
        PSY.AVRFixed,
        <:PSY.TurbineGovernorDynamics,
        PSY.PSSFixed,
    },
)
    return nothing
end

function is_valid(
    device::PSY.DynamicGenerator{PSY.BaseMachine, S, A, TG, P},
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    error("Device $(PSY.get_name(device)) uses a BaseMachine model with an AVR $A")
    return
end

# Active and reactive power controls with a common model. A new control is valid by default.
_works_with(::PSY.ActivePowerControl, ::PSY.ReactivePowerControl) = true
_works_with(
    ::Union{
        PSY.VirtualInertia,
        PSY.ActivePowerDroop,
        PSY.ActiveVirtualOscillator,
        PSY.ActivePowerPI,
        PSY.ActiveRenewableControllerAB,
    },
    ::Union{
        PSY.ReactivePowerDroop,
        PSY.ReactiveVirtualOscillator,
        PSY.ReactivePowerPI,
        PSY.ReactiveRenewableControllerAB,
    },
) = false
_works_with(
    ::Union{PSY.VirtualInertia, PSY.ActivePowerDroop},
    ::PSY.ReactivePowerDroop,
) = true
_works_with(::PSY.ActiveVirtualOscillator, ::PSY.ReactiveVirtualOscillator) = true
_works_with(::PSY.ActivePowerPI, ::PSY.ReactivePowerPI) = true
_works_with(::PSY.ActiveRenewableControllerAB, ::PSY.ReactiveRenewableControllerAB) = true
_works_with(::PSY.ActiveOuterBESSController, ::PSY.ReactiveOuterBESSController) = true

# References of the outer control that the inner control needs. A new control is valid by default.
_gives_references(::PSY.ActivePowerControl, ::PSY.InnerControl) = true
_gives_references(
    ::Union{PSY.VirtualInertia, PSY.ActivePowerDroop, PSY.ActiveVirtualOscillator},
    ::Union{PSY.CurrentModeControl, PSY.RECurrentControlB},
) = false
# The reactive current of the PI control has the opposite sign of the one of RECurrentControlB.
_gives_references(
    ::PSY.ActivePowerPI,
    ::Union{PSY.VoltageModeControl, PSY.RECurrentControlB},
) = false
_gives_references(
    ::PSY.ActiveRenewableControllerAB,
    ::Union{PSY.VoltageModeControl, PSY.CurrentModeControl},
) = false

_takes_commands(::PSY.Converter, ::PSY.InnerControl) = true
_takes_commands(::PSY.AverageConverter, ::PSY.RECurrentControlB) = false
_takes_commands(
    ::Union{
        PSY.RenewableEnergyConverterTypeA,
        PSY.RenewableEnergyVoltageConverterTypeA,
        PSY.RenewableEnergyConverterTypeC,
    },
    ::Union{PSY.VoltageModeControl, PSY.CurrentModeControl},
) = false

# A current behind an RLFilter needs the source impedance of its converter.
_has_filter_model(::PSY.Converter, ::PSY.Filter) = true
_has_filter_model(::PSY.Converter, ::PSY.LCFilter) = false
_has_filter_model(
    ::Union{PSY.AverageConverter, PSY.RenewableEnergyVoltageConverterTypeA},
    ::PSY.RLFilter,
) = false

# Error for the data of a part of an inverter that its model does not support
_check_inverter_data(::Any, ::PSY.DynamicInverter) = nothing

function is_valid(device::PSY.DynamicInverter)
    name = PSY.get_name(device)
    outer = PSY.get_active_power_control(device)
    reactive = PSY.get_reactive_power_control(device)
    inner = PSY.get_inner_control(device)
    converter = PSY.get_converter(device)
    _works_with(outer, reactive) || error(
        "Device $name: the active power control $(nameof(typeof(outer))) does not work with the reactive power control $(nameof(typeof(reactive))).",
    )
    _gives_references(outer, inner) || error(
        "Device $name: the outer control $(nameof(typeof(outer))) does not give the references that the inner control $(nameof(typeof(inner))) needs.",
    )
    _takes_commands(converter, inner) || error(
        "Device $name: the converter $(nameof(typeof(converter))) does not take the commands of the inner control $(nameof(typeof(inner))).",
    )
    filter = PSY.get_filter(device)
    _has_filter_model(converter, filter) || error(
        "Device $name: the converter $(nameof(typeof(converter))) does not have a model with the filter $(nameof(typeof(filter))). Use an LCLFilter.",
    )
    foreach(part -> _check_inverter_data(part, device), _get_modeled_components(device))
    return
end

function _check_inverter_data(
    outer::OuterControl{
        PSY.ActiveRenewableControllerAB,
        PSY.ReactiveRenewableControllerAB,
    },
    device::PSY.DynamicInverter,
)
    name, reactive = PSY.get_name(device), get_reactive_power_control(outer)
    active = get_active_power_control(outer)
    _check_plant_flag(active, reactive, name)
    _check_power_factor_flags(reactive, PSY.get_inner_control(device), name)
    PSY.get_Plant_Flag(active) || return
    T_fv = PSY.get_T_fv(reactive)
    T_fv > 0.0 ||
        !_uses_plant(reactive) ||
        error("Device $name: T_fv = $T_fv of its plant control must be above zero.")
    _warn_plant_data(active, name)
    return
end

function _check_power_factor_flags(reactive, inner, name)
    PSY.get_PF_Flag(reactive) && _has_voltage_reference(reactive, inner) || return
    throw(
        IS.ConflictingInputsError(
            "Device $name: it has PF_Flag = true and Q_Flag = true with V_Flag = false, so a power factor would give a voltage reference. Use V_Flag = true or Q_Flag = false.",
        ),
    )
end

# Data of the plant control REPC_A that act the wrong way or have no effect in the simulation
function _warn_plant_data(active, name)
    if PSY.get_Freq_Flag(active)
        for (gain, value, wrong) in (
            ("D_dn", PSY.get_D_dn(active), "raises its power at a high"),
            ("D_up", PSY.get_D_up(active), "lowers its power at a low"),
        )
            value < 0.0 &&
                @warn "Device $name: $gain = $value of its plant control is below zero, so the unit $wrong frequency. Use zero or a positive value."
        end
    end
    return
end

_has_remote_measurement(::Any, ::Int) = false
_has_remote_measurement(
    control::Union{PlantActiveControl, PlantReactiveControl},
    bus::Int,
) =
    _uses_plant(control) && !(
        PSY.get_bus_control(control) in (0, bus) &&
        iszero(PSY.get_from_branch_control(control)) &&
        iszero(PSY.get_to_branch_control(control))
    )

# The plant control REPC_A measures at the bus of its unit only.
_warn_remote_measurement(::PSY.StaticInjection, ::PSY.DynamicInjection) = nothing
function _warn_remote_measurement(device::PSY.StaticInjection, unit::PSY.DynamicInverter)
    bus = PSY.get_number(PSY.get_bus(device))
    outer = get_outer_control(unit)
    any(
        control -> _has_remote_measurement(control, bus),
        (get_active_power_control(outer), get_reactive_power_control(outer)),
    ) || return
    @warn "Device $(PSY.get_name(unit)): the data of its plant control has a remote bus or a monitored branch, which the simulation does not support. The plant control uses the voltage and the power of the unit at its bus $bus."
    return
end

# PowerSystems has no states for the lag of the power order without the frequency control.
function is_valid(device::PSY.AggregateDistributedGenerationA)
    if PSY.get_Freq_Flag(device)
        has_droop = !(iszero(PSY.get_D_dn(device)) && iszero(PSY.get_D_up(device)))
        has_droop && PSY.get_Trf(device) <= 0.0 &&
            error(
                "Device $(PSY.get_name(device)): `Trf` = $(PSY.get_Trf(device)), and the measurement of the frequency with `Freq_Flag = 1` needs a time constant above zero.",
            )
        return
    end
    Tpord = PSY.get_Tpord(device)
    dP_lim = PSY.get_dP_lim(device)
    P_lim = PSY.get_P_lim(device)
    ignored = String[]
    iszero(Tpord) || push!(ignored, "`Tpord` = $Tpord")
    any(isfinite, dP_lim) && push!(ignored, "`dP_lim` = $dP_lim")
    any(isfinite, P_lim) && push!(ignored, "`P_lim` = $P_lim")
    isempty(ignored) ||
        @warn "Device $(PSY.get_name(device)): with `Freq_Flag = 0`, the simulation ignores $(join(ignored, ", ", " and ")). They act only when `P_ref` changes, or when it is outside `P_lim`."
    return
end

# Both outer controls have the flag and gains of the plant control.
function _check_plant_flag(active, reactive, name)
    PSY.get_Plant_Flag(active) == PSY.get_Plant_Flag(reactive) || throw(
        IS.ConflictingInputsError(
            "Device $name: Plant_Flag is $(PSY.get_Plant_Flag(active)) in its $(nameof(typeof(active))) and $(PSY.get_Plant_Flag(reactive)) in its $(nameof(typeof(reactive))). Use the same value.",
        ),
    )
    PSY.get_Plant_Flag(active) || return
    gains = (
        PSY.get_K_pg(active),
        PSY.get_K_ig(active),
        PSY.get_K_p(reactive),
        PSY.get_K_i(reactive),
    )
    all(iszero, gains) &&
        @warn "Device $name: K_pg, K_ig, K_p and K_i of its plant control are zero, so the plant control holds its output. Use Plant_Flag = false for a unit without a plant control."
    return
end

# The control of REEC_D divides by these values. A power factor replaces its reactive part.
function _check_plant_control(active, reactive, name)
    _check_plant_flag(active, reactive, name)
    PSY.get_Plant_Flag(active) || return
    for (is_used, control, limit, getters) in (
        (
            PSY.get_Freq_Flag(active),
            active,
            "fe_lim",
            (PSY.get_K_ig, PSY.get_T_p, PSY.get_T_g),
        ),
        (
            !PSY.get_PF_Flag(reactive),
            reactive,
            "e_lim",
            (PSY.get_K_i, PSY.get_T_fltr, PSY.get_T_fv),
        ),
    )
        is_used || continue
        for getter in getters
            value = getter(control)
            advice = if getter == first(getters)
                " For a plant control without this part, set it to 1.0 and $limit to (min = 0.0, max = 0.0), which holds the output."
            else
                ""
            end
            value > 0.0 || throw(
                IS.ConflictingInputsError(
                    "Device $name: $(chopprefix(string(nameof(getter)), "get_")) = $value of its plant control must be above zero.$advice",
                ),
            )
        end
    end
    _warn_plant_data(active, name)
    return
end

function _check_bess_inner_control(inner::PSY.RECurrentControlB, name)
    PSY.get_Q_Flag(inner) || return
    throw(
        IS.ConflictingInputsError(
            "Device $name: the battery plant control needs Q_Flag = false in its RECurrentControlB. With Q_Flag = true, the current control follows a voltage reference that this plant control does not give.",
        ),
    )
end

_check_bess_inner_control(inner::PSY.InnerControl, name) = throw(
    IS.ConflictingInputsError(
        "Device $name: the battery plant control needs a RECurrentControlB. A $(nameof(typeof(inner))) takes other signals.",
    ),
)

_check_bess_frequency(::PSY.ReferenceFrameRotation, FL_P, name) = nothing

function _check_bess_frequency(::PSY.FixedFrequency, FL_P, name)
    iszero(FL_P) && return
    throw(
        IS.ConflictingInputsError(
            "Device $name: the battery plant control with FL_P = $FL_P acts on the frequency that the inverter measures, and a FixedFrequency does not measure it. Use a PLL, such as KauraPLL or ReducedOrderPLL.",
        ),
    )
end

function _check_inverter_data(
    outer_control::BESSOuterControl,
    device::PSY.DynamicInverter,
)
    name = PSY.get_name(device)
    active = get_active_power_control(outer_control)
    _check_bess_inner_control(PSY.get_inner_control(device), name)
    _check_bess_frequency(
        PSY.get_reference_frame_rotation(device),
        PSY.get_FL_P(active),
        name,
    )
    # `P_lim` also limits the changes of the power, and `dP_lim` must let the reference rest.
    for (limits, (low, high)) in
        (("P_lim", PSY.get_P_lim(active)), ("dP_lim", PSY.get_dP_lim(active)))
        low <= 0.0 <= high || throw(
            IS.ConflictingInputsError(
                "Device $name: the limits $limits = ($low, $high) of the battery plant control must contain zero.",
            ),
        )
    end
    return
end

_command_limit(control::PSY.RECurrentControlD) = PSY.get_I_max(control)

# These controls work only with their own pair.
const PairedActiveControl = Union{
    PSY.ActiveRenewableControllerAD,
    PSY.ActiveOuterBESSController,
    PSY.ActiveGridFormingControllerA,
    PSY.ActiveGridFormingControllerB,
}
const PairedReactiveControl = Union{
    PSY.ReactiveRenewableControllerAD,
    PSY.ReactiveOuterBESSController,
    PSY.ReactiveGridFormingControllerA,
    PSY.ReactiveGridFormingControllerB,
}

_works_with(::PSY.ActiveRenewableControllerAD, ::PSY.ReactiveRenewableControllerAD) = true

_works_with(::PSY.ActiveGridFormingControllerA, ::PSY.ReactiveGridFormingControllerA) = true

_works_with(::PSY.ActiveGridFormingControllerB, ::PSY.ReactiveGridFormingControllerB) = true

_works_with(::PairedActiveControl, ::PSY.ReactivePowerControl) = false

_works_with(::PSY.ActivePowerControl, ::PairedReactiveControl) = false

_works_with(::PairedActiveControl, ::PairedReactiveControl) = false

_gives_references(::PSY.ActiveRenewableControllerAD, ::PSY.RECurrentControlD) = true

# These controls give a voltage, so they also work with VoltageModeControl.
_gives_references(
    ::Union{PSY.ActiveGridFormingControllerA, PSY.ActiveGridFormingControllerB},
    ::PSY.VoltageModeControl,
) = true

_gives_references(
    ::PSY.ActiveGridFormingControllerA,
    ::PSY.GridFormingVoltageControllerA,
) = true

_gives_references(
    ::PSY.ActiveGridFormingControllerB,
    ::PSY.GridFormingVoltageControllerB,
) = true

# Controls that take references only from their own pair
const PairedInnerControl = Union{
    PSY.RECurrentControlD,
    PSY.GridFormingVoltageControllerA,
    PSY.GridFormingVoltageControllerB,
}
const PairedReferences = Union{
    PSY.ActiveRenewableControllerAD,
    PSY.ActiveGridFormingControllerA,
    PSY.ActiveGridFormingControllerB,
}

_gives_references(::PairedReferences, ::PSY.InnerControl) = false

_gives_references(::PSY.ActivePowerControl, ::PairedInnerControl) = false

_gives_references(::PairedReferences, ::PairedInnerControl) = false

function _check_inverter_data(outer::RECDOuterControl, device::PSY.DynamicInverter)
    name = PSY.get_name(device)
    inner = PSY.get_inner_control(device)
    control = get_reactive_power_control(outer)
    _check_plant_control(get_active_power_control(outer), control, name)
    PSY.get_P_Flag(get_active_power_control(outer)) && throw(
        IS.ConflictingInputsError(
            "Device $name: P_Flag = true of its ActiveRenewableControllerAD needs the speed of a wind turbine, and an inverter does not have it. Use P_Flag = false.",
        ),
    )
    _check_power_factor_flags(control, inner, name)
    PSY.get_V_Flag(control) &&
        !PSY.get_Q_Flag(inner) &&
        throw(
            IS.ConflictingInputsError(
                "Device $name: V_Flag = true of its ReactiveRenewableControllerAD has no effect with Q_Flag = false of its RECurrentControlD, and its integrator would drift: set V_Flag = false, which is the same model.",
            ),
        )
    return
end

# PowerSystems does not check the range for a part of an inverter.
function _check_charge_limit(control, name)
    0.0 <= PSY.get_Ke(control) <= 1.0 || throw(
        IS.ConflictingInputsError(
            "Device $name: Ke = $(PSY.get_Ke(control)) of its $(nameof(typeof(control))) must be between 0 and 1.",
        ),
    )
    return
end

_check_inverter_data(control::PSY.RECurrentControlB, device::PSY.DynamicInverter) =
    _check_charge_limit(control, PSY.get_name(device))

function _check_inverter_data(control::PSY.RECurrentControlD, device::PSY.DynamicInverter)
    name = PSY.get_name(device)
    _check_charge_limit(control, name)
    min(PSY.get_T_hld2(control), PSY.get_T_blk(control)) < 0.0 && throw(
        IS.ConflictingInputsError(
            "Device $name: T_hld2 and T_blk of its RECurrentControlD must not be negative.",
        ),
    )
    iszero(PSY.get_T_rv(control)) &&
        _has_sides(control) &&
        throw(
            IS.ConflictingInputsError(
                "Device $name: its RECurrentControlD has T_rv = 0. The current that the voltage dip logic and the block change would then step the voltage that they measure. Use T_rv > 0.",
            ),
        )
    for table in (PSY.get_VDL_q(control), PSY.get_VDL_p(control))
        issorted(table; by = point -> point.x, lt = <=) || throw(
            IS.ConflictingInputsError(
                "Device $name: the voltages of a VDL table of its RECurrentControlD must increase from each point to the next one.",
            ),
        )
    end
    any(point -> point.y < 0.0, PSY.get_VDL_p(control)) && throw(
        IS.ConflictingInputsError(
            "Device $name: the table VDL_p of its RECurrentControlD has a current below zero. The limit of the active current must not be negative.",
        ),
    )
    return
end

_source_impedance(filter::PSY.RLFilter) = complex(PSY.get_rf(filter), PSY.get_lf(filter))

_check_source_impedance(::PSY.Filter, converter, name) = throw(
    IS.ConflictingInputsError(
        "Device $name: the converter $(nameof(typeof(converter))) needs an RLFilter, which holds its source impedance.",
    ),
)

function _check_source_impedance(filter::PSY.RLFilter, converter, name)
    iszero(_source_impedance(filter)) || return
    throw(
        IS.ConflictingInputsError(
            "Device $name: the converter $(nameof(typeof(converter))) needs a source impedance above zero in its RLFilter.",
        ),
    )
end

# Current limit of an electrical control that has one
_command_limit(::PSY.InnerControl) = 0.0

_command_limit(control::PSY.RECurrentControlB) = PSY.get_I_max(control)

function _check_inverter_data(
    converter::PSY.RenewableEnergyConverterTypeC,
    device::PSY.DynamicInverter,
)
    name = PSY.get_name(device)
    _check_source_impedance(PSY.get_filter(device), converter, name)
    for (field, limits) in
        (("w_lim", PSY.get_w_lim(converter)), ("Iqr_lims", PSY.get_Iqr_lims(converter)))
        limits.min <= 0.0 <= limits.max || throw(
            IS.ConflictingInputsError(
                "Device $name: $field = $limits of its RenewableEnergyConverterTypeC must have a minimum of zero or less and a maximum of zero or more.",
            ),
        )
    end
    I_max, limit = PSY.get_I_max(converter), _command_limit(PSY.get_inner_control(device))
    I_max < limit &&
        @warn "Device $name: I_max = $I_max of its RenewableEnergyConverterTypeC is below I_max = $limit of its electrical control. The WECC memo asks for consistent values, and the current can swing slowly at the limit."
    return
end

function _check_inverter_data(
    converter::PSY.GridFormingConverter,
    device::PSY.DynamicInverter,
)
    name, filter = PSY.get_name(device), PSY.get_filter(device)
    _check_source_impedance(filter, converter, name)
    PSY.get_lf(filter) > 0.0 || throw(
        IS.ConflictingInputsError(
            "Device $name: the converter GridFormingConverter needs a reactance `lf` above zero in its RLFilter.",
        ),
    )
    return
end

const GridFormingVoltageControl =
    Union{PSY.GridFormingVoltageControllerA, PSY.GridFormingVoltageControllerB}

_takes_commands(::PSY.GridFormingConverter, ::GridFormingVoltageControl) = true

_takes_commands(::PSY.GridFormingConverter, ::PSY.InnerControl) = false

_takes_commands(::PSY.Converter, ::GridFormingVoltageControl) = false

_label(device) = "$(nameof(typeof(device))) $(PSY.get_name(device))"

function _check_parameter(device, is_right::Bool, text)
    is_right && return
    throw(IS.ConflictingInputsError("$(_label(device)) needs $text."))
end

_check_limits_around_zero(device, name, limits) = _check_parameter(
    device,
    limits.min < 0.0 < limits.max,
    "limits `$name` below and above zero",
)

_is_pll(::PSY.ReferenceFrameRotation) = true
_is_pll(::PSY.FixedFrequency) = false

function _check_inverter_data(outer::GridFormingOuterControlB, device::PSY.DynamicInverter)
    active, reactive = get_active_power_control(outer), get_reactive_power_control(outer)
    require(is_right, text) = _check_parameter(device, is_right, text)
    require(PSY.get_H(active) > 0.0, "an inertia constant `H` above zero")
    require(
        !PSY.get_FFlag(active) || PSY.get_mp(active) > 0.0,
        "a droop gain `mp` above zero",
    )
    require(PSY.get_wD(active) >= 0.0, "a corner `wD` of zero or more")
    _check_limits_around_zero(device, "dw_lim", PSY.get_dw_lim(active))
    require(
        !PSY.get_wFlag(active) || _is_pll(PSY.get_reference_frame_rotation(device)),
        "a phase-locked loop with `wFlag = true`",
    )
    require(
        !PSY.get_VdrpFlag(reactive) || _measures_current(PSY.get_inner_control(device)),
        "a GridFormingVoltageControllerB with `VdrpFlag = true`",
    )
    if iszero(PSY.get_wD(active)) && !iszero(PSY.get_D2(active))
        @warn "$(_label(device)) has `wD = 0`, so `D2` is a permanent damping, and it changes the droop."
    end
    return
end

_measures_current(::PSY.InnerControl) = false
_measures_current(::PSY.GridFormingVoltageControllerB) = true

function _check_inverter_data(pll::PSY.LimitedPLL, device::PSY.DynamicInverter)
    _check_parameter(device, PSY.get_kp_pll(pll) > 0.0, "a gain `kp_pll` above zero")
    _check_limits_around_zero(device, "dw_lim", PSY.get_dw_lim(pll))
    return
end

_is_limited_pll(::PSY.ReferenceFrameRotation) = false
_is_limited_pll(::PSY.LimitedPLL) = true

function _check_inverter_data(
    control::PSY.GridFormingVoltageControllerB,
    device::PSY.DynamicInverter,
)
    require(is_right, text) = _check_parameter(device, is_right, text)
    require(_is_limited_pll(PSY.get_reference_frame_rotation(device)), "a LimitedPLL")
    X, ImaxSS = _reactance(device), PSY.get_ImaxSS(control)
    require(X * ImaxSS <= 1.0, "a current limit `ImaxSS` up to `1 / lf`")
    ImaxF = PSY.get_ImaxF(PSY.get_converter(device))
    require(iszero(ImaxF) || ImaxSS <= ImaxF, "a current limit `ImaxSS` up to `ImaxF`")
    require(0.0 <= PSY.get_kf(control) <= 1.0, "a factor `kf` between 0 and 1")
    require(0.0 <= PSY.get_Ke(control) <= 1.0, "a factor `Ke` between 0 and 1")
    require(PSY.get_kiv(control) > 0.0, "a gain `kiv` above zero")
    require(PSY.get_kI(control) > 0.0, "a gain `kI` above zero")
    if iszero(PSY.get_kf(control))
        @warn "$(_label(device)) has `kf = 0`, and the simulation uses 1."
    end
    for (name, T) in (("TIf", PSY.get_TIf(control)), ("TVf", PSY.get_TVf(control)))
        T < MIN_LIMIT_FILTER_TIME &&
            @warn "$(_label(device)) has `$name = $T`, and the simulation uses $MIN_LIMIT_FILTER_TIME s. The limits need a delay."
    end
    return
end
