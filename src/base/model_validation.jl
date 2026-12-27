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
    T_fv = PSY.get_T_fv(reactive)
    T_fv > 0.0 ||
        error("Device $name: T_fv = $T_fv of its plant control must be above zero.")
    _warn_plant_data(get_active_power_control(outer), reactive, name)
    return
end

# Data of the plant control REPC_A that act the wrong way or have no effect in the simulation
function _warn_plant_data(active, reactive, name)
    if PSY.get_Freq_Flag(active)
        for (gain, value, wrong) in (
            ("D_dn", PSY.get_D_dn(active), "raises its power at a high"),
            ("D_up", PSY.get_D_up(active), "lowers its power at a low"),
        )
            value < 0.0 &&
                @warn "Device $name: $gain = $value of its plant control is below zero, so the unit $wrong frequency. Use zero or a positive value."
        end
    end
    PSY.get_V_frz(reactive) > 0.0 &&
        @warn "Device $name: the simulation ignores V_frz = $(PSY.get_V_frz(reactive)) of its plant control."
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

# PowerSystems has these fields, and the models do not use them: without an error the results
# would be wrong.
_check_data_without_model(::PSY.DynamicInjection) = nothing

function _check_data_without_model(device::PSY.DynamicGenerator)
    _refuse_data(device, "R_comp", !iszero(PSY.get_R_comp(device)))
    _refuse_data(device, "X_comp", !iszero(PSY.get_X_comp(device)))
    return
end

function _check_data_without_model(device::PSY.DynamicInverter)
    _check_data_without_model(device, PSY.get_active_power_control(device))
    _check_data_without_model(device, PSY.get_reactive_power_control(device))
    _check_data_without_model(device, PSY.get_inner_control(device))
    return
end

_check_data_without_model(::PSY.DynamicInverter, ::PSY.DynamicInverterComponent) = nothing

_check_data_without_model(
    device::PSY.DynamicInverter,
    control::Union{PSY.ActiveRenewableControllerAB, PSY.ReactiveRenewableControllerAB},
) = _refuse_data(device, "Plant_Flag", !PSY.get_Plant_Flag(control))

_check_data_without_model(device::PSY.DynamicInverter, control::PSY.RECurrentControlB) =
    _refuse_data(device, "Ke", !iszero(PSY.get_Ke(control)))

function _refuse_data(device, field, is_used::Bool)
    is_used || return
    throw(
        IS.ConflictingInputsError(
            "Device $(PSY.get_name(device)) uses the field `$field`, which has no model in this version.",
        ),
    )
end
