function _transform_load_data_to_constant_power!(data::PF.PowerFlowData)
    total_active_power =
        data.bus_active_power_withdrawals .+
        data.bus_active_power_constant_current_withdrawals .+
        data.bus_active_power_constant_impedance_withdrawals
    total_reactive_power =
        data.bus_reactive_power_withdrawals .+
        data.bus_reactive_power_constant_current_withdrawals .+
        data.bus_reactive_power_constant_impedance_withdrawals
    data.bus_active_power_withdrawals .= total_active_power
    data.bus_reactive_power_withdrawals .= total_reactive_power
    data.bus_active_power_constant_current_withdrawals .= 0.0
    data.bus_active_power_constant_impedance_withdrawals .= 0.0
    data.bus_reactive_power_constant_current_withdrawals .= 0.0
    data.bus_reactive_power_constant_impedance_withdrawals .= 0.0
    return
end

# PowerFlows gives the active and reactive power of the shunt at 1 per unit.
_get_total_admittance(shunt::PSY.SwitchedAdmittance) =
    conj(complex(PF._switched_admittance_withdrawal(shunt)...))

# PowerFlows has a switched shunt as a constant impedance load, with its power at 1 per unit
function _restore_switched_admittances!(data::PF.PowerFlowData, sys::PSY.System)
    lookup = PF.get_bus_lookup(data)
    for shunt in PSY.get_available_components(PSY.SwitchedAdmittance, sys)
        ix = lookup[PSY.get_number(PSY.get_bus(shunt))]
        Y = _get_total_admittance(shunt)
        data.bus_active_power_withdrawals[ix, :] .-= real(Y)
        data.bus_reactive_power_withdrawals[ix, :] .+= imag(Y)
        data.bus_active_power_constant_impedance_withdrawals[ix, :] .+= real(Y)
        data.bus_reactive_power_constant_impedance_withdrawals[ix, :] .-= imag(Y)
    end
    return
end

function _make_power_flow_data(sys::PSY.System, use_constant_power_loads::Bool)
    # The default solver on macOS does not always give the same last bit.
    solution_parameters = PF.SolutionParameters(; linear_solver = "KLU")
    pf = PF.ACPowerFlow{PF.TrustRegionACPowerFlow}(; solution_parameters)
    use_constant_power_loads || return PF.PowerFlowData(pf, sys)
    _warn_constant_power_loads(sys)
    data = PF.PowerFlowData(pf, _with_supported_exponents(sys))
    _transform_load_data_to_constant_power!(data)
    _restore_switched_admittances!(data, sys)
    return data
end

_has_supported_exponents(load::PSY.ExponentialLoad) =
    PSY.get_alpha(load) in (0.0, 1.0, 2.0) && PSY.get_beta(load) in (0.0, 1.0, 2.0)

# PowerFlows refuses other exponents, and an exponent has no effect at constant power.
function _with_supported_exponents(sys::PSY.System)
    all(_has_supported_exponents, PSY.get_components(PSY.ExponentialLoad, sys)) &&
        return sys
    copied_sys = deepcopy(sys)
    for load in PSY.get_components(PSY.ExponentialLoad, copied_sys)
        PSY.set_alpha!(load, 0.0)
        PSY.set_beta!(load, 0.0)
    end
    return copied_sys
end

_depends_on_voltage(::PSY.ElectricLoad) = false
_depends_on_voltage(load::PSY.ExponentialLoad) =
    !iszero(PSY.get_alpha(load)) || !iszero(PSY.get_beta(load))
_depends_on_voltage(load::ZIPLoads) = any(
    !iszero,
    (
        PSY.get_current_active_power(load, u"CU"),
        PSY.get_current_reactive_power(load, u"CU"),
        PSY.get_impedance_active_power(load, u"CU"),
        PSY.get_impedance_reactive_power(load, u"CU"),
    ),
)

function _warn_constant_power_loads(sys::PSY.System)
    loads = PSY.get_components(PSY.ElectricLoad, sys) do load
        return PSY.get_available(load) && _depends_on_voltage(load)
    end
    isempty(loads) && return
    @warn "The power flow holds the loads that depend on the voltage at constant power: $(join(PSY.get_name.(loads), ", ")). The dynamics start from this power at the solved voltage, and use the model of each load. To use the load models in the power flow too, build the Simulation with `use_constant_power_loads_in_pf = false`."
    return
end

_has_power_flow_model(::PSY.ElectricLoad) = true
_has_power_flow_model(load::PSY.ExponentialLoad) = _has_supported_exponents(load)

function _check_load_models(sys::PSY.System)
    loads = PSY.get_components(PSY.ElectricLoad, sys) do load
        return PSY.get_available(load) && !(
            isnothing(PSY.get_dynamic_injector(load)) && _has_power_flow_model(load)
        )
    end
    isempty(loads) && return
    throw(
        IS.ConflictingInputsError(
            "The power flow has no model of the loads $(join(PSY.get_name.(loads), ", ")): it has no dynamic models, and it supports only the exponents 0, 1 and 2 of an ExponentialLoad. Use `use_constant_power_loads_in_pf = true`.",
        ),
    )
end
