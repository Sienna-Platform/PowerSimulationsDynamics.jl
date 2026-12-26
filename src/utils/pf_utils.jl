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

_get_total_admittance(shunt::PSY.SwitchedAdmittance) =
    PSY.get_Y(shunt) + sum(PSY.get_initial_status(shunt) .* PSY.get_Y_increase(shunt))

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

function solve_and_save_powerflow!(pf, system, use_constant_power_loads_in_pf)
    if !use_constant_power_loads_in_pf
        converged = PF.solve_and_store_power_flow!(pf, system)
    else
        converged = false
        PSY.with_units_base(system, PSY.UnitSystem.SYSTEM_BASE) do
            data = PF.PowerFlowData(pf, system)
            _transform_load_data_to_constant_power!(data)
            _restore_switched_admittances!(data, system)

            converged = PF.solve_power_flow!(data)

            if converged
                PF.write_power_flow_solution!(
                    system,
                    pf,
                    data,
                    PF.DEFAULT_NR_MAX_ITER,
                )
                @debug(
                    "PowerFlow solve converged, the results have been stored in the system"
                )
            else
                @error("The power flow solver returned convergence = $converged")
            end
        end
    end
    return converged
end

"""
Active and reactive power of the static device, in per unit of the base power of its dynamic model
"""
function get_start_power(static::PSY.StaticInjection, dynamic_device)
    base_conversion = PSY.get_base_power(static) / PSY.get_base_power(dynamic_device)
    return PSY.get_active_power(static) * base_conversion,
    PSY.get_reactive_power(static) * base_conversion
end

function get_total_q(l::PSY.StandardLoad)
    return PSY.get_constant_reactive_power(l) + PSY.get_current_reactive_power(l) +
           PSY.get_impedance_reactive_power(l)
end

function get_total_p(l::PSY.StandardLoad)
    return PSY.get_constant_active_power(l) + PSY.get_current_active_power(l) +
           PSY.get_impedance_active_power(l)
end
