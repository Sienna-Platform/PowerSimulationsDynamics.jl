"""
The solved power flow that a simulation starts from. The `System` does not hold it.
The voltages are `(magnitude, angle)` by bus number, in per unit and radians.
The powers are `(active, reactive)` by type and name, in per unit on the base of the unit.
With `constant_power_loads`, the power flow held all loads at their rated power.
"""
struct OperatingPoint
    voltages::Dict{Int, Tuple{Float64, Float64}}
    powers::Dict{Tuple{DataType, String}, Tuple{Float64, Float64}}
    constant_power_loads::Bool
end

"""
Solve the AC power flow of `sys` and read the operating point from it.
"""
function OperatingPoint(sys::PSY.System, use_constant_power_loads::Bool = true)
    data = _make_power_flow_data(sys, use_constant_power_loads)
    if !PF.solve_power_flow!(data)
        throw(
            IS.ConflictingInputsError(
                "The power flow did not converge, so the simulation has no operating point to start from.",
            ),
        )
    end
    bus_lookup = PF.get_bus_lookup(data)
    magnitudes = PF.get_bus_magnitude(data)
    angles = PF.get_bus_angles(data)
    voltages =
        Dict(number => (magnitudes[ix, 1], angles[ix, 1]) for (number, ix) in bus_lookup)

    active_rows = PF.generator_output_rows(PF.PowerFlowGeneratorActivePower, data, sys)
    reactive_rows = PF.generator_output_rows(PF.PowerFlowGeneratorReactivePower, data, sys)
    powers = Dict{Tuple{DataType, String}, Tuple{Float64, Float64}}()
    for (T, rows) in active_rows
        active = PF.get_values(rows)
        reactive = PF.get_values(reactive_rows[T])
        for (ix, name) in enumerate(PF.get_names(rows))
            unit = PSY.get_component(T, sys, name)
            base_conversion = PSY.get_base_power(sys) / PSY.get_base_power(unit)
            powers[(T, name)] =
                (active[ix, 1] * base_conversion, reactive[ix, 1] * base_conversion)
        end
    end
    return OperatingPoint(voltages, powers, use_constant_power_loads)
end

"""
Voltage magnitude in per unit and angle in radians of `bus`.
"""
get_voltage(op::OperatingPoint, bus::PSY.ACBus) = op.voltages[PSY.get_number(bus)]

"""
Voltage magnitude in per unit at which the loads of `bus` take their rated power.
"""
get_load_V_ref(op::OperatingPoint, bus::PSY.ACBus) =
    op.constant_power_loads ? first(get_voltage(op, bus)) : 1.0

"""
Active and reactive power of `device` in per unit on its own base. A load has its rated power.
"""
get_power(op::OperatingPoint, device::T) where {T <: PSY.StaticInjection} =
    op.powers[(T, PSY.get_name(device))]

get_power(::OperatingPoint, load::PSY.ElectricLoad) =
    (PSY.get_active_power(load, u"CU"), PSY.get_reactive_power(load, u"CU"))

get_power(::OperatingPoint, load::ZIPLoads) = (
    PSY.get_constant_active_power(load, u"CU") +
    PSY.get_current_active_power(load, u"CU") +
    PSY.get_impedance_active_power(load, u"CU"),
    PSY.get_constant_reactive_power(load, u"CU") +
    PSY.get_current_reactive_power(load, u"CU") +
    PSY.get_impedance_reactive_power(load, u"CU"),
)

"""
Active and reactive power of `device` in per unit on the base of its dynamic model.
"""
function get_model_power(op::OperatingPoint, device::PSY.StaticInjection)
    model = PSY.get_dynamic_injector(device)
    return get_power(op, device) .*
           (PSY.get_base_power(device) / PSY.get_base_power(model))
end
