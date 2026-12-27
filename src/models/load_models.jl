# Voltage below which the admittance of an exponential load is constant, so that the derivative of
# its current is finite at zero voltage
const MIN_STATIC_LOAD_VOLTAGE = 1e-6

# Inverse of the voltage magnitude for the load terms `P` and `Q`, or zero if both are zero.
function _inverse_voltage(V_mag::ACCEPTED_REAL_TYPES, P::Float64, Q::Float64)
    if iszero(P) && iszero(Q)
        return zero(V_mag)
    end
    return 1.0 / V_mag
end

# Coefficient of the current of an exponential load, or zero if its `power` is zero. With an exponent
# above 1 the current goes to zero with the voltage, so the coefficient stays finite there.
function _exponential_coefficient(
    V_mag::ACCEPTED_REAL_TYPES,
    V0_mag_inv::Float64,
    power::Float64,
    exponent::Float64,
)
    if iszero(power)
        return zero(V_mag)
    elseif exponent > 1.0
        V_mag = max(V_mag, MIN_STATIC_LOAD_VOLTAGE)
    end
    return V_mag^(exponent - 2.0) * V0_mag_inv^exponent
end

"""
Model for ZIP Load model given by:

P_zip = P_power + P_current * (V / V0) + P_impedance * (V / V0)^2
Q_zip = Q_power + Q_current * (V / V0) + Q_impedance * (V / V0)^2

with V = sqrt(V_r^2 + V_i^2) and V0 the reference voltage of the loads: the voltage magnitude
from the power flow solution if the power flow holds the loads at constant power, and 1.0 otherwise

The current taken for the load is computed as:
I_zip = (P_zip + j Q_zip)^* / (V_r + j V_i)^*
I_zip = (P_zip - j Q_zip) / (V_r - j V_i)

For constant impedance it is obtained:
Iz_re = (1 / V0)^2 * (V_r * P_impedance + V_i * Q_impedance)
Iz_im = (1 / V0)^2 * (V_i * P_impedance - V_r * Q_impedance)

For constant current it is obtained:
Ii_re = (1 / V0) * ( (V_r * P_current + V_i * Q_current) / V )
Ii_im = (1 / V0) * ( (V_i * P_current - V_r * Q_current) / V )

For constant power it is obtained:
Ip_re =  (V_r * P_power + V_i * Q_power) / V^2
Ip_im =  (V_i * P_power - V_r * Q_power) / V^2

Model for Exponential Load model given by:

P_exp = P0 * (V / V0)^α
Q_exp = Q0 * (V / V0)^β

The current taken for the load is computed as:
I_exp = (P_exp + j Q_exp)^* / (V_r + j V_i)^*
I_exp = (P_exp - j Q_exp) / (V_r - j V_i)

It results:
Ir_exp = V_r * P0 * (V^(α - 2) / V0^α) + V_i * Q0 * (V^(β - 2)/ V0^β)
Ii_im  = V_i * P0 * (V^(α - 2) / V0^α) - V_r * Q0 * (V^(β - 2)/ V0^β)

A power with an exponent above 1 is that of a constant impedance below 1e-6 per unit, so the current
and its derivative are finite at zero voltage.

"""
function mdl_zip_load!(
    voltage_r::T,
    voltage_i::T,
    current_r::AbstractArray{T},
    current_i::AbstractArray{T},
    wrapper::StaticLoadWrapper,
) where {T <: ACCEPTED_REAL_TYPES}
    # Read the reference voltage
    V0_mag_inv = 1.0 / get_V_ref(wrapper)
    V0_mag_sq_inv = V0_mag_inv^2

    V_mag = sqrt(voltage_r^2 + voltage_i^2)

    # Load device parameters
    P_power = get_P_power(wrapper)
    P_current = get_P_current(wrapper)
    P_impedance = get_P_impedance(wrapper)
    Q_power = get_Q_power(wrapper)
    Q_current = get_Q_current(wrapper)
    Q_impedance = get_Q_impedance(wrapper)
    exp_params = get_exp_params(wrapper)
    Ir_exp = zero(T)
    Ii_exp = zero(T)

    # Compute ZIP currents
    Iz_re = V0_mag_sq_inv * (voltage_r * P_impedance + voltage_i * Q_impedance)
    Iz_im = V0_mag_sq_inv * (voltage_i * P_impedance - voltage_r * Q_impedance)

    # Without these terms, the current is also defined at zero voltage.
    V_mag_inv = _inverse_voltage(V_mag, P_current, Q_current)
    Ii_re = V0_mag_inv * V_mag_inv * (voltage_r * P_current + voltage_i * Q_current)
    Ii_im = V0_mag_inv * V_mag_inv * (voltage_i * P_current - voltage_r * Q_current)

    V_mag_sq_inv = _inverse_voltage(V_mag, P_power, Q_power)^2
    Ip_re = V_mag_sq_inv * (voltage_r * P_power + voltage_i * Q_power)
    Ip_im = V_mag_sq_inv * (voltage_i * P_power - voltage_r * Q_power)

    # Compute Exponential Currents
    if !isempty(exp_params)
        for tuple in exp_params
            P0 = tuple.P_exp
            α = tuple.P_coeff
            Q0 = tuple.Q_exp
            β = tuple.Q_coeff

            # Compute Auxiliary terms
            V_coeff_active = _exponential_coefficient(V_mag, V0_mag_inv, P0, α)
            V_coeff_reactive = _exponential_coefficient(V_mag, V0_mag_inv, Q0, β)

            # Compute currents
            Ir_exp += voltage_r * P0 * V_coeff_active + voltage_i * Q0 * V_coeff_reactive
            Ii_exp += voltage_i * P0 * V_coeff_active - voltage_r * Q0 * V_coeff_reactive
        end
    end

    # Update current
    current_r[1] += -(Iz_re + Ii_re + Ip_re + Ir_exp) #in system pu flowing out
    current_i[1] += -(Iz_im + Ii_im + Ip_im + Ii_exp) #in system pu flowing out

    return
end
