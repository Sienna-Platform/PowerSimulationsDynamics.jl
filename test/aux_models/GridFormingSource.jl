# Parts that REGFM_A1 and REGFM_B1 share: a voltage source behind an impedance, with an algebraic
# current limit, and a controller with limits. Each model has the getters that they call.

using PowerSimulationsDynamics:
    DynamicWrapper, SimulationInputs, SimulationResults, OperatingPoint, ACCEPTED_REAL_TYPES

include(joinpath(@__DIR__, "control_blocks.jl"))

# Half width of the band around `ImaxF` where the limit is smooth, as a share of `ImaxF`
const CURRENT_LIMIT_BAND = 1e-3

# The limit cuts the magnitude of the current and keeps its angle. Zero means no limit.
# In the band the slope goes from 1 to 0, so a solver can follow a current that moves across it.
function _output_current(device, E, δ, V_R, V_I)
    R, X, I_max = get_Re(device), get_XL(device), get_ImaxF(device)
    ΔV_R = E * cos(δ) - V_R
    ΔV_I = E * sin(δ) - V_I
    Z2 = R^2 + X^2
    I_R = (R * ΔV_R + X * ΔV_I) / Z2
    I_I = (R * ΔV_I - X * ΔV_R) / Z2
    I2 = I_R^2 + I_I^2
    I_low, I_high = (1 - CURRENT_LIMIT_BAND) * I_max, (1 + CURRENT_LIMIT_BAND) * I_max
    (iszero(I_max) || I2 <= I_low^2) && return I_R, I_I
    I = sqrt(I2)
    I_band = min(I, I_high)
    ratio = (I_band - (I_band - I_low)^2 / (2 * (I_high - I_low))) / I
    return ratio * I_R, ratio * I_I
end

_label(device) = "$(nameof(typeof(device))) $(PSY.get_name(device))"

function _check_parameter(device, is_right::Bool, text)
    is_right && return
    throw(IS.ConflictingInputsError("$(_label(device)) needs $text."))
end

_check_coupling_reactance(device) = _check_parameter(
    device,
    get_XL(device) > 0.0,
    "a coupling reactance `XL` above zero",
)

function _check_initial_value(device, quantity, value, limits, unit = "pu")
    tolerance = PSID.BOUNDS_TOLERANCE
    limits.min - tolerance <= value <= limits.max + tolerance && return
    throw(
        IS.ConflictingInputsError(
            "$(_label(device)) starts with $quantity = $value $unit, outside its limits ($(limits.min), $(limits.max)). Check the power flow or the parameters.",
        ),
    )
end

# The initialization has no limit in its equations, so a start must be below the band.
function _check_initial_current(device, I)
    I_start = (1 - CURRENT_LIMIT_BAND) * get_ImaxF(device)
    (iszero(I_start) || I <= I_start) && return
    throw(
        IS.ConflictingInputsError(
            "$(_label(device)) starts with current = $I pu, above $I_start pu, which is $(1 - CURRENT_LIMIT_BAND) of `ImaxF`. Increase `ImaxF`, or decrease the power of the unit.",
        ),
    )
end

function _set_references!(wrapper::DynamicWrapper, P_ref, V_ref, Q_ref)
    device = PSID.get_device(wrapper)
    PSY.set_P_ref!(device, P_ref)
    PSID.set_P_ref(wrapper, P_ref)
    PSY.set_V_ref!(device, V_ref)
    PSID.set_V_ref(wrapper, V_ref)
    PSY.set_Q_ref!(device, Q_ref)
    PSID.set_Q_ref(wrapper, Q_ref)
    return
end

# Per unit of the network over per unit of the device
_base_power_ratio(device, res::SimulationResults) =
    PSY.get_base_power(device) / PSY.get_base_power(PSID.get_system(res))
