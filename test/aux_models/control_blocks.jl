# Control blocks that the auxiliary models share

# Rate (pu/s) that means "no ramp limit"
const NO_RAMP_LIMIT = 99.0

_has_ramp_limit(limits) = limits.max < NO_RAMP_LIMIT || limits.min > -NO_RAMP_LIMIT

# Time constant (s) of the approach to the input of a rate limit
const RAMP_APPROACH_TIME = 1e-3

# Rate of the output `y` of a rate limit with the input `u`
_rate_limit(u, y, dy_min, dy_max) = clamp((u - y) / RAMP_APPROACH_TIME, dy_min, dy_max)

# Time constant (s) of the approach of an integrator to its limit. A jump of the derivative at
# the limit can trap a Rosenbrock solver there with very small steps.
const LIMIT_APPROACH_TIME = 1e-3

# Derivative of an integrator `x` with limits, from the derivative without them and the speeds of
# the limits. The integrator stops at its limit, and moves with a limit that moves.
_limited_derivative(dx_dt, x, y_min, y_max, dy_min_dt = 0.0, dy_max_dt = 0.0) = PSID._clamp(
    dx_dt,
    dy_min_dt + (y_min - x) / LIMIT_APPROACH_TIME,
    dy_max_dt + (y_max - x) / LIMIT_APPROACH_TIME,
)

# PI controller with the same limits on its integrator and its output
function _limited_pi(u, x, kp::Float64, ki::Float64, y_min, y_max)
    return PSID._clamp(kp * u + PSID._clamp(x, y_min, y_max), y_min, y_max),
    _limited_derivative(ki * u, x, y_min, y_max)
end

# Current that is left for the other axis. Only the value decides, because the root of a dual
# number with the value zero has an infinite derivative.
function _remaining_current(I_max, I)
    rest = I_max^2 - I^2
    return PSID.ForwardDiff.value(rest) > 0.0 ? sqrt(rest) : zero(rest)
end

# The derivative of `abs` is not a number at zero.
function _magnitude(z::Complex)
    z2 = abs2(z)
    return iszero(z2) ? z2 : sqrt(z2)
end

# Voltage and current of the converter in the network frame, as the WECC controls see them
_terminal_phasors(inner_vars) = (
    complex(inner_vars[PSID.Vr_filter_var], inner_vars[PSID.Vi_filter_var]),
    complex(inner_vars[PSID.Ir_cnv_var], inner_vars[PSID.Ii_cnv_var]),
)

# Active and reactive power and voltage at this point
function _converter_power(inner_vars)
    V, I = _terminal_phasors(inner_vars)
    S = V * conj(I)
    return real(S), imag(S), sqrt(abs2(V))
end

# A control that blocks the converter at a very low or high voltage has its own method.
_is_blocked(::PSY.InnerControl, ::PSID.DynamicWrapper) = false

################################### Plant control REPC_A ###################################

# Errors for the data of the plant control that both parts of an outer control have
function _check_plant_control(active, reactive, name)
    get_Plant_Flag(active) == get_Plant_Flag(reactive) || throw(
        IS.ConflictingInputsError(
            "Device $name: Plant_Flag is $(get_Plant_Flag(active)) in its $(nameof(typeof(active))) and $(get_Plant_Flag(reactive)) in its $(nameof(typeof(reactive))). Use the same value.",
        ),
    )
    get_Plant_Flag(active) || return
    gains = (
        PSY.get_K_pg(active),
        PSY.get_K_ig(active),
        PSY.get_K_p(reactive),
        PSY.get_K_i(reactive),
    )
    all(iszero, gains) && throw(
        IS.ConflictingInputsError(
            "Device $name: Plant_Flag = true, and K_pg, K_ig, K_p and K_i of its plant control are zero. Give the data of the plant control, or use Plant_Flag = false.",
        ),
    )
    # The control divides by these values. A power factor replaces the reactive plant control.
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
    PSID._warn_plant_data(active, reactive, name)
    return
end
