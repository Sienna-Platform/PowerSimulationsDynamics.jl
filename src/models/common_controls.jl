## Common implementation of each block:
## returns a tuple of (output, internal_derivative)

# `clamp` that compares only the values. ForwardDiff also compares the derivatives of equal numbers,
# and can lose them where a state stays at a limit that moves with another state. At a limit, the
# derivative is the one of `y`. Between equal limits `y` is not free, and it is the one of the limit.
function _clamp(y, y_min, y_max)
    value, low, high = ForwardDiff.value.((y, y_min, y_max))
    y, y_min, y_max = promote(y, y_min, y_max)
    is_above = (value > high) | (low == value == high)
    return ifelse(is_above, y_max, ifelse(value < low, y_min, y))
end

# Time constants (s) of a state near its non-windup limit: the approach from inside, and the
# return from outside. The return is slower, because a fast one makes `IDA` inaccurate at a
# `reltol` of 1e-3.
const LIMIT_APPROACH_TIME = 3e-4
const LIMIT_RETURN_TIME = 1e-2

# Rate of `y` with non-windup limits, multiplied by the time constant `T`. It falls to zero with the
# distance to a limit, because solvers can stall at a rate that jumps. With `T = 0`, its root is the
# limited value of `y`. At a limit, the gain is the one of the return, also between equal limits.
function _nonwindup_rate(rate, y, y_min, y_max, T::Float64)
    approach = max(T / LIMIT_APPROACH_TIME, 1.0)
    return_gain = max(T / LIMIT_RETURN_TIME, 1.0)
    to_min, to_max = y_min - y, y_max - y
    return _clamp(
        rate,
        (ForwardDiff.value(to_min) < 0.0 ? approach : return_gain) * to_min,
        (ForwardDiff.value(to_max) > 0.0 ? approach : return_gain) * to_max,
    )
end

# Low pass modified with denominator K_den instead of 1.0
"""
Low Pass Filter Modified
     ┌─────────────┐
     │      K      │
u -> │ ────────────│ -> y
     │ K_den + sT  │
     └─────────────┘
"""
function low_pass_modified_mass_matrix(
    u::Z,
    y::V,
    K::Float64,
    K_den::W,
    ::Float64,
) where {V <: ACCEPTED_REAL_TYPES, W <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    return y, K * u - K_den * y
end

function low_pass_modified(
    u::Z,
    y::V,
    K::Float64,
    K_den::W,
    T::Float64,
) where {V <: ACCEPTED_REAL_TYPES, W <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    return y, (1.0 / T) * low_pass_modified_mass_matrix(u, y, K, K_den, T)[2]
end

"""
Low Pass Filter
     ┌────────┐
     │    K   │
u -> │ ────── │ -> y
     │ 1 + sT │
     └────────┘
"""

# Use this one if T = 0 is allowed, and let the mass matrix take care of it.
function low_pass_mass_matrix(
    u::Z,
    y::V,
    K::Float64,
    T::Float64,
) where {V <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    return low_pass_modified_mass_matrix(u, y, K, 1.0, T)
end

function low_pass(
    u::Z,
    y::V,
    K::Float64,
    T::Float64,
) where {V <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    return low_pass_modified(u, y, K, 1.0, T)
end

"""
Low Pass Filter with non-windup
             y_max
           /¯¯¯¯¯¯
     ┌────────┐
     │    K   │
u -> │ ────── │ -> y
     │ 1 + sT │
     └────────┘
   ______/
   y_min
"""

function low_pass_nonwindup_mass_matrix(
    u::Z,
    y::V,
    K::Float64,
    T::Float64,
    y_min::ACCEPTED_REAL_TYPES,
    y_max::ACCEPTED_REAL_TYPES,
) where {V <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    # Non Windup logic from IEEE Std 421.5
    return _clamp(y, y_min, y_max), _nonwindup_rate(K * u - y, y, y_min, y_max, T)
end

# Does not accept T = 0
function low_pass_nonwindup(
    u::Z,
    y::V,
    K::Float64,
    T::Float64,
    y_min::Float64,
    y_max::Float64,
) where {V <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    y_sat, dydt_scaled = low_pass_nonwindup_mass_matrix(u, y, K, T, y_min, y_max)
    return y_sat, (1.0 / T) * dydt_scaled
end

# Does not accept T = 0
function low_pass_nonwindup_ramp_limits(
    u::Z,
    y::V,
    K::Float64,
    T::Float64,
    y_min::ACCEPTED_REAL_TYPES,
    y_max::ACCEPTED_REAL_TYPES,
    dy_min::ACCEPTED_REAL_TYPES,
    dy_max::ACCEPTED_REAL_TYPES,
) where {V <: ACCEPTED_REAL_TYPES, Z <: ACCEPTED_REAL_TYPES}
    y, dydt = low_pass(u, y, K, T)
    dydt_sat = clamp(dydt, dy_min, dy_max)
    # Non Windup logic from IEEE Std 421.5
    return _clamp(y, y_min, y_max), _nonwindup_rate(dydt_sat, y, y_min, y_max, 1.0)
end

"""
High Pass Filter 
     ┌────────┐
     │   sK   │
u -> │ ────── │ -> y
     │ 1 + sT │
     └────────┘

Internal State: x
"""

function high_pass_mass_matrix(
    u::Z,
    x::Z,
    K::Float64,
    T::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    K_T = T < eps() ? 0.0 : (K / T)
    return x + K_T * u, -(K_T * u + x)
end

function high_pass(u::Z, x::Z, K::Float64, T::Float64) where {Z <: ACCEPTED_REAL_TYPES}
    y, dxdt_scaled = high_pass_mass_matrix(u, x, K, T)
    return y, (1.0 / T) * dxdt_scaled
end

"""
Lead-Lag Block:
     ┌───────────┐
     │   1 + sT1 │
u -> │ K ─────── │ -> y
     │   1 + sT2 │
     └───────────┘

Internal State: x
"""

function lead_lag_mass_matrix(
    u::Z,
    x::Z,
    K::Float64,
    T1::Float64,
    T2::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    T1_T2 = T2 < eps() ? 0.0 : (T1 / T2)
    return x + (K * T1_T2) * u, K * (1 - T1_T2) * u - x
end

function lead_lag(
    u::Z,
    x::Z,
    K::Float64,
    T1::Float64,
    T2::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dxdt_scaled = lead_lag_mass_matrix(u, x, K, T1, T2)
    return y, (1.0 / T2) * dxdt_scaled
end

# Factor on the rates of the states of a lead-lag block with a non-windup limit. `y_end` is the
# steady state of the output for the present input, and `dydt` the part of the rate of the
# output `y` that comes from the states, multiplied by `T`.
function _lead_lag_hold(y_end, y, dydt, y_min::Float64, y_max::Float64, T::Float64)
    # A limit holds the states only while y_end is outside it. An overshoot of y with y_end inside
    # the limits does not hold them, only the output is clamped.
    target = ForwardDiff.value(y_end)
    room = if target > y_max
        _clamp(y_max - y, 0.0, Inf)
    elseif target < y_min
        _clamp(y - y_min, 0.0, Inf)
    else
        oftype(y, Inf)
    end
    speed = abs(dydt)
    speed_lim = _nonwindup_rate(speed, -room, -Inf, 0.0, T)
    return speed_lim == speed ? one(speed) : speed_lim / speed
end

"""
Lead-Lag Block with non-windup limits
                y_max
               /¯¯¯¯¯¯
     ┌───────────┐
     │   1 + sT1 │
u -> │ K ─────── │ -> y
     │   1 + sT2 │
     └───────────┘
      ______/
      y_min

Internal State: x
"""

function lead_lag_mass_matrix_nonwindup(
    u::Z,
    x::Z,
    K::Float64,
    T1::Float64,
    T2::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dxdt_scaled = lead_lag_mass_matrix(u, x, K, T1, T2)
    # Without a lag there is no state to hold
    hold =
        T2 < eps() ? one(y) : _lead_lag_hold(K * u, y, dxdt_scaled, y_min, y_max, T2)
    return _clamp(y, y_min, y_max), hold * dxdt_scaled
end

"""
2nd Order Low Pass Filter
     ┌──────────────────┐
     │         K        │
u -> │ ──────────────── │ -> y
     │ 1 + sT1 + s^2 T2 │
     └──────────────────┘

Internal state: x
"""

function low_pass_2nd_mass_matrix(
    u::Z,
    x::Z,
    y::Z,
    K::Float64,
    T1::Float64,
    T2::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dxdt = K * u - T1 * x - y
    dydt = x
    return y, dxdt, dydt
end

"""
Entry of the mass matrix for the second state of a 2nd order block. If the block has no time
constants, this state is equal to the input. Then it is algebraic, and it can jump with the input.
"""
_get_second_state_mass(time_constants::Float64...) =
    all(iszero, time_constants) ? 0.0 : 1.0

"""
2nd Order Lead-Lag Block
     ┌──────────────────┐
     │ 1 + sT3 + s^2 T4 │
u -> │ ──────────────── │ -> y
     │ 1 + sT1 + s^2 T2 │
     └──────────────────┘
    
Internal States: x1, x2
"""

function lead_lag_2nd_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T1 * x1 - x2
    dx2dt = x1
    T4_T2 = T2 < eps() ? 0.0 : (T4 / T2)
    y = T4_T2 * u + (T3 - T1 * T4_T2) * x1 + (1.0 - T4_T2) * x2
    return y, dx1dt, dx2dt
end

function lead_lag_2nd(
    u::Z,
    x1::Z,
    x2::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt = lead_lag_2nd_mass_matrix(u, x1, x2, T1, T2, T3, T4)
    return y, (1.0 / T2) * dx1dt_scaled, dx2dt
end

"""
2nd Order Lead-Lag Block with non-windup limits
                  y_max
                 /¯¯¯¯¯¯
     ┌──────────────────┐
     │ 1 + sT3 + s^2 T4 │
u -> │ ──────────────── │ -> y
     │ 1 + sT1 + s^2 T2 │
     └──────────────────┘
      ______/
      y_min
    
Internal States: x1, x2
"""

function lead_lag_2nd_mass_matrix_nonwindup(
    u::Z,
    x1::Z,
    x2::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt = lead_lag_2nd_mass_matrix(u, x1, x2, T1, T2, T3, T4)
    T4_T2 = T2 < eps() ? 0.0 : (T4 / T2)
    dydt = (T3 - T1 * T4_T2) * dx1dt_scaled + (1.0 - T4_T2) * T2 * dx2dt
    hold = _lead_lag_hold(u, y, dydt, y_min, y_max, T2)
    return _clamp(y, y_min, y_max), hold * dx1dt_scaled, hold * dx2dt
end

function lead_lag_2nd_nonwindup(
    u::Z,
    x1::Z,
    x2::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt =
        lead_lag_2nd_mass_matrix_nonwindup(u, x1, x2, T1, T2, T3, T4, y_min, y_max)
    return y, (1.0 / T2) * dx1dt_scaled, dx2dt
end

"""
3rd Order Lead-Lag Block
     ┌───────────────────────────┐
     │ 1 + sT4 + s^2 T5 + s^3 T6 │
u -> │ ───────────────────────── │ -> y
     │ 1 + sT1 + s^2 T2 + s^3 T3 │
     └───────────────────────────┘
    
Internal States: x1, x2, x3
"""

function lead_lag_3rd_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T2 * x1 - T1 * x2 - x3
    dx2dt = x1
    dx3dt = x2
    T6_T3 = T3 < eps() ? 0.0 : (T6 / T3)
    y = T6_T3 * u + (T5 - T2 * T6_T3) * x1 + (T4 - T1 * T6_T3) * x2 + (1.0 - T6_T3) * x3
    return y, dx1dt, dx2dt, dx3dt
end

function lead_lag_3rd(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt, dx3dt =
        lead_lag_3rd_mass_matrix(u, x1, x2, x3, T1, T2, T3, T4, T5, T6)
    return y, (1.0 / T3) * dx1dt_scaled, dx2dt, dx3dt
end

"""
4th Order Lead-Lag Block
     ┌────────────────────────────────────┐
     │ 1 + sT5 + s^2 T6 + s^3 T7 + s^4 T8 │
u -> │ ────────────────────────────────── │ -> y
     │ 1 + sT1 + s^2 T2 + s^3 T3 + s^4 T4 │
     └────────────────────────────────────┘
    
Internal States: x1, x2, x3, x4
"""

function lead_lag_4th_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T3 * x1 - T2 * x2 - T1 * x3 - x4
    dx2dt = x1
    dx3dt = x2
    dx4dt = x3
    T8_T4 = T4 < eps() ? 0.0 : (T8 / T4)
    y =
        T8_T4 * u +
        (T7 - T3 * T8_T4) * x1 +
        (T6 - T2 * T8_T4) * x2 +
        (T5 - T1 * T8_T4) * x3 +
        (1.0 - T8_T4) * x4
    return y, dx1dt, dx2dt, dx3dt, dx4dt
end

function lead_lag_4th(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt, dx3dt, dx4dt =
        lead_lag_4th_mass_matrix(u, x1, x2, x3, x4, T1, T2, T3, T4, T5, T6, T7, T8)
    return y, (1.0 / T4) * dx1dt_scaled, dx2dt, dx3dt, dx4dt
end

"""
5th Order Lead-Lag Block
     ┌──────────────────────────────────────────────┐
     │ 1 + sT6 + s^2 T7 + s^3 T8 + s^4 T9 + s^5 T10 │
u -> │ ──────────────────────────────────────────── │ -> y
     │ 1 + sT1 + s^2 T2 + s^3 T3 + s^4 T4 + s^5 T5  │
     └──────────────────────────────────────────────┘
    
Internal States: x1, x2, x3, x4, x5
"""

function lead_lag_5th_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T4 * x1 - T3 * x2 - T2 * x3 - T1 * x4 - x5
    dx2dt = x1
    dx3dt = x2
    dx4dt = x3
    dx5dt = x4
    T10_T5 = T5 < eps() ? 0.0 : (T10 / T5)
    y =
        T10_T5 * u +
        (T9 - T4 * T10_T5) * x1 +
        (T8 - T3 * T10_T5) * x2 +
        (T7 - T2 * T10_T5) * x3 +
        (T6 - T1 * T10_T5) * x4 +
        (1.0 - T10_T5) * x5
    return y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt
end

function lead_lag_5th(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt = lead_lag_5th_mass_matrix(
        u,
        x1,
        x2,
        x3,
        x4,
        x5,
        T1,
        T2,
        T3,
        T4,
        T5,
        T6,
        T7,
        T8,
        T9,
        T10,
    )
    return y, (1.0 / T5) * dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt
end

"""
6th Order Lead-Lag Block
     ┌─────────────────────────────────────────────────────────┐
     │ 1 + sT7 + s^2 T8 + s^3 T9 + s^4 T10 + s^5 T11 + s^6 T12 │
u -> │ ─────────────────────────────────────────────────────── │ -> y
     │ 1 + sT1 + s^2 T2 + s^3 T3 + s^4 T4  + s^5 T5  + s^6 T6  │
     └─────────────────────────────────────────────────────────┘
    
Internal States: x1, x2, x3, x4, x5, x6
"""

function lead_lag_6th_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
    T11::Float64,
    T12::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T5 * x1 - T4 * x2 - T3 * x3 - T2 * x4 - T1 * x5 - x6
    dx2dt = x1
    dx3dt = x2
    dx4dt = x3
    dx5dt = x4
    dx6dt = x5
    T12_T6 = T6 < eps() ? 0.0 : (T12 / T6)
    y =
        T12_T6 * u +
        (T11 - T5 * T12_T6) * x1 +
        (T10 - T4 * T12_T6) * x2 +
        (T9 - T3 * T12_T6) * x3 +
        (T8 - T2 * T12_T6) * x4 +
        (T7 - T1 * T12_T6) * x5 +
        (1.0 - T12_T6) * x6
    return y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt
end

function lead_lag_6th(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
    T11::Float64,
    T12::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt = lead_lag_6th_mass_matrix(
        u,
        x1,
        x2,
        x3,
        x4,
        x5,
        x6,
        T1,
        T2,
        T3,
        T4,
        T5,
        T6,
        T7,
        T8,
        T9,
        T10,
        T11,
        T12,
    )
    return y, (1.0 / T6) * dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt
end

"""
7th Order Lead-Lag Block
     ┌────────────────────────────────────────────────────────────────────┐
     │ 1 + sT8 + s^2 T9 + s^3 T10 + s^4 T11 + s^5 T12 + s^6 T13 + s^7 T14 │
u -> │ ────────────────────────────────────────────────────────────────── │ -> y
     │ 1 + sT1 + s^2 T2 + s^3 T3  + s^4 T4  + s^5 T5  + s^6 T6  + s^7 T7  │
     └────────────────────────────────────────────────────────────────────┘
    
Internal States: x1, x2, x3, x4, x5, x6, x7
"""

function lead_lag_7th_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    x7::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
    T11::Float64,
    T12::Float64,
    T13::Float64,
    T14::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T6 * x1 - T5 * x2 - T4 * x3 - T3 * x4 - T2 * x5 - T1 * x6 - x7
    dx2dt = x1
    dx3dt = x2
    dx4dt = x3
    dx5dt = x4
    dx6dt = x5
    dx7dt = x6
    T14_T7 = T7 < eps() ? 0.0 : (T14 / T7)
    y =
        T14_T7 * u +
        (T13 - T6 * T14_T7) * x1 +
        (T12 - T5 * T14_T7) * x2 +
        (T11 - T4 * T14_T7) * x3 +
        (T10 - T3 * T14_T7) * x4 +
        (T9 - T2 * T14_T7) * x5 +
        (T8 - T1 * T14_T7) * x6 +
        (1.0 - T14_T7) * x7
    return y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt
end

function lead_lag_7th(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    x7::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
    T11::Float64,
    T12::Float64,
    T13::Float64,
    T14::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt = lead_lag_7th_mass_matrix(
        u,
        x1,
        x2,
        x3,
        x4,
        x5,
        x6,
        x7,
        T1,
        T2,
        T3,
        T4,
        T5,
        T6,
        T7,
        T8,
        T9,
        T10,
        T11,
        T12,
        T13,
        T14,
    )
    return y, (1.0 / T7) * dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt
end

"""
8th Order Lead-Lag Block
     ┌───────────────────────────────────────────────────────────────────────────────┐
     │ 1 + sT9 + s^2 T10 + s^3 T11 + s^4 T12 + s^5 T13 + s^6 T14 + s^7 T15 + s^8 T16 │
u -> │ ───────────────────────────────────────────────────────────────────────────── │ -> y
     │ 1 + sT1 + s^2 T2  + s^3 T3  + s^4 T4  + s^5 T5  + s^6 T6  + s^7 T7  + s^8 T8  │
     └───────────────────────────────────────────────────────────────────────────────┘
    
Internal States: x1, x2, x3, x4, x5, x6, x7, x8
"""

function lead_lag_8th_mass_matrix(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    x7::Z,
    x8::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
    T11::Float64,
    T12::Float64,
    T13::Float64,
    T14::Float64,
    T15::Float64,
    T16::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = u - T7 * x1 - T6 * x2 - T5 * x3 - T4 * x4 - T3 * x5 - T2 * x6 - T1 * x7 - x8
    dx2dt = x1
    dx3dt = x2
    dx4dt = x3
    dx5dt = x4
    dx6dt = x5
    dx7dt = x6
    dx8dt = x7
    T16_T8 = T8 < eps() ? 0.0 : (T16 / T8)
    y =
        T16_T8 * u +
        (T15 - T7 * T16_T8) * x1 +
        (T14 - T6 * T16_T8) * x2 +
        (T13 - T5 * T16_T8) * x3 +
        (T12 - T4 * T16_T8) * x4 +
        (T11 - T3 * T16_T8) * x5 +
        (T10 - T2 * T16_T8) * x6 +
        (T9 - T1 * T16_T8) * x7 +
        (1.0 - T16_T8) * x8
    return y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt
end

function lead_lag_8th(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    x7::Z,
    x8::Z,
    T1::Float64,
    T2::Float64,
    T3::Float64,
    T4::Float64,
    T5::Float64,
    T6::Float64,
    T7::Float64,
    T8::Float64,
    T9::Float64,
    T10::Float64,
    T11::Float64,
    T12::Float64,
    T13::Float64,
    T14::Float64,
    T15::Float64,
    T16::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt =
        lead_lag_8th_mass_matrix(
            u,
            x1,
            x2,
            x3,
            x4,
            x5,
            x6,
            x7,
            x8,
            T1,
            T2,
            T3,
            T4,
            T5,
            T6,
            T7,
            T8,
            T9,
            T10,
            T11,
            T12,
            T13,
            T14,
            T15,
            T16,
        )
    return y, (1.0 / T8) * dx1dt_scaled, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt
end

"""
Ramp Tracking Filter Block

M >= 0

N >= 0

M * N <= 8

If M == 0, N = 0

To bypass: use M = 0, N = 0

     ┌─────────────────────┐
     │  ┌─           ─┐^N  │
     │  │   1 + sT2   │    │
u -> │  │ ─────────── │    │ -> y
     │  │ (1 + sT1)^M │    │
     │  └─           ─┘    │
     └─────────────────────┘
    
Internal States: x1, x2, x3, x4, x5, x6, x7, x8
"""

function ramp_tracking_filter(
    u::Z,
    x1::Z,
    x2::Z,
    x3::Z,
    x4::Z,
    x5::Z,
    x6::Z,
    x7::Z,
    x8::Z,
    T1::Float64,
    T2::Float64,
    M::Int64,
    N::Int64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dx1dt = 0.0
    dx2dt = 0.0
    dx3dt = 0.0
    dx4dt = 0.0
    dx5dt = 0.0
    dx6dt = 0.0
    dx7dt = 0.0
    dx8dt = 0.0
    y = 0.0

    if N == 0
        y = u
    elseif N == 1
        if M == 0
            y = u
        elseif M == 1
            T1_ll = T2 # time parameter for the lead-lag filter
            T2_ll = T1 # time parameter for the lead-lag filter

            y, dx1dt = lead_lag(u, x1, 1.0, T1_ll, T2_ll)
        elseif M == 2
            T1_ll = 2.0 * T1 # time parameter for the lead-lag filter
            T2_ll = T1^2 # time parameter for the lead-lag filter
            T3_ll = T2 # time parameter for the lead-lag filter
            T4_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt = lead_lag_2nd(u, x1, x2, T1_ll, T2_ll, T3_ll, T4_ll)
        elseif M == 3
            T1_ll = 3.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 3.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = T1^3 # time parameter for the lead-lag filter
            T4_ll = T2 # time parameter for the lead-lag filter
            T5_ll = 0.0 # time parameter for the lead-lag filter
            T6_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt =
                lead_lag_3rd(u, x1, x2, x3, T1_ll, T2_ll, T3_ll, T4_ll, T5_ll, T6_ll)
        elseif M == 4
            T1_ll = 4.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 6.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 4.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = T1^4 # time parameter for the lead-lag filter
            T5_ll = T2 # time parameter for the lead-lag filter
            T6_ll = 0.0 # time parameter for the lead-lag filter
            T7_ll = 0.0 # time parameter for the lead-lag filter
            T8_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt = lead_lag_4th(
                u,
                x1,
                x2,
                x3,
                x4,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
            )
        elseif M == 5
            T1_ll = 5.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 10.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 10.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 5.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = T1^5 # time parameter for the lead-lag filter
            T6_ll = T2 # time parameter for the lead-lag filter
            T7_ll = 0.0 # time parameter for the lead-lag filter
            T8_ll = 0.0 # time parameter for the lead-lag filter
            T9_ll = 0.0 # time parameter for the lead-lag filter
            T10_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt = lead_lag_5th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
            )
        elseif M == 6
            T1_ll = 6.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 15.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 20.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 15.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 6.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = T1^6 # time parameter for the lead-lag filter
            T7_ll = T2 # time parameter for the lead-lag filter
            T8_ll = 0.0 # time parameter for the lead-lag filter
            T9_ll = 0.0 # time parameter for the lead-lag filter
            T10_ll = 0.0 # time parameter for the lead-lag filter
            T11_ll = 0.0 # time parameter for the lead-lag filter
            T12_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt = lead_lag_6th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
            )
        elseif M == 7
            T1_ll = 7.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 21.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 35.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 35.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 21.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = 7.0 * T1^6 # time parameter for the lead-lag filter
            T7_ll = T1^7 # time parameter for the lead-lag filter
            T8_ll = T2 # time parameter for the lead-lag filter
            T9_ll = 0.0 # time parameter for the lead-lag filter
            T10_ll = 0.0 # time parameter for the lead-lag filter
            T11_ll = 0.0 # time parameter for the lead-lag filter
            T12_ll = 0.0 # time parameter for the lead-lag filter
            T13_ll = 0.0 # time parameter for the lead-lag filter
            T14_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt = lead_lag_7th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                x7,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
                T13_ll,
                T14_ll,
            )
        elseif M == 8
            T1_ll = 8.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 28.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 56.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 70.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 56.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = 28.0 * T1^6 # time parameter for the lead-lag filter
            T7_ll = 8.0 * T1^7 # time parameter for the lead-lag filter
            T8_ll = T1^8 # time parameter for the lead-lag filter
            T9_ll = T2 # time parameter for the lead-lag filter
            T10_ll = 0.0 # time parameter for the lead-lag filter
            T11_ll = 0.0 # time parameter for the lead-lag filter
            T12_ll = 0.0 # time parameter for the lead-lag filter
            T13_ll = 0.0 # time parameter for the lead-lag filter
            T14_ll = 0.0 # time parameter for the lead-lag filter
            T15_ll = 0.0 # time parameter for the lead-lag filter
            T16_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt = lead_lag_8th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                x7,
                x8,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
                T13_ll,
                T14_ll,
                T15_ll,
                T16_ll,
            )
        end
    elseif N == 2
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 2.0 * T1 # time parameter for the lead-lag filter
            T2_ll = T1^2 # time parameter for the lead-lag filter
            T3_ll = 2.0 * T2 # time parameter for the lead-lag filter
            T4_ll = T2^2 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt = lead_lag_2nd(u, x1, x2, T1_ll, T2_ll, T3_ll, T4_ll)
        elseif M == 2
            T1_ll = 4.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 6.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 4.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = T1^4 # time parameter for the lead-lag filter
            T5_ll = 2.0 * T2 # time parameter for the lead-lag filter
            T6_ll = T2^2 # time parameter for the lead-lag filter
            T7_ll = 0.0 # time parameter for the lead-lag filter
            T8_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt = lead_lag_4th(
                u,
                x1,
                x2,
                x3,
                x4,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
            )
        elseif M == 3
            T1_ll = 6.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 15.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 20.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 15.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 6.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = T1^6 # time parameter for the lead-lag filter
            T7_ll = 2.0 * T2 # time parameter for the lead-lag filter
            T8_ll = T2^2 # time parameter for the lead-lag filter
            T9_ll = 0.0 # time parameter for the lead-lag filter
            T10_ll = 0.0 # time parameter for the lead-lag filter
            T11_ll = 0.0 # time parameter for the lead-lag filter
            T12_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt = lead_lag_6th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
            )
        elseif M == 4
            T1_ll = 8.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 28.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 56.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 70.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 56.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = 28.0 * T1^6 # time parameter for the lead-lag filter
            T7_ll = 8.0 * T1^7 # time parameter for the lead-lag filter
            T8_ll = T1^8 # time parameter for the lead-lag filter
            T9_ll = 2.0 * T2 # time parameter for the lead-lag filter
            T10_ll = T2^2 # time parameter for the lead-lag filter
            T11_ll = 0.0 # time parameter for the lead-lag filter
            T12_ll = 0.0 # time parameter for the lead-lag filter
            T13_ll = 0.0 # time parameter for the lead-lag filter
            T14_ll = 0.0 # time parameter for the lead-lag filter
            T15_ll = 0.0 # time parameter for the lead-lag filter
            T16_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt = lead_lag_8th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                x7,
                x8,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
                T13_ll,
                T14_ll,
                T15_ll,
                T16_ll,
            )
        end
    elseif N == 3
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 3.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 3.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = T1^3 # time parameter for the lead-lag filter
            T4_ll = 3.0 * T2 # time parameter for the lead-lag filter
            T5_ll = 3.0 * T2^2 # time parameter for the lead-lag filter
            T6_ll = T2^3 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt =
                lead_lag_3rd(u, x1, x2, x3, T1_ll, T2_ll, T3_ll, T4_ll, T5_ll, T6_ll)
        elseif M == 2
            T1_ll = 6.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 15.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 20.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 15.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 6.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = T1^6 # time parameter for the lead-lag filter
            T7_ll = 3.0 * T2 # time parameter for the lead-lag filter
            T8_ll = 3.0 * T2^2 # time parameter for the lead-lag filter
            T9_ll = T2^3 # time parameter for the lead-lag filter
            T10_ll = 0.0 # time parameter for the lead-lag filter
            T11_ll = 0.0 # time parameter for the lead-lag filter
            T12_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt = lead_lag_6th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
            )
        end
    elseif N == 4
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 4.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 6.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 4.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = T1^4 # time parameter for the lead-lag filter
            T5_ll = 4.0 * T2 # time parameter for the lead-lag filter
            T6_ll = 6.0 * T2^2 # time parameter for the lead-lag filter
            T7_ll = 4.0 * T2^3 # time parameter for the lead-lag filter
            T8_ll = T2^4 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt = lead_lag_4th(
                u,
                x1,
                x2,
                x3,
                x4,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
            )
        elseif M == 2
            T1_ll = 8.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 28.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 56.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 70.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 56.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = 28.0 * T1^6 # time parameter for the lead-lag filter
            T7_ll = 8.0 * T1^7 # time parameter for the lead-lag filter
            T8_ll = T1^8 # time parameter for the lead-lag filter
            T9_ll = 4.0 * T2 # time parameter for the lead-lag filter
            T10_ll = 6.0 * T2^2 # time parameter for the lead-lag filter
            T11_ll = 4.0 * T2^3 # time parameter for the lead-lag filter
            T12_ll = T2^4 # time parameter for the lead-lag filter
            T13_ll = 0.0 # time parameter for the lead-lag filter
            T14_ll = 0.0 # time parameter for the lead-lag filter
            T15_ll = 0.0 # time parameter for the lead-lag filter
            T16_ll = 0.0 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt = lead_lag_8th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                x7,
                x8,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
                T13_ll,
                T14_ll,
                T15_ll,
                T16_ll,
            )
        end
    elseif N == 5
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 5.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 10.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 10.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 5.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = T1^5 # time parameter for the lead-lag filter
            T6_ll = 5.0 * T2 # time parameter for the lead-lag filter
            T7_ll = 10.0 * T2^2 # time parameter for the lead-lag filter
            T8_ll = 10.0 * T2^3 # time parameter for the lead-lag filter
            T9_ll = 5.0 * T2^4 # time parameter for the lead-lag filter
            T10_ll = T2^5 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt = lead_lag_5th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
            )
        end
    elseif N == 6
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 6.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 15.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 20.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 15.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 6.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = T1^6 # time parameter for the lead-lag filter
            T7_ll = 6.0 * T2 # time parameter for the lead-lag filter
            T8_ll = 15.0 * T2^2 # time parameter for the lead-lag filter
            T9_ll = 20.0 * T2^3 # time parameter for the lead-lag filter
            T10_ll = 15.0 * T2^4 # time parameter for the lead-lag filter
            T11_ll = 6.0 * T2^5 # time parameter for the lead-lag filter
            T12_ll = T2^6 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt = lead_lag_6th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
            )
        end
    elseif N == 7
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 7.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 21.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 35.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 35.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 21.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = 7.0 * T1^6 # time parameter for the lead-lag filter
            T7_ll = T1^7 # time parameter for the lead-lag filter
            T8_ll = 7.0 * T2 # time parameter for the lead-lag filter
            T9_ll = 21.0 * T2^2 # time parameter for the lead-lag filter
            T10_ll = 35.0 * T2^3 # time parameter for the lead-lag filter
            T11_ll = 35.0 * T2^4 # time parameter for the lead-lag filter
            T12_ll = 21.0 * T2^5 # time parameter for the lead-lag filter
            T13_ll = 7.0 * T2^6 # time parameter for the lead-lag filter
            T14_ll = T2^7 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt = lead_lag_7th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                x7,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
                T13_ll,
                T14_ll,
            )
        end
    elseif N == 8
        if M == 0
            y = u
        elseif M == 1
            T1_ll = 8.0 * T1 # time parameter for the lead-lag filter
            T2_ll = 28.0 * T1^2 # time parameter for the lead-lag filter
            T3_ll = 56.0 * T1^3 # time parameter for the lead-lag filter
            T4_ll = 70.0 * T1^4 # time parameter for the lead-lag filter
            T5_ll = 56.0 * T1^5 # time parameter for the lead-lag filter
            T6_ll = 28.0 * T1^6 # time parameter for the lead-lag filter
            T7_ll = 8.0 * T1^7 # time parameter for the lead-lag filter
            T8_ll = T1^8 # time parameter for the lead-lag filter
            T9_ll = 8.0 * T2 # time parameter for the lead-lag filter
            T10_ll = 28.0 * T2^2 # time parameter for the lead-lag filter
            T11_ll = 56.0 * T2^3 # time parameter for the lead-lag filter
            T12_ll = 70.0 * T2^4 # time parameter for the lead-lag filter
            T13_ll = 56.0 * T2^5 # time parameter for the lead-lag filter
            T14_ll = 28.0 * T2^6 # time parameter for the lead-lag filter
            T15_ll = 8.0 * T2^7 # time parameter for the lead-lag filter
            T16_ll = T2^8 # time parameter for the lead-lag filter

            y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt = lead_lag_8th(
                u,
                x1,
                x2,
                x3,
                x4,
                x5,
                x6,
                x7,
                x8,
                T1_ll,
                T2_ll,
                T3_ll,
                T4_ll,
                T5_ll,
                T6_ll,
                T7_ll,
                T8_ll,
                T9_ll,
                T10_ll,
                T11_ll,
                T12_ll,
                T13_ll,
                T14_ll,
                T15_ll,
                T16_ll,
            )
        end
    end

    return y, dx1dt, dx2dt, dx3dt, dx4dt, dx5dt, dx6dt, dx7dt, dx8dt
end

"""
Proportional-Integral Block
             y_max
            /¯¯¯¯¯¯
     ┌──────────┐
     │      ki  │
u -> │kp + ───  │ -> y
     │      s   │
     └──────────┘
    ______/
     y_min

Internal State: x
"""

function pi_block(u::Z, x::Z, kp::Float64, ki::Float64) where {Z <: ACCEPTED_REAL_TYPES}
    return kp * u + ki * x, u
end

function pi_block_nonwindup(
    u::Z,
    x::Z,
    kp::Float64,
    ki::Float64,
    y_min::ACCEPTED_REAL_TYPES,
    y_max::ACCEPTED_REAL_TYPES,
) where {Z <: ACCEPTED_REAL_TYPES}
    y, _ = pi_block(u, x, kp, ki)
    # The proportional part can put y outside its limits; the integrator then holds.
    dydt = _nonwindup_rate(ki * u, y, _clamp(y, -Inf, y_min), _clamp(y, y_max, Inf), 1.0)
    return _clamp(y, y_min, y_max), iszero(ki) ? u : dydt / ki
end

"""
Integrator with windup limits
                                 y_max
                                _ _ _ 
        ┌────────┐             /
        │    K   │   y        /
 u - -->│ ────── │ - - - - - /- - - - - --> ysat
        │   sT   │          /
        └────────┘   _ _ _ / 
                     y_min
 """

function integrator_windup_mass_matrix(
    u::Z,
    y::Z,
    K::Float64,
    ::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    dydt_scaled = K * u
    y_sat = _clamp(y, y_min, y_max)
    return y_sat, dydt_scaled
end

# Does not accept T = 0
function integrator_windup(
    u::Z,
    y::Z,
    K::Float64,
    T::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y_sat = _clamp(y, y_min, y_max)
    return y_sat, (1.0 / T) * integrator_windup_mass_matrix(u, y, K, T, y_min, y_max)[2]
end

"""
Integrator with non-windup limits
             y_max
           /¯¯¯¯¯¯
     ┌────────┐
     │    K   │
u -> │ ────── │ -> y
     │   sT   │
     └────────┘
   ______/
   y_min
"""

function integrator_nonwindup_mass_matrix(
    u::Z,
    y::Z,
    K::Float64,
    T::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    return _clamp(y, y_min, y_max), _nonwindup_rate(K * u, y, y_min, y_max, T)
end

# Does not accept T = 0
function integrator_nonwindup(
    u::Z,
    y::Z,
    K::Float64,
    T::Float64,
    y_min::Float64,
    y_max::Float64,
) where {Z <: ACCEPTED_REAL_TYPES}
    y_sat, dydt_scaled = integrator_nonwindup_mass_matrix(u, y, K, T, y_min, y_max)
    return y_sat, (1.0 / T) * dydt_scaled
end

"""
Three level gate to power transformation for PIDGOV    
(G0, 0), (G1, P1), (G2, P2), (1, P3) are (x,y) coordinates of Power vs Gate functions
"""
function three_level_gate_to_power_map(
    input::Z,
    gates::Tuple{Float64, Float64, Float64},
    powers::Tuple{Float64, Float64, Float64},
) where {Z <: ACCEPTED_REAL_TYPES}
    g0, g1, g2 = gates
    p1, p2, p3 = powers
    p0 = 0.0
    g3 = 1.0
    if input <= g0
        return zero(Z)
    elseif g0 < input <= g1
        return ((p1 - p0) / (g1 - g0)) * (input - g0) + p0
    elseif g1 < input <= g2
        return ((p2 - p1) / (g2 - g1)) * (input - g1) + p1
    elseif g2 < input
        return ((p3 - p2) / (g3 - g2)) * (input - g2) + p2
    end
end

"""
Inverse Three level gate to power transformation for PIDGOV    
(G0, 0), (G1, P1), (G2, P2), (1, P3) are (x,y) coordinates of Power vs Gate functions
"""
function three_level_power_to_gate_map(
    power_input::Z,
    gates::Tuple{Float64, Float64, Float64},
    powers::Tuple{Float64, Float64, Float64},
) where {Z <: ACCEPTED_REAL_TYPES}
    g0, g1, g2 = gates
    p1, p2, p3 = powers
    p0 = 0.0
    g3 = 1.0
    if power_input <= p0
        return g0
    elseif p0 < power_input <= p1
        return ((g1 - g0) / (p1 - p0)) * (power_input - p0) + g0
    elseif p1 < power_input <= p2
        return ((g2 - g1) / (p2 - p1)) * (power_input - p1) + g1
    elseif p2 < power_input
        return ((g3 - g2) / (p3 - p2)) * (power_input - p2) + g2
    end
end

# Rate (pu/s) that means "no ramp limit"
const NO_RAMP_LIMIT = 99.0

_has_ramp_limit(limits) = limits.max < NO_RAMP_LIMIT || limits.min > -NO_RAMP_LIMIT

# Time constant (s) of the approach to the input of a rate limit
const RAMP_APPROACH_TIME = 1e-3

# Rate of the output `y` of a rate limit with the input `u`
_rate_limit(u, y, dy_min, dy_max) = clamp((u - y) / RAMP_APPROACH_TIME, dy_min, dy_max)

# Time constant (s) of the approach of an integrator to its limit. A jump of the derivative at
# the limit can trap a Rosenbrock solver there with very small steps.
const INTEGRATOR_APPROACH_TIME = 1e-3

# Derivative of an integrator `x` with limits, from the derivative without them and the speeds of
# the limits. The integrator stops at its limit, and moves with a limit that moves.
_limited_derivative(dx_dt, x, y_min, y_max, dy_min_dt = 0.0, dy_max_dt = 0.0) = _clamp(
    dx_dt,
    dy_min_dt + (y_min - x) / INTEGRATOR_APPROACH_TIME,
    dy_max_dt + (y_max - x) / INTEGRATOR_APPROACH_TIME,
)

# PI controller with the same limits on its integrator and its output
function _limited_pi(u, x, kp::Float64, ki::Float64, y_min, y_max)
    return _clamp(kp * u + _clamp(x, y_min, y_max), y_min, y_max),
    _limited_derivative(ki * u, x, y_min, y_max)
end

# The derivative of `abs` is not a number at zero.
function _magnitude(z::Complex)
    z2 = abs2(z)
    return iszero(z2) ? z2 : sqrt(z2)
end

# Voltage and current of the converter in the network frame, as the WECC controls see them
_terminal_phasors(inner_vars) = (
    complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var]),
    complex(inner_vars[Ir_cnv_var], inner_vars[Ii_cnv_var]),
)

# Active and reactive power and voltage at this point
function _converter_power(inner_vars)
    V, I = _terminal_phasors(inner_vars)
    S = V * conj(I)
    return real(S), imag(S), sqrt(abs2(V))
end
