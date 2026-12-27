"""
    Saturation function for quadratic saturation models for machines and AC exciters
        Se(x) = B * (x - A)^2 / x for x > A, and zero below
"""
function saturation_function(
    device::Union{PSY.RoundRotorQuadratic, PSY.SalientPoleQuadratic, PSY.ESAC1A},
    x::ACCEPTED_REAL_TYPES,
)
    Sat_A, Sat_B = PSY.get_saturation_coeffs(device)
    return x > Sat_A ? Sat_B * (x - Sat_A)^2 / x : zero(x)
end

"""
    Saturation function for exponential saturation models for machines
        Se(x) = B * x^A
"""
function saturation_function(
    machine::Union{PSY.RoundRotorExponential, PSY.SalientPoleExponential},
    x::ACCEPTED_REAL_TYPES,
)
    Sat_A, Sat_B = PSY.get_saturation_coeffs(machine)
    return Sat_B * x^Sat_A
end

"""
    Quadratic saturation of the rotating exciters, as the product Se(x) * x = B * (x - A)^2 for x > A
"""
function dc_exciter_saturation(
    avr::Union{
        PSY.IEEET1,
        PSY.ESDC1A,
        PSY.ESDC2A,
        PSY.ESAC6A,
        PSY.ESAC8B,
        PSY.EXAC1,
        PSY.EXAC1A,
        PSY.EXAC2,
        PSY.EXPIC1,
    },
    x::ACCEPTED_REAL_TYPES,
)
    Sat_A, Sat_B = PSY.get_saturation_coeffs(avr)
    return x > Sat_A ? Sat_B * (x - Sat_A)^2 : zero(x)
end

function rectifier_function(I::Float64)
    if I <= 0.0
        return 1.0
    elseif I <= 0.433
        return 1.0 - 0.577 * I
    elseif I < 0.75
        return sqrt(0.75 - I^2)
    elseif I <= 1.0
        return 1.732 * (1.0 - I)
    else
        return 0.0
    end
end

function rectifier_function(I::T) where {T <: ACCEPTED_REAL_TYPES}
    if I <= 0.0
        return one(T)
    elseif I <= 0.433
        return 1.0 - 0.577 * I
    elseif I < 0.75
        return sqrt(0.75 - I^2)
    elseif I <= 1.0
        return 1.732 * (1.0 - I)
    else
        return zero(T)
    end
end

# Output voltage of a rectifier with the source voltage `V_E`. `V_load` is Kc * Ifd.
function rectified_voltage(V_E::ACCEPTED_REAL_TYPES, V_load::ACCEPTED_REAL_TYPES)
    return V_E > 0.0 ? V_E * rectifier_function(V_load / V_E) : zero(V_E * V_load)
end

# Source voltage of a rectifier with the output voltage `Vf > 0`, the inverse of `rectified_voltage`
function rectifier_source_voltage(Vf::Float64, V_load::Float64)
    V_load <= 0.0 && return Vf
    V_E = Vf + 0.577 * V_load
    V_load <= 0.433 * V_E && return V_E
    V_E = sqrt((Vf^2 + V_load^2) / 0.75)
    V_load < 0.75 * V_E && return V_E
    return Vf / 1.732 + V_load
end

function output_pss_limiter(
    V_ss::X,
    V_ct::X,
    V_cl::Float64,
    V_cu::Float64,
) where {X <: ACCEPTED_REAL_TYPES}
    # Bypass limiter block if one limiter parameter is set to zero.
    if V_cl == 0.0 || V_cu == 0.0
        return V_ss
    end
    if V_cl <= V_ct <= V_cu
        return V_ss
    elseif V_ct < V_cl
        return zero(X)
    elseif V_ct > V_cu
        return zero(X)
    else
        error("Logic error in PSS")
    end
end

function deadband_function(
    x::T,
    db_low::Float64,
    db_high::Float64,
) where {T <: ACCEPTED_REAL_TYPES}
    if x > db_high
        return x - db_high
    elseif x < db_low
        return x - db_low
    else
        return zero(T)
    end
end

# Droop outside a deadband, with one gain for each side. It compares only the values: the
# derivative of `min` and `max` at zero can be the one of no side.
function droop_function(
    x::T,
    db_low::Float64,
    db_high::Float64,
    D_low::Float64,
    D_high::Float64,
) where {T <: ACCEPTED_REAL_TYPES}
    value = ForwardDiff.value(x)
    if value >= db_high
        return D_high * (x - db_high)
    elseif value <= db_low
        return D_low * (x - db_low)
    else
        return zero(T)
    end
end

# Largest current in one axis, with `I_cmd` in the other one. The slope of a root is infinite at
# zero, so a dual number gives zero there.
function _remaining_current(I_max::Float64, I_cmd::X) where {X <: ACCEPTED_REAL_TYPES}
    rest = I_max^2 - I_cmd^2
    return ForwardDiff.value(rest) > 0.0 ? sqrt(rest) : zero(X)
end

function current_limit_logic(
    inner_control::PSY.RECurrentControlB,
    ::Val{false}, #PQ_Flag = 0: Q Priority
    Vt_filt::X,
    Ip_cmd::X,
    Iq_cmd::X,
) where {X <: ACCEPTED_REAL_TYPES}
    I_max = PSY.get_I_max(inner_control)
    Iq_max = I_max
    Iq_min = -Iq_max
    Ip_max = _remaining_current(I_max, Iq_cmd)
    Ip_min = 0.0 - PSY.get_Ke(inner_control) * Ip_max
    return Ip_min, Ip_max, Iq_min, Iq_max
end

function current_limit_logic(
    inner_control::PSY.RECurrentControlB,
    ::Val{true}, #PQ_Flag = 1: P Priority
    Vt_filt::X,
    Ip_cmd::X,
    Iq_cmd::X,
) where {X <: ACCEPTED_REAL_TYPES}
    I_max = PSY.get_I_max(inner_control)
    Ip_max = I_max
    Ip_min = 0.0 - PSY.get_Ke(inner_control) * Ip_max
    Iq_max = _remaining_current(I_max, clamp(Ip_cmd, Ip_min, Ip_max))
    Iq_min = -Iq_max
    return Ip_min, Ip_max, Iq_min, Iq_max
end

function current_limit_logic(
    device::PSY.AggregateDistributedGenerationA,
    Ip_cmd::X,
    Iq_cmd::X,
) where {X <: ACCEPTED_REAL_TYPES}
    PQ_Flag = PSY.get_PQ_Flag(device)
    Gen_Flag = PSY.get_Gen_Flag(device)
    I_max = PSY.get_I_max(device)

    if PQ_Flag == 1  #P Priority 
        Ip_max = I_max
        Iq_max = _remaining_current(I_max, Ip_cmd)
    elseif PQ_Flag == 0     #Q Priority  
        Iq_max = I_max
        Ip_max = _remaining_current(I_max, Iq_cmd)
    else
        @error "Unsupported value of PQ_Flag"
    end
    if Gen_Flag == 1
        Ip_min = 0
    elseif Gen_Flag == 0
        Ip_min = -Ip_max
    else
        @error "Unsupported value of Gen_Flag"
    end
    Iq_min = -Iq_max
    return Ip_min, Ip_max, Iq_min, Iq_max
end

function get_LVPL_gain(
    Vmeas::T,
    Zerox::Float64,
    Brkpt::Float64,
    Lvpl1::Float64,
) where {T <: ACCEPTED_REAL_TYPES}
    if Vmeas < Zerox
        return zero(T)
    elseif Vmeas >= Brkpt
        return one(T) * Lvpl1
    else
        return Lvpl1 / (Brkpt - Zerox) * (Vmeas - Zerox)
    end
end

function get_LV_current_gain(
    V_t::T,
    Lv_pnt0::Float64,
    Lv_pnt1::Float64,
) where {T <: ACCEPTED_REAL_TYPES}
    if V_t < Lv_pnt0
        return zero(T)
    elseif V_t >= Lv_pnt1
        return one(T)
    else
        return (V_t - Lv_pnt0) / (Lv_pnt1 - Lv_pnt0)
    end
end
