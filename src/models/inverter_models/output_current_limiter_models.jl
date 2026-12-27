function limit_output_current(
    limiter::Nothing,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
)
    return Id_cnv_ref, Iq_cnv_ref
end

function limit_output_current(
    limiter::PSY.InstantaneousOutputCurrentLimiter,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
)
    d_lim = PSY.get_Id_max(limiter)
    q_lim = PSY.get_Iq_max(limiter)
    Id_cnv_ref2 = clamp(Id_cnv_ref, -d_lim, d_lim)
    Iq_cnv_ref2 = clamp(Iq_cnv_ref, -q_lim, q_lim)
    return Id_cnv_ref2, Iq_cnv_ref2
end

function limit_output_current(
    limiter::PSY.MagnitudeOutputCurrentLimiter,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
)
    limit_value = PSY.get_I_max(limiter)
    theta = atan(Iq_cnv_ref, Id_cnv_ref)
    if (Id_cnv_ref^2 + Iq_cnv_ref^2)^(1 / 2) > limit_value
        Id_cnv_ref2 = limit_value * cos(theta)
        Iq_cnv_ref2 = limit_value * sin(theta)
    else
        Id_cnv_ref2 = Id_cnv_ref
        Iq_cnv_ref2 = Iq_cnv_ref
    end
    return Id_cnv_ref2, Iq_cnv_ref2
end

"""
Share of the limited current in the output of a limiter. The integrators of the voltage control
run with the rest. Only a `PriorityOutputCurrentLimiter` stops them.
"""
_limited_share(::Union{Nothing, PSY.CurrentLimitation}, Id_cnv_ref, Iq_cnv_ref) = 0

function _limited_share(
    limiter::PSY.PriorityOutputCurrentLimiter,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
)
    I_max = PSY.get_I_max(limiter)
    excess = sqrt(Id_cnv_ref^2 + Iq_cnv_ref^2) - I_max
    return clamp(1 + excess / (PRIORITY_LIMITER_BAND * I_max), 0.0, 1.0)
end

"""
Limit of a `PriorityOutputCurrentLimiter`: a current reference above `I_max` becomes the current
with the magnitude `I_max` and the angle `phi_I`, measured from the d axis.
Equation (5) of [arXiv 2607.09058](https://arxiv.org/pdf/2607.09058).

  - The current is `Id + j Iq` with the d axis on the voltage reference, so a positive `phi_I`
    absorbs reactive power. To support the voltage in a fault, use `phi_I < 0`.
  - At the limit, the integrators of the voltage control stop, as in the paper.
    The inverter can still stay at the limit after a fault.
  - The paper changes the output and stops the integrators at once.
    PSID does both in a band of `0.001 I_max` below the limit, so a solver with a variable step can
    follow a reference that moves to the limit from both sides.
"""
function limit_output_current(
    limiter::PSY.PriorityOutputCurrentLimiter,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
)
    λ = _limited_share(limiter, Id_cnv_ref, Iq_cnv_ref)
    d_priority, q_priority =
        PSY.get_I_max(limiter) .* reverse(sincos(PSY.get_phi_I(limiter)))
    return (1 - λ) * Id_cnv_ref + λ * d_priority, (1 - λ) * Iq_cnv_ref + λ * q_priority
end

function limit_output_current(
    limiter::PSY.SaturationOutputCurrentLimiter,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
    ::ACCEPTED_REAL_TYPES,
)
    limit_value = PSY.get_I_max(limiter)
    gain = PSY.get_kw(limiter)
    theta = atan(Iq_cnv_ref, Id_cnv_ref)
    if (Id_cnv_ref^2 + Iq_cnv_ref^2)^(1 / 2) > limit_value
        Id_cnv_ref2 = limit_value * cos(theta)
        Iq_cnv_ref2 = limit_value * sin(theta)
    else
        Id_cnv_ref2 = Id_cnv_ref
        Iq_cnv_ref2 = Iq_cnv_ref
    end
    Del_Vv_d = gain * (Id_cnv_ref - Id_cnv_ref2)
    Del_Vv_q = gain * (Iq_cnv_ref - Iq_cnv_ref2)
    return Id_cnv_ref2, Iq_cnv_ref2, Del_Vv_d, Del_Vv_q
end

function limit_output_current(
    limiter::PSY.HybridOutputCurrentLimiter,
    Id_cnv_ref::ACCEPTED_REAL_TYPES,
    Iq_cnv_ref::ACCEPTED_REAL_TYPES,
    ω::ACCEPTED_REAL_TYPES,
)
    limit_value = PSY.get_I_max(limiter)
    real_imped = PSY.get_rv(limiter)
    imag_imped = PSY.get_lv(limiter)
    theta = atan(Iq_cnv_ref, Id_cnv_ref)
    if (Id_cnv_ref^2 + Iq_cnv_ref^2)^(1 / 2) > limit_value
        Id_cnv_ref2 = limit_value * cos(theta)
        Iq_cnv_ref2 = limit_value * sin(theta)
    else
        Id_cnv_ref2 = Id_cnv_ref
        Iq_cnv_ref2 = Iq_cnv_ref
    end
    Del_Vv_d =
        ω * imag_imped * (Iq_cnv_ref2 - Iq_cnv_ref) +
        real_imped * (Id_cnv_ref - Id_cnv_ref2)
    Del_Vv_q =
        ω * imag_imped * (Id_cnv_ref - Id_cnv_ref2) +
        real_imped * (Iq_cnv_ref - Iq_cnv_ref2)
    return Id_cnv_ref2, Iq_cnv_ref2, Del_Vv_d, Del_Vv_q
end
