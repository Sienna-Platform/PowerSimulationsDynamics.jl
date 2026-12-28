# REGFM_B1 with the example data of its specification

# Table 1 of the specification
b1_parameters(; kwargs...) = (;
    wFlag = false,
    VdrpFlag = false,
    QVFlag = true,
    PQFlag = true,
    FFlag = true,
    ESFlag = true,
    Re = 0.0,
    XL = 0.1,
    mq = 0.05,
    kpv = 0.0,
    kiv = 5.0,
    mp = 0.02,
    dw_lim = (min = -0.05, max = 0.05),
    kpPLL = 0.265,
    kiPLL = 2.65,
    dwPLL_lim = (min = -0.2, max = 0.2),
    Tp = 0.0,
    H = 0.5,
    D1 = 0.0,
    D2 = 100.0,
    wD = 50.0,
    ImaxSS = 1.0,
    kf = 0.9,
    kI = 2.0,
    ImaxF = 1.5,
    TPf = 0.02,
    TQf = 0.02,
    TVf = 0.02,
    TIf = 0.02,
    Ke = 1.0,
    VPLLfrz = 0.05,
    kwargs...,
)

function b1_controls(p)
    pick(names...) = NamedTuple{names}(p)
    return (
        active_power_control = ActiveGridFormingControllerB(;
            pick(:wFlag, :FFlag, :mp, :Tp, :H, :D1, :D2, :wD, :dw_lim, :TPf)...,
        ),
        reactive_power_control = ReactiveGridFormingControllerB(;
            pick(:VdrpFlag, :QVFlag, :mq, :TQf)...,
        ),
        inner_control = GridFormingVoltageControllerB(;
            pick(:PQFlag, :ESFlag, :kpv, :kiv, :ImaxSS, :kf, :kI, :Ke, :TVf, :TIf)...,
        ),
    )
end

b1_pll(p) = LimitedPLL(;
    kp_pll = p.kpPLL,
    ki_pll = p.kiPLL,
    dw_lim = p.dwPLL_lim,
    V_frz = p.VPLLfrz,
)

function b1_for(generator; kwargs...)
    p = b1_parameters(; kwargs...)
    return DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        base_power = get_base_power(generator),
        converter = GridFormingConverter(; ImaxF = p.ImaxF),
        b1_controls(p)...,
        dc_source = FixedDCSource(; voltage = 1.0),
        reference_frame_rotation = b1_pll(p),
        filter = RLFilter(; rf = p.Re, lf = p.XL),
    )
end
