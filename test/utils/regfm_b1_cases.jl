# REGFM_B1 with the example data of its specification

include(joinpath(TEST_FILES_DIR, "aux_models", "REGFM_B1.jl"))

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

b1_for(generator; kwargs...) = REGFM_B1(;
    name = get_name(generator),
    base_power = get_base_power(generator),
    b1_parameters(; kwargs...)...,
)
