# REGFM_A1 with the example data of its specification

include(joinpath(TEST_FILES_DIR, "aux_models", "REGFM_A1.jl"))

# Table 1 of the specification. The gains of the Q limit controllers depend on VFlag.
gfm_parameters(; VFlag = true, kwargs...) = (;
    TPf = 0.01,
    TQf = 0.01,
    TVf = 0.01,
    XL = 0.15,
    ImaxF = 2.0,
    E_lim = (min = 0.0, max = 1.15),
    P_lim = (min = 0.0, max = 0.9),
    Q_lim = (min = -0.44, max = 0.44),
    mp = 0.01,
    mq = 0.05,
    kpv = 0.0,
    kiv = 5.86,
    kppmax = 0.01,
    kipmax = 0.1,
    kpqmax = VFlag ? 3.0 : 0.1,
    kiqmax = VFlag ? 20.0 : 10.0,
    VFlag = VFlag,
    QVFlag = true,
    Re = 0.0,
    kwargs...,
)

gfm_for(generator; kwargs...) = REGFM_A1(;
    name = get_name(generator),
    base_power = get_base_power(generator),
    gfm_parameters(; kwargs...)...,
)
