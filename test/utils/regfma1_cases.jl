# REGFM_A1 with the example data of its specification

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

function gfm_controls(p)
    pick(names...) = NamedTuple{names}(p)
    return (
        active_power_control = ActiveGridFormingControllerA(;
            pick(:TPf, :mp, :P_lim, :kppmax, :kipmax)...,
        ),
        reactive_power_control = ReactiveGridFormingControllerA(;
            pick(:TQf, :mq, :Q_lim, :kpqmax, :kiqmax, :QVFlag)...,
        ),
        inner_control = GridFormingVoltageControllerA(;
            pick(:TVf, :kpv, :kiv, :E_lim, :VFlag)...,
        ),
    )
end

function gfm_for(generator; kwargs...)
    p = gfm_parameters(; kwargs...)
    return DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        base_power = get_base_power(generator),
        converter = GridFormingConverter(; ImaxF = p.ImaxF),
        gfm_controls(p)...,
        dc_source = FixedDCSource(; voltage = 1.0),
        reference_frame_rotation = FixedFrequency(),
        filter = RLFilter(; rf = p.Re, lf = p.XL),
    )
end
