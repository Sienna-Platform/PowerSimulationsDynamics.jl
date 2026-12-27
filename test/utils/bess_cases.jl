# Cases of the plant control of a battery behind a line to an infinite bus

using PowerSimulationsDynamics: BESSInverter

const BESS = "generator-102-1"
const BESS_W0 = 2 * π * 60.0
const BESS_BASE = 45.0
const BESS_FILTER = (lf = 0.08, rf = 0.003, lg = 0.05, rg = 0.005)
const BESS_X_LINE = 0.045            # on the base of the battery
const BESS_T_CONVERTER = 0.02        # each of T_iq and T_g
const BESS_TOLERANCES = (abstol = 1e-9, reltol = 1e-9, dtmax = 5e-3)
const BESS_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

# Table I of the paper. It does not give K_wd, P_lim and Q_lim: 1.0 and 1 pu are our values.
const BESS_ACTIVE = (
    T_rf = 0.02,
    K_osc = 2552.0,
    K_w = 1.0,
    T_w = 0.031,
    T_l1 = 0.1,
    T_l2 = 0.068,
    T_lg1 = 0.0,
    T_lg2 = 0.0,
    K_d = 500.0,
    db_p = 1e-4,
    K_pf = 3000.0,
    K_if = 2000.0,
    K_wd = 1.0,
    P_lim = (min = -1.0, max = 1.0),
    dP_lim = (min = -99.0, max = 99.0),
)
const BESS_REACTIVE = (
    T_p = 0.02,
    T_rv = 0.02,
    db_q = 1e-4,
    Kp_vr = 35.0,
    Ki_vr = 150.0,
    Q_lim = (min = -1.0, max = 1.0),
)
# The PLL of the paper has the gains 60 and 1400 in rad/s, and no filter.
const PAPER_PLL =
    (atan = true, frequency_lp = 500.0, kp_pll = 60 / BESS_W0, ki_pll = 1400 / BESS_W0)
const REDUCED_PLL = (atan = false, frequency_lp = 66.0, kp_pll = 0.05, ki_pll = 1.0)

bess_parameters(; kwargs...) = (;
    FL_P = 0,
    FL_Q = 0,
    BESS_ACTIVE...,
    BESS_REACTIVE...,
    pll = PAPER_PLL,
    I_max = 1.2,
    kwargs...,
)

bess_active(p) = ActiveOuterBESSController(; p[(:FL_P, keys(BESS_ACTIVE)...)]...)
bess_reactive(p) = ReactiveOuterBESSController(; p[(:FL_Q, keys(BESS_REACTIVE)...)]...)
bess_pll(pll) = (pll.atan ? KauraPLL : ReducedOrderPLL)(;
    pll.frequency_lp,
    pll.kp_pll,
    pll.ki_pll,
)
bess_pll(pll::PSY.ReferenceFrameRotation) = pll

# Lags only: no ramp limit, and no logic for a low or a high voltage.
bess_converter() = RenewableEnergyVoltageConverterTypeA(;
    T_g = BESS_T_CONVERTER,
    Rrpwr = 999.0,
    Brkpt = 0.9,
    Zerox = 0.4,
    Lvpl1 = 1.22,
    Vo_lim = 1.2,
    Lv_pnts = (min = 0.0, max = 0.01),
    Io_lim = -1.3,
    T_fltr = 0.02,
    K_hv = 0.0,
    Iqr_lims = (min = -999.0, max = 999.0),
    Accel = 0.0,
    Lvpl_sw = 0,
)

bess_inner(; I_max = 1.2, Q_Flag = false, Ke = 0.0, K_qv = 0.0, V_ref0 = 0.0) =
    RECurrentControlB(;
        Q_Flag,
        Ke,
        PQ_Flag = true,
        Vdip_lim = (min = -99.0, max = 99.0),
        T_rv = 0.02,
        dbd_pnts = (-0.01, 0.01),
        K_qv,
        Iqinj_lim = (min = -1.1, max = 1.1),
        V_ref0,
        K_vp = 10.0,
        K_vi = 60.0,
        T_iq = BESS_T_CONVERTER,
        I_max,
    )

bess_filter(; lg = BESS_FILTER.lg, rg = BESS_FILTER.rg) = LCLFilter(;
    lf = BESS_FILTER.lf,
    rf = BESS_FILTER.rf,
    cf = 0.0,
    lg,
    rg,
    ext = Dict{String, Any}("is_filter_differential" => 0.0),
)

bess_for(
    generator,
    p;
    converter = bess_converter(),
    inner = bess_inner(; p.I_max),
    filter = bess_filter(),
    active = bess_active(p),
    reactive = bess_reactive(p),
) =
    PSY.DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        converter,
        active_power_control = active,
        reactive_power_control = reactive,
        inner_control = inner,
        dc_source = FixedDCSource(; voltage = 1.0),
        reference_frame_rotation = bess_pll(p.pll),
        filter,
        base_power = get_base_power(generator),
    )

# One battery of 45 MVA behind a line to an infinite bus, `P` in per unit on its base
function bess_case(p; P = 0.4, V = 1.003, kwargs...)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "OMIB.raw"))
    x = BESS_X_LINE * 100.0 / BESS_BASE
    add_source_to_ref(sys, x / 2)
    PSY.set_x!(only(get_components(Line, sys)), x / 2 * u"SU")
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 101), 1.0)
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 102), V)
    generator = only(get_components(ThermalStandard, sys))
    PSY.rebase_component!(generator, BESS_BASE)
    PSY.set_active_power_setpoint!(generator, P * u"CU")
    add_component!(sys, bess_for(generator, p; kwargs...), generator)
    return sys
end

function bess_simulation(
    sys,
    perturbations = PSID.Perturbation[];
    model = MassMatrixModel,
    tspan = (0.0, 2.0),
)
    sim = Simulation(model, sys, mktempdir(), tspan, perturbations)
    @test sim.status == PSID.BUILT
    return sim
end

# Name, parameters and events `(time, input, step)`
const FAST_RAMP = (min = -0.5, max = 0.5)
const BESS_MODES = [
    ("FL_P 0, step of P_ref", (;), [(0.1, :P_ref, 0.1)]),
    ("FL_P 0, step of Q_ref", (;), [(0.1, :Q_ref, -0.1)]),
    ("FL_P 1, step of the frequency reference", (; FL_P = 1), [(0.1, :ω_ref, 2e-4)]),
    ("FL_P 1, angle jump", (; FL_P = 1), [(0.1, :θ, 0.02)]),
    (
        "FL_P 1, second lead-lag",
        (; FL_P = 1, T_lg1 = 0.05, T_lg2 = 0.03),
        [(0.1, :θ, 0.02)],
    ),
    (
        "FL_P 1, at its limit",
        (; FL_P = 1, P_lim = (min = -0.3, max = 0.9)),
        [(0.1, :ω_ref, 1e-3)],
    ),
    ("FL_P 2, droop", (; FL_P = 2), [(0.1, :ω_ref, 5e-4)]),
    (
        "FL_P 2, droop at its limit",
        (; FL_P = 2, P_lim = (min = -0.3, max = 0.9)),
        [(0.1, :ω_ref, -4e-3)],
    ),
    ("FL_P 2, droop, angle jump", (; FL_P = 2), [(0.1, :θ, 0.02)]),
    ("FL_P 2, droop, ramp limit", (; FL_P = 2, dP_lim = FAST_RAMP), [(0.1, :ω_ref, 5e-4)]),
    ("FL_P 2, PI", (; FL_P = 2, K_d = 0.0), [(0.1, :ω_ref, 5e-5)]),
    (
        "FL_P 2, PI at its limit",
        (; FL_P = 2, K_d = 0.0, P_lim = (min = -0.3, max = 0.9)),
        [(0.1, :ω_ref, -5e-4), (0.6, :ω_ref, 0.0)],
    ),
    ("FL_P 3, droop", (; FL_P = 3), [(0.1, :ω_ref, 3e-4)]),
    ("FL_P 3, PI", (; FL_P = 3, K_d = 0.0), [(0.1, :ω_ref, 5e-5)]),
    ("FL_P 3, ramp limit", (; FL_P = 3, dP_lim = FAST_RAMP), [(0.1, :ω_ref, 3e-4)]),
    ("FL_P 3, reduced order PLL", (; FL_P = 3, pll = REDUCED_PLL), [(0.1, :θ, 0.02)]),
    ("FL_Q 1, step of P_ref", (; FL_Q = 1), [(0.1, :P_ref, 0.1)]),
    ("FL_Q 2, step of V_ref", (; FL_Q = 2), [(0.1, :V_ref, 0.005)]),
    ("FL_Q 2, voltage of the infinite bus", (; FL_Q = 2), [(0.1, :E, -0.01)]),
    ("FL_P 3 and FL_Q 2", (; FL_P = 3, FL_Q = 2), [(0.1, :ω_ref, 3e-4), (0.5, :E, -0.01)]),
    (
        "no time constants",
        (; FL_P = 3, FL_Q = 1, T_rf = 0.0, T_l1 = 0.0, T_l2 = 0.0, T_p = 0.0, T_rv = 0.0),
        [(0.1, :θ, 0.01)],
    ),
    ("no washout", (; FL_P = 1, T_w = 0.0), [(0.1, :ω_ref, 2e-4)]),
]
