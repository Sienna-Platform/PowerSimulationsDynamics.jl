# Data for the machines GENTPJ and GENQEC, the exciters ESAC7C, ESST4C and REXS, and the governors
# GGOV3, HYG3, HYGOV4 and HYGOVR. The numbers of the exciters and governors are made up.

# Three bus case of a PSS/E validation, with other models in the generator at bus 102. Each function
# takes the old model and gives the new one.
function threebus_case(
    name;
    dyr = "ThreeBus_$name.dyr",
    machine = identity,
    exciter = identity,
    governor = identity,
    kwargs...,
)
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse", name)
    sys, _ = load_case(joinpath(folder, "ThreeBusMulti.raw"), joinpath(folder, dyr))
    foreach(
        transform_load_to_constant_impedance,
        collect(get_components(StandardLoad, sys)),
    )
    gen = get_component(ThermalStandard, sys, "generator-102-1")
    old = get_dynamic_injector(gen)
    remove_component!(sys, old)
    new = DynamicGenerator(;
        name = get_name(gen),
        frequency_ref = PSY.get_frequency_ref(old),
        synchronous_machine_dynamics = machine(PSY.get_synchronous_machine_dynamics(old)),
        shaft = PSY.get_shaft(old),
        excitation_system_dynamics = exciter(PSY.get_excitation_system_dynamics(old)),
        turbine_governor_dynamics = governor(PSY.get_turbine_governor_dynamics(old)),
        power_system_stabilizer_dynamics = PSY.get_power_system_stabilizer_dynamics(old),
        base_power = PSY.get_base_power(old),
        kwargs...,
    )
    add_component!(sys, new, gen)
    return sys
end

threebus_simulation(
    sys;
    tspan = (0.0, 20.0),
    model = ResidualModel,
    event = BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1"),
) = Simulation!(model, sys, mktempdir(), tspan, event)

# Largest derivative at the start
start_residual(sim) = LinearAlgebra.norm(start_derivatives(sim.problem, sim), Inf)
function start_derivatives(problem::SciMLBase.DAEProblem, sim)
    f = similar(sim.x0_init)
    problem.f(f, zero(f), sim.x0_init, sim.inputs, 0.0)
    return f
end
function start_derivatives(problem, sim)
    f = similar(sim.x0_init)
    problem.f(f, sim.x0_init, sim.inputs, 0.0)
    return f
end

######################################### Machines #########################################

const ROUND_ROTOR_DATA = (
    R = 0.01, Xl = 0.15, Td0_p = 6.7, Td0_pp = 0.039, Tq0_p = 0.586, Tq0_pp = 0.079,
    Xd = 2.12, Xq = 2.02, Xd_p = 0.26, Xq_p = 0.464, Xd_pp = 0.195, Xq_pp = 0.21,
    Se = (0.057, 0.441),
)
# A salient pole machine has no transient winding in the q axis
const SALIENT_DATA = (; ROUND_ROTOR_DATA..., Tq0_p = 0.0, Xq_p = ROUND_ROTOR_DATA.Xq)

const SATURATED_MACHINES = (
    "GENTPJ" => () -> GENTPJ(; ROUND_ROTOR_DATA..., Kis = 0.03),
    "GENTPJ, salient" => () -> GENTPJ(; SALIENT_DATA..., Kis = 0.1),
    "GENQEC, exponential" =>
        () -> GENQEC(; ROUND_ROTOR_DATA..., Kw = 0.1, sat_flag = 0),
    "GENQEC" => () -> GENQEC(; ROUND_ROTOR_DATA..., Kw = 0.1),
    "GENQEC, quadratic" => () -> GENQEC(; ROUND_ROTOR_DATA..., Kw = 0.1, sat_flag = 2),
    "GENQEC, salient" => () -> GENQEC(; SALIENT_DATA..., Kw = 0.1),
)

######################################### Exciters #########################################

const WIDE_LIMITS = (min = -100.0, max = 100.0)
const REGULATOR_DATA = (Tr = 0.01, K_pr = 20.0, K_ir = 10.0, Vr_lim = WIDE_LIMITS)
const ROTATING_DATA = (E_sat = (3.0, 4.0), Se = (0.05, 0.2), Ke = 1.0, Te = 0.8)

avr_esac7c(; kwargs...) = ESAC7C(;
    REGULATOR_DATA...,
    ROTATING_DATA...,
    K_dr = 0.0,
    T_dr = 0.0,
    K_pa = 5.0,
    K_ia = 1.0,
    Va_lim = (min = -20.0, max = 20.0),
    Kp = 0.0,
    Kl = 10.0,
    K_f1 = 0.0,
    K_f2 = 1.0,
    K_f3 = 0.0,
    T_f3 = 1.0,
    Kc = 0.15,
    Kd = 0.6,
    VFE_max = 15.0,
    VE_min = 0.0,
    kwargs...,
)

avr_esst4c(; kwargs...) = ESST4C(;
    REGULATOR_DATA...,
    K_pm = 1.0,
    K_im = 0.0,
    Vm_lim = WIDE_LIMITS,
    Ta = 0.02,
    Va_lim = (min = -5.0, max = 5.0),
    Kg = 0.0,
    Tg = 0.0,
    VG_max = 100.0,
    Kp = 6.0,
    Ki = 0.0,
    Xl = 0.0,
    thetap = 0.0,
    Kc = 0.1,
    VB_max = 8.0,
    kwargs...,
)

avr_rexs(; kwargs...) = REXS(;
    ROTATING_DATA...,
    Tr = 0.01,
    K_vp = 100.0,
    K_vi = 0.0,
    Vi_max = 0.0,
    Ta = 0.01,
    Tb1 = 0.0,
    Tc1 = 0.0,
    Tb2 = 0.0,
    Tc2 = 0.0,
    Vr_lim = (min = -30.0, max = 30.0),
    Kf = 0.05,
    Tf = 1.0,
    T_f1 = 0.0,
    T_f2 = 0.0,
    feedback_flag = 1,
    K_ip = 5.0,
    K_ii = 0.0,
    Tp = 0.0,
    Vf_lim = (min = -20.0, max = 20.0),
    Kh = 0.0,
    Kc = 0.1,
    Kd = 0.4,
    kwargs...,
)

const REGULATOR_EXCITERS = (
    "ESAC7C" => () -> avr_esac7c(),
    "ESAC7C, terminal source" => () -> avr_esac7c(; Kp = 5.0, K_f1 = 0.1),
    "ESAC7C, constant source and PID" =>
        () -> avr_esac7c(;
            SW1_Flag = 2, Kp = 2.0, K_dr = 2.0, T_dr = 0.05, K_f3 = 0.02, K_ia = 0.0,
        ),
    "ESAC7C, proportional" => () -> avr_esac7c(; K_pr = 80.0, K_ir = 0.0),
    "ESAC7C, compound source" =>
        () -> avr_esac7c(;
            Kp = 5.0, Ki = 0.5, Xl = 0.05, thetap = 10.0, Kc1 = 0.1, VB_max = 8.0,
        ),
    "ESAC7C, field voltage source" => () -> avr_esac7c(; SW2_Flag = 2, Kr = 2.0),
    "ESST4C" => () -> avr_esst4c(; Ki = 0.5, Xl = 0.05, thetap = 10.0),
    "ESST4C, constant source" => () -> avr_esst4c(; SW1_Flag = 2, Kp = 3.0, Kc = 0.0),
    "ESST4C, inner loop" =>
        () -> avr_esst4c(; K_pm = 2.0, K_im = 3.0, Kg = 0.5, Tg = 0.05),
    "REXS" => () -> avr_rexs(; Kh = 1.0),
    "REXS, regulator feedback" =>
        () -> avr_rexs(;
            feedback_flag = 0, T_f1 = 0.1, T_f2 = 0.2, K_ip = 1.0, Ta = 0.0,
        ),
    "REXS, two PI" =>
        () -> avr_rexs(;
            feedback_flag = 2, F_1imf = 1.0, speed_flag = true, K_vp = 20.0,
            K_vi = 10.0,
            Vi_max = 0.2, K_ii = 2.0, Kh = 1.0, Tp = 0.01, Tc1 = 0.5, Tb1 = 1.0,
            Tc2 = 0.1,
            Tb2 = 0.2,
        ),
    "REXS, compounding" =>
        () -> avr_rexs(; Kh = 1.0, limit_flag = 1, Xc = 0.2, VC_max = 1.0),
)

######################################### Governors ########################################

# This data needs `GGOV1_DATA` of `governor_diagrams.jl`
tg_ggov3(; kwargs...) = GGOV3(; GGOV1_DATA..., kwargs...)

const HYDRO_DATA = (
    Tp = 0.05,
    V_lim = (min = -0.15, max = 0.15),
    G_lim = (min = 0.0, max = 1.0),
    Tw = 1.3,
    At = 1.2,
    q_nl = 0.08,
    D_turb = 0.0,
    gate_curve = [(x = 0.1, y = 0.0), (x = 0.5, y = 0.6), (x = 0.9, y = 0.95)],
)

tg_hyg3(; kwargs...) = HYG3(;
    HYDRO_DATA...,
    PID_Flag = true,
    R_gate = 0.05,
    R_elec = 0.0,
    Tt = 0.0,
    Td = 0.05,
    K1 = 0.5,
    K2 = 1.5,
    Ki = 0.3,
    Tf = 0.1,
    Kg = 2.0,
    kwargs...,
)
tg_hygov4(; kwargs...) =
    HYGOV4(; HYDRO_DATA..., R_perm = 0.05, R_temp = 0.4, Tr = 6.0, Tg = 0.5, kwargs...)
tg_hygovr(; kwargs...) = HYGOVR(;
    HYDRO_DATA...,
    R = 0.05,
    Td = 0.02,
    Tt = 0.0,
    T1 = 2.0,
    T2 = 0.1,
    T3 = 1.0,
    T4 = 0.1,
    T5 = 0.0,
    T6 = 0.0,
    T7 = 0.0,
    T8 = 0.0,
    Ki = 0.5,
    P_lim = (min = 0.0, max = 1.0),
    Kg = 2.0,
    kwargs...,
)

const HYDRO_GOVERNORS = (
    "HYG3" => () -> tg_hyg3(),
    "HYG3, double derivative" =>
        () -> tg_hyg3(; PID_Flag = false, K1 = 1.0, K2 = 0.1, Ki = 2.0),
    "HYG3, electrical droop" =>
        () -> tg_hyg3(;
            h0 = 0.95, R_gate = 0.0, R_elec = 0.05, Tt = 0.5, Td = 0.0, K1 = 0.0,
            db = 3e-4,
        ),
    "HYGOV4" => () -> tg_hygov4(),
    "HYGOVR" => () -> tg_hygovr(),
)
