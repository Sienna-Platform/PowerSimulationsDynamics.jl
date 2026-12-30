"""
Field current of the machines without saturation, and the exciters that read it.

The reference is the field equation `T'd0 dE/dt = vf - Xad Ifd` with the rate that the machine
gives, so it does not use the equation of the field current.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))

function with_leakage(machine)
    PSY.set_T_AA!(machine, 0.05)
    return machine
end

const FIELD_MACHINES = (
    "OneDOneQMachine" => machine_oneDoneQ,
    "SauerPaiMachine" => machine_sauerpai,
    "AndersonFouadMachine" => machine_anderson,
    "SimpleAFMachine" => machine_simple_anderson,
    "MarconatoMachine" => () -> with_leakage(machine_marconato()),
    "SimpleMarconatoMachine" => () -> with_leakage(machine_simple_marconato()),
)

# Scale of the field flux in the state e'q
flux_scale(::PSY.SynchronousMachineDynamics) = 1.0
flux_scale(m::Union{MarconatoMachine, SimpleMarconatoMachine}) =
    1.0 - PSY.get_T_AA(m) / PSY.get_Td0_p(m)

# Outputs of the unit at the state `x` of the simulation, with its field current from the rate
function field_signals(sim, x)
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, DC_UNIT)
    out = PSID._evaluate_device(wrapper, sim.inputs, x)
    machine = PSY.get_synchronous_machine_dynamics(wrapper)
    avr = PSY.get_excitation_system_dynamics(wrapper)
    ix = PSID.get_local_state_ix(wrapper, typeof(machine))
    rate = out.ode[ix[findfirst(==(:eq_p), PSY.get_states(machine))]]
    Vf = out.inner_vars[PSID.Vf_var]
    avr_ix = PSID.get_local_state_ix(wrapper, typeof(avr))
    states = PSY.get_states(avr)
    return (
        Vt = hypot(out.inner_vars[PSID.VR_gen_var], out.inner_vars[PSID.VI_gen_var]),
        Vf,
        Ifd = Vf - PSY.get_Td0_p(machine) * rate / flux_scale(machine),
        exciter_input = out.inner_vars[PSID.Xad_Ifd_var],
        avr = NamedTuple{Tuple(states)}(
            local_values(x[PSID.get_ix_range(wrapper)], avr_ix),
        ),
        rates = NamedTuple{Tuple(states)}(local_values(out.ode, avr_ix)),
    )
end

field_exac1() = PSY.EXAC1(;
    Tr = 0.02,
    Tb = 1.0,
    Tc = 0.3,
    Ka = 100.0,
    Ta = 0.02,
    Vr_lim = (min = -8.0, max = 8.0),
    Te = 0.6,
    Kf = 0.03,
    Tf = 1.0,
    Kc = 0.2,
    Kd = 0.4,
    Ke = 1.0,
    E_sat = (1.5, 3.0),
    Se = (0.05, 0.3),
)
field_scrx() = psse_controls("SCRX/ThreeBus_SCRX_withRcRfd.dyr").avr

@testset "The field current of $name" for (name, build) in FIELD_MACHINES
    sim = input_simulation(build_controls_case(; machine = build()))
    for k in 1:20
        # States far from the operating point
        x = sim.x0_init .+ 0.5 .* sin.(k .* eachindex(sim.x0_init))
        signals = field_signals(sim, x)
        @test abs(signals.Ifd) > 1e-3
        @test signals.exciter_input ≈ signals.Ifd atol = 1e-10
    end
end

@testset "The start of $exciter with $name" for (name, build) in FIELD_MACHINES,
    (exciter, build_avr) in ("EXAC1" => field_exac1, "SCRX" => field_scrx)

    sys = build_controls_case(; machine = build(), avr = build_avr())
    logs, _ = Test.collect_test_logs() do
        return PSID.SimulationInputs(ResidualModel, sys, ConstantFrequency())
    end
    @test !any(log -> contains(string(log.message), "field current"), logs)
    sim = input_simulation(sys)
    @test sim.status == PSID.BUILT
    signals = field_signals(sim, sim.x0_init)
    @test signals.Ifd ≈ signals.Vf atol = 1e-8
    @test signals.exciter_input ≈ signals.Vf atol = 1e-8
    @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-8
    # The exciter runs before the machine, and it does not read an old field current
    x = sim.x0_init .+ 1e-3
    @test residual_from(sim, x, NaN) == residual_from(sim, x, 0.0)
    jacobian = Matrix(PSID.get_jacobian(ResidualModel, sim.inputs, x, false).Jv)
    @test maximum(abs, jacobian .- difference_jacobian(sim, x)) < 1e-4
end

@testset "An SCRX with a negative field current of $name" for (name, build) in
                                                              FIELD_MACHINES
    avr = field_scrx()
    sim = input_simulation(build_controls_case(; machine = build(), avr))
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, DC_UNIT)
    x = copy(sim.x0_init)
    for state in intersect((:eq_p, :eq_pp, :ψd_pp, :ψd), PSY.get_states(wrapper.device))
        x[PSID.get_global_index(wrapper)[state]] -= 2.0
    end
    signals = field_signals(sim, x)
    @test signals.Ifd < -0.5
    @test signals.Vf ≈ -signals.Ifd * PSY.get_rc_rfd(avr)
end

@testset "The Sauer-Pai machine has the field current of GENROU without saturation" begin
    data = (;
        R = 0.002,
        Td0_p = 8.0,
        Td0_pp = 0.03,
        Tq0_p = 0.4,
        Tq0_pp = 0.05,
        Xd = 1.8,
        Xq = 1.7,
        Xd_p = 0.3,
        Xq_p = 0.55,
        Xd_pp = 0.25,
        Xl = 0.2,
    )
    round_rotor = PSY.RoundRotorQuadratic(; data..., Se = (0.0, 0.0))
    sauer_pai = PSY.SauerPaiMachine(; data..., Xq_pp = data.Xd_pp)
    sim = input_simulation(build_controls_case(; machine = round_rotor))
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, DC_UNIT)
    index = PSID.get_global_index(wrapper)
    base_ratio = PSY.get_base_power(sim.sys) / PSY.get_base_power(wrapper.device)
    for k in 1:20
        x = sim.x0_init .+ 0.5 .* sin.(k .* eachindex(sim.x0_init))
        out = PSID._evaluate_device(wrapper, sim.inputs, x)
        i_d, _ = base_ratio .* (PSID.ri_dq(x[index[:δ]]) * out.current)
        states = [0.0, 0.0, x[index[:eq_p]], 0.0, x[index[:ψ_kd]], 0.0]
        @test PSID._machine_field_current(sauer_pai, states, i_d) ≈
              out.inner_vars[PSID.Xad_Ifd_var] atol = 1e-10
    end
end

# Two units, an infinite source and three lines. The unit at bus 102 has the machine and the exciter.
function build_trip_case(machine, avr)
    sys = build_input_case("psid_test_threebus_marconato")
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    generator = get_component(ThermalStandard, sys, DC_UNIT)
    remove_component!(sys, unit)
    new_unit = DynamicGenerator(;
        name = DC_UNIT,
        frequency_ref = PSY.get_frequency_ref(unit),
        synchronous_machine_dynamics = machine,
        shaft = shaft_damping(),
        excitation_system_dynamics = avr,
        turbine_governor_dynamics = tg_none(),
        power_system_stabilizer_dynamics = pss_none(),
    )
    add_component!(sys, new_unit, generator)
    return sys
end

# The model of Sauer-Pai is exact, and that of Marconato is approximate
@testset "A line trip with $name and EXAC1A, $(nameof(typeof(solver)))" for name in (
        "SauerPaiMachine",
        "MarconatoMachine",
    ),
    (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

    m, avr = EXAC1A_MODEL, ac_exac1a()
    sim = input_simulation(
        build_trip_case(Dict(FIELD_MACHINES)[name](), avr),
        BranchTrip(1.0, Line, "BUS 1-BUS 3-i_1");
        model,
        tspan = (0.0, 5.0),
    )
    @test execute!(sim, solver; abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    signals(t) = field_signals(sim, results.solution(t; continuity = :right))
    times = collect(0.0:0.05:5.0)
    _, Vf = get_field_voltage_series(results, DC_UNIT; dt = times)
    _, I_fd = get_field_current_series(results, DC_UNIT; dt = times)
    x0, V_ref = m.start(avr, signals(0.0).Vt, Vf[1], signals(0.0).Ifd)
    function inputs(t)
        (; Vt, Ifd) = signals(t)
        return (; V_ref, Vt, Ifd)
    end
    diagram = solve(
        ODEProblem(ac_diagram!, x0, (0.0, 5.0), (m, avr, inputs)),
        Rodas5P();
        abstol = 1e-9,
        reltol = 1e-9,
        tstops = [1.0],
        saveat = times,
    )
    for (k, t) in enumerate(times)
        t == 1.0 && continue
        @test Vf[k] ≈ m.signals(diagram(t), avr, inputs(t)).Vf atol = 1e-6
        @test I_fd[k] ≈ inputs(t).Ifd atol = 1e-6
    end
    @test maximum(abs, I_fd .- I_fd[1]) > 0.05
end

function esac1a_with_field_current()
    avr = psse_controls("AC1A/ThreeBus_ESAC1A.dyr").avr
    PSY.set_Kc!(avr, 0.2)
    PSY.set_Kd!(avr, 0.4)
    return avr
end
function exst1_with_field_current()
    avr =
        psse_controls(
            "EXST1/TVC_System.dyr";
            raw = "TVC_System_32.raw",
            name = "generator-2-1",
        ).avr
    PSY.set_Vr_lim!(avr, (min = 0.0, max = 3.0))
    PSY.set_Kc!(avr, 0.3)
    return avr
end
function esst1a_with_field_current(; kwargs...)
    avr = esst1a_avr()
    PSY.set_Va_lim!(avr, (min = -6.3, max = 6.3))
    foreach(((name, value),) -> setproperty!(avr, name, value), pairs(kwargs))
    return avr
end
function st6b_with_field_current()
    avr = psse_controls("ST6B/ThreeBus_ST6B.dyr").avr
    PSY.set_I_lr!(avr, 1.8)
    return avr
end

# Regulator output of the ST6B, without the gains that are zero in its data
function st6b_regulator(avr, s)
    VA = clamp(avr.K_pa * (s.V_ref - s.avr.Vm) + avr.K_ia * s.avr.x_i, avr.Va_lim...)
    return clamp(avr.K_m * (VA - s.avr.Vg) + avr.K_ff * VA, avr.Vr_lim...)
end

# Machine, exciter, and its field voltage without and with the field current
const FIELD_CURRENT_CASES = (
    "the rectifier of ESAC1A" => (
        machine_sauerpai,
        esac1a_with_field_current,
        (avr, s) -> s.avr.Ve,
        (avr, s) -> rectifier_output(s.avr.Ve, avr.Kc * s.Ifd),
    ),
    "the upper limit of EXST1" => (
        machine_anderson,
        exst1_with_field_current,
        (avr, s) -> s.avr.Vr,
        (avr, s) -> min(s.avr.Vr, avr.Vr_lim.max * s.Vt - avr.Kc * s.Ifd),
    ),
    "the upper limit of ESST1A" => (
        machine_simple_marconato,
        () -> esst1a_with_field_current(;
            Vr_lim = (min = 0.0, max = 4.0),
            Kc = 0.5,
            K_lr = 0.0,
        ),
        (avr, s) -> s.avr.Va,
        (avr, s) -> min(s.avr.Va, avr.Vr_lim.max * s.Vt - avr.Kc * s.Ifd),
    ),
    "the field current limiter of ESST1A" => (
        machine_marconato,
        () -> esst1a_with_field_current(; Kc = 0.0, K_lr = 2.0, I_lr = 1.8),
        (avr, s) -> s.avr.Va,
        (avr, s) -> s.avr.Va - avr.K_lr * max(s.Ifd - avr.I_lr, 0.0),
    ),
    "the field current limiter of ST6B" => (
        machine_oneDoneQ,
        st6b_with_field_current,
        (avr, s) -> st6b_regulator(avr, s) * s.avr.Vm,
        (avr, s) ->
            min(st6b_regulator(avr, s), avr.K_lr * (avr.K_ci * avr.I_lr - s.Ifd)) *
            s.avr.Vm,
    ),
)

@testset "The field current acts on $name" for (name, case) in FIELD_CURRENT_CASES
    build_machine, build_avr, without, with = case
    avr = build_avr()
    sys = build_controls_case(; machine = build_machine(), avr)
    unit = get_component(DynamicGenerator, sys, DC_UNIT)
    V_ref0 = PSID.get_V_ref(PSID.get_dynamic_wrapper(input_simulation(sys).inputs, DC_UNIT))
    step = ControlReferenceChange(0.5, unit, :V_ref, V_ref0 + 0.1)
    sim = input_simulation(sys, step; model = MassMatrixModel, tspan = (0.0, 3.0))
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED
    solution = read_results(sim).solution
    signals = map(0.51:0.02:3.0) do t
        return (; field_signals(sim, solution(t))..., V_ref = V_ref0 + 0.1)
    end
    @test maximum(s -> abs(s.Vf - with(avr, s)), signals) < 1e-10
    @test maximum(s -> abs(s.Vf - without(avr, s)), signals) > 0.1
end

@testset "The ESAC1A has the field current in its exciter load" begin
    avr = esac1a_with_field_current()
    sim = input_simulation(build_controls_case(; machine = machine_sauerpai(), avr))
    s = field_signals(sim, sim.x0_init .+ 0.01)
    V_R = clamp(s.avr.Vr2, avr.Vr_lim...)
    @test avr.Te * s.rates.Ve ≈ V_R - avr.Ke * s.avr.Ve - avr.Kd * s.Ifd atol = 1e-10
end

@testset "A $(nameof(typeof(machine))) with a T_AA that is not smaller than Td0_p" for machine in
                                                                                       (
    machine_marconato(),
    machine_simple_marconato(),
)
    PSY.set_T_AA!(machine, PSY.get_Td0_p(machine))
    sys = build_controls_case(; machine)
    @test_throws "$DC_UNIT: $(nameof(typeof(machine))) has T_AA = 5.89 and Td0_p = 5.89" begin
        PSID.SimulationInputs(ResidualModel, sys, ConstantFrequency())
    end
end
