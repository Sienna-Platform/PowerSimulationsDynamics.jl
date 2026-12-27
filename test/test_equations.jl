"""
Test small systems against results that do not come from the simulation: phasor equations,
the power flow, or the same system built in another way.
"""

# Three buses in a ring of lines, a machine at 101 and 102, and a constant impedance load at 103.
function build_equation_case(
    machine = machine_marconato();
    avr = AVRSimple(1.0),
    pss = pss_none(),
    base_frequency = 60.0,
)
    raw = joinpath(TEST_FILES_DIR, "data_tests/ThreeBusMultiLoad.raw")
    sys = load_case(raw; base_frequency)
    for generator in collect(get_components(ThermalStandard, sys))
        dynamic_generator = DynamicGenerator(;
            name = get_name(generator),
            frequency_ref = 60.0,
            synchronous_machine_dynamics = machine,
            shaft = shaft_damping(),
            excitation_system_dynamics = deepcopy(avr),
            turbine_governor_dynamics = tg_none(),
            power_system_stabilizer_dynamics = pss,
        )
        add_component!(sys, dynamic_generator, generator)
    end
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    return sys
end

function run_equation_case(sys, perturbations...; kwargs...)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, perturbations);
        kwargs...,
    )
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

@testset "Field voltage of $(nameof(typeof(machine)))" for machine in (
    machine_anderson(),
    machine_simple_anderson(),
)
    results = read_results(run_equation_case(build_equation_case(machine)))
    for (name, bus) in (("generator-101-1", 101), ("generator-102-1", 102))
        V = get_voltage_magnitude_series(results, bus)[2][1]
        P = get_activepower_series(results, name)[2][1]
        Q = get_reactivepower_series(results, name)[2][1]
        # The q axis has the direction of V + j Xq I, and Vf = v_q + Xd i_d (R = 0)
        I = complex(P, -Q) / V
        q_axis = cis(angle(V + im * PSY.get_Xq(machine) * I))
        expected = real(V * conj(q_axis)) - PSY.get_Xd(machine) * imag(I * conj(q_axis))
        Vf = get_field_voltage_series(results, name)[2]
        @test maximum(abs, Vf .- expected) < 1e-6
    end
end

@testset "Series of $machine_type with saturation" for machine_type in (
    RoundRotorQuadratic,
    RoundRotorExponential,
    SalientPoleQuadratic,
    SalientPoleExponential,
)
    q_axis = if machine_type <: Union{RoundRotorQuadratic, RoundRotorExponential}
        (Tq0_p = 0.4, Xq_p = 0.55)
    else
        (;)
    end
    machine = machine_type(;
        R = 0.01,
        Td0_p = 8.0,
        Td0_pp = 0.03,
        Tq0_pp = 0.05,
        Xd = 1.8,
        Xq = 1.7,
        Xd_p = 0.3,
        Xd_pp = 0.25,
        Xl = 0.2,
        Se = (0.1, 0.4),
        q_axis...,
    )
    sys = build_equation_case(machine)
    sim = run_equation_case(sys, BranchTrip(0.1, Line, "BUS 1-BUS 3-i_1"))
    results, inputs = read_results(sim), PSID.get_simulation_inputs(sim)
    for generator in get_components(ThermalStandard, sys)
        name = get_name(generator)
        wrapper = PSID.get_dynamic_wrapper(inputs, name)
        times, P = get_activepower_series(results, name)
        Q = get_reactivepower_series(results, name)[2]
        I_fd = get_field_current_series(results, name)[2]
        # A steady field has a current equal to its voltage
        @test I_fd[1] ≈ get_field_voltage_series(results, name)[2][1] atol = 1e-6
        # In the transient, the series follow the equations of the model
        for time in (0.0, 0.15, 0.5, 1.0)
            ix = findlast(t -> isapprox(t, time; atol = 1e-9), times)
            x = results.solution.u[findlast(==(times[ix]), results.solution.t)]
            bus = PSID.get_bus_ix(wrapper)
            V = complex(x[bus], x[bus + PSID.get_bus_count(inputs)])
            I_r, I_i, inner_vars = [0.0], [0.0], zeros(PSID.GEN_INNER_VARS_SIZE)
            states = x[PSID.get_ix_range(wrapper)]
            PSID.device!(
                states,
                similar(states),
                real(V),
                imag(V),
                I_r,
                I_i,
                [1.0],
                inner_vars,
                wrapper,
                nothing,
                time,
            )
            @test complex(P[ix], Q[ix]) ≈ V * complex(I_r[1], -I_i[1]) atol = 1e-8
            @test I_fd[ix] ≈ inner_vars[PSID.Xad_Ifd_var] atol = 1e-8
        end
    end
end

# A shunt of resistance and reactance `z` (pu) at a bus from `t_on` to `t_off`
function shunt_fault(sys, bus, z, t_on, t_off)
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
    faulted = copy(ybus.data)
    ix = PNM.get_bus_lookup(ybus)[bus]
    faulted[ix, ix] += 1 / z
    return NetworkSwitch(t_on, faulted), NetworkSwitch(t_off, ybus)
end

@testset "No saturation below the threshold: $(nameof(typeof(device)))" for device in (
    RoundRotorQuadratic(;
        R = 0.0,
        Td0_p = 7.4,
        Td0_pp = 0.03,
        Tq0_p = 0.06,
        Tq0_pp = 0.033,
        Xd = 0.8979,
        Xq = 0.646,
        Xd_p = 0.2995,
        Xq_p = 0.646,
        Xd_pp = 0.23,
        Xl = 0.1,
        Se = (0.1, 0.8),
    ),
    SalientPoleQuadratic(;
        R = 0.0,
        Td0_p = 7.4,
        Td0_pp = 0.03,
        Tq0_pp = 0.033,
        Xd = 0.8979,
        Xq = 0.646,
        Xd_p = 0.2995,
        Xd_pp = 0.23,
        Xl = 0.1,
        Se = (0.1, 0.8),
    ),
    EXAC1(;
        Tr = 0.0,
        Tb = 0.0,
        Tc = 0.0,
        Ka = 400.0,
        Ta = 0.02,
        Vr_lim = (-8.0, 8.0),
        Te = 0.8,
        Kf = 0.03,
        Tf = 1.0,
        Kc = 0.2,
        Kd = 0.38,
        Ke = 1.0,
        E_sat = (3.0, 4.0),
        Se = (0.03, 0.1),
    ),
    ESAC1A(;
        Tr = 0.0,
        Tb = 0.0,
        Tc = 0.0,
        Ka = 400.0,
        Ta = 0.02,
        Va_lim = (-14.5, 14.5),
        Te = 0.8,
        Kf = 0.03,
        Tf = 1.0,
        Kc = 0.2,
        Kd = 0.38,
        Ke = 1.0,
        E_sat = (3.0, 4.0),
        Se = (0.03, 0.1),
        Vr_lim = (-5.43, 6.03),
    ),
)
    A, B = PSY.get_saturation_coeffs(device)
    @test A > 0 && B > 0
    for x in (0.2 * A, 0.5 * A, A)
        @test PSID.saturation_function(device, x) == 0
    end
    @test PSID.saturation_function(device, 1.2 * A) ≈ B * (0.2 * A)^2 / (1.2 * A)
end

@testset "Fault near a machine with saturation" begin
    machine = RoundRotorQuadratic(;
        R = 0.0,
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
        Se = (0.1, 0.8),
    )
    sys = build_equation_case(machine)
    sim = run_equation_case(sys, shunt_fault(sys, 102, 0.01im, 0.1, 0.25)...)
    results, name = read_results(sim), "generator-102-1"
    times, I_fd = get_field_current_series(results, name)
    P = get_activepower_series(results, name)[2]
    Q = get_reactivepower_series(results, name)[2]
    V = get_voltage_magnitude_series(results, 102)[2]
    eq_p, ψ_kd = (get_state_series(results, (name, state))[2] for state in (:eq_p, :ψ_kd))
    δ = get_state_series(results, (name, :δ))[2]
    θ = get_voltage_angle_series(results, 102)[2]
    ix = findall(t -> 0.15 <= t <= 0.24, times)
    # The current of the d axis from the results, and the field current of the linear machine
    base_ratio =
        PSY.get_base_power(sys) /
        PSY.get_base_power(get_component(ThermalStandard, sys, name))
    current = base_ratio .* complex.(P, -Q) ./ V .* cis.(θ .- δ .+ pi / 2)
    Xd, Xd_p, Xd_pp, Xl = 1.8, 0.3, 0.25, 0.2
    γ_d2 = (Xd_p - Xd_pp) / (Xd_p - Xl)^2
    I_d = real.(current)
    linear = @. eq_p + (Xd - Xd_p) * (I_d + γ_d2 * (eq_p - ψ_kd - (Xd_p - Xl) * I_d))
    @test length(ix) > 5
    @test maximum(abs, I_fd[ix] - linear[ix]) < 1e-6
end

@testset "REGCA1 current at low voltage" begin
    converter = converter_regca()
    points = PSY.get_Lv_pnts(converter)
    gain(V) = PSID.get_LV_current_gain(V, points.min, points.max)
    @test gain(0.4) == 0
    @test gain(0.5) ≈ 0 atol = 1e-12
    @test gain(0.7) ≈ 0.5
    @test gain(0.9) ≈ 1
    @test gain(1.0) == 1

    # A plant that produces power does not take power from the network in a voltage dip
    sys = load_case(joinpath(TEST_FILES_DIR, "data_tests/ThreeBusRenewable_RENA.raw"))
    add_source_to_ref(sys)
    source = only(get_components(Source, sys))
    add_component!(
        sys,
        PeriodicVariableSource(;
            name = get_name(source),
            R_th = get_R_th(source, u"CU"),
            X_th = get_X_th(source, u"CU"),
            internal_voltage_bias = 1.0,
            internal_voltage_frequencies = [pi],
            internal_voltage_coefficients = [(-0.25, 0.0)],
            internal_angle_bias = 0.0,
            internal_angle_frequencies = [pi],
            internal_angle_coefficients = [(0.0, 0.0)],
        ),
        source,
    )
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    plant = only(get_components(Generator, sys))
    add_component!(
        sys,
        DynamicInverter(;
            name = get_name(plant),
            frequency_ref = 60.0,
            converter = converter,
            outer_control_TypeAB()...,
            inner_control = inner_ctrl_typeB(),
            dc_source = dc_source_lv(),
            reference_frame_rotation = no_pll(),
            filter = filt_current(),
        ),
        plant,
    )
    # Half a period: the voltage falls below the upper point and returns
    results = read_results(run_equation_case(sys))
    V = get_voltage_magnitude_series(results, get_number(get_bus(plant)))[2]
    P = get_activepower_series(results, get_name(plant))[2]
    @test V[1] > points.max
    @test points.min < minimum(V) < 0.85
    @test all(P .> 0)
    # The power has no jump where the voltage crosses the point
    @test maximum(abs, diff(P)) < 0.05
end

function converter_regca_voltage()
    converter = converter_regca()
    fields = filter(
        field -> !(field in (:ext, :states, :n_states)),
        fieldnames(RenewableEnergyVoltageConverterTypeA),
    )
    return RenewableEnergyVoltageConverterTypeA(;
        (field => getproperty(converter, field) for field in fields)...,
    )
end

const REGCA_CONVERTERS = (
    (converter_regca, filt_current()),
    (
        converter_regca_voltage,
        LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.0, lg = 0.2, rg = 0.01),
    ),
)

# A renewable plant at bus 103 and an infinite source. The rate limits are 2 pu/s for the active
# current, and -3 and 3 pu/s for the reactive one.
function build_rate_limit_case(make_converter, converter_filter)
    sys = load_case(joinpath(TEST_FILES_DIR, "data_tests/ThreeBusRenewable_RENA.raw"))
    add_source_to_ref(sys)
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    plant = only(get_components(Generator, sys))
    converter = make_converter()
    PSY.set_Rrpwr!(converter, 2.0)
    PSY.set_Iqr_lims!(converter, (min = -3.0, max = 3.0))
    unit = DynamicInverter(;
        name = get_name(plant),
        frequency_ref = 60.0,
        converter = converter,
        outer_control_TypeAB()...,
        inner_control = inner_ctrl_typeB(),
        dc_source = dc_source_lv(),
        reference_frame_rotation = no_pll(),
        filter = converter_filter,
    )
    add_component!(sys, unit, plant)
    return sys, unit
end

# Rates of the states `Ip`, `Iq` and `Vmeas` of a REGCA at a voltage of 1 pu
function regca_rates(wrapper, x, Ip_cmd, Iq_cmd)
    device = PSID.get_device(wrapper)
    ix = PSID.get_local_state_ix(wrapper, typeof(PSY.get_converter(device)))
    states, ode = (zeros(eltype(x), PSY.get_n_states(device)) for _ in 1:2)
    states[ix] = x
    inner_vars = zeros(eltype(x), PSID.get_inner_vars_count(device))
    inner_vars[PSID.Vr_filter_var] = inner_vars[PSID.Vr_inv_var] = 1.0
    inner_vars[PSID.Id_ic_var], inner_vars[PSID.Iq_ic_var] = Ip_cmd, Iq_cmd
    PSID.mdl_converter_ode!(states, ode, inner_vars, wrapper, nothing, 0.0)
    return ode[ix]
end

# `Rrpwr` limits a current that goes away from zero, and each of `Iqr_lims` one direction for one
# sign of the reactive power at the start (EPRI 3002027129, 2023, section 4.1; WECC memo Rev27b).
@testset "The rate limits of $(nameof(typeof(make_converter()))) are in pu/s" for (
    make_converter,
    converter_filter,
) in REGCA_CONVERTERS
    sys, _ = build_rate_limit_case(make_converter, converter_filter)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    converter = PSY.get_converter(PSID.get_device(wrapper))
    T_g = PSY.get_T_g(converter)
    function rates(Ip, Iq, Ip_cmd, Iq_cmd, Q0)
        PSY.set_Q_ref!(converter, Q0)
        return regca_rates(wrapper, [Ip, Iq, 1.0], Ip_cmd, Iq_cmd)
    end
    for (Ip, Ip_cmd, rate) in (
        (0.5, 0.51, 0.01 / T_g),
        (0.5, 0.9, 2.0),
        (0.0, 0.9, 2.0),
        (0.5, 0.1, -0.4 / T_g),
        # A current that changes its sign has no limit until zero.
        (0.1, -0.9, -1.0 / T_g),
        # The limit has no jump there.
        (1e-6, -0.9, -2.0),
        (0.0, -0.9, -2.0),
        (-1e-9, -0.9, -2.0),
        (-0.5, -0.9, -2.0),
        (-0.5, -0.1, 0.4 / T_g),
    )
        @test first(rates(Ip, 0.0, Ip_cmd, 0.0, 0.1)) ≈ rate
    end
    for (Q0, Iq_cmd, rate) in (
        (0.1, 0.5, 3.0),
        (0.1, -0.5, -0.5 / T_g),
        (-0.1, 0.5, 0.5 / T_g),
        (-0.1, -0.5, -3.0),
    )
        @test rates(0.5, 0.0, 0.5, Iq_cmd, Q0)[2] ≈ rate
    end

    # A battery starts to charge from zero, and the solver passes the corner of the limit.
    charge!(dx, x, p, t) = dx .= regca_rates(wrapper, x, -0.5, 0.0)
    problem = SciMLBase.ODEProblem(charge!, [0.0, 0.0, 1.0], (0.0, 1.0))
    x = SciMLBase.solve(problem, Rodas5P(); abstol = 1e-8, reltol = 1e-8)
    @test SciMLBase.successful_retcode(x)
    @test first(x(0.1)) ≈ -0.2 atol = 1e-6
end

# The voltage of the infinite source falls by 60 % and returns, two times per second and without a
# jump.
function run_voltage_dips(sys, model, solver)
    source = only(get_components(Source, sys))
    dips = PeriodicVariableSource(;
        name = get_name(source),
        R_th = get_R_th(source, u"CU"),
        X_th = get_X_th(source, u"CU"),
        internal_voltage_bias = 0.7,
        internal_voltage_frequencies = [4 * pi],
        internal_voltage_coefficients = [(0.0, 0.3)],
        internal_angle_bias = 0.0,
        internal_angle_frequencies = [4 * pi],
        internal_angle_coefficients = [(0.0, 0.0)],
    )
    add_component!(sys, dips, source)
    sim = Simulation(model, sys, mktempdir(), (0.0, 1.0))
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8, saveat = 0.002) ==
          PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

const DIP_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

@testset "The active current of $(nameof(typeof(make_converter()))) rises at Rrpwr, $(nameof(typeof(solver)))" for (
        make_converter,
        converter_filter,
    ) in REGCA_CONVERTERS,
    (model, solver) in DIP_SOLVERS

    sys, unit = build_rate_limit_case(make_converter, converter_filter)
    # The control asks for the same power at a low voltage.
    results = run_voltage_dips(sys, model, solver)
    ts, Ip = get_state_series(results, (get_name(unit), :Ip))
    @test maximum(Ip) > first(Ip) + 0.2
    @test maximum(diff(Ip) ./ diff(ts)) ≈ 2.0 atol = 1e-3
end

# LVPL is the upper limit of the state that also has the rate limit (EPRI 3002027129, 2023,
# Figure 4-1), so the current follows it down and returns with `Rrpwr`.
@testset "LVPL limits the state of $(nameof(typeof(make_converter()))), $(nameof(typeof(solver)))" for (
        make_converter,
        converter_filter,
    ) in REGCA_CONVERTERS,
    (model, solver) in DIP_SOLVERS

    sys, unit = build_rate_limit_case(make_converter, converter_filter)
    converter = PSY.get_converter(unit)
    PSY.set_Lvpl_sw!(converter, 1)
    PSY.set_T_fltr!(converter, 0.02)
    limit(V) = PSID.get_LVPL_gain(
        V,
        PSY.get_Zerox(converter),
        PSY.get_Brkpt(converter),
        PSY.get_Lvpl1(converter),
    )
    sim = Simulation(model, sys, mktempdir(), (0.0, 1.0))
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    LVPL = limit(0.65)
    rate(Ip, Ip_cmd) = first(regca_rates(wrapper, [Ip, 0.0, 0.65], Ip_cmd, 0.0))
    @test rate(LVPL - 0.1, 0.9) ≈ 2.0
    @test rate(LVPL, 0.9) ≈ 0.0 atol = 1e-12
    @test rate(LVPL + 0.1, 0.9) < -5.0
    @test rate(LVPL + 0.1, 0.1) ≈ -LVPL / PSY.get_T_g(converter)
    @test rate(-0.5, -0.9) ≈ -2.0

    results, name = run_voltage_dips(sys, model, solver), get_name(unit)
    ts, Ip = get_state_series(results, (name, :Ip))
    LVPL = limit.(get_state_series(results, (name, :Vmeas))[2])
    current = min.(Ip, LVPL)
    # The limit acts in the dips.
    @test count(LVPL .< Ip) > 10
    @test maximum(Ip .- LVPL) < 0.1
    # Largest rise above a ramp of `Rrpwr` from the lowest current before it
    ramp = accumulate((ramp, I) -> min(ramp + 2.0 * 0.002, I), current)
    @test maximum(current .- ramp) < 0.05
end

@testset "The current series of a REGCA converter has the limit of LVPL at each time" begin
    sys, unit = build_rate_limit_case(first(REGCA_CONVERTERS)...)
    converter = PSY.get_converter(unit)
    PSY.set_Lvpl_sw!(converter, 1)
    results, name = run_voltage_dips(sys, first(DIP_SOLVERS)...), get_name(unit)
    LVPL =
        PSID.get_LVPL_gain.(
            last(get_state_series(results, (name, :Vmeas))),
            PSY.get_Zerox(converter),
            PSY.get_Brkpt(converter),
            PSY.get_Lvpl1(converter),
        )
    Ip = last(get_state_series(results, (name, :Ip)))
    # The limit acts at a part of the times.
    @test 10 < count(LVPL .< Ip) < length(Ip) - 10
    V = last(get_voltage_magnitude_series(results, 103))
    gain = PSID.get_LV_current_gain.(V, PSY.get_Lv_pnts(converter)...)
    ratio = PSY.get_base_power(unit) / PSY.get_base_power(sys)
    P = last(get_activepower_series(results, name))
    @test P ≈ ratio .* V .* gain .* min.(Ip, LVPL) atol = 1e-10
end

# The machine at the reference bus becomes an infinite source, which can cover a lost current
function replace_reference_machine!(sys)
    generator = get_component(ThermalStandard, sys, "generator-101-1")
    remove_component!(sys, get_dynamic_injector(generator))
    remove_component!(sys, generator)
    add_source_to_ref(sys, 0.1)
    return
end

# A separate power flow with all loads at constant power
function solve_test_power_flow(sys)
    sys = deepcopy(sys)
    foreach(transform_load_to_constant_power, get_components(StandardLoad, sys))
    for load in get_components(ExponentialLoad, sys)
        PSY.set_alpha!(load, 0.0)
        PSY.set_beta!(load, 0.0)
    end
    data = PowerFlows.PowerFlowData(ACPowerFlow(), sys)
    @test PowerFlows.solve_power_flow!(data)
    return data
end

# Without a perturbation the voltages stay at the solution of a separate power flow
function test_power_flow_voltages(sim, sys)
    results = read_results(sim)
    data = solve_test_power_flow(sys)
    for (number, ix) in PowerFlows.get_bus_lookup(data)
        V = get_voltage_magnitude_series(results, number)[2]
        θ = get_voltage_angle_series(results, number)[2]
        @test maximum(abs, V .- PowerFlows.get_bus_magnitude(data)[ix, 1]) < 1e-6
        @test maximum(abs, θ .- PowerFlows.get_bus_angles(data)[ix, 1]) < 1e-6
    end
    return
end

function add_dera!(sys, name; freq_flag)
    generator = ThermalStandard(;
        name = name,
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = get_component(ACBus, sys, "BUS 2"),
        active_power_setpoint = 0.2,
        reactive_power_setpoint = 0.0,
        rating = 1.0,
        active_power_limits = (min = 0.0, max = 1.0),
        reactive_power_limits = (min = -1.0, max = 1.0),
        ramp_limits = nothing,
        operation_cost = PSY.ThermalGenerationCost(nothing),
        base_power = 100.0,
        input_basis = u"CU",
    )
    add_component!(sys, generator)
    add_component!(sys, dera(generator, freq_flag), generator)
    return
end

function add_svc!(sys, name; base_power = 100.0)
    source = Source(;
        name = name,
        available = true,
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.2 * 100.0 / base_power,
        bus = get_component(ACBus, sys, "BUS 3"),
        base_power = base_power,
        R_th = 0.0,
        X_th = 0.0,
        active_power_limits = (min = -10.0, max = 10.0),
        reactive_power_limits = (min = -10.0, max = 10.0),
        input_basis = u"CU",
    )
    add_component!(sys, source)
    svc = CSVGN1(;
        name = name,
        K = 20.0,
        T1 = 0.0,
        T2 = 1.0,
        T3 = 0.154833,
        T4 = 1.0,
        T5 = 0.005167,
        Rmin = 0.0,
        Vmax = 1.0,
        Vmin = 0.0,
        CBase = 50.0,
        R_th = 0.0,
        X_th = 0.0,
        base_power = 100.0,
    )
    set_dynamic_injector!(source, svc)
    return
end

# Current of a device in system base, on top of the current `I` of the other devices at the bus
function add_device_current(wrapper, states, I)
    I_r, I_i = [real(I)], [imag(I)]
    PSID.device!(
        states,
        similar(states),
        1.0,
        0.0,
        I_r,
        I_i,
        [1.0],
        zeros(40),
        wrapper,
        nothing,
        0.0,
    )
    return complex(I_r[1], I_i[1])
end

@testset "Two $unit at one bus" for (unit, add_unit!) in (
    ("DERA without frequency control", (sys, name) -> add_dera!(sys, name; freq_flag = 0)),
    ("DERA with frequency control", (sys, name) -> add_dera!(sys, name; freq_flag = 1)),
    ("CSVGN1", add_svc!),
)
    sys = build_equation_case()
    replace_reference_machine!(sys)
    add_unit!(sys, "a-unit")
    add_unit!(sys, "z-unit")
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)

    # The current of the device adds to the current that is already at the bus
    wrapper = PSID.get_dynamic_wrapper(PSID.get_simulation_inputs(sim), "a-unit")
    states = 1.1 * sim.x0_init[PSID.get_ix_range(wrapper)]
    I = add_device_current(wrapper, states, 0.0im)
    @test abs(I) > 0.01
    @test add_device_current(wrapper, states, 0.7 - 0.2im) ≈ I + 0.7 - 0.2im
end

# Replace the line between buses 1 and 3
function replace_line!(make_branch, sys)
    line = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    remove_component!(sys, line)
    add_component!(sys, make_branch(get_arc(line)))
    return
end

function make_transformer(arc; base_power = 100.0, data...)
    base_voltage = get_base_voltage(PSY.get_from(arc))
    circuit = PSY.TransformerCircuit(;
        available = true,
        arc = arc,
        rating = 2.0,
        r = 0.01,
        x = 0.12,
        base_power = base_power,
        base_voltage_primary = base_voltage,
        base_voltage_secondary = base_voltage,
        input_basis = u"CU",
        data...,
    )
    return TwoWindingTransformer(; name = "branch", circuit, input_basis = u"CU")
end

@testset "Phase shifting transformer" begin
    sys = build_equation_case()
    replace_reference_machine!(sys)
    replace_line!(arc -> make_transformer(arc; tap = 0.95, alpha = 0.2), sys)
    # A switch to the same network changes nothing
    ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
    test_power_flow_voltages(run_equation_case(sys, NetworkSwitch(0.5, ybus)), sys)
end

const LOAD_POWER = (active_power = 0.6, reactive_power = 0.2, max_active_power = 0.6)
const LOAD_ZIP = (
    constant_active_power = 0.1,
    constant_reactive_power = 0.02,
    current_active_power = 0.2,
    current_reactive_power = 0.04,
    impedance_active_power = 0.3,
    impedance_reactive_power = 0.06,
)
const LOAD_COST = (operation_cost = LoadCost(nothing),)
const SHIFTABLE_DATA =
    (active_power_limits = (min = 0.0, max = 0.6), load_balance_time_horizon = 1)

@testset "$load_type acts as $equivalent" for (load_type, equivalent, data, extra_data) in (
    (
        InterruptiblePowerLoad,
        PowerLoad,
        (; LOAD_POWER..., max_reactive_power = 0.2),
        LOAD_COST,
    ),
    (
        ShiftablePowerLoad,
        PowerLoad,
        (; LOAD_POWER..., max_reactive_power = 0.2),
        (; LOAD_COST..., SHIFTABLE_DATA...),
    ),
    (MotorLoad, PowerLoad, LOAD_POWER, (rating = 1.0,)),
    (InterruptibleStandardLoad, StandardLoad, LOAD_ZIP, LOAD_COST),
)
    voltages = map((load_type, equivalent)) do T
        sys = build_equation_case()
        replace_reference_machine!(sys)
        extra = if T == load_type
            extra_data
        elseif T == PowerLoad
            (max_reactive_power = 0.2,)
        else
            (;)
        end
        load = T(;
            name = "test-load",
            available = true,
            bus = get_component(ACBus, sys, "BUS 3"),
            base_power = 50.0,
            input_basis = u"CU",
            data...,
            extra...,
        )
        add_component!(sys, load)
        generator = get_component(DynamicGenerator, sys, "generator-102-1")
        sim =
            run_equation_case(sys, ControlReferenceChange(0.1, generator, :P_ref, 0.5))
        get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    @test voltages[1] ≈ voltages[2] atol = 1e-6
    @test maximum(abs, voltages[1] .- voltages[1][1]) > 1e-3
end

# Blocks with admittance `Y` in total, at a load bus and at the bus of a generator
function add_shunts!(sys, ::Type{SwitchedAdmittance}, Y)
    for (name, bus) in (("shunt-2", "BUS 2"), ("shunt-3", "BUS 3"))
        shunt = SwitchedAdmittance(;
            name = name,
            available = true,
            bus = get_component(ACBus, sys, bus),
            number_engaged = [2, 0],
            number_of_steps = [2, 1],
            Y_increase = [Y / 2, 1.0im],
        )
        add_component!(sys, shunt)
    end
    return
end

function add_shunts!(sys, ::Type{FixedAdmittance}, Y)
    for (name, bus) in (("shunt-2", "BUS 2"), ("shunt-3", "BUS 3"))
        shunt = FixedAdmittance(;
            name = name,
            available = true,
            bus = get_component(ACBus, sys, bus),
            Y = Y,
        )
        add_component!(sys, shunt)
    end
    return
end

@testset "Switched shunts" begin
    voltages = map((SwitchedAdmittance, FixedAdmittance)) do T
        sys = build_equation_case()
        replace_reference_machine!(sys)
        add_shunts!(sys, T, 0.02 + 0.4im)
        test_power_flow_voltages(run_equation_case(sys), sys)
        sim = run_equation_case(sys, BranchTrip(0.5, Line, "BUS 1-BUS 2-i_1"))
        get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    @test voltages[1] ≈ voltages[2] atol = 1e-6
    @test maximum(abs, voltages[1] .- voltages[1][1]) > 1e-3
end

# The motor or converter takes the power of its load, and the two can have other bases
@testset "$(nameof(dynamic_load)) of $base_power MVA on a $load_type" for dynamic_load in
                                                                          (
        Ind_Motor,
        Ind_Motor3rd,
        ActiveLoad,
    ),
    (load_type, data) in (
        (PowerLoad, (; LOAD_POWER..., max_reactive_power = 0.2)),
        (StandardLoad, LOAD_ZIP),
        (
            ExponentialLoad,
            (; LOAD_POWER..., max_reactive_power = 0.2, alpha = 1.0, beta = 1.0),
        ),
        (MotorLoad, (; LOAD_POWER..., rating = 1.0)),
        (
            InterruptiblePowerLoad,
            (; LOAD_POWER..., max_reactive_power = 0.2, LOAD_COST...),
        ),
        (
            ShiftablePowerLoad,
            (; LOAD_POWER..., max_reactive_power = 0.2, LOAD_COST..., SHIFTABLE_DATA...),
        ),
    ),
    base_power in (50.0, 80.0)

    sys = build_equation_case()
    replace_reference_machine!(sys)
    load = load_type(;
        name = "test-load",
        available = true,
        bus = get_component(ACBus, sys, "BUS 3"),
        base_power = 50.0,
        input_basis = u"CU",
        data...,
    )
    add_component!(sys, load)
    dynamic_injector = dynamic_load(load)
    dynamic_injector.base_power = base_power
    add_component!(sys, dynamic_injector, load)
    test_power_flow_voltages(run_equation_case(sys), sys)
end

@testset "CSVGN1 on a source of $base_power MVA" for base_power in (50.0, 200.0)
    sys = build_equation_case()
    replace_reference_machine!(sys)
    add_svc!(sys, "svc"; base_power = base_power)
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)

    # A start from the same states without initialization has the same voltage reference
    restarted = Simulation(
        ResidualModel,
        sys,
        mktempdir(),
        (0.0, 1.0);
        initialize_simulation = false,
        initial_conditions = sim.x0_init,
    )
    @test restarted.status == PSID.BUILT
    get_reference(sim) =
        PSID.get_V_ref(PSID.get_dynamic_wrapper(PSID.get_simulation_inputs(sim), "svc"))
    @test get_reference(restarted) ≈ get_reference(sim)
end

const LINE_12 = "BUS 1-BUS 2-i_1"

const LINE_23 = "BUS 2-BUS 3-i_1"

function build_impedance_case(; factor = 1.0)
    sys = build_equation_case()
    replace_reference_machine!(sys)
    line = get_component(Line, sys, LINE_12)
    set_r!(line, factor * get_r(line, u"SU") * u"SU")
    set_x!(line, factor * get_x(line, u"SU") * u"SU")
    set_b!(line, (from = 0.05 * u"SU", to = 0.1 * u"SU"))
    set_g!(line, (from = 0.01 * u"SU", to = 0.02 * u"SU"))
    return sys
end

@testset "Line impedance times $factor, dynamic line: $dynamic_line" for factor in
                                                                         (2.0, 0.5),
    dynamic_line in (false, true)

    # The reference switches to the network of a system that has the changed impedance.
    changed_sys = build_impedance_case(; factor = factor)
    ybus = PNM.Ybus(changed_sys; include_constant_impedance_loads = false)
    voltages = map((
        BranchImpedanceChange(0.1, Line, LINE_12, factor),
        NetworkSwitch(0.1, ybus),
    )) do perturbation
        dynamic_branches = dynamic_line ? [LINE_23] : String[]
        sim = run_equation_case(build_impedance_case(), perturbation; dynamic_branches)
        results = read_results(sim)
        get_voltage_magnitude_series(results, 102)[2]
    end
    @test maximum(abs, voltages[1] .- voltages[2]) < 1e-6
    @test maximum(abs, voltages[1] .- voltages[1][1]) > 1e-3
end

# Ybus of a system built with the last state: a factor on the impedance, or `nothing` for a trip
function line_state_ybus(state)
    sys = build_impedance_case(; factor = something(state, 1.0))
    isnothing(state) && remove_component!(sys, get_component(Line, sys, LINE_12))
    return PNM.Ybus(sys; include_constant_impedance_loads = false)
end

line_perturbation(time, ::Nothing) = BranchTrip(time, Line, LINE_12)
line_perturbation(time, factor) = BranchImpedanceChange(time, Line, LINE_12, factor)

@testset "Line states $(join(states, ", "))" for states in (
    (2.0, 0.5),
    (0.5, 2.0),
    (2.0, 2.0),
    (3.0, 3.0),
    (2.0, 1.0),
    (0.5, nothing),
    (2.0, nothing),
    (nothing, nothing),
    (nothing, 1.0),
    (nothing, 2.0),
    (0.5, nothing, 2.0, nothing),
)
    times = 0.1 .* eachindex(states)
    ybus = line_state_ybus(last(states))
    voltage(sim) = get_voltage_magnitude_series(read_results(sim), 102)[2]
    current_ybus(sim) = PSID.get_ybus(PSID.get_simulation_inputs(sim))
    expected_ybus = PSID.transform_ybus_to_rectangular(ybus.data)

    sim = run_equation_case(build_impedance_case(), line_perturbation.(times, states)...)
    @test maximum(abs, current_ybus(sim) - expected_ybus) < 1e-5
    first_voltage = voltage(sim)

    # The second run starts from the original line
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    @test maximum(abs, current_ybus(sim) - expected_ybus) < 1e-5
    @test maximum(abs, voltage(sim) - first_voltage) < 1e-6
    PSID.reset!(sim)
    original_ybus = PSID.transform_ybus_to_rectangular(line_state_ybus(1.0).data)
    @test maximum(abs, current_ybus(sim) - original_ybus) < 1e-5

    # The reference switches to the network of each state
    switches = NetworkSwitch.(times, line_state_ybus.(states))
    reference = run_equation_case(build_impedance_case(), switches...)
    @test maximum(abs, first_voltage - voltage(reference)) < 1e-6
end

@testset "Line trip after a network switch" begin
    # The switch brings the original line back
    sim = run_equation_case(
        build_impedance_case(),
        line_perturbation(0.1, 0.5),
        NetworkSwitch(0.2, line_state_ybus(1.0)),
        line_perturbation(0.3, nothing),
    )
    expected = PSID.transform_ybus_to_rectangular(line_state_ybus(nothing).data)
    ybus = PSID.get_ybus(PSID.get_simulation_inputs(sim))
    @test maximum(abs, ybus - expected) < 1e-5
end

@testset "Impedance changes that give an error" begin
    # A dynamic line has no static impedance to change, and zero has no admittance
    for (dynamic_line, multiplier) in ((true, 2.0), (false, 0.0), (false, -1.0))
        change = BranchImpedanceChange(0.1, Line, LINE_12, multiplier)
        sim = Simulation(
            MassMatrixModel,
            build_impedance_case(),
            mktempdir(),
            (0.0, 1.0),
            change;
            dynamic_branches = dynamic_line ? [LINE_12] : String[],
        )
        @test sim.status == PSID.BUILD_FAILED
    end
end

# The exciter of a generator in a PSS/E case
function psse_avr(dyr; raw = "ThreeBusMulti.raw", name = "generator-102-1")
    file = joinpath(TEST_FILES_DIR, "benchmarks/psse", dyr)
    sys = load_case(joinpath(dirname(file), raw), file)
    return PSY.get_excitation_system_dynamics(get_component(DynamicGenerator, sys, name))
end

esst1a_with_flag(PSS_flags) = ESST1A(;
    UEL_flags = 1,
    PSS_flags = PSS_flags,
    Tr = 0.01,
    Vi_lim = (-5.0, 5.0),
    Tc = 14.0,
    Tb = 20.0,
    Tc1 = 14.0,
    Tb1 = 20.0,
    Ka = 200.0,
    Ta = 0.1,
    Va_lim = (min = -6.3, max = 6.3),
    Vr_lim = (min = 0.0, max = 6.0),
    Kc = 0.5,
    Kf = 0.01,
    Tf = 0.01,
    K_lr = 0.01,
    I_lr = 2.8,
)

# The start of an ST6B needs a low current limit, and then it raises the limit
set_start_limit!(::PSY.ExcitationSystemDynamics) = nothing
set_start_limit!(avr::ST6B) = PSY.set_I_lr!(avr, 1.0)

get_test_avr(sys) = PSY.get_excitation_system_dynamics(
    get_component(DynamicGenerator, sys, "generator-102-1"),
)

function set_start_limits!(sys)
    foreach(
        set_start_limit! ∘ PSY.get_excitation_system_dynamics,
        get_components(DynamicGenerator, sys),
    )
    return sys
end

# Largest residual at the start, before the build corrects it
function start_residual(sim)
    set_start_limits!(sim.sys)
    inputs = PSID.get_simulation_inputs(sim)
    x0 = PSID.get_flat_start(inputs)
    PSID.set_operating_point!(x0, inputs, sim.sys)
    residual = similar(x0)
    PSID.MassMatrixModel(inputs, x0, PSID.SimCache)(residual, x0, nothing, 0.0)
    return maximum(abs, residual)
end

# The signal of a PSSFixed only moves the set point of the exciter, so the run does not change.
# Last entry: the change of the voltage reference for each unit of the signal.
@testset "Constant stabilizer signal with $name" for (name, avr, gain) in (
    ("AVRFixed", avr_fixed(), 0.0),
    ("AVRSimple", avr_propr(), 0.0),
    ("AVRTypeI", avr_type1(), -1.0),
    ("AVRTypeII", avr_type2(), -1.0),
    ("ESAC1A", psse_avr("AC1A/ThreeBus_ESAC1A_SAT.dyr"), -1.0),
    ("SEXS", psse_avr("SEXS/ThreeBus_SEXS.dyr"), -1.0),
    ("SCRX", psse_avr("SCRX/ThreeBus_SCRX_withSwitch.dyr"), -1.0),
    ("EXST1", avr_exst1(), -1.0),
    (
        "EXAC1",
        psse_avr("EXAC1/TVC_System.dyr"; raw = "TVC_System_32.raw", name = "generator-2-1"),
        -1.0,
    ),
    ("ESST1A, PSS_flags = 1", esst1a_with_flag(1), -1.0),
    ("ESST1A, PSS_flags = 2", esst1a_with_flag(2), -1.0 / 200.0),
    ("ST6B", psse_avr("ST6B/ThreeBus_ST6B.dyr"), -1.0),
    ("ST8C", psse_avr("ST8C/ThreeBus_ST8C.dyr"), -1.0),
)
    V_pss = 0.01
    starts = map((0.0, V_pss)) do signal
        sys = build_equation_case(machine_genrou(); avr = avr, pss = PSSFixed(signal))
        set_start_limits!(sys)
        return Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    end
    @test all(sim -> sim.status == PSID.BUILT, starts)
    V_ref = map(sim -> PSY.get_V_ref(get_test_avr(sim.sys)), starts)
    @test V_ref[2] - V_ref[1] ≈ gain * V_pss atol = 1e-10
    residuals = map(start_residual, starts)
    @test residuals[2] <= residuals[1] + 1e-9

    # A second build of the same system starts at the same point
    sims = map(starts) do start
        sys = set_start_limits!(start.sys)
        load = only(get_components(StandardLoad, sys))
        return run_equation_case(sys, LoadChange(0.1, load, :P_ref_impedance, 1.5))
    end
    @test all(isapprox.(map(sim -> PSY.get_V_ref(get_test_avr(sim.sys)), sims), V_ref))

    runs = read_results.(sims)
    for series in (
        r -> get_voltage_magnitude_series(r, 102),
        r -> get_state_series(r, ("generator-102-1", :δ)),
        r -> get_field_current_series(r, "generator-102-1"),
        # The results have no field voltage of an EXST1, so this case has its regulator output
        if name == "EXST1"
            r -> get_state_series(r, ("generator-102-1", :Vr))
        else
            r -> get_field_voltage_series(r, "generator-102-1")
        end,
    )
        values = map(last ∘ series, runs)
        @test maximum(abs, values[1] - values[2]) < 1e-6
    end
    @test all(last(get_pss_output_series(runs[2], "generator-102-1")) .== V_pss)
end

# T7 = 0 removes the lag of the second input, so it must agree with a very short lag
@testset "$pss_type without the lag of its second input" for (pss_type, extra) in (
    (PSS2A, (;)),
    (PSS2B, (T10 = 1.0, T11 = 1.0, Vs1_lim = (-2.0, 2.0), Vs2_lim = (-2.0, 2.0))),
    (
        PSS2C,
        (
            T10 = 1.0,
            T11 = 1.0,
            Vs1_lim = (-2.0, 2.0),
            Vs2_lim = (-2.0, 2.0),
            T12 = 1.0,
            T13 = 1.0,
            PSS_Hysteresis_param = (-2.0, -1.0),
            Xcomp = 1.0,
            Tcomp = 1.0,
        ),
    ),
)
    runs = map((0.0, 1e-5)) do T7
        pss = pss_type(;
            input_code_1 = 1,
            remote_bus_control_1 = 0,
            input_code_2 = 3,
            remote_bus_control_2 = 0,
            M_rtf = 5,
            N_rtf = 1,
            Tw1 = 1.5,
            Tw2 = 1.5,
            T6 = 0.0,
            Tw3 = 1.5,
            Tw4 = 0.0,
            T7 = T7,
            Ks2 = 0.2,
            Ks3 = 1.0,
            T8 = 0.5,
            T9 = 0.1,
            Ks1 = 2.0,
            T1 = 0.2,
            T2 = 0.05,
            T3 = 0.2,
            T4 = 0.05,
            Vst_lim = (-1.0, 1.0),
            extra...,
        )
        sys = build_equation_case(machine_genrou(); avr = avr_type1(), pss = pss)
        load = only(get_components(StandardLoad, sys))
        change = LoadChange(0.1, load, :P_ref_impedance, 1.5)
        return read_results(run_equation_case(sys, change))
    end
    for (series, tolerance) in (
        (r -> get_field_voltage_series(r, "generator-102-1"), 1e-3),
        (r -> get_voltage_magnitude_series(r, 102), 1e-4),
    )
        values = map(last ∘ series, runs)
        difference = maximum(abs, values[1] - values[2])
        @test difference < tolerance
    end
end

function add_load_at_103!(sys, name, P, Q; base_power = 100.0, load_type = PowerLoad)
    coefficients = load_type == ExponentialLoad ? (; alpha = 1.5, beta = 1.5) : (;)
    load = load_type(;
        name = name,
        available = true,
        bus = get_component(ACBus, sys, "BUS 3"),
        active_power = P,
        reactive_power = Q,
        base_power = base_power,
        max_active_power = 2.0,
        max_reactive_power = 2.0,
        input_basis = u"CU",
        coefficients...,
    )
    add_component!(sys, load)
    return load
end

# The dynamic lines keep the voltages continuous at a change of a constant power load
function run_load_case(sys, perturbations...)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, perturbations);
        all_lines_dynamic = true,
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

@testset "LoadChange of the reactive power of a load with another base power" begin
    voltages = map(((100.0, 1.0), (50.0, 2.0))) do (base_power, factor)
        sys = build_equation_case(machine_oneDoneQ())
        load = add_load_at_103!(sys, "load", 0.3 * factor, 0.1 * factor; base_power)
        sim = run_load_case(sys, LoadChange(0.1, load, :Q_ref_power, 0.2 * factor))
        return get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    @test maximum(abs, voltages[1] - voltages[2]) < 1e-6
end

@testset "Repeated changes of a $load_type" for load_type in (PowerLoad, ExponentialLoad)
    # A second load makes the last change of the reference
    function get_voltage(make_perturbations)
        sys = build_equation_case(machine_oneDoneQ())
        load = add_load_at_103!(sys, "load", 0.3, 0.1; load_type)
        other = add_load_at_103!(sys, "other", 0.2, 0.1; load_type)
        sim = run_load_case(
            sys,
            LoadChange(0.1, load, :P_ref_power, 0.5),
            make_perturbations(load, other)...,
        )
        return get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    change = get_voltage((load, _) -> (LoadChange(0.2, load, :P_ref_power, 0.4),))
    expected = get_voltage((_, other) -> (LoadChange(0.2, other, :P_ref_power, 0.1),))
    @test maximum(abs, change - expected) < 1e-6
    trip = get_voltage((load, _) -> (LoadTrip(0.2, load),))
    expected = get_voltage() do _, other
        return (
            LoadChange(0.2, other, :P_ref_power, -0.3),
            LoadChange(0.2, other, :Q_ref_power, 0.0),
        )
    end
    @test maximum(abs, trip - expected) < 1e-6
end

@testset "Repeated changes of a StandardLoad" begin
    sys = build_equation_case()
    load = only(get_components(StandardLoad, sys))
    sim = run_load_case(
        sys,
        LoadChange(0.1, load, :P_ref_impedance, 1.5),
        LoadChange(0.2, load, :P_ref_impedance, 1.4),
    )
    wrapper = only(PSID.get_static_loads(PSID.get_simulation_inputs(sim)))
    @test PSID.get_P_impedance(wrapper) ≈ 1.4
end

@testset "Trip of $tripped and change of $changed at the same bus" for (tripped, changed) in
                                                                       (
    ("a", "b"),
    ("b", "c"),
    ("c", "a"),
)
    sys = build_equation_case(machine_oneDoneQ())
    loads = Dict(
        name => add_load_at_103!(sys, name, 0.2, 0.1; load_type = ExponentialLoad) for
        name in ("a", "b", "c")
    )
    sim = run_load_case(
        sys,
        LoadTrip(0.1, loads[tripped]),
        LoadChange(0.2, loads[changed], :P_ref_power, 0.4),
    )
    wrapper = only(PSID.get_static_loads(PSID.get_simulation_inputs(sim)))
    powers = Dict(
        name => PSID.get_exp_params(wrapper)[ix].P_exp for
        (name, ix) in PSID.get_exp_names(wrapper)
    )
    rest = only(setdiff(keys(loads), (tripped, changed)))
    @test powers == Dict(tripped => 0.0, changed => 0.4, rest => 0.2)
end

@testset "A LoadTrip does not change the System" begin
    sys = build_equation_case(machine_oneDoneQ())
    load = add_load_at_103!(sys, "load", 0.3, 0.1)
    sim = Simulation!(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        LoadTrip(0.5, load);
        all_lines_dynamic = true,
    )
    voltages = map(1:2) do _
        @test execute!(sim, Rodas5P(); saveat = 0.01) == PSID.SIMULATION_FINALIZED
        @test get_available(load)
        return get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    @test maximum(abs, voltages[1] - voltages[2]) < 1e-9
end

@testset "$perturbation of a load with a dynamic model" for perturbation in
                                                            (:LoadTrip, :LoadChange)
    sys = build_equation_case()
    load = add_load_at_103!(sys, "motor", 0.2, 0.1)
    add_component!(sys, Ind_Motor(load), load)
    change = if perturbation == :LoadTrip
        LoadTrip(0.1, load)
    else
        LoadChange(0.1, load, :P_ref_power, 0.4)
    end
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    @test_throws "motor has a dynamic model" PSID.get_affect(inputs, sys, change)
end

@testset "A perturbation at the start of the simulation" begin
    sys = build_equation_case()
    trip = BranchTrip(0.0, Line, "BUS 1-BUS 3-i_1")
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), trip)
    @test sim.status == PSID.BUILD_FAILED
end

# Values of a series of a load, and its voltage over the one of the start, at three times
function get_load_values(getter, results, name)
    times, values = getter(results, name)
    V = get_voltage_magnitude_series(results, 103)[2]
    ixs = [findfirst(≈(time), times) for time in (0.05, 0.3, 0.7)]
    return values[ixs], V[ixs] ./ V[1]
end

@testset "Power series of a $load_type after its events" for load_type in
                                                             (PowerLoad, ExponentialLoad)
    sys = build_equation_case(machine_oneDoneQ())
    load = add_load_at_103!(sys, "load", 0.3, 0.1; load_type)
    off = add_load_at_103!(sys, "off", 0.3, 0.1; load_type)
    set_available!(off, false)
    sim = run_load_case(
        sys,
        LoadChange(0.1, load, :P_ref_power, 0.5),
        LoadTrip(0.5, load),
    )
    results = read_results(sim)
    exponent = load_type == PowerLoad ? 0.0 : 1.5
    P, V = get_load_values(get_activepower_series, results, "load")
    @test P ≈ [0.3, 0.5, 0.0] .* V .^ exponent
    Q, V = get_load_values(get_reactivepower_series, results, "load")
    @test Q ≈ [0.1, 0.1, 0.0] .* V .^ exponent
    @test all(iszero, get_activepower_series(results, "off")[2])
end

@testset "Power series of a StandardLoad after its events" begin
    sys = build_equation_case(machine_oneDoneQ())
    load = only(get_components(StandardLoad, sys))
    P0 = get_impedance_active_power(load, u"CU")
    sim = run_load_case(
        sys,
        LoadChange(0.1, load, :P_ref_impedance, 0.5),
        LoadTrip(0.5, load),
    )
    P, V = get_load_values(get_activepower_series, read_results(sim), get_name(load))
    @test P ≈ [P0, 0.5, 0.0] .* V .^ 2
end

@testset "$change of a load of 50 MVA" for change in ("LoadTrip", "LoadChange")
    voltages = map(((100.0, 1.0), (50.0, 2.0))) do (base_power, factor)
        sys = build_equation_case(machine_oneDoneQ())
        load = add_load_at_103!(sys, "load", 0.3 * factor, 0.1 * factor; base_power)
        perturbation = if change == "LoadTrip"
            LoadTrip(0.1, load)
        else
            LoadChange(0.1, load, :P_ref_power, 0.4 * factor)
        end
        sim = run_load_case(sys, perturbation)
        return get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    @test maximum(abs, voltages[1] - voltages[2]) < 1e-6
end

@testset "Series of a machine after its trip" begin
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    name = "generator-102-1"
    trip = GeneratorTrip(0.1, get_component(DynamicGenerator, sys, name))
    results = read_results(run_equation_case(sys, trip))
    for getter in (
        get_activepower_series,
        get_reactivepower_series,
        get_field_current_series,
        get_field_voltage_series,
        get_mechanical_torque_series,
        get_frequency_series,
    )
        times, values = getter(results, name)
        @test abs(values[1]) > 1e-3
        @test all(iszero, values[times .> 0.1])
    end
end

@testset "Series of a motor after its trip" for make_motor in (Ind_Motor, Ind_Motor3rd)
    sys = build_equation_case()
    load = add_load_at_103!(sys, "motor", 0.2, 0.1)
    add_component!(sys, make_motor(load), load)
    trip = GeneratorTrip(0.1, get_dynamic_injector(load))
    results = read_results(run_equation_case(sys, trip))
    times, P = get_activepower_series(results, "motor")
    @test P[1] ≈ -0.2 atol = 1e-6
    @test all(iszero, P[times .> 0.1])
end

@testset "Series of a droop inverter after its trip" begin
    sys = build_equation_case()
    name = "generator-102-1"
    generator = get_component(ThermalStandard, sys, name)
    remove_component!(sys, get_dynamic_injector(generator))
    inverter = DynamicInverter(;
        name = name,
        frequency_ref = 60.0,
        converter = converter_high_power(),
        outer_control_droop()...,
        inner_control = inner_control(),
        dc_source = dc_source_hv(),
        reference_frame_rotation = no_pll(),
        filter = filt(),
    )
    add_component!(sys, inverter, generator)
    results = read_results(run_equation_case(sys, GeneratorTrip(0.1, inverter)))
    times, ω = get_frequency_series(results, name)
    @test ω[1] ≈ 1.0 atol = 1e-6
    @test all(iszero, ω[times .> 0.1])
end

# Power that all units and loads inject at a bus, from the voltages at the end and the Ybus
function get_final_injection(sim, bus_number)
    results = read_results(sim)
    ybus = PNM.Ybus(sim.sys; include_constant_impedance_loads = false)
    lookup = PNM.get_bus_lookup(ybus)
    V = zeros(ComplexF64, length(lookup))
    for (number, ix) in lookup
        V[ix] =
            get_voltage_magnitude_series(results, number)[2][end] *
            cis(get_voltage_angle_series(results, number)[2][end])
    end
    ix = lookup[bus_number]
    return V[ix] * conj((ybus.data * V)[ix])
end

@testset "Trip of a DERA with Freq_Flag = $freq_flag" for freq_flag in (0, 1)
    sys = build_equation_case()
    replace_reference_machine!(sys)
    add_dera!(sys, "unit"; freq_flag)
    trip = GeneratorTrip(0.1, get_component(AggregateDistributedGenerationA, sys, "unit"))
    sim = run_equation_case(sys, trip)
    results = read_results(sim)
    injection = complex(
        get_activepower_series(results, "generator-102-1")[2][end],
        get_reactivepower_series(results, "generator-102-1")[2][end],
    )
    @test injection ≈ get_final_injection(sim, 102) atol = 1e-5
    @test abs(get_activepower_series(results, "unit")[2][end]) < 1e-6
    @test abs(get_reactivepower_series(results, "unit")[2][end]) < 1e-6
end

# The internal voltage and angle have a sine each, if they have a coefficient
function add_periodic_source!(sys, voltage_coefficient, angle_coefficient)
    source = only(get_components(Source, sys))
    periodic_source = PeriodicVariableSource(;
        name = get_name(source),
        R_th = get_R_th(source, u"CU"),
        X_th = get_X_th(source, u"CU"),
        internal_voltage_bias = 1.0,
        internal_voltage_frequencies = [10pi],
        internal_voltage_coefficients = [(voltage_coefficient, 0.0)],
        internal_angle_bias = 0.0,
        internal_angle_frequencies = [2pi],
        internal_angle_coefficients = [(angle_coefficient, 0.0)],
        base_power = get_base_power(source),
    )
    add_component!(sys, periodic_source, source)
    return periodic_source
end

@testset "Trip of a PeriodicVariableSource" begin
    sys = build_equation_case()
    replace_reference_machine!(sys)
    source = add_periodic_source!(sys, 0.0, 0.0)
    sim = run_equation_case(sys, GeneratorTrip(0.1, source))
    @test abs(get_final_injection(sim, 101)) < 1e-5
    @test abs(get_activepower_series(read_results(sim), get_name(source))[2][end]) < 1e-6
end

@testset "Internal voltage of a PeriodicVariableSource" begin
    sys = build_equation_case()
    replace_reference_machine!(sys)
    source = add_periodic_source!(sys, 0.05, 0.02)
    results = read_results(run_equation_case(sys))
    times, V = get_state_series(results, (get_name(source), :Vt))
    θ = get_state_series(results, (get_name(source), :θt))[2]
    @test V ≈ V[1] .+ 0.05 .* sin.(10pi .* times) atol = 1e-6
    @test θ ≈ θ[1] .+ 0.02 .* sin.(2pi .* times) atol = 1e-6
end

@testset "$source_type with another base power" for source_type in
                                                    (Source, PeriodicVariableSource)
    currents = map(((100.0, 0.1), (50.0, 0.05))) do (base_power, X_th)
        sys = build_equation_case()
        replace_reference_machine!(sys)
        source = only(get_components(Source, sys))
        PSY.rebase_component!(source, base_power)
        @test get_X_th(source, u"CU") ≈ X_th
        source_type == Source || add_periodic_source!(sys, 0.0, 0.0)
        test_power_flow_voltages(run_equation_case(sys), sys)
        sim = run_equation_case(sys, BranchTrip(0.1, Line, "BUS 1-BUS 3-i_1"))
        getter = if source_type == Source
            get_source_real_current_series
        else
            get_real_current_series
        end
        return getter(read_results(sim), get_name(source))[2]
    end
    @test maximum(abs, currents[1] - currents[2]) < 1e-6
end

@testset "Current series of a source after a change of its $signal" for (signal, value) in (
    (:V_ref, 1.1),
    (:θ_ref, 0.1),
)
    sys = build_equation_case()
    replace_reference_machine!(sys)
    source = only(get_components(Source, sys))
    sim = run_equation_case(sys, SourceBusVoltageChange(0.1, source, signal, value))
    results = read_results(sim)
    I = complex(
        get_source_real_current_series(results, get_name(source))[2][end],
        get_source_imaginary_current_series(results, get_name(source))[2][end],
    )
    V =
        get_voltage_magnitude_series(results, 101)[2][end] *
        cis(get_voltage_angle_series(results, 101)[2][end])
    @test V * conj(I) ≈ get_final_injection(sim, 101) atol = 1e-5
end

@testset "DERA with Freq_Flag = $freq_flag at a bus angle of $angle rad" for freq_flag in
                                                                             (0, 1),
    angle in (0.0, 2.0, -2.5)

    sys = build_equation_case()
    replace_reference_machine!(sys)
    # The transformer is the only path to the source, so it turns the voltages of buses 2 and 3.
    replace_line!(arc -> make_transformer(arc; alpha = -angle), sys)
    remove_component!(sys, get_component(Line, sys, LINE_12))
    add_dera!(sys, "unit"; freq_flag)
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)
    P = get_activepower_series(read_results(sim), "unit")[2]
    @test maximum(abs, P .- 0.2) < 1e-6
end

@testset "$source_type at a bus that is not the reference bus" for source_type in
                                                                   (
    Source,
    PeriodicVariableSource,
)
    sys = build_equation_case()
    source = Source(;
        name = "source",
        available = true,
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        bus = get_component(ACBus, sys, "BUS 3"),
        R_th = 0.0,
        X_th = 0.1,
        base_power = 100.0,
        active_power_limits = (min = -10.0, max = 10.0),
        reactive_power_limits = (min = -10.0, max = 10.0),
        input_basis = u"CU",
    )
    add_component!(sys, source)
    source_type == Source || add_periodic_source!(sys, 0.0, 0.0)
    change = ControlReferenceChange(
        0.1,
        get_component(DynamicGenerator, sys, "generator-102-1"),
        :P_ref,
        1.0,
    )
    speeds = map((ReferenceBus(), ConstantFrequency())) do frequency_reference
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 3.0),
            change;
            frequency_reference,
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return get_state_series(read_results(sim), ("generator-101-1", :ω))[2]
    end
    @test maximum(abs, speeds[1] - speeds[2]) < 1e-6
end

function get_input_warnings(sys, text; frame = ReferenceBus())
    logs, _ = Test.collect_test_logs() do
        PSID.SimulationInputs(MassMatrixModel, sys, frame)
    end
    return [
        log.message for
        log in logs if log.level == Logging.Warn && occursin(text, log.message)
    ]
end

@testset "A HVDC line gives a warning" begin
    sys = build_equation_case()
    line = TwoTerminalGenericHVDCLine(;
        name = "dc-line",
        available = true,
        active_power_setpoint = 0.3,
        arc = get_component(Arc, sys, "BUS 1 -> BUS 3"),
        rating = 1.0,
        reactive_power_limits_from = (min = -1.0, max = 1.0),
        reactive_power_limits_to = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, line)
    @test length(get_input_warnings(sys, "dc-line")) == 1
    PSY.set_active_power_setpoint!(line, 0.0 * u"CU")
    @test isempty(get_input_warnings(sys, "dc-line"))
end

@testset "Flow series of a transformer with $data" for data in (
    (base_power = 50.0,),
    (tap = 1.08,),
    (tap = 0.95, alpha = 0.2),
)
    sys = build_equation_case()
    replace_line!(arc -> make_transformer(arc; data...), sys)
    # Bus 1 has the branch and one line without charging
    line = get_component(Line, sys, "BUS 1-BUS 2-i_1")
    set_b!(line, (from = 0.0 * u"SU", to = 0.0 * u"SU"))
    sim = run_equation_case(sys, BranchTrip(0.1, Line, "BUS 2-BUS 3-i_1"))
    results = read_results(sim)
    flow(name) = complex(
        get_activepower_branch_flow(results, name, :from)[2][1],
        get_reactivepower_branch_flow(results, name, :from)[2][1],
    )
    injection = complex(
        get_activepower_series(results, "generator-101-1")[2][1],
        get_reactivepower_series(results, "generator-101-1")[2][1],
    )
    @test flow("branch") + flow("BUS 1-BUS 2-i_1") ≈ injection atol = 1e-5
end

@testset "Flow series of a line after a $change" for (change, make_perturbation, factor) in
                                                     (
    ("BranchTrip", name -> BranchTrip(0.1, Line, name), 0.0),
    ("BranchImpedanceChange", name -> BranchImpedanceChange(0.1, Line, name, 2.0), 0.5),
)
    name = "BUS 1-BUS 3-i_1"
    sys = build_equation_case()
    results = read_results(run_equation_case(sys, make_perturbation(name)))
    line = get_component(Line, sys, name)
    voltage(number) =
        get_voltage_magnitude_series(results, number)[2] .*
        cis.(get_voltage_angle_series(results, number)[2])
    V_from, V_to = voltage(101), voltage(103)
    I = (V_from - V_to) / complex(get_r(line, u"SU"), get_x(line, u"SU"))
    times, P = get_activepower_branch_flow(results, name, :from)
    after = times .> 0.1
    @test P[.!after] ≈ real.(V_from .* conj.(I))[.!after] atol = 1e-6
    @test P[after] ≈ factor * real.(V_from .* conj.(I))[after] atol = 1e-6
end

@testset "Flow series of a line that is not available" begin
    sys = build_equation_case()
    set_available!(get_component(Line, sys, "BUS 1-BUS 3-i_1"), false)
    results = read_results(run_equation_case(sys))
    @test all(iszero, get_activepower_branch_flow(results, "BUS 1-BUS 3-i_1", :from)[2])
end

@testset "Flow series of a dynamic line" begin
    name = "BUS 1-BUS 3-i_1"
    sys = build_equation_case()
    load = only(get_components(StandardLoad, sys))
    results = read_results(run_load_case(sys, LoadChange(0.1, load, :P_ref_impedance, 1.5)))
    I =
        complex.(
            get_state_series(results, (name, :Il_R))[2],
            get_state_series(results, (name, :Il_I))[2],
        )
    V =
        get_voltage_magnitude_series(results, 101)[2] .*
        cis.(get_voltage_angle_series(results, 101)[2])
    P = get_activepower_branch_flow(results, name, :from)[2]
    @test P ≈ real.(V .* conj.(I)) atol = 1e-6
end

psse_unit(dyr; raw = "ThreeBusMulti.raw", name = "generator-102-1") =
    get_component(
        DynamicGenerator,
        load_case(
            joinpath(TEST_FILES_DIR, "benchmarks/psse", dirname(dyr), raw),
            joinpath(TEST_FILES_DIR, "benchmarks/psse", dyr),
        ),
        name,
    )

# Give the machine `name` other parts: `machine`, `avr`, `prime_mover` or `pss`
function replace_parts!(
    sys,
    name;
    machine = nothing,
    avr = nothing,
    prime_mover = nothing,
    pss = nothing,
)
    generator = get_component(ThermalStandard, sys, name)
    old = get_dynamic_injector(generator)
    remove_component!(sys, old)
    unit = DynamicGenerator(;
        name = name,
        frequency_ref = 60.0,
        synchronous_machine_dynamics = something(
            machine,
            PSY.get_synchronous_machine_dynamics(old),
        ),
        shaft = PSY.get_shaft(old),
        excitation_system_dynamics = something(
            avr,
            PSY.get_excitation_system_dynamics(old),
        ),
        turbine_governor_dynamics = something(
            prime_mover,
            PSY.get_turbine_governor_dynamics(old),
        ),
        power_system_stabilizer_dynamics = something(
            pss,
            PSY.get_power_system_stabilizer_dynamics(old),
        ),
    )
    add_component!(sys, unit, generator)
    return unit
end

# Inner variable `var` of a unit that the model has at the end of the run
function get_model_value(sim, name, var)
    inputs = PSID.get_simulation_inputs(sim)
    unit = PSID.get_dynamic_wrapper(inputs, name)
    solution = PSID.get_solution(read_results(sim))
    x = solution.u[end]
    states = x[PSID.get_ix_range(unit)]
    bus = PSID.get_bus_ix(unit)
    frame = PSID.get_global_vars_update_pointers(inputs)[1]
    inner_vars = zeros(PSID.INV_INNER_VARS_SIZE)
    # A part can use the value of another part from the evaluation before
    for _ in 1:3
        PSID.device!(
            states,
            similar(states),
            x[bus],
            x[bus + PSID.get_bus_count(inputs)],
            [0.0],
            [0.0],
            [frame == 0 ? 1.0 : x[frame]],
            inner_vars,
            unit,
            nothing,
            solution.t[end],
        )
    end
    return inner_vars[var]
end

const GOVERNOR_FILES = (
    "PIDGOV/ThreeBus_PIDGOV_PowerFlag.dyr",
    "PIDGOV/ThreeBus_PIDGOV_GateFlag.dyr",
    "WPIDHY/ThreeBus_WPIDHY.dyr",
)

@testset "Speed reference of $(basename(file)) at the reference machine" for file in
                                                                             GOVERNOR_FILES
    sys = build_equation_case(machine_genrou())
    # The machine at the reference bus starts inside the limits of its gate
    PSY.set_active_power_setpoint!(
        get_component(ThermalStandard, sys, "generator-102-1"),
        1.4 * u"CU",
    )
    governor = PSY.get_turbine_governor_dynamics(psse_unit(file))
    replace_parts!(sys, "generator-101-1"; prime_mover = governor)
    load = only(get_components(StandardLoad, sys))
    P = 0.9 * get_impedance_active_power(load, u"CU")
    speeds = map((ReferenceBus(), ConstantFrequency())) do frequency_reference
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 5.0),
            LoadChange(0.1, load, :P_ref_impedance, P);
            frequency_reference,
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return get_state_series(read_results(sim), ("generator-101-1", :ω))[2]
    end
    @test maximum(abs, speeds[1] - speeds[2]) < 1e-5
end

function pss_with_torque()
    pss = PSY.get_power_system_stabilizer_dynamics(psse_unit("IEEEST/ThreeBus_IEEEST.dyr"))
    PSY.set_input_code!(pss, 3)
    return pss
end

# Derivatives of the unit at 102 from two evaluations at one point
function evaluate_twice(inputs)
    unit = PSID.get_dynamic_wrapper(inputs, "generator-102-1")
    # Any operating point is good, but the speed and the gates need values larger than zero
    states = collect(range(0.5, 1.0; length = length(PSID.get_ix_range(unit))))
    inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
    # The second evaluation has the inner variables of the first one
    return map(1:2) do _
        ode = zero(states)
        PSID.device!(
            states,
            ode,
            1.0,
            0.1,
            [0.0],
            [0.0],
            [1.0],
            inner_vars,
            unit,
            nothing,
            0.0,
        )
        return ode
    end
end

@testset "The electric torque comes before $name" for (name, parts) in (
        (
            "DEGOV1",
            (
                prime_mover = PSY.get_turbine_governor_dynamics(
                    psse_unit("DEGOV1/ThreeBus_DEGOV1_nodelay_flag1.dyr"),
                ),
            ),
        ),
        (
            "PIDGOV",
            (
                prime_mover = PSY.get_turbine_governor_dynamics(
                    psse_unit(GOVERNOR_FILES[1]),
                ),
            ),
        ),
        (
            "WPIDHY",
            (
                prime_mover = PSY.get_turbine_governor_dynamics(
                    psse_unit(GOVERNOR_FILES[3]),
                ),
            ),
        ),
        ("IEEEST", (pss = pss_with_torque(),)),
    ),
    machine in (
        machine_classic(),
        machine_oneDoneQ(),
        machine_marconato(),
        machine_simple_marconato(),
        machine_sauerpai(),
        machine_anderson(),
    )

    # A BaseMachine accepts no stabilizer
    name == "IEEEST" && machine isa BaseMachine && continue
    sys = build_equation_case(machine; avr = avr_none())
    replace_parts!(sys, "generator-102-1"; parts...)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    first_ode, second_ode = evaluate_twice(inputs)
    @test first_ode ≈ second_ode atol = 1e-12
end

# The equation of the block that measures the power, for a power `P`
measure_power(::DEGOV1, unit, states, P) = P - states[6]
measure_power(tg::PSY.PIDGOV, unit, states, P) =
    PSY.get_Rperm(tg) * (PSID.get_P_ref(unit) - P) - states[1]
measure_power(tg::PSY.WPIDHY, unit, states, P) =
    PSY.get_reg(tg) * (P - PSID.get_P_ref(unit)) - states[1]

@testset "$(basename(file)) measures the power at the terminals, $(nameof(typeof(machine)))" for file in
                                                                                                 (
        "DEGOV1/ThreeBus_DEGOV1_nodelay_flag1.dyr",
        "PIDGOV/ThreeBus_PIDGOV_PowerFlag.dyr",
        "WPIDHY/ThreeBus_WPIDHY.dyr",
    ),
    machine in (machine_genrou(), machine_marconato())
    # The armature loss and the speed make the torque different from the power
    PSY.set_R!(machine, 0.02)
    sys = build_equation_case(machine)
    prime_mover = PSY.get_turbine_governor_dynamics(psse_unit(file))
    replace_parts!(sys, "generator-102-1"; prime_mover)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    unit = PSID.get_dynamic_wrapper(inputs, "generator-102-1")
    states = collect(range(0.5, 1.0; length = length(PSID.get_ix_range(unit))))
    ode, V, I = zero(states), (1.0, 0.1), ([0.0], [0.0])
    inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
    PSID.device!(states, ode, V..., I..., [1.0], inner_vars, unit, nothing, 0.0)
    P =
        (V[1] * I[1][1] + V[2] * I[2][1]) * PSID.get_system_base_power(unit) /
        PSY.get_base_power(unit)
    tg = PSY.get_turbine_governor_dynamics(unit)
    ix = PSID.get_local_state_ix(unit, typeof(tg))
    row = tg isa DEGOV1 ? 6 : 1
    @test ode[ix[row]] ≈ measure_power(tg, unit, states[ix], P) atol = 1e-10
end

@testset "Mechanical torque of $name after a change of $signal" for (name, governor) in (
        ("TGFixed", tg_none()),
        ("TGTypeII", tg_type2()),
        (
            "SteamTurbineGov1",
            PSY.get_turbine_governor_dynamics(psse_unit("TGOV1/ThreeBus_TGOV1.dyr")),
        ),
        (
            "HydroTurbineGov",
            PSY.get_turbine_governor_dynamics(psse_unit("HYGOV/ThreeBus_HYGOV.dyr")),
        ),
        (
            basename.(GOVERNOR_FILES) .=>
                PSY.get_turbine_governor_dynamics.(psse_unit.(GOVERNOR_FILES))
        )...,
    ), signal in (:P_ref, :ω_ref)
    sys = build_equation_case(machine_genrou())
    unit = replace_parts!(sys, "generator-102-1"; prime_mover = governor)
    start = get_setpoints(Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0)))
    value = 1.02 * start["generator-102-1"][String(signal)]
    sim = run_equation_case(sys, ControlReferenceChange(0.1, unit, signal, value))
    results = read_results(sim)
    times, torque = get_mechanical_torque_series(results, "generator-102-1")
    @test torque[end] ≈ get_model_value(sim, "generator-102-1", PSID.τm_var) atol = 1e-6
    before = times .<= 0.1
    @test torque[before] ≈ fill(0.8, count(before)) atol = 1e-6
end

@testset "Field voltage of $name after a change of V_ref" for (name, avr, value) in (
    ("AVRFixed", avr_fixed(), 2.5),
    ("ST6B", psse_avr("ST6B/ThreeBus_ST6B.dyr"), 1.03),
)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    set_start_limit!(avr)
    unit = replace_parts!(sys, "generator-102-1"; avr)
    sim = run_equation_case(sys, ControlReferenceChange(0.1, unit, :V_ref, value))
    results = read_results(sim)
    times, Vf = get_field_voltage_series(results, "generator-102-1")
    @test Vf[end] ≈ get_model_value(sim, "generator-102-1", PSID.Vf_var) atol = 1e-6
    before = times .<= 0.1
    @test maximum(abs, Vf[before] .- Vf[1]) < 1e-6
end

function replace_with_inverter!(sys, name; outer_control, parts...)
    generator = get_component(ThermalStandard, sys, name)
    remove_component!(sys, get_dynamic_injector(generator))
    inverter = DynamicInverter(;
        name = name,
        frequency_ref = 60.0,
        converter = converter_high_power(),
        outer_control...,
        inner_control = inner_control(),
        dc_source = dc_source_hv(),
        reference_frame_rotation = no_pll(),
        filter = filt(),
        parts...,
    )
    add_component!(sys, inverter, generator)
    return inverter
end

@testset "A FixedFrequency of $frequency Hz is the nominal speed of its System" for frequency in
                                                                                    (
    50.0,
    60.0,
)
    function inverter_start(estimator_frequency)
        sys = build_equation_case(; base_frequency = frequency)
        replace_with_inverter!(
            sys,
            "generator-102-1";
            outer_control = outer_control(),
            reference_frame_rotation = FixedFrequency(; frequency = estimator_frequency),
        )
        for unit in get_components(DynamicInjection, sys)
            PSY.set_frequency_ref!(unit, frequency)
        end
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
        @test sim.status == PSID.BUILT
        return start_residual(sim)
    end
    @test inverter_start(frequency) < 1e-6
    # The damping gain is 400 and the time constant is 2 s.
    @test inverter_start(1.0001 * frequency) ≈ 400 * 1e-4 / 2 rtol = 1e-3
end

@testset "Frequency of $name after a change of $signal" for (name, outer) in (
        ("a droop inverter", outer_control_droop()),
        ("an oscillator inverter", outer_voc()),
    ), (signal, value) in ((:P_ref, 0.6), (:Q_ref, 0.3))
    sys = build_equation_case()
    replace_with_inverter!(sys, "generator-102-1"; outer_control = outer)
    unit = get_component(DynamicInverter, sys, "generator-102-1")
    sim = run_equation_case(sys, ControlReferenceChange(0.1, unit, signal, value))
    ω = get_frequency_series(read_results(sim), "generator-102-1")[2]
    @test ω[1] ≈ 1.0 atol = 1e-6
    @test ω[end] ≈ get_model_value(sim, "generator-102-1", PSID.ω_oc_var) atol = 1e-6
end

@testset "Limits in the mechanical torque series of WPIDHY" begin
    sys = build_equation_case(machine_genrou())
    governor = PSY.get_turbine_governor_dynamics(psse_unit("WPIDHY/ThreeBus_WPIDHY.dyr"))
    # The water column first lowers the power when the gate opens
    PSY.set_P_lim!(governor, (min = 0.79, max = 1.5))
    unit = replace_parts!(sys, "generator-102-1"; prime_mover = governor)
    sim = run_equation_case(sys, ControlReferenceChange(0.1, unit, :P_ref, 2.0))
    torque = get_mechanical_torque_series(read_results(sim), "generator-102-1")[2][end]
    @test torque ≈ get_model_value(sim, "generator-102-1", PSID.τm_var) atol = 1e-6
    ω = get_frequency_series(read_results(sim), "generator-102-1")[2][end]
    @test torque ≈ (0.79 - PSY.get_D(governor) * (ω - 1.0)) / ω atol = 1e-6
end

function esst1a_at_limit()
    avr = esst1a_with_flag(1)
    PSY.set_Vr_lim!(avr, (min = 0.0, max = 3.2))
    return avr
end

# The stabilizer has no output above 1.033, between the last voltages of buses 101 and 102
function pss_with_voltage_limit()
    pss = PSY.get_power_system_stabilizer_dynamics(psse_unit("IEEEST/ThreeBus_IEEEST.dyr"))
    PSY.set_Vcl!(pss, 0.5)
    PSY.set_Vcu!(pss, 1.033)
    return pss
end

@testset "Terminal voltage of $name in a unit with another name" for (
    name,
    parts,
    getter,
    var,
) in (
    (
        "SCRX",
        (avr = psse_avr("SCRX/ThreeBus_SCRX_withSwitch.dyr"),),
        get_field_voltage_series,
        PSID.Vf_var,
    ),
    ("ESST1A", (avr = esst1a_at_limit(),), get_field_voltage_series, PSID.Vf_var),
    (
        "IEEEST",
        (
            avr = psse_avr("IEEEST/ThreeBus_IEEEST.dyr"),
            pss = pss_with_voltage_limit(),
        ),
        get_pss_output_series,
        PSID.V_pss_var,
    ),
)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    unit = "unit-101-a"
    generator = get_component(ThermalStandard, sys, "generator-102-1")
    dynamic_generator = get_dynamic_injector(generator)
    remove_component!(sys, dynamic_generator)
    set_name!(sys, generator, unit)
    set_name!(dynamic_generator, unit)
    add_component!(sys, dynamic_generator, generator)
    replace_parts!(sys, unit; parts...)
    load = only(get_components(StandardLoad, sys))
    step = LoadChange(0.9, load, :P_ref_impedance, 1.4)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), step)
    @test execute!(sim, Rodas5P(); abstol = 1e-6, reltol = 1e-6) ==
          PSID.SIMULATION_FINALIZED
    series = getter(read_results(sim), unit)[2]
    @test series[end] ≈ get_model_value(sim, unit, var) atol = 1e-6
end

@testset "Mechanical torque of DEGOV with a delay" begin
    file = joinpath(TEST_FILES_DIR, "benchmarks/psse/DEGOV/ThreeBus_GAST_simple.dyr")
    sys = load_case(joinpath(dirname(file), "ThreeBusMulti.raw"), file)
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    governor = PSY.DEGOV(;
        T1 = 0.0,
        T2 = 0.0,
        T3 = 0.0,
        K = 18.0,
        T4 = 12.0,
        T5 = 5.0,
        T6 = 0.2,
        Td = 0.3,
        P_ref = 0.0,
    )
    replace_parts!(sys, "generator-102-1"; prime_mover = governor)
    trip = BranchTrip(0.1, Line, "BUS 1-BUS 2-i_1")
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0), trip)
    solver = MethodOfSteps(Rodas4(; autodiff = AutoFiniteDiff()))
    @test execute!(sim, solver; dtmax = 0.01, saveat = 0.01) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    times, torque = get_mechanical_torque_series(results, "generator-102-1")
    x_a3 = get_state_series(results, ("generator-102-1", :x_act3))[2]
    @test torque[31:end] ≈ x_a3[1:(end - 30)] atol = 1e-6
    @test torque[1:30] ≈ fill(x_a3[1], 30) atol = 1e-6
    @test maximum(abs, torque - x_a3) > 1e-3
end

@testset "Reactive current limit of RECurrentControlB with an active current of $Ip" for Ip in
                                                                                         (
    -0.9,
    0.0,
    0.6,
)
    control = inner_ctrl_typeB()
    I_max = PSY.get_I_max(control)
    limits = PSID.current_limit_logic(control, Val(true), 1.0, Ip, 0.0)
    Iq_max = sqrt(I_max^2 - max(Ip, 0.0)^2)
    @test collect(limits) ≈ [0.0, I_max, -Iq_max, Iq_max]
end

# A renewable plant that controls the voltage at bus 102
function build_plant_case(
    converter,
    plant_filter;
    V_Flag = 0,
    Q_Flag = V_Flag,
    V_ref0 = 0.0,
    parameters...,
)
    sys = build_equation_case()
    outer = outer_control_TypeAB(; V_Flag)
    control = outer.reactive_power_control
    PSY.set_Ref_Flag!(control, 1)
    PSY.set_dbd_pnts!(control, (0.0, 0.0))
    for (name, value) in parameters
        getproperty(PSY, Symbol("set_", name, "!"))(control, value)
    end
    inner = inner_ctrl_typeB(; Q_Flag)
    PSY.set_V_ref0!(inner, V_ref0)
    replace_with_inverter!(
        sys,
        "generator-102-1";
        converter = converter,
        outer_control = outer,
        inner_control = inner,
        filter = plant_filter,
    )
    return sys
end

@testset "Compensated voltage of a renewable plant, $name, $(nameof(typeof(plant_filter)))" for (
        name,
        parameters,
    ) in (
        ("no compensation", (;)),
        ("R_c", (VC_Flag = 1, R_c = 0.05)),
        ("X_c", (VC_Flag = 1, X_c = 0.05)),
        ("K_c", (K_c = 0.05,)),
    ),
    (converter, plant_filter) in (
        (converter_regca(), filt_current()),
        (
            converter_regca_voltage(),
            LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.05, lg = 0.2, rg = 0.01),
        ),
    )

    function regulated_voltage(results, k)
        V = get_voltage_magnitude_series(results, 102)[2][k]
        S = complex(
            get_activepower_series(results, "generator-102-1")[2][k],
            get_reactivepower_series(results, "generator-102-1")[2][k],
        )
        haskey(parameters, :K_c) && return V + parameters.K_c * imag(S)
        Z = complex(get(parameters, :R_c, 0.0), get(parameters, :X_c, 0.0))
        return abs(V - Z * conj(S) / V)
    end

    sys = build_plant_case(converter, plant_filter; parameters...)
    test_power_flow_voltages(run_equation_case(sys), sys)
    machine = get_component(DynamicGenerator, sys, "generator-101-1")
    step = ControlReferenceChange(0.1, machine, :V_ref, 1.04)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 20.0), step)
    @test execute!(sim, Rodas5P(); abstol = 1e-7, reltol = 1e-7) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    V = get_voltage_magnitude_series(results, 102)[2]
    Q = get_reactivepower_series(results, "generator-102-1")[2]
    @test abs(Q[end] - Q[1]) > 1e-2
    @test regulated_voltage(results, 1) ≈ regulated_voltage(results, lastindex(V)) atol =
        1e-4
end

@testset "A virtual oscillator in two reference frames" begin
    runs = map((ReferenceBus(), ConstantFrequency())) do frame
        sys = build_equation_case()
        replace_with_inverter!(sys, "generator-102-1"; outer_control = outer_voc())
        load = only(get_components(StandardLoad, sys))
        step = LoadChange(0.1, load, :P_ref_impedance, 1.4)
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 3.0),
            step;
            frequency_reference = frame,
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        frequency = get_frequency_series(read_results(sim), "generator-102-1")[2]
        @test frequency[end] ≈ get_model_value(sim, "generator-102-1", PSID.ω_oc_var) atol =
            1e-6
        read_results(sim)
    end
    for series in (
        results -> get_voltage_magnitude_series(results, 102),
        results -> get_activepower_series(results, "generator-101-1"),
        results -> get_frequency_series(results, "generator-102-1"),
    )
        values = map(last ∘ series, runs)
        @test maximum(abs, values[1] - values[2]) < 1e-5
    end
end

@testset "The warning of an ST6B gives its current limit" begin
    avr = psse_avr("ST6B/ThreeBus_ST6B.dyr")
    set_start_limit!(avr)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    replace_parts!(sys, "generator-102-1"; avr = avr)
    folder = mktempdir()
    sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0))
    @test sim.status == PSID.BUILT
    limit = get_setpoints(sim)["generator-102-1"]["I_lr"]
    text = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test occursin("I_lr = 1.0 allows", text)
    @test occursin("This simulation uses I_lr = $limit,", text)
end

@testset "ESAC1A without the lag of the voltage sensor" begin
    avr = psse_avr("AC1A/ThreeBus_ESAC1A.dyr")
    PSY.set_Tr!(avr, 0.0)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    unit = replace_parts!(sys, "generator-102-1"; avr = avr)
    sim = run_equation_case(sys, ControlReferenceChange(0.1, unit, :V_ref, 1.05))
    results = read_results(sim)
    Vm = get_state_series(results, ("generator-102-1", :Vm))[2]
    V = get_voltage_magnitude_series(results, 102)[2]
    @test maximum(V) - minimum(V) > 1e-3
    @test Vm ≈ V atol = 1e-6
end

@testset "$name with a lead and without its lag" for (name, avr) in (
    ("ESAC1A", psse_avr("AC1A/ThreeBus_ESAC1A.dyr")),
    (
        "EXAC1",
        psse_avr("EXAC1/TVC_System.dyr"; raw = "TVC_System_32.raw", name = "generator-2-1"),
    ),
)
    PSY.set_Tb!(avr, 0.0)
    PSY.set_Tc!(avr, 1.0)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    replace_parts!(sys, "generator-102-1"; avr = avr)
    folder = mktempdir()
    sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0))
    @test sim.status == PSID.BUILD_FAILED
    text = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test occursin("AVR of generator-102-1 has Tc = 1.0 with Tb = 0", text)
end

@testset "Start of $(nameof(typeof(machine))) with a rotor angle beyond 90 degrees" for machine in
                                                                                        (
    machine_genrou(),
    PSY.get_synchronous_machine_dynamics(psse_unit("GENSAE/ThreeBus_GENSAE.dyr")),
)
    sys = build_equation_case(machine; avr = avr_type1())
    PSY.set_active_power_setpoint!(
        get_component(ThermalStandard, sys, "generator-102-1"),
        0.4 * u"CU",
    )
    PSY.set_voltage_setpoint!(get_component(ACBus, sys, "BUS 1"), 1.06)
    PSY.set_voltage_setpoint!(get_component(ACBus, sys, "BUS 2"), 0.93)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    @test sim.status == PSID.BUILT
    start = read_initial_conditions(sim)
    unit = start["generator-102-1"]
    @test abs(unit[:δ] - start["θ"][102]) > pi / 2
    @test unit[:Vf] > 0.0
end

@testset "V_ref0 of the user after Simulation!" begin
    sys = build_plant_case(converter_regca(), filt_current())
    control =
        PSY.get_inner_control(get_component(DynamicInverter, sys, "generator-102-1"))
    @test iszero(PSY.get_V_ref0(control))
    for V in (1.0142, 1.03)
        PSY.set_voltage_setpoint!(get_component(ACBus, sys, "BUS 2"), V)
        sim = Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        @test get_voltage_magnitude_series(read_results(sim), 102)[2][1] ≈ V atol = 1e-6
        @test iszero(PSY.get_V_ref0(control))
    end
end

@testset "Damping of a state is the damping of its largest mode" begin
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    result =
        small_signal_analysis(Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0)))
    # A conjugate pair is one mode
    modes = [complex(real(λ), abs(imag(λ))) for λ in result.eigenvalues]
    for (name, factors) in result.participation_factors, (state, factor) in factors
        weights = [sum(factor[modes .== mode]) for mode in modes]
        λ = result.eigenvalues[argmax(weights)]
        @test result.damping[name][state] ≈ -real(λ) / abs(λ) nans = true
    end
end

@testset "Initial conditions of a residual model after a run" begin
    sys = build_equation_case()
    unit = get_component(DynamicGenerator, sys, "generator-102-1")
    step = ControlReferenceChange(0.1, unit, :P_ref, 0.9)
    sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 2.0), step)
    x0 = copy(PSID.get_initial_conditions(sim))
    @test execute!(sim, IDA(); abstol = 1e-6, reltol = 1e-6) == PSID.SIMULATION_FINALIZED
    @test PSID.get_initial_conditions(sim) == x0
end

# A PSS2C at bus 102 that measures a power between 0.8 and 0.8884
build_switch_pss(PSSOFF, PSSON; input_code_2 = 3) = PSS2C(;
    input_code_1 = 1,
    remote_bus_control_1 = 0,
    input_code_2 = input_code_2,
    remote_bus_control_2 = 0,
    M_rtf = 5,
    N_rtf = 1,
    Tw1 = 1.5,
    Tw2 = 1.5,
    T6 = 0.0,
    Tw3 = 1.5,
    Tw4 = 0.0,
    T7 = 1.5,
    Ks2 = 0.1875,
    Ks3 = 1.0,
    T8 = 0.5,
    T9 = 0.1,
    Ks1 = 20.0,
    T1 = 0.6,
    T2 = 0.045,
    T3 = 0.6,
    T4 = 0.045,
    T10 = 1.0,
    T11 = 1.0,
    Vs1_lim = (-2.0, 2.0),
    Vs2_lim = (-2.0, 2.0),
    Vst_lim = (-0.1, 0.1),
    T12 = 1.0,
    T13 = 1.0,
    PSS_Hysteresis_param = (PSSOFF, PSSON),
    Xcomp = 1.0,
    Tcomp = 1.0,
)

function build_switch_case(PSSON; PSSOFF = 0.801, model = MassMatrixModel)
    pss = build_switch_pss(PSSOFF, PSSON)
    avr = PSY.SEXS(; Ta_Tb = 0.4, Tb = 5.0, K = 20.0, Te = 0.1, V_lim = (-5.0, 5.0))
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    unit = replace_parts!(sys, "generator-102-1"; avr = avr, pss = pss)
    step = ControlReferenceChange(0.5, unit, :P_ref, 0.9)
    return Simulation(model, sys, mktempdir(), (0.0, 1.5), step)
end

function run_switch_case(PSSON, tolerance; solver = Rodas5P(), kwargs...)
    sim = build_switch_case(PSSON; kwargs...)
    @test execute!(sim, solver; abstol = tolerance, reltol = tolerance) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

@testset "Output switch of a PSS2C with a tolerance of $tolerance" for tolerance in
                                                                       (1e-3, 1e-4, 1e-5)
    # The output stays off below 0.8904, and it turns on at 0.88
    for (PSSON, is_on) in ((0.8904, 0), (0.88, 1))
        sim = run_switch_case(PSSON, tolerance)
        results = read_results(sim)
        P = get_activepower_series(results, "generator-102-1")[2]
        @test (maximum(P) >= PSSON) == is_on
        switch = PSY.get_power_system_stabilizer_dynamics(
            PSID.get_dynamic_wrapper(sim, "generator-102-1"),
        )
        @test PSY.get_hysteresis_binary_logic(switch) == is_on
        Vf = get_field_voltage_series(results, "generator-102-1")[2]
        @test (maximum(abs, Vf .- Vf[1]) > 0.1) == is_on
    end
end

@testset "Warning for a current limiter that $(nameof(typeof(inner_control))) ignores" for (
    inner_control,
    parts,
    count,
) in (
    (inner_control(), (; outer_control = outer_control()), 0),
    (current_mode_inner(), (; outer_control = outer_control_gfoll()), 1),
    (
        inner_ctrl_typeB(),
        (;
            outer_control = outer_control_TypeAB(),
            converter = converter_regca(),
            filter = filt_current(),
        ),
        1,
    ),
)
    limiter = PSY.MagnitudeOutputCurrentLimiter(; I_max = 1.0)
    for (limiter, expected) in ((nothing, 0), (limiter, count))
        sys = build_equation_case()
        replace_with_inverter!(
            sys,
            "generator-102-1";
            inner_control = inner_control,
            current_limitation = limiter,
            parts...,
        )
        text = "generator-102-1 has a Magnitude"
        @test length(get_input_warnings(sys, text)) == expected
        unit = get_component(ThermalStandard, sys, "generator-102-1")
        set_available!(unit, false)
        set_bustype!(get_bus(unit), ACBusTypes.PQ)
        @test isempty(get_input_warnings(sys, text))
    end
end

function build_stabilizer_case(input_code)
    pss = PSY.get_power_system_stabilizer_dynamics(psse_unit("IEEEST/ThreeBus_IEEEST.dyr"))
    PSY.set_input_code!(pss, input_code)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    replace_parts!(sys, "generator-102-1"; pss = pss)
    return sys
end

function build_frequency_plant_case(outer_control; D_dn = 0.0)
    PSY.set_D_dn!(outer_control.active_power_control, D_dn)
    sys = build_equation_case()
    replace_with_inverter!(
        sys,
        "generator-102-1";
        converter = converter_regca(),
        outer_control = outer_control,
        inner_control = inner_ctrl_typeB(),
        filter = filt_current(),
    )
    return sys
end

get_unit(sys, number) = get_component(DynamicInjection, sys, "generator-$number-1")

@testset "The build refuses `$field` of $name" for (name, field, get_part, value) in (
    ("a generator", :R_comp, sys -> get_unit(sys, 101), 0.01),
    ("a generator", :X_comp, sys -> get_unit(sys, 101), 0.05),
    ("RECurrentControlB", :Ke, sys -> get_unit(sys, 102).inner_control, 1.0),
    (
        "the active control",
        :Plant_Flag,
        sys -> get_unit(sys, 102).active_power_control,
        false,
    ),
    (
        "the reactive control",
        :Plant_Flag,
        sys -> get_unit(sys, 102).reactive_power_control,
        false,
    ),
)
    sys = build_frequency_plant_case(outer_control_TypeAB_FreqFlag())
    build() = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    @test !isempty(PSID.get_dynamic_injectors(build()))
    setproperty!(get_part(sys), field, value)
    @test_throws "`$field`" build()
end

function build_dera_warning_case(freq_flag)
    sys = build_equation_case()
    add_dera!(sys, "generator-102-1-dera"; freq_flag = freq_flag)
    return sys
end

@testset "Warning for a frequency that a constant frame does not measure, $name" for (
    name,
    sys,
    expected,
) in (
    ("DERA", build_dera_warning_case(1), 1),
    ("DERA without frequency control", build_dera_warning_case(0), 0),
    (
        "plant",
        build_frequency_plant_case(outer_control_TypeAB_FreqFlag(); D_dn = 20.0),
        1,
    ),
    (
        "plant without droop",
        build_frequency_plant_case(outer_control_TypeAB_FreqFlag()),
        0,
    ),
    (
        "plant without frequency control",
        build_frequency_plant_case(outer_control_TypeAB()),
        0,
    ),
    ("IEEEST with frequency", build_stabilizer_case(2), 1),
    ("IEEEST with speed", build_stabilizer_case(1), 0),
)
    text = "measured frequency: generator-102-1"
    @test isempty(get_input_warnings(sys, text))
    @test length(get_input_warnings(sys, text; frame = ConstantFrequency())) == expected
end

@testset "Warning for the source of an ST8C with SW1_Flag = $flag" for (flag, expected) in
                                                                       (
    (0, true),
    (2, false),
)
    avr = psse_avr("ST8C/ThreeBus_ST8C.dyr")
    PSY.set_SW1_Flag!(avr, flag)
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    replace_parts!(sys, "generator-102-1"; avr = avr)
    folder = mktempdir()
    sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0))
    @test sim.status == PSID.BUILT
    text = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test occursin("Device generator-102-1: ST8C has SW1_Flag = 0", text) == expected
end

@testset "The PLL of an active load in two reference frames" begin
    runs = map((ReferenceBus(), ConstantFrequency())) do frame
        sys = build_equation_case()
        load = PowerLoad(;
            name = "test-load",
            available = true,
            bus = get_component(ACBus, sys, "BUS 3"),
            base_power = 100.0,
            active_power = 0.3,
            reactive_power = 0.1,
            max_active_power = 0.6,
            max_reactive_power = 0.2,
            input_basis = u"CU",
        )
        add_component!(sys, load)
        add_component!(sys, ActiveLoad(load), load)
        step = LoadChange(
            0.1,
            only(get_components(StandardLoad, sys)),
            :P_ref_impedance,
            1.4,
        )
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 3.0),
            step;
            frequency_reference = frame,
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        read_results(sim)
    end
    for series in (
        results -> get_voltage_magnitude_series(results, 103),
        results -> get_activepower_series(results, "generator-101-1"),
    )
        values = map(last ∘ series, runs)
        @test maximum(abs, values[1] - values[2]) < 1e-5
    end
end

# Active power of DER_A with Freq_flag = 1, from Figure 2 of its public specification (WECC, June
# 2019), with Euler steps. States: measured voltage, frequency and power order, integrator, ramp,
# power order, Ip
function dera_diagram_response(d, P_ref, ω, V, x0, times; steps = 200)
    x, du = copy(x0), zero(x0)
    columns = [copy(x)]
    h = step(times) / steps
    for t0 in times[1:(end - 1)], k in 1:steps
        t = t0 + (k - 1) * h
        Vm, Fm, Pm, integral, ramp, P_ord, Ip = x
        ω_error = 1.0 - Fm
        ω_error = sign(ω_error) * max(abs(ω_error) - d.fdbd_pnts[2], 0.0)
        e = P_ref(t) - Pm + min(d.D_dn * ω_error, 0.0) + max(d.D_up * ω_error, 0.0)
        y = d.Kpg * e + integral
        is_held = (y >= d.P_lim.max && e > 0.0) || (y <= d.P_lim.min && e < 0.0)
        du[1] = (V(t) - Vm) / d.T_rv
        du[2] = (ω(t) - Fm) / d.Trf
        du[3] = (P_ord - Pm) / d.Tp
        du[4] = is_held ? 0.0 : d.Kig * e
        ramp_input = clamp(y, d.P_lim.min, d.P_lim.max)
        du[5] = clamp((ramp_input - ramp) / 1e-4, d.dP_lim.min, d.dP_lim.max)
        du[6] = (ramp - P_ord) / d.Tpord
        du[7] = (P_ord / Vm - Ip) / d.Tg
        x .+= h .* du
        k == steps && push!(columns, copy(x))
    end
    return reduce(hcat, columns)
end

@testset "The frequency control of a DERA, $name, $(nameof(typeof(solver)))" for (
        name,
        machine_P_ref,
        P_step,
        data,
    ) in (
        ("high frequency", 0.95, 0.0, (;)),
        ("low frequency", 0.75, 0.0, (; D_up = 20.0)),
        ("P_ref to the upper limit", 0.75, 0.3, (; P_lim = (min = 0.0, max = 0.4))),
        ("P_ref to the lower limit", 0.85, -0.15, (; P_lim = (min = 0.1, max = 1.1))),
    ),
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = build_equation_case()
    add_dera!(sys, "unit"; freq_flag = 1)
    unit = get_component(AggregateDistributedGenerationA, sys, "unit")
    for (field, value) in pairs(data)
        getproperty(PSY, Symbol(:set_, field, :!))(unit, value)
    end
    machine = get_component(DynamicGenerator, sys, "generator-101-1")
    P0 = 0.2
    events = [
        ControlReferenceChange(0.1, machine, :P_ref, machine_P_ref),
        ControlReferenceChange(0.1, unit, :P_ref, P0 + P_step),
    ]
    sim = Simulation(model, sys, mktempdir(), (0.0, 4.0), events)
    @test execute!(sim, solver; abstol = 1e-8, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    results, times = read_results(sim), 0.0:0.01:4.0
    solution = results.solution
    index = PSID.make_global_state_map(sim.inputs)
    ω(t) = solution(t; idxs = index["generator-101-1"][:ω])
    V(t) = hypot(solution(t; idxs = 2), solution(t; idxs = 5))
    P_ref(t) = t < 0.1 ? P0 : P0 + P_step
    names = [:Vmeas, :Fmeas, :Pmeas, :Power_PI, :dPord, :Pord, :Ip]
    ix = [index["unit"][state] for state in names]
    x0 = [V(0.0), 1.0, P0, P0, P0, P0, P0 / V(0.0)]
    @test sim.x0_init[ix] ≈ x0 atol = 1e-6
    x = dera_diagram_response(unit, P_ref, ω, V, x0, times)
    saved = reduce(hcat, [solution(t; idxs = ix, continuity = :left) for t in times])
    @test maximum(abs, x[5:7, :] - saved[5:7, :]) < 2e-3
    _, P = get_activepower_series(results, "unit"; dt = collect(times))
    @test maximum(abs, P - x[7, :] .* V.(times)) < 2e-3
    @test abs(P[end] - P0) > 0.05
end

# The case with a second circuit of the line 1-3
function build_double_circuit()
    sys = build_equation_case()
    line = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    circuit = Line(;
        name = "circuit",
        available = true,
        arc = get_arc(line),
        r = get_r(line, u"CU"),
        x = get_x(line, u"CU"),
        b = get_b(line, u"CU"),
        rating = 1.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, circuit)
    return sys
end

function switch_ybus(sys)
    sys = deepcopy(sys)
    line = get_component(Line, sys, LINE_23)
    set_x!(line, 3 * get_x(line, u"SU") * u"SU")
    return PNM.Ybus(sys; include_constant_impedance_loads = false)
end

@testset "NetworkSwitch with a dynamic circuit parallel to a static one" begin
    sys = build_double_circuit()
    voltages = map((String[], ["circuit"])) do dynamic_branches
        sim = Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 20.0),
            NetworkSwitch(0.1, switch_ybus(sys));
            dynamic_branches,
        )
        @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
              PSID.SIMULATION_FINALIZED
        get_voltage_magnitude_series(read_results(sim), 103)[2]
    end
    @test abs(voltages[1][end] - voltages[1][1]) > 1e-3
    @test voltages[1][end] ≈ voltages[2][end] atol = 1e-4
end

# Log of the build with a `NetworkSwitch` to `ybus`
function get_switch_log(sys, ybus; dynamic_branches = String[])
    folder = mktempdir()
    switch = NetworkSwitch(0.1, ybus)
    sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0), switch; dynamic_branches)
    @test sim.status == PSID.BUILT
    return read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
end

@testset "NetworkSwitch to a matrix with a dynamic branch" begin
    # The dynamic branch has a static line in parallel
    sys = build_equation_case()
    line = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    circuit = Line(;
        name = "circuit",
        available = true,
        arc = PSY.get_arc(line),
        r = 0.02,
        x = 0.2,
        b = (from = 0.01, to = 0.01),
        rating = 5.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    )
    add_component!(sys, circuit)
    static_sys = deepcopy(sys)
    remove_component!(static_sys, get_component(Line, static_sys, "circuit"))
    get_ybus(sys) = PNM.Ybus(sys; include_constant_impedance_loads = false)
    # The change of another line does not hide the branch
    changed = deepcopy(sys)
    PSY.set_x!(get_component(Line, changed, "BUS 2-BUS 3-i_1"), 0.5 * u"SU")
    text = "dynamic branches circuit"
    dynamic_branches = ["circuit"]
    for (ybus, is_double) in (
        (get_ybus(sys).data, true),
        (get_ybus(changed).data, true),
        (get_ybus(static_sys).data, false),
        (get_ybus(sys), false),
    )
        @test occursin(text, get_switch_log(sys, ybus; dynamic_branches)) == is_double
    end
    @test !occursin(text, get_switch_log(sys, get_ybus(sys).data))
end

@testset "NetworkSwitch to a Ybus with the constant impedance loads, $name" for (
    name,
    loads,
    change!,
) in (
    ("no change", 1, identity),
    ("two loads", 2, identity),
    (
        "changed line",
        1,
        sys -> PSY.set_x!(get_component(Line, sys, "BUS 2-BUS 3-i_1"), 0.5 * u"SU"),
    ),
    (
        "line trip",
        2,
        sys -> remove_component!(sys, get_component(Line, sys, "BUS 2-BUS 3-i_1")),
    ),
)
    sys = build_equation_case()
    set_b!(get_component(Line, sys, LINE_23), (from = 0.05 * u"SU", to = 0.05 * u"SU"))
    if loads == 2
        load = StandardLoad(;
            name = "second",
            available = true,
            bus = PSY.get_bus(sys, 103),
            base_power = 50.0,
            impedance_active_power = 0.4,
            impedance_reactive_power = 0.1,
            input_basis = u"CU",
        )
        add_component!(sys, load)
    end
    changed = deepcopy(sys)
    change!(changed)
    for include_constant_impedance_loads in (true, false)
        ybus = PNM.Ybus(changed; include_constant_impedance_loads)
        for network in (ybus, ybus.data)
            text = "loads at bus 103, and the simulation has its own model of them, so they count twice"
            @test occursin(text, get_switch_log(sys, network)) ==
                  include_constant_impedance_loads
        end
    end
end

@testset "The warning of a NetworkSwitch names each bus with loads" begin
    sys = build_equation_case()
    load = StandardLoad(;
        name = "second",
        available = true,
        bus = PSY.get_bus(sys, 102),
        base_power = 100.0,
        impedance_active_power = 0.2,
        input_basis = u"CU",
    )
    add_component!(sys, load)
    @test occursin("loads at buses 102, 103, and", get_switch_log(sys, PNM.Ybus(sys)))
end

@testset "NetworkSwitch with loads and a fault at another bus" begin
    sys = build_equation_case()
    ybus = PNM.Ybus(sys)
    faulted = copy(ybus.data)
    ix = PNM.get_bus_lookup(ybus)[102]
    faulted[ix, ix] += 10.0
    @test occursin("they count twice", get_switch_log(sys, faulted))
end

@testset "Damping of the states of the electromechanical mode" begin
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    result =
        small_signal_analysis(Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0)))
    # The two modes of the exciters are below 8 rad/s.
    is_swing(λ) = 10.0 < imag(λ) < 6π
    λ = only(filter(is_swing, result.eigenvalues))
    for machine in ("generator-101-1", "generator-102-1")
        @test result.damping[machine][:ω] ≈ -real(λ) / abs(λ)
    end
end

@testset "$(nameof(perturbation)) of a load that is not available" for perturbation in
                                                                       (
    LoadTrip,
    LoadChange,
)
    sys = build_equation_case()
    load = add_load_at_103!(sys, "load", 0.3, 0.1)
    set_available!(load, false)
    data = perturbation == LoadChange ? (:P_ref_power, 0.5) : ()
    run_equation_case(sys, perturbation(0.1, load, data...))
end

@testset "A LoadChange of a load of 50 MVA without initialization" begin
    sys = build_equation_case(machine_oneDoneQ())
    load = add_load_at_103!(sys, "load", 0.6, 0.2; base_power = 50.0)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    @test sim.status == PSID.BUILT
    sim = Simulation(
        MassMatrixModel,
        sim.sys,
        mktempdir(),
        (0.0, 1.0),
        LoadChange(0.1, load, :P_ref_power, 0.4);
        initialize_simulation = false,
        initial_conditions = copy(PSID.get_initial_conditions(sim)),
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    @test only(PSID.get_static_loads(sim.inputs)).P_power ≈ 0.2
end

# Field voltage of the case of `run_switch_case` with an output that turns only at the times `turns`
function run_with_turns(turns, times)
    sim = build_switch_case(9.0; PSSOFF = -9.0)
    pss = PSY.get_power_system_stabilizer_dynamics(
        PSID.get_dynamic_wrapper(sim, "generator-102-1"),
    )
    PSY.set_hysteresis_binary_logic!(pss, 0)
    turn!(_) =
        PSY.set_hysteresis_binary_logic!(pss, 1 - PSY.get_hysteresis_binary_logic(pss))
    push!(sim.callbacks, SciMLBase.DiscreteCallback((x, t, _) -> t in turns, turn!))
    append!(sim.tstops, turns)
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED
    Vf = get_field_voltage_series(read_results(sim), "generator-102-1"; dt = times)[2]
    return measured_power(sim, times), Vf
end

# Power at the terminals of the unit, which the PSS2C measures
function measured_power(sim, times)
    wrapper = PSID.get_dynamic_wrapper(sim, "generator-102-1")
    pss = PSY.get_power_system_stabilizer_dynamics(wrapper)
    solution = read_results(sim).solution
    return [PSID._measure(wrapper, pss, sim.inputs, solution(t)) for t in times]
end

@testset "PSS2C with equal limits" begin
    limit, times = 0.85, collect(0.0:1e-4:1.5)
    # The reference turns at given times. It is right if its power is at the limit at these times.
    fine = run_switch_case(limit, 1e-9; PSSOFF = limit)
    P = measured_power(fine, times)
    P_network =
        last(get_activepower_series(read_results(fine), "generator-102-1"; dt = times))
    @test maximum(abs, P - P_network) < 1e-6
    crossings = findall(!iszero, diff(P .>= limit))
    turns = [times[k] + 1e-4 * (limit - P[k]) / (P[k + 1] - P[k]) for k in crossings]
    @test length(turns) == 4
    P_reference, Vf_reference = run_with_turns(turns, times)
    far = [all(t -> abs(t - time) > 2e-4, turns) for time in times]
    @test (P_reference .>= limit)[far] == [isodd(count(<(t), turns)) for t in times[far]]
    for (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))
        sim = run_switch_case(limit, 1e-8; PSSOFF = limit, model, solver)
        Vf = get_field_voltage_series(read_results(sim), "generator-102-1"; dt = times)[2]
        @test maximum(Vf) - minimum(Vf) > 0.1
        @test maximum(abs, Vf - Vf_reference) < 5e-5
    end
end

@testset "Small signal analysis with the output of a PSS2C, PSSOFF = $PSSOFF" for PSSOFF in
                                                                                  (
    0.839,
    0.84,
)
    # The output is off at the start and on at the end of the run
    sim = run_switch_case(0.84, 1e-6; PSSOFF)
    switch = PSY.get_power_system_stabilizer_dynamics(
        PSID.get_dynamic_wrapper(sim, "generator-102-1"),
    )
    x_end = read_results(sim).solution.u[end]
    # Here the output has the given state for each power
    fixed = build_switch_case(9.0; PSSOFF = -9.0)
    fixed_switch = PSY.get_power_system_stabilizer_dynamics(
        PSID.get_dynamic_wrapper(fixed, "generator-102-1"),
    )
    for (x, state) in ((PSID.get_initial_conditions(sim), 0), (x_end, 1))
        PSY.set_hysteresis_binary_logic!(fixed_switch, state)
        jacobian = PSID.get_jacobian(MassMatrixModel, fixed.inputs, x, 0)
        expected = PSID._small_signal_analysis(jacobian.Jv, x, fixed.inputs, true)
        for present in (0, 1)
            PSY.set_hysteresis_binary_logic!(switch, present)
            result = small_signal_analysis(sim; operating_point = x)
            @test result.eigenvalues ≈ expected.eigenvalues
            @test PSY.get_hysteresis_binary_logic(switch) == present
        end
    end
end

# With the dead band, a start away from the power flow can also be at rest.
@testset "Start of a renewable plant with a lead, Ref_Flag = $Ref_Flag, V_Flag = $V_Flag" for (
    Ref_Flag,
    V_Flag,
) in (
    (0, 0),
    (0, 1),
    (1, 0),
    (1, 1),
)
    T_ft, T_fv = 0.04, 0.05
    sys = build_plant_case(
        converter_regca(),
        filt_current();
        V_Flag,
        Ref_Flag,
        T_ft,
        T_fv,
        dbd_pnts = (-0.01, 0.01),
    )
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)
    results = read_results(sim)
    q_LL = get_state_series(results, ("generator-102-1", :q_LL))[2]
    # The converter also supplies the reactive power of its source impedance.
    V = get_voltage_magnitude_series(results, 102)[2]
    X = PSY.get_X_source(converter_regca())
    Q = get_reactivepower_series(results, "generator-102-1")[2] .+ V .^ 2 ./ X
    @test q_LL ≈ Q * (1 - T_ft / T_fv) atol = 1e-6
end

@testset "Start with a $load_type of 50 MVA" for (load_type, data) in (
    (PowerLoad, (; LOAD_POWER..., max_reactive_power = 0.2)),
    (InterruptiblePowerLoad, (; LOAD_POWER..., max_reactive_power = 0.2, LOAD_COST...)),
    (
        ShiftablePowerLoad,
        (; LOAD_POWER..., max_reactive_power = 0.2, LOAD_COST..., SHIFTABLE_DATA...),
    ),
    (MotorLoad, (; LOAD_POWER..., rating = 1.0)),
    (ExponentialLoad, (; LOAD_POWER..., max_reactive_power = 0.2, alpha = 1.5, beta = 1.5)),
    (StandardLoad, (constant_active_power = 0.6, constant_reactive_power = 0.2)),
    (StandardLoad, (current_active_power = 0.6, current_reactive_power = 0.2)),
    (StandardLoad, (impedance_active_power = 0.6, impedance_reactive_power = 0.2)),
    (InterruptibleStandardLoad, (; LOAD_COST..., constant_active_power = 0.6)),
)
    sys = build_equation_case(machine_oneDoneQ())
    load = load_type(;
        name = "load",
        available = true,
        bus = get_component(ACBus, sys, "BUS 3"),
        base_power = 50.0,
        input_basis = u"CU",
        data...,
    )
    add_component!(sys, load)
    test_power_flow_voltages(run_equation_case(sys), sys)
end

@testset "The output of a PSS2C with equal limits uses the present torque" begin
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    replace_parts!(
        sys,
        "generator-102-1";
        machine = machine_oneDoneQ(),
        avr = PSY.SEXS(; Ta_Tb = 0.4, Tb = 5.0, K = 20.0, Te = 0.1, V_lim = (-50.0, 50.0)),
        pss = build_switch_pss(0.0, 0.0; input_code_2 = 1),
    )
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    first_ode, second_ode = evaluate_twice(inputs)
    @test first_ode ≈ second_ode atol = 1e-12
end

@testset "Start of a renewable plant with a reactive injection, V_ref0 = $V_ref0, Ref_Flag = $Ref_Flag, V_Flag = $V_Flag, Q_Flag = $Q_Flag" for V_ref0 in
                                                                                                                                                (
        0.9,
        1.1,
    ),
    Ref_Flag in (0, 1),
    (V_Flag, Q_Flag) in ((0, 0), (1, 0), (1, 1))

    T_ft, T_fv = 0.04, 0.05
    sys = build_plant_case(
        converter_regca(),
        filt_current();
        V_ref0,
        V_Flag,
        Q_Flag,
        Ref_Flag,
        T_ft,
        T_fv,
        dbd_pnts = (-0.01, 0.01),
    )
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)
    results = read_results(sim)
    get_state(name) = get_state_series(results, ("generator-102-1", name))[2]
    # The converter also supplies the reactive power of its source impedance.
    V = get_voltage_magnitude_series(results, 102)[2]
    X = PSY.get_X_source(converter_regca())
    Q = get_reactivepower_series(results, "generator-102-1")[2] .+ V .^ 2 ./ X
    # The dead band of the current control is 0.01 pu and its gain is 1.
    injection = @. V * (V_ref0 - V - copysign(0.01, V_ref0 - V))
    q_cmd = Q_Flag == 0 ? Q - injection : Q
    @test get_state(:q_LL) ≈ q_cmd * (1 - T_ft / T_fv) atol = 1e-6
end

@testset "Current limit at the start of a renewable plant with a reactive injection, V_ref0 = $V_ref0" for V_ref0 in
                                                                                                           (
    0.9,
    1.1,
)
    name = "generator-102-1"
    sys = build_plant_case(converter_regca(), filt_current(); V_ref0, Q_Flag = 0)
    results = read_results(run_equation_case(sys))
    get_start(get_series, id) = first(get_series(results, id)[2])
    V = get_start(get_voltage_magnitude_series, 102)
    Ip = get_start(get_activepower_series, name) / V
    command = get_start(get_state_series, (name, :I_icv))
    # The dead band of the current control is 0.01 pu and its gain is 1.
    current = command + V_ref0 - V - copysign(0.01, V_ref0 - V)
    # The limit is between the command and the current that the converter needs.
    inner = PSY.get_inner_control(get_component(DynamicInverter, sys, name))
    PSY.set_PQ_Flag!(inner, true)
    PSY.set_I_max!(inner, hypot(Ip, (command + current) / 2))
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    is_valid = abs(current) < abs(command)
    @test sim.status == (is_valid ? PSID.BUILT : PSID.BUILD_FAILED)
    log = read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test contains(log, "reactive current Iq") != is_valid
end

# Changes the base power of a static device and not of its model. The power in MW stays.
function change_base_power!(sys, name, base_power)
    device = get_component(StaticInjection, sys, name)
    model = get_dynamic_injector(device)
    # PowerSystems refuses to change the base of a device that has a model.
    device.dynamic_injector = nothing
    PSY.rebase_component!(device, base_power)
    device.dynamic_injector = model
    return
end

@testset "Start of IEEEST with input code $input_code on a unit of $base_power MVA" for input_code in
                                                                                        (
        3,
        5,
    ),
    base_power in (100.0, 200.0)

    pss = PSY.get_power_system_stabilizer_dynamics(psse_unit("IEEEST/ThreeBus_IEEEST.dyr"))
    PSY.set_input_code!(pss, input_code)
    PSY.set_Ks!(pss, 0.1)
    # Without this filter, a state is the derivative of the power, which is algebraic.
    PSY.set_A3!(pss, 0.05)
    PSY.set_A4!(pss, 0.001)
    avr = PSY.SEXS(; Ta_Tb = 0.4, Tb = 5.0, K = 20.0, Te = 0.1, V_lim = (-5.0, 5.0))
    sys = build_equation_case(machine_genrou(); avr = avr_type1())
    change_base_power!(sys, "generator-102-1", base_power)
    replace_parts!(sys, "generator-102-1"; avr, pss)
    sim = run_equation_case(sys)
    test_power_flow_voltages(sim, sys)
    results = read_results(sim)
    @test maximum(abs, get_pss_output_series(results, "generator-102-1")[2]) < 1e-6
    # At rest, the torque of the turbine is the electric power on the base of the unit.
    power = get_mechanical_torque_series(results, "generator-102-1")[2]
    voltage = get_voltage_magnitude_series(results, 102)[2]
    signal = get_state_series(results, ("generator-102-1", :x_p2))[2]
    @test signal ≈ (input_code == 3 ? power : voltage) atol = 1e-6
end

# A name, the name of the device and its system for each kind of start with a static power
function build_base_power_cases()
    cases = Tuple{String, String, System}[]
    name = "generator-102-1"
    genrou_case() = build_equation_case(machine_genrou(); avr = avr_type1())
    for machine in (
        machine_classic(),
        machine_oneDoneQ(),
        machine_simple_marconato(),
        machine_marconato(),
        machine_sauerpai(),
        machine_simple_anderson(),
        machine_anderson(),
        machine_genrou(),
        PSY.get_synchronous_machine_dynamics(psse_unit("GENSAE/ThreeBus_GENSAE.dyr")),
    )
        sys = genrou_case()
        # A BaseMachine has a constant field voltage
        avr = machine isa BaseMachine ? avr_none() : avr_type1()
        replace_parts!(sys, name; machine, avr)
        push!(cases, (string(nameof(typeof(machine))), name, sys))
    end
    for file in GOVERNOR_FILES[[1, 3]]
        sys = genrou_case()
        replace_parts!(
            sys,
            name;
            prime_mover = PSY.get_turbine_governor_dynamics(psse_unit(file)),
        )
        push!(cases, (basename(file), name, sys))
    end
    sys = build_equation_case()
    replace_with_inverter!(sys, name; outer_control = outer_control_nopll())
    push!(cases, ("LCL filter", name, sys))
    sys = build_plant_case(converter_regca(), filt_current())
    push!(cases, ("renewable plant", name, sys))
    sys = build_equation_case()
    add_dera!(sys, "unit"; freq_flag = 1)
    push!(cases, ("DERA", "unit", sys))
    sys = build_equation_case()
    replace_reference_machine!(sys)
    add_periodic_source!(sys, 0.0, 0.0)
    source = get_name(only(get_components(Source, sys)))
    return push!(cases, ("PeriodicVariableSource", source, sys))
end

@testset "A device of $base_power MVA with a model of 100 MVA, $name" for (
        name,
        device,
        sys,
    ) in
                                                                          build_base_power_cases(),
    base_power in (50.0, 200.0)

    series = map((100.0, base_power)) do power
        case = deepcopy(sys)
        change_base_power!(case, device, power)
        change = BranchImpedanceChange(0.1, Line, LINE_12, 1.5)
        results = read_results(run_equation_case(case, change))
        return [
            get_voltage_magnitude_series(results, 102)[2],
            get_activepower_series(results, device)[2],
            get_reactivepower_series(results, device)[2],
            get_real_current_series(results, device)[2],
        ]
    end
    for (values, reference) in zip(series[2], series[1])
        @test values ≈ reference atol = 1e-5
    end
end

@testset "Q_ref without initialization, $static MVA with a model of $dynamic MVA" for (
    static,
    dynamic,
) in (
    (100.0, 100.0),
    (200.0, 200.0),
    (50.0, 100.0),
)
    sys = build_equation_case()
    name = "generator-102-1"
    replace_with_inverter!(sys, name; outer_control = outer_control_nopll())
    change_base_power!(sys, name, static)
    get_component(DynamicInverter, sys, name).base_power = dynamic
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    Q_ref = PSID.get_Q_ref(PSID.get_dynamic_wrapper(inputs, name))
    data = solve_test_power_flow(sys)
    ix = PowerFlows.get_bus_lookup(data)[102]
    P = PowerFlows.get_bus_active_power_injections(data)[ix, 1]
    Q = PowerFlows.get_bus_reactive_power_injections(data)[ix, 1]
    V = PowerFlows.get_bus_magnitude(data)[ix, 1]
    # The control measures the reactive power at the capacitor of the filter.
    lg = PSY.get_lg(filt()) * 100.0 / dynamic
    @test abs(Q) > 1e-3
    @test Q_ref * dynamic / 100.0 ≈ Q + lg * (P^2 + Q^2) / V^2 atol = 1e-6
end

# The system of `sim` with a SynchronousCondenser in place of the unit `name`
function replace_with_condenser(sim, base_power, name = "generator-102-1")
    sys = deepcopy(sim.sys)
    unit = get_component(ThermalStandard, sys, name)
    model = get_dynamic_injector(unit)
    remove_component!(sys, model)
    remove_component!(sys, unit)
    condenser = SynchronousCondenser(;
        name = get_name(unit),
        available = true,
        bus = get_bus(unit),
        reactive_power_setpoint = 0.0,
        rating = 10.0,
        reactive_power_limits = (min = -10.0, max = 10.0),
        base_power = PSY.get_base_power(model),
        input_basis = u"CU",
    )
    add_component!(sys, condenser)
    add_component!(sys, model, condenser)
    # The model keeps its 100 MVA.
    change_base_power!(sys, get_name(condenser), base_power)
    return sys
end

@testset "SynchronousCondenser of $base_power MVA without initialization" for base_power in
                                                                              (100.0, 50.0)
    sys = build_equation_case()
    unit = get_component(ThermalStandard, sys, "generator-102-1")
    PSY.set_active_power_setpoint!(unit, 0.0 * u"CU")
    start = run_equation_case(sys)
    Q = get_reactivepower_series(read_results(start), "generator-102-1")[2][1]
    sim = Simulation(
        MassMatrixModel,
        replace_with_condenser(start, base_power),
        mktempdir(),
        (0.0, 1.0);
        initialize_simulation = false,
        initial_conditions = copy(PSID.get_initial_conditions(start)),
    )
    @test sim.status == PSID.BUILT
    @test PSID.get_Q_ref(PSID.get_dynamic_wrapper(sim, "generator-102-1")) ≈ Q atol = 1e-6
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    voltages = [get_voltage_magnitude_series(read_results(s), 102)[2] for s in (start, sim)]
    @test voltages[1] ≈ voltages[2] atol = 1e-6
end

# A System keeps its types in an order that can change. For one of the two systems, that order is not
# the order of the names.
@testset "Order of the units with a SynchronousCondenser at $bus" for bus in (101, 102)
    start = run_equation_case(build_equation_case())
    sys = replace_with_condenser(start, 100.0, "generator-$bus-1")
    @test get_name.(PSID.get_injectors_with_dynamics(sys)) ==
          ["generator-101-1", "generator-102-1"]
end

@testset "Order of the dynamic lines" begin
    lines = PSID.get_dynamic_branches(build_equation_case(), String[], true, false)
    @test length(lines) > 1
    @test issorted(get_name.(lines))
end

get_model_ybus(sys) =
    PSID.get_ybus(PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus()))

# The branch types of PowerSystems that the test systems do not have
make_other_branch(T, arc) = T(;
    name = "branch",
    available = true,
    arc = arc,
    r = 0.01,
    x = 0.12,
    rating = 2.0,
    input_basis = u"CU",
)

@testset "Trip of $name" for (name, make_branch) in (
    ("a transformer of 50 MVA", arc -> make_transformer(arc; base_power = 50.0)),
    ("a phase shifter", arc -> make_transformer(arc; tap = 0.95, alpha = 0.2)),
    ("a compensator", arc -> make_other_branch(PSY.SeriesCompensator, arc)),
    ("a breaker", arc -> make_other_branch(PSY.DiscreteControlledACBranch, arc)),
)
    sys = build_impedance_case()
    expected = copy(get_model_ybus(sys))
    branch = make_branch(get_arc(get_component(Line, sys, LINE_12)))
    add_component!(sys, branch)
    @test maximum(abs, get_model_ybus(sys) - expected) > 1.0
    sim = run_equation_case(sys, BranchTrip(0.1, typeof(branch), "branch"))
    ybus = PSID.get_ybus(PSID.get_simulation_inputs(sim))
    @test maximum(abs, ybus - expected) < 1e-5
end

@testset "Trip of a transformer with an impedance correction" begin
    sys = build_impedance_case()
    expected = copy(get_model_ybus(sys))
    arc = get_arc(get_component(Line, sys, LINE_12))
    transformer = make_transformer(arc; tap = 1.05)
    add_component!(sys, transformer)
    without_correction = copy(get_model_ybus(sys))
    correction = PSY.ImpedanceCorrectionData(;
        table_number = 1,
        tap_ratio_correction_curve = IS.PiecewiseLinearData([(0.9, 1.3), (1.1, 1.7)]),
        transformer_winding = PSY.WindingCategory.TR2W_WINDING,
        transformer_control_mode = PSY.ImpedanceCorrectionTransformerControlMode.TAP_RATIO,
    )
    PSY.add_supplemental_attribute!(sys, transformer, correction)
    @test maximum(abs, get_model_ybus(sys) - without_correction) > 1.0
    sim = run_equation_case(sys, BranchTrip(0.1, TwoWindingTransformer, "branch"))
    ybus = PSID.get_ybus(PSID.get_simulation_inputs(sim))
    @test maximum(abs, ybus - expected) < 1e-5
end

@testset "Trip of an open breaker" begin
    sys = build_impedance_case()
    breaker = make_other_branch(
        PSY.DiscreteControlledACBranch,
        get_arc(get_component(Line, sys, LINE_12)),
    )
    add_component!(sys, breaker)
    PSY.set_branch_status!(breaker, PSY.DiscreteControlledBranchStatus.OPEN)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    trip = BranchTrip(0.1, PSY.DiscreteControlledACBranch, "branch")
    @test_throws "unavailable" PSID.get_affect(inputs, sys, trip)
end

@testset "Trip of a three-winding transformer" begin
    sys = build_equation_case()
    buses = [get_component(ACBus, sys, "BUS $ix") for ix in 1:3]
    star_bus = ACBus(;
        number = 104,
        name = "star",
        available = true,
        bustype = ACBusTypes.PQ,
        voltage_limits = (min = 0.8, max = 1.2),
        base_voltage = get_base_voltage(first(buses)),
        input_basis = u"CU",
    )
    add_component!(sys, star_bus)
    circuits = map(buses) do bus
        arc = Arc(; from = bus, to = star_bus)
        add_component!(sys, arc)
        return PSY.get_circuit(make_transformer(arc))
    end
    transformer = PSY.ThreeWindingTransformer(;
        name = "branch",
        primary_circuit = circuits[1],
        secondary_circuit = circuits[2],
        tertiary_circuit = circuits[3],
        star_bus,
        input_basis = u"CU",
    )
    add_component!(sys, transformer)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
    trip = BranchTrip(0.1, PSY.ThreeWindingTransformer, "branch")
    @test_throws "not one branch between two AC buses" PSID.get_affect(inputs, sys, trip)
end

@testset "Selection of the dynamic branches" begin
    sys = build_equation_case()
    line_13 = get_component(Line, sys, "BUS 1-BUS 3-i_1")
    select(names...; all_lines = false, all_branches = false) = sort(
        get_name.(
            PSID.get_dynamic_branches(sys, String[names...], all_lines, all_branches),
        ),
    )
    @test isempty(select())
    @test select(LINE_12, LINE_12) == [LINE_12]
    @test select(; all_lines = true) == [LINE_12, "BUS 1-BUS 3-i_1", LINE_23]
    @test_throws "not-a-line" select(LINE_12, "not-a-line")
    set_available!(line_13, false)
    @test select(; all_branches = true) == [LINE_12, LINE_23]
    @test_throws "BUS 1-BUS 3-i_1" select("BUS 1-BUS 3-i_1")
    add_component!(sys, make_transformer(get_arc(line_13)))
    @test select(; all_lines = true) == [LINE_12, LINE_23]
    @test_throws "branch" select("branch")
    @test_throws "branch" select(; all_branches = true)
end

@testset "The simulation does not change the System" begin
    sys = build_impedance_case()
    folder = mktempdir()
    files = joinpath.(folder, ("before.json", "after.json"))
    PSY.to_file(sys, files[1])
    sim = run_equation_case(sys, line_perturbation(0.1, 2.0); dynamic_branches = [LINE_23])
    PSY.to_file(sys, files[2])
    @test read(files[1], String) == read(files[2], String)
end

# A second power flow with the load models: the load takes its rated power at 1 per unit.
@testset "Start with the load models in the power flow" begin
    sys = build_equation_case()
    load = only(get_components(StandardLoad, sys))
    P = get_impedance_active_power(load, u"SU")
    for (is_constant, exponent) in ((true, 0), (false, 2))
        sim = run_equation_case(sys; use_constant_power_loads_in_pf = is_constant)
        results = read_results(sim)
        V = get_voltage_magnitude_series(results, 103)[2]
        @test abs(V[1] - 1.0) > 1e-3
        @test maximum(abs, V .- V[1]) < 1e-6
        @test get_activepower_series(results, get_name(load))[2][1] ≈ P * V[1]^exponent atol =
            1e-6
    end
    @test length(get_input_warnings(sys, "at constant power (1: $(get_name(load))).")) == 1

    # The power flow has no model of these loads.
    add_load_at_103!(sys, "exponential", 0.1, 0.0; load_type = ExponentialLoad)
    motor = add_load_at_103!(sys, "motor", 0.1, 0.05)
    add_component!(sys, Ind_Motor(motor), motor)
    for name in ("exponential", "motor")
        @test_throws name Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 1.0);
            use_constant_power_loads_in_pf = false,
        )
    end
end

@testset "A power flow without a solution" begin
    sys = build_equation_case()
    add_load_at_103!(sys, "load", 100.0, 100.0)
    # PowerFlows logs an error too.
    Logging.with_logger(Logging.NullLogger()) do
        @test_throws "did not converge" PSID.OperatingPoint(nothing, sys)
    end
end

@testset "Warning for a unit that is not online" begin
    sys = build_equation_case()
    @test isempty(get_input_warnings(sys, "OFFLINE"))
    unit = get_component(ThermalStandard, sys, "generator-102-1")
    PSY.set_status!(unit, PSY.OperationalStates.OFFLINE)
    @test occursin("generator-102-1", only(get_input_warnings(sys, "OFFLINE")))
end
