"""
Test the voltage dip logic, the power factor and the voltage reference of REEC_B, and the freeze of
the plant control REPC_A, with the converter REGC_C.

The expected values come from Figure D-2 and section 3 of the guide of EPRI (3002014083, 2018): a
separate solution against an infinite bus. REEC_D has the same equations away from the limits.
"""

include(joinpath(TEST_FILES_DIR, "utils", "reec_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "reecb_cases.jl"))

const DIP = (; Vdip_lim = (min = 0.9, max = 1.1), K_qv = 1.0)

@testset "REEC_B matches a separate solution with its dip logic: $name" for (
    name,
    options,
    kinds,
) in (
    ("Q over V", (;), (:fault, :two_faults, :swell)),
    (
        "Q and V control, Q priority",
        (; Q_Flag = true, V_Flag = true, PQ_Flag = false),
        (:sag,),
    ),
    ("V control", (; Q_Flag = true), (:sag, :swell)),
    ("power factor", (; PF_Flag = true), (:fault,)),
)
    p = reecb_parameters(; DIP..., options...)
    for kind in kinds
        sys = reecb_case(p)
        s, u = reecb_start(sys, p)
        test_regc_reference(name, sys, p, kind, s, u)
    end
end

# The state `name` while the control has the side `is_side`, one vector for each time. The converter
# is the last switched block.
function values_in_side(sim, name, is_side)
    changes = PSID._get_side_changes(first(PSID._get_switched_blocks(sim.inputs))...)
    t, x = get_state_series(read_results(sim), (REGC, name))
    ends = [first.(changes)[2:end]; Inf]
    return [
        x[start .< t .< stop] for
        ((start, side), stop) in zip(changes, ends) if is_side(side)
    ]
end

function test_held_states(sim, solver, names, is_side)
    @test execute!(sim, solver; REGC_TOLERANCES..., saveat = 0.001) ==
          PSID.SIMULATION_FINALIZED
    # Only a run holds the side.
    @test isnothing(PSID._get_sides(first(PSID._get_switched_blocks(sim.inputs))...))
    for name in names
        parts = values_in_side(sim, name, is_side)
        @test sum(length, parts) > 100
        @test all(part -> maximum(part) - minimum(part) < 1e-9, filter(!isempty, parts))
        x = last(get_state_series(read_results(sim), (REGC, name)))
        @test maximum(x) - minimum(x) > 1e-4
    end
    return
end

@testset "A voltage dip of REEC_B holds its states: $name, T_iq = $T_iq" for (
        name,
        flags,
        held,
    ) in
                                                                             (
        ("Q over V", (;), (:p_ord, :I_icv)),
        ("Q and V control", (; Q_Flag = true, V_Flag = true), (:p_ord, :ξ_Q, :ξ_icv)),
    ),
    T_iq in (0.02, 0.0)

    p = reecb_parameters(; DIP..., flags..., T_iq)
    sys = reecb_case(p)
    _, u = reecb_start(sys, p)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    # In the dip, a new reference does not act.
    steps = [
        first(regc_event(:sag, sys, u))
        ControlReferenceChange(0.2, unit, :P_ref, u.P - 0.1)
    ]
    for (model, solver) in REGC_SOLVERS
        test_held_states(
            regc_simulation(sys, steps; model),
            solver,
            held,
            side -> side.is_dip,
        )
    end
end

@testset "Without a voltage dip, the logic of REEC_B changes nothing" begin
    runs = map(((min = -1.0, max = 2.0), (min = 0.5, max = 1.5))) do Vdip_lim
        p = reecb_parameters(; Vdip_lim)
        sys = reecb_case(p)
        unit = get_component(PSY.DynamicInverter, sys, REGC)
        return regc_series(run_regc(sys, [ControlReferenceChange(0.1, unit, :Q_ref, 0.0)]))
    end
    @test maximum(abs, runs[1].Q .- runs[2].Q) < 1e-6
end

@testset "REEC_B holds its power factor: $name" for (name, options, kinds) in (
    ("Q over V", (;), (:P_ref, :sag)),
    ("Q over V, injection at the start", (; V_ref0 = 1.1), (:P_ref,)),
    ("Q and V control", (; Q_Flag = true, V_Flag = true), (:P_ref,)),
)
    p = reecb_parameters(; PF_Flag = true, options...)
    sys = reecb_case(p)
    s, u = reecb_start(sys, p)
    for (model, _) in REGC_SOLVERS
        sim = regc_simulation(sys; model)
        start = read_initial_conditions(sim)[REGC]
        @test start[:pr_flt] ≈ u.P atol = 1e-8
        @test is_stable(small_signal_analysis(sim))
    end
    for kind in kinds
        test_regc_reference(name, sys, p, kind, s, u)
    end
    p.Q_Flag || continue
    final = map(
        last,
        regc_series(run_regc(sys, first(regc_event(:P_ref, sys, u)); tspan = (0.0, 20.0))),
    )
    @test final.Q / final.P ≈ u.QP atol = 1e-6
end

@testset "REEC_B holds its power factor from given states" begin
    p = reecb_parameters(; PF_Flag = true)
    sys = reecb_case(p)
    _, u = reecb_start(sys, p)
    change = first(regc_event(:P_ref, sys, u))
    series = regc_series(run_regc(sys, change))
    # It writes the set points in `sys`.
    first_sim = Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 1.0))
    given = regc_series(
        run_regc(
            sys,
            change;
            initialize_simulation = false,
            initial_conditions = copy(PSID.get_initial_conditions(first_sim)),
        ),
    )
    @test series.Q ≈ given.Q atol = 1e-7
end

# The same data in both controls. `T_r1` is the lag of the voltage control, which REEC_B takes from
# its measured voltage.
function plant_pair(flags, plant)
    data = (; flags..., T_rv = 0.02, K_qv = 0.0)
    limits = (P_lim = (min = 0.0, max = 1.0), Q_lim = (min = -1.5, max = 1.5))
    b = reecb_parameters(; data..., limits...)
    d = reec_parameters(; data..., limits..., T_r1 = 0.02, plant)
    controls = reecb_controls(b; plant...)
    return b, regc_case(b; controls...), reec_case(d)
end

@testset "REEC_B and REEC_D agree with the plant control: $name, Ref_Flag = $Ref_Flag" for (
        name,
        flags,
    ) in (
        ("Q over V", (;)),
        ("voltage reference", (; Q_Flag = true)),
        ("Q and V control", (; Q_Flag = true, V_Flag = true)),
        ("power factor", (; PF_Flag = true)),
    ),
    Ref_Flag in (false, true)

    plant = plant_parameters(;
        active = (; Freq_Flag = true),
        reactive = (; Ref_Flag, T_ft = 0.02),
    )
    _, sys_b, sys_d = plant_pair(flags, plant)
    signal = Ref_Flag ? :V_ref : :Q_ref
    signal = haskey(flags, :PF_Flag) ? :P_ref : signal
    series = map((sys_b, sys_d)) do sys
        sim = regc_simulation(sys)
        wrapper = PSID.get_dynamic_wrapper(sim.inputs, REGC)
        value = getfield(wrapper, signal)[] + 0.02
        x0 = PSID.get_initial_conditions(sim)
        @test maximum(abs, PSID.get_solution(run_regc(sys)).u[end] .- x0) < 1e-7
        @test is_stable(small_signal_analysis(sim))
        unit = get_component(PSY.DynamicInverter, sys, REGC)
        return regc_series(
            run_regc(sys, [ControlReferenceChange(0.1, unit, signal, value)]),
        )
    end
    for key in (:P, :Q, :V)
        @test maximum(abs, series[1][key] .- series[2][key]) < 1e-6
    end
    @test maximum(abs, series[1].Q .- first(series[1].Q)) > 1e-4
end

@testset "Below V_frz, the integrator of the plant control stops, Ref_Flag = $Ref_Flag" for Ref_Flag in
                                                                                            (
    false,
    true,
)
    plant = plant_parameters(; reactive = (; Ref_Flag, V_frz = 0.85))
    # The separate solution has the plant control of REEC_D.
    p = reec_parameters(; plant, K_qv = 0.0)
    sys = reec_case(p)
    s, u = reec_start(sys, p)
    test_regc_reference("plant freeze", sys, p, :sag, s, u; limit = 5e-5)
    _, systems... = plant_pair((;), plant)
    sims = map(systems) do sys
        sim = regc_simulation(sys, first(regc_event(:sag, sys, u)))
        test_held_states(sim, Rodas5P(), (:ξq_oc,), side -> side == (true,))
        return sim
    end
    last_values = map(
        sim -> last(last(get_state_series(read_results(sim), (REGC, :ξq_oc)))),
        sims,
    )
    @test last_values[1] ≈ last_values[2] atol = 1e-6
end

@testset "REEC_B rejects data that it cannot hold" begin
    inputs(p, controls) = PSID.SimulationInputs(
        MassMatrixModel,
        regc_case(p; controls...),
        ConstantFrequency(),
    )
    p = reecb_parameters(; PF_Flag = true, Q_Flag = true)
    @test_throws "power factor would give a voltage" inputs(p, reecb_controls(p))
    # Without its reactive part, the data of the plant control have no effect.
    p = reecb_parameters(; PF_Flag = true)
    @test !isempty(
        PSID.get_dynamic_injectors(inputs(p, reecb_controls(p; reactive = (; T_fv = 0.0)))),
    )
    function start(p, controls; P = 0.7)
        sys = regc_case(p; P, controls...)
        data = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
        wrapper = only(PSID.get_dynamic_injectors(data))
        return PSID.initialize_dynamic_device!(
            wrapper,
            get_component(ThermalStandard, sys, REGC),
            PSID.get_operating_point(data),
            zeros(PSID.get_inner_vars_count(PSID.get_device(wrapper))),
        )
    end
    @test_throws "no power factor to hold" start(p, reecb_controls(p); P = 0.001)
    p = reecb_parameters(; Vdip_lim = (min = 1.05, max = 2.0))
    @test_throws "terminal voltage V_t" start(p, with_flag(reecb_controls(p), false))
    p = reecb_parameters()
    @test_throws "terminal voltage of its plant control" start(
        p,
        reecb_controls(p; reactive = (; V_frz = 1.05)),
    )
    p = reecb_parameters(; Q_Flag = true)
    @test_throws "voltage of its plant control" start(p, reecb_controls(p))
end
