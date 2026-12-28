"""
Test the bypass of the plant control REPC_A in the outer controls of REEC_B, with the flag
`Plant_Flag` and the converter REGC_C.

The expected values with the bypass come from the block diagram of REEC_B in the guide of EPRI
(3002027129, 2023): closed forms and a separate solution against an infinite bus.
"""

include(joinpath(TEST_FILES_DIR, "utils", "reecb_cases.jl"))

const BYPASS_CASES = (
    ("Q over V", (;), (:P_ref, :Q_ref, :fault)),
    ("Q over V, injection at the start", (; V_ref0 = 1.1), (:Q_ref, :fault)),
    (
        "Q and V control, rate limit",
        (; Q_Flag = true, V_Flag = true, dP_lim = (min = -1.0, max = 1.0)),
        (:P_ref, :Q_ref),
    ),
    ("V control, Q priority", (; Q_Flag = true, PQ_Flag = false), (:P_ref, :V_ref)),
)

@testset "Without the plant control, REEC_B starts at rest: $name" for (name, options, _) in
                                                                       BYPASS_CASES
    p = reecb_parameters(; options...)
    sys = reecb_case(p)
    s, u = reecb_start(sys, p)
    for (model, solver) in REGC_SOLVERS
        sim = regc_simulation(sys; model)
        start = read_initial_conditions(sim)[REGC]
        @test isempty(intersect(keys(start), (:p_flt, :ξ_P, :p_ext, :q_flt, :ξq_oc, :q_LL)))
        @test start[:p_ord] ≈ s[13] atol = 1e-8
        p.V_Flag && @test start[:ξ_Q] * p.K_qi ≈ s[14] atol = 1e-8
        wrapper = PSID.get_dynamic_wrapper(sim.inputs, REGC)
        @test PSID.get_Q_ref(wrapper) ≈ u.Q atol = 1e-8
        @test is_stable(small_signal_analysis(sim))
        @test execute!(sim, solver; REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
        solution = PSID.get_solution(read_results(sim)).u
        @test maximum(abs, last(solution) .- first(solution)) < 1e-7
    end
end

@testset "Without the plant control, REEC_B matches a separate solution: $name" for (
    name,
    options,
    kinds,
) in BYPASS_CASES
    p = reecb_parameters(; options...)
    for kind in kinds
        sys = reecb_case(p)
        s, u = reecb_start(sys, p)
        test_regc_reference(name, sys, p, kind, s, u)
    end
end

@testset "The plant control of REEC_B starts at the power flow: $name, Ref_Flag = $Ref_Flag" for (
        name,
        options,
    ) in (
        ("lead", (; Q_Flag = true, V_Flag = true)),
        ("lead, injection", (; V_ref0 = 1.1)),
        ("lead, injection, V_Flag", (; V_ref0 = 1.1, V_Flag = true)),
        ("lead, injection, both flags", (; V_ref0 = 1.1, Q_Flag = true, V_Flag = true)),
    ),
    Ref_Flag in (false, true)

    p = reecb_parameters(; options...)
    T_ft, T_fv = 0.02, 0.05
    controls = reecb_controls(p; reactive = (; Ref_Flag, T_ft, T_fv))
    sys = regc_case(p; controls...)
    _, u = reecb_start(sys, p)
    for (model, solver) in REGC_SOLVERS
        sim = regc_simulation(sys; model)
        start = read_initial_conditions(sim)
        @test start["Vm"][102] ≈ u.V atol = 1e-8
        # The lead gives the rest of the output, which is the reactive power without the injection.
        @test start[REGC][:q_LL] ≈ u.Q * (1 - T_ft / T_fv) atol = 1e-8
        @test execute!(sim, solver; REGC_TOLERANCES...) == PSID.SIMULATION_FINALIZED
        solution = PSID.get_solution(read_results(sim)).u
        @test maximum(abs, last(solution) .- first(solution)) < 1e-7
    end
end

@testset "REEC_B warns about a change of a reference that it does not use" begin
    droop = (; active = (; Freq_Flag = true, D_dn = 20.0))
    voltage = (; reactive = (; Ref_Flag = true))
    for (flags, plant, has_plant, used) in (
        ((;), (;), true, [:P_ref, :Q_ref]),
        ((;), voltage, true, [:V_ref, :P_ref]),
        ((;), droop, true, [:ω_ref, :P_ref, :Q_ref]),
        ((;), droop, false, [:P_ref, :Q_ref]),
        ((; Q_Flag = true), (;), false, [:V_ref, :P_ref]),
        ((; PF_Flag = true), (;), false, [:P_ref]),
        ((; Q_Flag = true, V_Flag = true), voltage, false, [:P_ref, :Q_ref]),
    )
        p = reecb_parameters(; flags...)
        sys = regc_case(p; with_flag(reecb_controls(p; plant...), has_plant)...)
        unit = get_component(PSY.DynamicInverter, sys, REGC)
        sim = regc_simulation(sys)
        x0 = PSID.get_initial_conditions(sim)
        for signal in PSID.ACCEPTED_CONTROL_REFS
            change = ControlReferenceChange(0.1, unit, signal, 0.2)
            check() = PSID._check_reference_change(change, sim.inputs, x0, Set{String}())
            if signal in used
                @test_logs check()
            else
                text = "Device $REGC: the ControlReferenceChange at 0.1 s sets :$signal, which has no effect at the start of the simulation. The references that act at the start: $(join(repr.(used), ", "))."
                @test_logs (:warn, text) check()
            end
        end
    end
end

@testset "The build warns about data of the plant control without an effect" begin
    p = reecb_parameters()
    function plant_warnings(; kwargs...)
        sys = regc_case(p; reecb_controls(p; kwargs...)...)
        logs, _ = Test.collect_test_logs() do
            return PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
        end
        return filter(
            contains("of its plant control"),
            [string(log.message) for log in logs],
        )
    end
    droop = (; Freq_Flag = true, D_dn = -20.0, D_up = -10.0)
    dn, up = plant_warnings(; active = droop)
    @test contains(dn, "Device $REGC: D_dn = -20.0")
    @test contains(dn, "raises its power at a high frequency")
    @test contains(up, "D_up = -10.0")
    @test contains(up, "lowers its power at a low frequency")
    @test isempty(plant_warnings(; active = (; droop..., Freq_Flag = false)))
    @test isempty(plant_warnings(; active = (; droop..., D_dn = 20.0, D_up = 0.0)))
    no_gains = (active = (; K_pg = 0.0, K_ig = 0.0), reactive = (; K_p = 0.0, K_i = 0.0))
    @test contains(
        only(plant_warnings(; no_gains...)),
        "so the plant control holds its output",
    )
end

@testset "The build warns about a plant control that measures at another place" begin
    p = reecb_parameters()
    bus =
        PSY.get_number(PSY.get_bus(get_component(PSY.StaticInjection, regc_case(p), REGC)))
    function remote_warnings(plant; has_plant = true)
        controls = reecb_controls(p; plant...)
        sys = regc_case(p; with_flag(controls, has_plant)...)
        logs, _ = Test.collect_test_logs() do
            return PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
        end
        return count(
            log -> contains(string(log.message), "a remote bus or a monitored"),
            logs,
        )
    end
    remote = (; bus_control = bus + 1)
    branch = (; from_branch_control = bus, to_branch_control = bus + 1)
    for data in (remote, branch)
        @test remote_warnings((; reactive = data)) == 1
        @test remote_warnings((;
            active = (; data..., Freq_Flag = true),
            reactive = data,
        )) == 1
        # This part of the plant control does not act.
        @test remote_warnings((; active = (; data..., Freq_Flag = false))) == 0
        @test remote_warnings((; reactive = data); has_plant = false) == 0
    end
    @test remote_warnings((; reactive = (; bus_control = bus))) == 0
    @test remote_warnings((;)) == 0
end

@testset "The data of the plant control and its flag must agree" begin
    p = reecb_parameters()
    inputs(controls) = PSID.SimulationInputs(
        MassMatrixModel,
        regc_case(p; controls...),
        ConstantFrequency(),
    )
    @test_throws "Plant_Flag is true in its ActiveRenewableControllerAB and false" inputs(
        with_flag(reecb_controls(p), true, false),
    )
    no_lag = reecb_controls(p; reactive = (; T_fv = 0.0))
    @test_throws "T_fv = 0.0 of its plant control" inputs(with_flag(no_lag, true))
    # Without the plant control, its data have no effect.
    @test !isempty(PSID.get_dynamic_injectors(inputs(with_flag(no_lag, false))))
    # A frequency droop belongs to the plant control.
    droop = reecb_controls(p; active = (; Freq_Flag = true, D_dn = 20.0))
    for (flag, count) in ((true, 1), (false, 0))
        unit = get_component(
            PSY.DynamicInverter,
            regc_case(p; with_flag(droop, flag)...),
            REGC,
        )
        @test PSID._measures_frequency(unit) == flag
        @test length(PSID._dead_bands(unit)) == 3 * count
    end
end
