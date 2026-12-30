"""
Blocks that the data turns off have no states in the simulation.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/governor_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))
include(joinpath(TEST_FILES_DIR, "utils/generator_cases.jl"))

const BLOCK_UNIT = "generator-102-1"

stab1_with(T3, T4) = (pss = pss_stab1(); set_T3!(pss, T3); set_T4!(pss, T4); pss)
filter_states(range) = [Symbol(:x_p, 6 + i) for i in range]
# All the blocks of these stabilizers are on
const ALL_BLOCKS = (; DUAL_INPUT_PSS..., T6 = 0.1, Tw4 = 2.0, M_rtf = 4, N_rtf = 2)

# Parts of the unit, and the states of their disabled blocks
const BLOCK_VARIANTS = (
    "STAB1" => ((; pss = stab1_with(0.0, 0.03)), [:x_p2]),
    "STAB1, no lags" => ((; pss = stab1_with(0.0, 0.0)), [:x_p2, :x_p3]),
    "STAB1, all blocks" => ((; pss = pss_stab1()), Symbol[]),
    "PSS2A" =>
        ((; pss = PSS2A(; DUAL_INPUT_PSS...)), [:x_p3; :x_p5; filter_states(6:8)]),
    "PSS2A, all blocks" => ((; pss = PSS2A(; ALL_BLOCKS...)), Symbol[]),
    "PSS2B" => (
        (; pss = PSS2B(; DUAL_INPUT_PSS..., PSS2B_DATA..., T7 = 0.0, M_rtf = 0)),
        [:x_p3; :x_p5; :x_p6; filter_states(1:8)],
    ),
    "PSS2B, all blocks" => ((; pss = PSS2B(; ALL_BLOCKS..., PSS2B_DATA...)), Symbol[]),
    "PSS2C, all blocks" =>
        ((; pss = PSS2C(; ALL_BLOCKS..., PSS2B_DATA..., PSS2C_DATA...)), [:x_p19]),
    "ESAC8B" => ((; avr = ac_esac8b(; Ki = 0.0)), [:x_i]),
    "ESAC8B, all blocks" => ((; avr = ac_esac8b()), Symbol[]),
    "ESAC8B with HYG3" => ((; avr = ac_esac8b(; Ki = 0.0), tg = tg_hyg3()), [:x_i]),
    "ESAC8B with HYGOVR" =>
        ((; avr = ac_esac8b(; Ki = 0.0), tg = tg_hygovr()), [:x_i]),
    "ESST4B" => (
        (;
            avr = ESST4B(;
                REGULATOR_DATA..., K_ir = 0.0, Ta = 0.02, K_pm = 1.0, K_im = 0.0,
                Vm_lim = WIDE_LIMITS, Kg = 0.0, Kp = 6.0, Ki = 0.5, VB_max = 8.0,
                Kc = 0.1, Xl = 0.05, thetap = 10.0,
            )
        ),
        [:Vr1, :Vm],
    ),
    "ESST4C" => ((; avr = avr_esst4c(; K_ir = 0.0)), [:Vr, :Vm]),
    "ESAC7C" => ((; avr = avr_esac7c(; K_ir = 0.0, K_ia = 0.0)), [:Vr, :Va]),
    "ESAC7C, all blocks" => ((; avr = avr_esac7c()), Symbol[]),
    "REXS" => ((; avr = avr_rexs()), [:Vi, :If]),
    "GGOV1" => ((; tg = tg_ggov1()), [:x_g7]),
    # The states of the disabled block and of the acceleration limiter
    "GGOV1, limiter" => ((; tg = tg_ggov1(; Ka = 10.0)), [:x_g7]),
    "GGOV3" => ((; tg = tg_ggov3()), [:x_g7]),
    "GGOV3, all blocks" => ((; tg = tg_ggov3(; Ki_mw = 0.01)), Symbol[]),
)

block_case(parts) = build_controls_case(; machine = machine_genrou(), parts...)

# Data states of the parts that the unit does not have
function get_absent_states(unit, states)
    data = reduce(vcat, [PSY.get_states(c) for c in PSY.get_dynamic_components(unit)])
    return setdiff(data, states)
end

@testset "A disabled block has no states, $name, $model" for (name, (parts, disabled)) in
                                                             BLOCK_VARIANTS,
    (model, solver) in ((ResidualModel, IDA()), (MassMatrixModel, Rodas5P()))

    sys = block_case(parts)
    unit = get_component(DynamicGenerator, sys, BLOCK_UNIT)
    change = ControlReferenceChange(0.1, unit, :P_ref, 0.75)
    sim = input_simulation(sys, change; model, tspan = (0.0, 1.0))
    @test sim.status == PSID.BUILT
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, BLOCK_UNIT)
    @test get_absent_states(unit, PSY.get_states(wrapper)) == disabled
    # Each state has an equation
    jacobian = PSID._get_jacobian(sim)
    J = Matrix(jacobian.Jv)
    jacobian(J, sim.x0_init .+ 1e-4)
    rows = J[PSID.get_ix_range(wrapper), :]
    @test PSY.get_states(wrapper)[vec(all(iszero, rows; dims = 2))] == Symbol[]

    @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-8) == PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    for get_series in
        (get_field_voltage_series, get_pss_output_series, get_mechanical_torque_series)
        @test all(isfinite, last(get_series(results, BLOCK_UNIT)))
    end
    @test_throws IS.ConflictingInputsError get_state_index(sim, BLOCK_UNIT, :no_state)
    @test_throws "State no_state not found" get_state_series(
        results,
        (BLOCK_UNIT, :no_state),
    )
    for state in disabled
        reason = "The block of $state is disabled: "
        @test_throws reason get_state_series(results, (BLOCK_UNIT, state))
        @test_throws reason get_state_index(sim, BLOCK_UNIT, state)
    end
end

@testset "Each unit has the states of its own data" begin
    sys = PSB.build_system(
        PSB.PSIDTestSystems,
        "psid_test_threebus_multimachine_dynlines";
        force_build = true,
    )
    units = sort!(collect(get_components(DynamicGenerator, sys)); by = get_name)
    @test length(units) == 2
    for (old, T7) in zip(units, (1.5, 0.0))
        static = get_component(ThermalStandard, sys, get_name(old))
        remove_component!(sys, old)
        new = DynamicGenerator(;
            name = get_name(old),
            frequency_ref = PSY.get_frequency_ref(old),
            synchronous_machine_dynamics = PSY.get_synchronous_machine_dynamics(old),
            shaft = PSY.get_shaft(old),
            excitation_system_dynamics = PSY.get_excitation_system_dynamics(old),
            turbine_governor_dynamics = PSY.get_turbine_governor_dynamics(old),
            power_system_stabilizer_dynamics = PSS2A(; DUAL_INPUT_PSS..., T7),
            base_power = PSY.get_base_power(old),
        )
        add_component!(sys, new, static)
    end
    sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 1.0))
    @test sim.status == PSID.BUILT
    a, b = [keys(PSID.make_global_state_map(sim.inputs)[get_name(u)]) for u in units]
    @test :x_p6 in a
    @test !(:x_p6 in b)
    @test filter_states(1:5) ⊆ a && filter_states(1:5) ⊆ b
end

@testset "A disabled block takes only the value zero" begin
    values = [1.0, 2.0]
    states = PSID.LocalStates(values, [2, 0, 1])
    @test collect(states) == [2.0, 0.0, 1.0]
    states[2] = 0.0
    @test values == [1.0, 2.0]
    @test_throws "State 2 of a stabilizer, exciter or governor belongs to a disabled block" states[2] =
        0.1
end

@testset "States of a run do not start a system with another block" begin
    sys = block_case((; tg = tg_ggov3()))
    sim = input_simulation(sys)
    states = copy(sim.x0_init)
    set_Ki_mw!(
        get_turbine_governor_dynamics(get_component(DynamicGenerator, sys, BLOCK_UNIT)),
        0.01,
    )
    folder = mktempdir()
    other = Simulation(
        ResidualModel,
        sys,
        folder,
        (0.0, 1.0);
        initialize_simulation = false,
        initial_conditions = states,
        console_level = Logging.Error + 1,
    )
    @test other.status == PSID.BUILD_FAILED
    log = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    @test occursin("initial_conditions have $(length(states)) values", log)
end
