"""
Start, field current and lead-lag blocks of the exciters.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams.jl"))
include(joinpath(TEST_FILES_DIR, "utils/exciter_diagrams_ac.jl"))

build_ac_case(avr) = build_controls_case(; machine = ac_machine(), avr = avr)

tvc_avr(name) =
    psse_controls(
        "$name/TVC_System.dyr";
        raw = "TVC_System_32.raw",
        name = "generator-2-1",
    ).avr

@testset "Test the errors at the start of EXAC1" begin
    avr = tvc_avr("EXAC1")
    PSY.set_Tb!(avr, 0.0)
    PSY.set_Tc!(avr, 0.3)
    @test_throws "Tc = 0.3 with Tb = 0" avr_block(avr)
    PSY.set_Tc!(avr, 0.0)
    @test avr_block(avr).x0[1] ≈ DC_VT0
    # The third range of the rectifier
    avr = tvc_avr("EXAC1")
    PSY.set_Kc!(avr, 2.0)
    PSY.set_Vr_lim!(avr, (min = -50.0, max = 50.0))
    block = avr_block(avr)
    rates, Vf = avr_rates(
        block.wrapper,
        block.ix,
        block.x0,
        block.V_ref,
        DC_VT0,
        AVR_IFD0,
    )
    @test maximum(abs, rates) < 1e-9
    @test Vf ≈ DC_EFD0
end

three_bus_avr(dyr) = psse_controls(dyr).avr

const FIELD_CURRENT_AVRS = Dict(
    "SEXS" => () -> three_bus_avr("SEXS/ThreeBus_SEXS.dyr"),
    "ESAC1A" => () -> three_bus_avr("AC1A/ThreeBus_ESAC1A.dyr"),
    "EXAC1" => () -> tvc_avr("EXAC1"),
    "EXST1" => () -> tvc_avr("EXST1"),
    "ESST1A" => esst1a_avr,
    "ST6B" => () -> three_bus_avr("ST6B/ThreeBus_ST6B.dyr"),
    "ST8C" => () -> three_bus_avr("ST8C/ThreeBus_ST8C.dyr"),
    "ST8C with a current source" => ac_st8c,
    "ST8C with the terminal source" => () -> ST8C_TERMINAL_MODEL.build(),
    "SCRX" => () -> three_bus_avr("SCRX/ThreeBus_SCRX.dyr"),
    "SCRX with a crowbar" => () -> three_bus_avr("SCRX/ThreeBus_SCRX_withRcRfd.dyr"),
)

@testset "Test that $name reads no old field current" for (name, build) in
                                                          FIELD_CURRENT_AVRS
    for build_case in (avr -> build_controls_case(; avr), build_ac_case)
        inputs = PSID.SimulationInputs(
            ResidualModel,
            build_case(build()),
            ConstantFrequency(),
        )
        x = 1.0 .+ 0.1 .* sin.(1:PSID.get_variable_count(inputs))
        case = (; inputs, x0_init = x)
        @test residual_from(case, x, NaN) == residual_from(case, x, 0.0)
    end
end

# The operating point of these tests is below the lower limit of the data
function wide_esst1a()
    avr = esst1a_avr()
    PSY.set_Va_lim!(avr, (min = -6.3, max = 6.3))
    return avr
end

# Exciters with their lead-lag blocks, as pairs of the lead and the lag
const LEAD_LAG_AVRS = (
    "EXST1" => (() -> tvc_avr("EXST1"), [(:Tc, :Tb)]),
    "ESST1A" => (wide_esst1a, [(:Tc, :Tb), (:Tc1, :Tb1)]),
)

@testset "$name without its lead-lag blocks" for (name, (build, blocks)) in LEAD_LAG_AVRS
    # Equal time constants make a gain of 1, like a block without time constants.
    runs = map((0.0, 0.5)) do T
        avr = build()
        foreach(parameter -> setproperty!(avr, parameter, T), Iterators.flatten(blocks))
        sys = build_ac_case(avr)
        unit = only(get_components(DynamicGenerator, sys))
        step = ControlReferenceChange(0.1, unit, :V_ref, 1.05)
        sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 2.0), step)
        @test sim.status == PSID.BUILT
        @test maximum(abs, residual_from(sim, sim.x0_init, 0.0)) < 1e-8
        @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        times = collect(0.0:0.01:2.0)
        last(get_field_voltage_series(read_results(sim), get_name(unit); dt = times))
    end
    @test maximum(abs, runs[1] - runs[2]) < 1e-5
    @test maximum(runs[1]) - minimum(runs[1]) > 1e-2
    for (lead, lag) in blocks
        avr = build()
        setproperty!(avr, lag, 0.0)
        T_lead = getproperty(avr, lead)
        @test_throws "has $lead = $T_lead with $lag = 0" avr_block(avr)
    end
end

@testset "A lead of ESAC1A needs its lag" begin
    avr = three_bus_avr("AC1A/ThreeBus_ESAC1A.dyr")
    PSY.set_Tb!(avr, 0.0)
    PSY.set_Tc!(avr, 1.0)
    @test_throws "AVR of generator-102-1 has Tc = 1.0 with Tb = 0" avr_block(avr)
end

@testset "ESAC1A with Tr = 0 and Tb = 0, $(nameof(typeof(solver)))" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    name = "generator-102-1"
    # Equal time constants make a gain of 1, like a block without time constants.
    runs = map((0.0, 0.5)) do T
        sys = build_ac_case(three_bus_avr("AC1A/ThreeBus_ESAC1A.dyr"))
        unit = get_component(DynamicGenerator, sys, name)
        avr = PSY.get_excitation_system_dynamics(unit)
        PSY.set_Tr!(avr, 0.0)
        PSY.set_Tb!(avr, T)
        PSY.set_Tc!(avr, T)
        step = ControlReferenceChange(0.1, unit, :V_ref, 1.1)
        sim = Simulation(model, sys, mktempdir(), (0.0, 2.0), step)
        @test sim.status == PSID.BUILT
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        read_results(sim)
    end
    times = collect(0.0:0.01:2.0)
    for state in (:Vm, :Vr2, :Ve, :Vr3)
        x, y = (last(get_state_series(run, (name, state); dt = times)) for run in runs)
        @test maximum(abs, x - y) < 1e-5
    end
    _, Vm = get_state_series(first(runs), (name, :Vm); dt = times)
    _, V = get_voltage_magnitude_series(first(runs), 102; dt = times)
    @test Vm ≈ V atol = 1e-6
    @test maximum(V) - minimum(V) > 1e-2
end
