"""
Test the sensitivities to the parameters of the devices. The references are complete runs with the
parameter up and down.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/sensitivity_cases.jl"))

@testset "Values of device parameters" begin
    sys = build_sensitivity_case()
    unit = event_device(sys)
    parameters =
        DeviceParameter.([(EVENT_GENERATOR, :shaft, :H), (EVENT_GENERATOR, MACHINE, :Xd_p)])
    @test get_parameter_values(sys, parameters) ==
          [PSY.get_H(PSY.get_shaft(unit)), PSY.get_Xd_p(machine_of(unit))]
    old = machine_of(unit)
    set_parameter_values!(sys, parameters, [4.0, 0.4])
    @test get_parameter_values(sys, parameters) == [4.0, 0.4]
    # The constructor computes the derived data of the machine
    data = (f => getfield(old, f) for f in fieldnames(typeof(old)) if !PSID._is_derived(f))
    @test PSY.get_γd(machine_of(unit)) ==
          PSY.get_γd(MarconatoMachine(; data..., Xd_p = 0.4))
    @test PSY.get_γd(machine_of(unit)) != PSY.get_γd(old)

    wrong(tuple...) = [DeviceParameter(tuple)]
    @test_throws r"Hx.*:H" get_parameter_values(sys, wrong(EVENT_GENERATOR, :shaft, :Hx))
    @test_throws r":shaft" get_parameter_values(sys, wrong(EVENT_GENERATOR, :Shaft, :H))
    @test_throws r"generator-102-1" get_parameter_values(sys, wrong("none", :shaft, :H))
    @test_throws IS.ConflictingInputsError set_parameter_values!(sys, parameters, [1.0])
end

@testset "Derived data of the PowerSystems components" begin
    descriptor = joinpath(pkgdir(PSY), "src/descriptors/power_system_structs.json")
    for struct_ in PSY.JSON.parsefile(descriptor)["auto_generated_structs"]
        type = getfield(PSY, Symbol(struct_["struct_name"]))
        type <: Union{PSY.DynamicComponent, PSY.DynamicInjection} || continue
        derived = [f["name"] for f in struct_["fields"] if haskey(f, "internal_default")]
        @test all(PSID._is_derived, Symbol.(derived))
    end
end

@testset "One device with another parameter" begin
    for (unit, component, parameter) in (
        (EVENT_GENERATOR, MACHINE, :Xd_p),
        (EVENT_GENERATOR, :excitation_system_dynamics, :Ka),
        (SENSITIVITY_INVERTER, :filter, :lg),
        (SENSITIVITY_INVERTER, :reactive_power_control, :kq),
    )
        sys = build_sensitivity_case()
        p = DeviceParameter(unit, component, parameter)
        sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
        value = 1.01 * only(get_parameter_values(sys, [p]))
        variant, x0, mass = PSID._with_parameter(sim, p, value)

        set_parameter_values!(sys, [p], [value])
        build = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
        expected = PSID.get_dynamic_wrapper(build, unit)
        ix = PSID.get_ix_range(expected)
        @test x0 ≈ build.x0_init[ix] atol = 1e-9
        @test mass == LinearAlgebra.diag(PSID.get_mass_matrix(build.inputs))[ix]
        for f in (PSID.get_V_ref, PSID.get_P_ref, PSID.get_Q_ref, PSID.get_ω_ref)
            @test f(variant) ≈ f(expected) atol = 1e-9
        end
        # The device of the simulation keeps its data
        @test get_parameter_values(PSID.get_system(sim), [p]) ≈ [value / 1.01]
    end
end

@testset "Parameters without a derivative" begin
    sys = build_sensitivity_case()
    zero_parameter = DeviceParameter(EVENT_GENERATOR, :shaft, :D)
    set_parameter_values!(sys, [zero_parameter], [0.0])
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    @test_throws r"D.*zero" PSID._make_column(sim, zero_parameter)
    all_parameters = get_device_parameters(sim, EVENT_GENERATOR)
    @test zero_parameter ∉ all_parameters
    @test DeviceParameter(EVENT_GENERATOR, :shaft, :H) in all_parameters
    @test issubset(all_parameters, get_device_parameters(sim))
    @test_throws r"generator-102-1" get_device_parameters(sim, "none")
end
