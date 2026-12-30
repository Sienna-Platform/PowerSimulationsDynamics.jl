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

@testset "Phases of a run" begin
    for (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))
        fault, relay = sensitivity_fault(), speed_relay()
        sim = event_simulation(model, build_sensitivity_case(), [fault, relay])
        phases, solution = PSID._record_run(sim, solver; TIGHT...)
        trip = last(only(get_state_event_times(read_results(sim))))
        @test [p.start for p in phases] ≈ [0.0, 1.0, 1.1, trip]
        @test [p.stop for p in phases] ≈ [1.0, 1.1, trip, 2.0]
        planned = [only(p.causes).perturbation for p in phases[1:3]]
        @test planned == [nothing, fault, fault]
        crossing = only(phases[4].causes)
        @test crossing.time ≈ trip - 0.1
        @test crossing.condition === relay
        @test all(p -> isempty(p.resets), phases)
        # Each phase has the equations of its time, also after the end of the run
        algebraic = findall(!, PSID.get_DAE_vector(sim.inputs))
        for phase in phases, x in (phase.x_start, phase.x_stop)
            f = similar(x)
            phase.f!(f, x, phase.stop)
            @test maximum(abs, f[algebraic]) < 1e-6
        end
        f = similar(phases[2].x_start)
        phases[1].f!(f, phases[2].x_start, 1.0)
        @test maximum(abs, f[algebraic]) > 0.1
        # The Jacobian is that of these equations
        phase, x = phases[3], phases[3].x_start
        J = copy(phase.jacobian!.Jv)
        phase.jacobian!(J, x, phase.inputs, phase.start)
        difference(k) =
            map((1e-6, -1e-6)) do h
                f = similar(x)
                phase.f!(f, x .+ h .* (eachindex(x) .== k), phase.start)
                return f
            end
        columns = [(-(difference(k)...)) ./ 2e-6 for k in eachindex(x)]
        @test maximum(abs, reduce(hcat, columns) .- J) < 1e-4 * maximum(abs, J)
    end
end

@testset "A phase does not copy the system" begin
    sim = event_simulation(MassMatrixModel, build_sensitivity_case(), PSID.Perturbation[])
    copied = PSID._copy_inputs(sim.inputs)
    for (new, old) in
        zip(PSID.get_dynamic_injectors(copied), PSID.get_dynamic_injectors(sim.inputs))
        new, old = PSID.get_device(new), PSID.get_device(old)
        @test new !== old && PSY.get_internal(new) === PSY.get_internal(old)
    end
    for list in (PSID.get_static_injectors, PSID.get_static_loads)
        new, old = first(list(copied)), first(list(sim.inputs))
        @test new !== old
    end
    @test PSID.get_device(first(PSID.get_static_injectors(copied))) ===
          PSID.get_device(first(PSID.get_static_injectors(sim.inputs)))
    @test first(PSID.get_static_loads(copied)).bus ===
          first(PSID.get_static_loads(sim.inputs)).bus
end

@testset "Runs without sensitivities" begin
    line_trip(t) = BranchTrip(t, Line, SENSITIVITY_LINE)
    output = ControlOutput(EVENT_GENERATOR, :ω)
    record(events; kwargs...) = PSID._record_run(
        event_simulation(MassMatrixModel, build_sensitivity_case(), events),
        Rodas5P();
        TIGHT...,
        kwargs...,
    )
    # It stops early. The two angles differ more than this limit after the fault.
    @test_throws r"stopped at.*synchronism" record(
        [sensitivity_fault()];
        angle_limit = 0.01,
    )
    by_state = StateEvent(output, (t, x) -> line_trip(t); above = 1.0005)
    @test_throws r"uses the state" record([sensitivity_fault(), by_state])
    by_time = StateEvent(output, t -> line_trip(1.2t); above = 1.0005)
    @test_throws r"uses the time" record([sensitivity_fault(), by_time])
    @test_throws r"saveat" record([sensitivity_fault()]; saveat = 0.1)
end
