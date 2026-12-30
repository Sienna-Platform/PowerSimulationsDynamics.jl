"""
Test the sensitivities to the parameters of the devices. The references are complete runs with the
parameter up and down.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/fault_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/island_cases.jl"))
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

@testset "Each model accepts its own data" begin
    types = filter(
        T -> hasmethod(T, Tuple{Nothing}),
        [
            IS.get_all_concrete_subtypes(PSY.DynamicComponent)
            IS.get_all_concrete_subtypes(PSY.DynamicInjection)
        ],
    )
    @test length(types) > 50
    for T in types
        old = T(nothing)
        new = PSID._rebuild(old, PSID._get_data(old))
        @test all(
            isequal(last(a), last(b)) for
            (a, b) in zip(PSID._get_data(old), PSID._get_data(new))
        )
    end
    # The data that a user adds stay
    machine = PSY.RoundRotorQuadratic(nothing)
    PSY.get_ext(PSY.get_base_machine(machine))["note"] = 1
    new = PSID._rebuild(machine, PSID._get_data(machine))
    @test PSY.get_ext(PSY.get_base_machine(new)) == Dict("note" => 1)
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

build_with(; kwargs...) =
    sys -> event_simulation(MassMatrixModel, sys, PSID.Perturbation[]; kwargs...)

@testset "Equations of one device against the whole system" begin
    test_local_derivatives(build_with(), build_sensitivity_case())
end

@testset "Equations of the center of inertia and of a motor" begin
    areas = build_two_areas()
    add_modeled_load!(areas, "motor", 7, 0.1, small_motor)
    unit = get_name(unit_at(areas, 2))
    parameters =
        DeviceParameter.([
            (unit, :shaft, :H),
            (unit, MACHINE, :Xd_p),
            ("motor", :H),
            ("motor", :R_r),
        ])
    test_local_derivatives(
        build_with(; frequency_reference = CenterOfInertia()),
        areas,
        parameters,
    )
end

# The current balance of these buses follows the derivative of the currents
@testset "Equations of a bus without capacitance" begin
    for (unit, component) in (
        (fixed_generator(machine_sauerpai()), MACHINE),
        (case_inverter(; filter = filter_with(0.0, 0.0)), :filter),
    )
        sys = add_step_up_transformer!(build_unit_case(unit), 3)
        make = build_with(; all_branches_dynamic = true)
        sim = make(sys)
        @test length(PSID.get_differentiated_buses(sim.inputs)) == 1
        parameters = filter(p -> p.component == component, get_device_parameters(sim))
        test_local_derivatives(make, sys, parameters)
    end
end

@testset "Series of dy/dp against complete runs, $(nameof(typeof(solver)))" for (
    model,
    solver,
    parameters,
) in (
    (MassMatrixModel, Rodas5P(), SENSITIVITY_PARAMETERS),
    (ResidualModel, IDA(), SENSITIVITY_PARAMETERS[1:2]),
)
    events(sys) = [
        sensitivity_fault(),
        BranchTrip(1.3, Line, SENSITIVITY_LINE),
        ControlReferenceChange(1.5, event_device(sys), :P_ref, 0.6),
    ]
    times = [0.0, 0.5, 1.0, 1.05, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0]
    sys = build_sensitivity_case()
    sim = event_simulation(model, sys, events(sys))
    sensitivity = get_output_sensitivity(
        sim, solver, parameters, SENSITIVITY_OUTPUTS;
        saveat = times, abstol = 1e-8, reltol = 1e-8, enable_progress_bar = false,
    )
    @test sim.status == PSID.SIMULATION_FINALIZED
    @test sensitivity.times == times
    @test size(sensitivity.values) == (10, 5, length(parameters))
    @test sensitivity.parameters == parameters
    # A sample at an event is the value before it, and a series of a run too.
    for (k, p) in enumerate(parameters)
        reference = difference_of_runs(p, events, times)
        for j in eachindex(SENSITIVITY_OUTPUTS)
            difference = largest(sensitivity.values[:, j, k] .- reference[:, j])
            scale = largest(reference[:, j])
            difference < 2e-3 * scale ||
                @info "dy/dp" p SENSITIVITY_OUTPUTS[j] scale difference
            @test difference < 2e-3 * scale
        end
    end
end

@testset "Options of the sensitivities" begin
    make() =
        event_simulation(MassMatrixModel, build_sensitivity_case(), [sensitivity_fault()])
    H, ω = (EVENT_GENERATOR, :shaft, :H), (EVENT_GENERATOR, :ω)
    get_values(; kwargs...) =
        get_output_sensitivity(
            make(),
            Rodas5P(),
            [H],
            [ω];
            saveat = 0.5,
            TIGHT...,
            kwargs...,
        )
    sensitivity = get_values()
    @test sensitivity.times == 0.0:0.5:2.0
    @test sensitivity.outputs == [ControlOutput(ω)]
    # The speed starts at one with any inertia
    @test iszero(sensitivity.values[1, 1, 1])
    for options in
        ((max_step = 0.0,), (substeps = 0,), (saveat = [1.0, 0.5],), (saveat = [3.0],))
        @test_throws IS.ConflictingInputsError get_values(; options...)
    end
    bad_output = [(EVENT_GENERATOR, :none)]
    @test_throws r"valid outputs" get_output_sensitivity(
        make(), Rodas5P(), [H], bad_output; saveat = 0.5, TIGHT...,
    )
    # The branch without the current after its trip, and the output of a unit that trips
    trip = BranchTrip(1.0, Line, SENSITIVITY_LINE)
    sim = event_simulation(MassMatrixModel, build_sensitivity_case(), [trip])
    current = get_output_sensitivity(
        sim, Rodas5P(), [H], [(SENSITIVITY_LINE, :Im)]; saveat = [0.5, 1.5], TIGHT...,
    )
    @test current.values[2, 1, 1] == 0.0
    sys = build_sensitivity_case()
    sim = event_simulation(MassMatrixModel, sys, [GeneratorTrip(1.0, event_device(sys))])
    tripped = get_output_sensitivity(
        sim, Rodas5P(), [H], [ω, ("BUS 3", :Vm)]; saveat = [0.5, 1.5], TIGHT...,
    )
    @test tripped.values[2, 1, 1] == 0.0
    @test all(isfinite, tripped.values)
end

@testset "Gradient of a loss" begin
    make(model) = event_simulation(
        model,
        build_sensitivity_case(),
        [sensitivity_fault(), BranchTrip(1.3, Line, SENSITIVITY_LINE)],
    )
    times = [0.0; 0.9:0.05:1.9]
    weights = [1e4, 1.0, 1.0, 10.0, 1.0]'
    loss(y) = sum(abs2, (y .- y[1:1, :]) .* weights) + y[end, 2]
    for (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))
        options =
            (saveat = times, abstol = 1e-7, reltol = 1e-7, enable_progress_bar = false)
        sim = make(model)
        parameters = get_device_parameters(sim)
        @test length(parameters) > 40
        value, gradient =
            get_loss_gradient(
                sim,
                solver,
                parameters,
                SENSITIVITY_OUTPUTS,
                loss;
                options...,
            )
        res = read_results(sim)
        y = hcat(
            last(get_state_series(res, (EVENT_GENERATOR, :ω); dt = times)),
            last(get_state_series(res, (EVENT_GENERATOR, :δ); dt = times)),
            last(get_activepower_series(res, EVENT_GENERATOR; dt = times)),
            last(get_voltage_magnitude_series(res, 103; dt = times)),
            last(get_state_series(res, (SENSITIVITY_INVERTER, :q_oc); dt = times)),
        )
        @test value ≈ loss(y) rtol = 1e-8
        # The gradient is the transpose of the forward steps, so they agree to rounding.
        sensitivity = get_output_sensitivity(
            make(model), solver, parameters, SENSITIVITY_OUTPUTS; options...,
        )
        slope = PSID.ForwardDiff.gradient(loss, y)
        forward = [sum(slope .* dy) for dy in eachslice(sensitivity.values; dims = 3)]
        @test gradient ≈ forward rtol = 1e-8
        @test all(
            abs.(gradient .- forward) .<= 1e-6 .* abs.(forward) .+ 1e-9 * largest(forward),
        )
    end
end

@testset "Fit of two parameters to a measurement" begin
    parameters =
        DeviceParameter.([
            (EVENT_GENERATOR, :shaft, :H),
            (EVENT_GENERATOR, :excitation_system_dynamics, :Ka),
        ])
    outputs = [(EVENT_GENERATOR, :ω), ("BUS 3", :Vm)]
    sys = build_sensitivity_case()
    exact = get_parameter_values(sys, parameters)
    function get_series(values)
        set_parameter_values!(sys, parameters, values)
        sim = event_simulation(MassMatrixModel, sys, [sensitivity_fault()])
        options = (saveat = 0.05, TIGHT...)
        sensitivity =
            get_output_sensitivity(sim, Rodas5P(), parameters, outputs; options...)
        res, times = read_results(sim), sensitivity.times
        y = [
            last(get_state_series(res, outputs[1]; dt = times));
            last(get_voltage_magnitude_series(res, 103; dt = times))
        ]
        return y, reshape(sensitivity.values, :, 2)
    end
    measured, _ = get_series(exact)
    values = exact .* [0.8, 1.2]
    for _ in 1:8
        y, slope = get_series(values)
        values .+= slope \ (measured .- y)
    end
    @test values ≈ exact rtol = 1e-5
end
