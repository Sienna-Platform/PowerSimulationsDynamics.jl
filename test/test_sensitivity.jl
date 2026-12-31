"""
Test the sensitivities to the parameters of the devices. The references are complete runs with the
parameter up and down.
"""

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/fault_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/island_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/reec_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/sensitivity_cases.jl"))

@testset "Values of device parameters" begin
    sys = build_sensitivity_case()
    unit = event_device(sys)
    parameters =
        DeviceSensitivityParameter.([
            (EVENT_GENERATOR, :shaft, :H),
            (EVENT_GENERATOR, MACHINE, :Xd_p),
        ])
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

    wrong(tuple...) = [DeviceSensitivityParameter(tuple)]
    @test_throws r"Hx.*:H" get_parameter_values(sys, wrong(EVENT_GENERATOR, :shaft, :Hx))
    @test_throws r":shaft" get_parameter_values(sys, wrong(EVENT_GENERATOR, :Shaft, :H))
    @test_throws r"generator-102-1" get_parameter_values(sys, wrong("none", :shaft, :H))
    @test_throws IS.ConflictingInputsError set_parameter_values!(sys, parameters, [1.0])
end

@testset "Short names of the components" begin
    for (short, full, parameter) in (
        (:machine, MACHINE, :Xd_p),
        (:avr, :excitation_system_dynamics, :Ka),
        (:exciter, :excitation_system_dynamics, :Ka),
        (:tg, :turbine_governor_dynamics, :R),
        (:governor, :turbine_governor_dynamics, :R),
        (:pss, :power_system_stabilizer_dynamics, :KT),
        (:pll, :reference_frame_rotation, :kp_pll),
        (:freq_estimator, :reference_frame_rotation, :kp_pll),
        (:limiter, :current_limitation, :I_max),
    )
        p = DeviceSensitivityParameter("device", short, parameter)
        @test p == DeviceSensitivityParameter("device", full, parameter)
        @test p == DeviceSensitivityParameter(("device", short, parameter))
        # Each name is a field of a device of PowerSystems
        @test full in (fieldnames(DynamicGenerator)..., fieldnames(DynamicInverter)...)
    end
    @test DeviceSensitivityParameter("device", :shaft, :H).component == :shaft
    @test isnothing(DeviceSensitivityParameter(("motor", :H)).component)
    sys = build_sensitivity_case()
    ka = DeviceSensitivityParameter(EVENT_GENERATOR, :avr, :Ka)
    @test get_parameter_values(sys, [ka]) ==
          [PSY.get_Ka(PSY.get_excitation_system_dynamics(event_device(sys)))]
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
        p = DeviceSensitivityParameter(unit, component, parameter)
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
    zero_parameter = DeviceSensitivityParameter(EVENT_GENERATOR, :shaft, :D)
    set_parameter_values!(sys, [zero_parameter], [0.0])
    sim = event_simulation(MassMatrixModel, sys, PSID.Perturbation[])
    @test_throws r"D.*zero" PSID._make_column(sim, zero_parameter)
    all_parameters = get_device_parameters(sim, EVENT_GENERATOR)
    @test zero_parameter ∉ all_parameters
    @test DeviceSensitivityParameter(EVENT_GENERATOR, :shaft, :H) in all_parameters
    @test issubset(all_parameters, get_device_parameters(sim))
    @test_throws r"generator-102-1" get_device_parameters(sim, "none")
    # The start computes the voltage of a fixed exciter.
    set_points = build_input_case("psid_test_omib")
    simulation = event_simulation(MassMatrixModel, set_points, PSID.Perturbation[])
    @test isempty(
        intersect([p.parameter for p in get_device_parameters(simulation)], (:eq_p, :Vf)),
    )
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
    # The calls of these actions give two perturbations in turn.
    other_line(t) = BranchTrip(t, Line, "BUS 1-BUS 3-i_1")
    for other in (other_line, t -> BusFault(t, t + 0.1, 103; r = 0.05, x = 0.1))
        n_calls = Ref(0)
        change(t) = isodd(n_calls[] += 1) ? line_trip(t) : other(t)
        event = StateEvent(output, t -> change(t); above = 1.0005)
        @test_throws r"uses the time" record([sensitivity_fault(), event])
    end
    # These options change the states between the steps.
    for option in (:saveat, :save_on, :save_end, :save_start, :calck)
        @test_throws Regex("option `$option`") record(
            [sensitivity_fault()];
            option => false,
        )
    end
end

build_with(; kwargs...) =
    sys -> event_simulation(MassMatrixModel, sys, PSID.Perturbation[]; kwargs...)

@testset "Equations of one device against the whole system" begin
    test_local_derivatives(build_with(), build_sensitivity_case())
end

@testset "Equations of a device that reads the time" begin
    sys = build_sensitivity_case()
    source = only(get_components(Source, sys))
    device = PeriodicVariableSource(;
        name = get_name(source),
        R_th = PSY.get_R_th(source, u"CU"),
        X_th = PSY.get_X_th(source, u"CU"),
        internal_voltage_bias = 1.0,
        internal_voltage_frequencies = [2π],
        internal_voltage_coefficients = [(0.02, 0.01)],
        internal_angle_bias = 0.0,
        internal_angle_frequencies = [π],
        internal_angle_coefficients = [(0.05, 0.02)],
    )
    add_component!(sys, device, source)
    sim = build_with()(sys)
    (; inputs, x0_init) = sim
    phase = PSID._make_phase(PSID._copy_inputs(inputs), x0_init, 0.0, 1.0)
    wrapper = PSID._find_wrapper(inputs, get_name(source))
    index = findfirst(==(wrapper), PSID.get_dynamic_injectors(inputs))
    rows, states = PSID.get_element_ix(wrapper, inputs), PSID.get_ix_range(wrapper)
    for t in (0.2, 0.7)
        f = zero(x0_init)
        phase.f!(f, x0_init, t)
        @test !iszero(f[states])
        rates = PSID._get_local_equations(wrapper, rows, index, phase, x0_init, t)
        @test rates[eachindex(states)] ≈ f[states]
    end
end

@testset "Equations of the center of inertia and of a motor" begin
    areas = build_two_areas()
    add_modeled_load!(areas, "motor", 7, 0.1, small_motor)
    unit = get_name(unit_at(areas, 2))
    parameters =
        DeviceSensitivityParameter.([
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
    run(p) = only(get_parameter_values(sys, [p]))
    function run(p, value)
        sys = with_parameter(build_sensitivity_case(), p, value)
        new = event_simulation(MassMatrixModel, sys, events(sys))
        return run_series(new, SENSITIVITY_OUTPUTS, times)
    end
    test_series(run, sensitivity)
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
    @test get_values(; saveat = big"0.5").times == sensitivity.times
    @test sensitivity.outputs == [ControlOutput(ω)]
    # The speed starts at one with any inertia
    @test iszero(sensitivity.values[1, 1, 1])
    for options in
        ((max_step = 0.0,), (substeps = 0,), (saveat = [1.0, 0.5],), (saveat = [3.0],),
        (saveat = -0.1,), (saveat = 0.0,))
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
    # A time with a rounding error is the time of the event, and its value is the one before it.
    @test get_values(; saveat = [0.5, nextfloat(1.1)]).values ==
          get_values(; saveat = [0.5, 1.1]).values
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

@testset "Gradients of several simulations" begin
    sys = build_sensitivity_case()
    make(perturbations) = event_simulation(MassMatrixModel, sys, perturbations)
    events = [
        [sensitivity_fault()],
        [sensitivity_fault(; clearing = 1.15)],
        [speed_relay(), sensitivity_fault()],
        [BranchTrip(1.0, Line, SENSITIVITY_LINE)],
    ]
    parameters = [
        SENSITIVITY_PARAMETERS
        PowerFlowSensitivityParameter(Line, SENSITIVITY_LINE, :x)
    ]
    options = (saveat = 0.1, abstol = 1e-7, reltol = 1e-7, enable_progress_bar = false)
    get_gradients(sims, loss) = get_loss_gradient(
        sims, Rodas5P(), parameters, SENSITIVITY_OUTPUTS, loss; options...,
    )
    losses = [y -> k * sum(abs2, y .- y[1:1, :]) for k in 1:length(events)]
    alone = [get_gradients(make(event), loss) for (event, loss) in zip(events, losses)]
    values, gradients = get_gradients(make.(events), losses)
    @test values == first.(alone)
    @test gradients == reduce(hcat, last.(alone))
    # One loss for all
    @test first(get_gradients(make.(events[1:2]), losses[1])) ==
          first.(alone[1:2]) ./ [1, 2]

    sims = make.(events[1:2])
    @test_throws r"2 simulations and 4 losses" get_gradients(sims, losses)
    @test_throws r"no simulation" get_gradients(sims[1:0], losses[1])
    @test_throws r"same `System`" get_gradients(sims[[1, 1]], losses[1])
    # The error of one simulation names it.
    failing = [losses[1], y -> throw(DomainError(1.0, "a loss of the user"))]
    @test_logs (:error, r"simulation number 2") match_mode = :any @test_throws DomainError get_gradients(
        sims,
        failing,
    )
end

@testset "Fit of two parameters to a measurement" begin
    parameters =
        DeviceSensitivityParameter.([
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

# Each event of these cases moves with the parameters, except the fault and an event that it causes.
line_trip(t) = BranchTrip(t, Line, SENSITIVITY_LINE)
voltage_relay(action = line_trip; kwargs...) =
    StateEvent(ControlOutput("BUS 3", :Vm), action; kwargs...)
const MOVING_EVENTS = (
    "a relay without delay" => speed_relay(; delay = 0.0),
    "a relay with a delay" => speed_relay(),
    "a relay of an algebraic output" => voltage_relay(; below = 1.003, delay = 0.11),
    "a relay that the fault starts" => voltage_relay(; below = 0.8, delay = 0.05),
    "a trip with the end of the fault" => voltage_relay(; above = 1.02),
    "an action with a later time" => StateEvent(
        ControlOutput(EVENT_GENERATOR, :ω), t -> line_trip(t + 0.1); above = 1.0005,
    ),
)
const MOVING_PARAMETERS = [
    DeviceSensitivityParameter(EVENT_GENERATOR, :shaft, :H),
    DeviceSensitivityParameter(EVENT_GENERATOR, MACHINE, :Xd_p),
    DeviceSensitivityParameter(SENSITIVITY_INVERTER, :active_power_control, :Ta),
    EventTimeSensitivityParameter(sensitivity_fault(), :time),
    EventTimeSensitivityParameter(sensitivity_fault(), :clearing_time),
]

const MOVING_RUNS = [
    [(event, MassMatrixModel, Rodas5P()) for event in MOVING_EVENTS]
    (MOVING_EVENTS[3], ResidualModel, IDA())
]

@testset "Series with $name, $(nameof(typeof(solver)))" for (
    (name, relay),
    model,
    solver,
) in
                                                            MOVING_RUNS
    times = [0.5, 1.04, 1.08, 1.15, 1.25, 1.33, 1.45, 1.6, 1.8, 2.0]
    options = (saveat = times, abstol = 1e-8, reltol = 1e-8, enable_progress_bar = false)
    make(
        sys = build_sensitivity_case();
        fault = sensitivity_fault(),
        model = MassMatrixModel,
    ) =
        event_simulation(model, sys, [fault, relay])
    sim = make(; model)
    sensitivity = get_output_sensitivity(
        sim, solver, MOVING_PARAMETERS, SENSITIVITY_OUTPUTS; options...,
    )
    @test length(get_state_event_times(sim.results)) == 1
    run(p::DeviceSensitivityParameter) =
        only(get_parameter_values(build_sensitivity_case(), [p]))
    run(p::EventTimeSensitivityParameter) = getfield(p.perturbation, p.field)
    run(p::DeviceSensitivityParameter, value) = run_series(
        make(with_parameter(build_sensitivity_case(), p, value)), SENSITIVITY_OUTPUTS,
        times,
    )
    function run(p::EventTimeSensitivityParameter, value)
        time, clearing = p.field == :time ? (value, 1.1) : (1.0, value)
        fault = BusFault(time, clearing, 103; r = 0.05, x = 0.1)
        return run_series(make(; fault), SENSITIVITY_OUTPUTS, times)
    end
    test_series(run, sensitivity)
    loss(y) = sum(abs2, y[:, 1] .- 1.0) * 1e4 + sum(abs2, y[:, 4]) + y[end, 2]
    _, gradient = get_loss_gradient(
        make(; model), solver, MOVING_PARAMETERS, SENSITIVITY_OUTPUTS, loss; options...,
    )
    y = run_series(make(), SENSITIVITY_OUTPUTS, times)
    slope = PSID.ForwardDiff.gradient(loss, y)
    forward = [sum(slope .* dy) for dy in eachslice(sensitivity.values; dims = 3)]
    @test gradient ≈ forward rtol = 1e-5
end

@testset "Series with a block that turns after a delay" begin
    case = reec_parameters(; V_blk_lim = (min = 0.5, max = 1.5), T_blk = 0.1)
    build() = reec_case(case)
    _, u = regc_start(build(), case)
    make(sys) = regc_simulation(sys, first(regc_event(:fault, sys, u)))
    parameters =
        [DeviceSensitivityParameter(REGC, :inner_control, name) for name in (:T_blk, :T_rv)]
    outputs = ControlOutput.([(REGC, :P), (REGC, :Vt_filt)])
    times = [0.05, 0.2, 0.3, 0.36, 0.4, 0.5, 0.7]
    sensitivity = test_both_directions(
        make, build, parameters, outputs, times; REGC_TOLERANCES...,
    )
    @test largest(sensitivity.values[:, 1, 1]) > 1.0
end

@testset "A device that holds a value of the state" begin
    # After a voltage dip, the electrical control holds the commands of the dip.
    dip = reec_parameters(; Vdip_lim = (min = 0.8, max = 1.5), T_hld = -0.1)
    # In a deep fault, a unit holds the frequency that it measures.
    plant = plant_parameters(; active = (; Freq_Flag = true))
    frequency = reec_parameters(; plant)
    for (case, kind) in ((dip, :fault), (frequency, :deep_fault))
        sys = reec_case(case)
        _, u = regc_start(sys, case)
        sim = regc_simulation(sys, first(regc_event(kind, sys, u)))
        @test_throws r"holds a value of the state" PSID._record_run(
            sim, Rodas5P(); REGC_TOLERANCES..., enable_progress_bar = false,
        )
    end
end

@testset "Two blocks that turn at the same time" begin
    case = regc_parameters(; V_frz = 0.5)
    function build()
        sys = regc_case(case; P = 0.35)
        first_unit = only(get_components(ThermalStandard, sys))
        second = ThermalStandard(;
            name = "second",
            available = true,
            status = PSY.OperationalStates.ONLINE,
            bus = get_bus(first_unit),
            active_power_setpoint = 0.35,
            reactive_power_setpoint = 0.0,
            rating = 1.0,
            active_power_limits = (min = 0.0, max = 1.0),
            reactive_power_limits = (min = -1.0, max = 1.0),
            ramp_limits = nothing,
            operation_cost = ThermalGenerationCost(nothing),
            base_power = REGC_BASE,
            input_basis = u"CU",
        )
        add_component!(sys, second)
        add_component!(sys, regc_unit(second, case), second)
        return sys
    end
    # With the first voltage the two turns are one event, and with the second one they can be two
    # events that a rounding error separates.
    @testset "Voltage $V" for V in (0.12, 0.02)
        sys = build()
        source = get_component(Source, sys, "InfBus")
        dip = [
            SourceBusVoltageChange(0.1, source, :V_ref, V),
            SourceBusVoltageChange(0.25, source, :V_ref, 1.0),
        ]
        @test_throws r"at the same time" get_output_sensitivity(
            event_simulation(MassMatrixModel, sys, dip; tspan = (0.0, 0.8)),
            Rodas5P(), [(REGC, :converter, :V_frz)], [("second", :ξ_pll)];
            saveat = 0.1, REGC_TOLERANCES..., enable_progress_bar = false,
        )
    end
end

@testset "Series with a relay and a filter without capacitance" begin
    function build()
        sys = build_sensitivity_case()
        PSY.set_cf!(PSY.get_filter(event_device(sys, SENSITIVITY_INVERTER)), 0.0)
        return sys
    end
    relays = (
        speed_relay(),
        StateEvent(
            ControlOutput("BUS 3", :Vm),
            t -> BranchTrip(t, Line, SENSITIVITY_LINE);
            above = 1.0061,
            delay = 0.05,
        ),
    )
    @testset "$(relay.output.signal)" for relay in relays
        make(sys) = event_simulation(MassMatrixModel, sys, [sensitivity_fault(), relay])
        # The quantity crosses its limit between two events, and not in a jump.
        phases, _ = PSID._record_run(make(build()), Rodas5P(); TIGHT...)
        @test !isnothing(PSID._find_crossing(last(phases)))
        test_both_directions(
            make, build, DeviceSensitivityParameter.([(EVENT_GENERATOR, :shaft, :H)]),
            ControlOutput.([(EVENT_GENERATOR, :ω), ("BUS 3", :Vm)]),
            [0.5, 1.05, 1.3, 1.6, 2.0]; TIGHT...,
        )
    end
end

# Networks and events that change the equations in another way. `events` makes them for a system.
const NETWORK_CASES = (
    ("dynamic lines", _ -> [sensitivity_fault()], (; all_lines_dynamic = true)),
    (
        "the center of inertia",
        _ -> [sensitivity_fault()],
        (; frequency_reference = CenterOfInertia()),
    ),
    (
        "a trip of a unit",
        sys -> [GeneratorTrip(1.0, event_device(sys, SENSITIVITY_INVERTER))],
        (;),
    ),
)
@testset "Series with $name" for (name, events, options) in NETWORK_CASES
    make(sys) = event_simulation(MassMatrixModel, sys, events(sys); options...)
    parameters = [(EVENT_GENERATOR, :shaft, :H), (EVENT_GENERATOR, MACHINE, :Xd_p)]
    test_both_directions(
        make, build_sensitivity_case, DeviceSensitivityParameter.(parameters),
        ControlOutput.([(EVENT_GENERATOR, :ω), ("BUS 3", :Vm)]),
        [0.5, 1.05, 1.1, 1.3, 1.6, 2.0]; TIGHT...,
    )
end

@testset "Series with a relay that starts a fault" begin
    relay = StateEvent(
        ControlOutput(EVENT_GENERATOR, :ω),
        t -> BusFault(t, t + 0.05, 103; r = 0.05, x = 0.1);
        above = 1.0005,
        delay = 0.1,
    )
    make(sys) = event_simulation(MassMatrixModel, sys, [sensitivity_fault(), relay])
    test_both_directions(
        make, build_sensitivity_case,
        DeviceSensitivityParameter.([(EVENT_GENERATOR, :shaft, :H)]),
        ControlOutput.([(EVENT_GENERATOR, :ω), (EVENT_GENERATOR, :δ)]),
        [0.5, 1.05, 1.3, 1.6, 2.0]; TIGHT...,
    )
end

@testset "Voltage of a bus without a source" begin
    sys = build_radial_buses()
    trip = BranchTrip(0.5, Line, "radial-12")
    unit = get_name(unit_at(sys, 2))
    make() = event_simulation(
        MassMatrixModel, build_radial_buses(), [trip];
        tspan = (0.0, 1.0), frequency_reference = ConstantFrequency(),
    )
    outputs = [("BUS 12", :Vm), (get_name(PSY.get_bus(sys, 8)), :Vm)]
    options = (saveat = [0.25, 0.75, 1.0], TIGHT...)
    parameters = [(unit, :shaft, :H)]
    sensitivity = get_output_sensitivity(make(), Rodas5P(), parameters, outputs; options...)
    @test all(iszero, sensitivity.values[2:end, 1, 1])
    loss(y) = sum(abs2, y .- 1.0)
    _, gradient =
        get_loss_gradient(make(), Rodas5P(), parameters, outputs, loss; options...)
    @test all(isfinite, gradient)
    # Without parameters, only the value of the loss is left.
    value, gradient = get_loss_gradient(make(), Rodas5P(), [], outputs, loss; options...)
    @test value > 0.0 && isempty(gradient)
end

@testset "Series with a block that stops at a limit" begin
    case = regc_parameters(; V_frz = 0.5)
    build() = regc_case(case)
    _, u = regc_start(build(), case)
    make(sys) = regc_simulation(sys, first(regc_event(:deep_fault, sys, u)))
    parameters =
        [
            DeviceSensitivityParameter(REGC, :converter, name) for
            name in (:V_frz, :T_fltr, :K_ipll)
        ]
    outputs = ControlOutput.([(REGC, :ξ_pll), (REGC, :Vmeas), (REGC, :P)])
    times = [0.05, 0.12, 0.2, 0.26, 0.28, 0.3, 0.4, 0.6]
    sys = build()
    sensitivity = get_output_sensitivity(
        make(sys), Rodas5P(), parameters, outputs;
        saveat = times, REGC_TOLERANCES..., enable_progress_bar = false,
    )
    run(p) = only(get_parameter_values(sys, [p]))
    run(p, value) = run_series(make(with_parameter(build(), p, value)), outputs, times)
    test_series(run, sensitivity)
    # The limit changes only the times when the block stops and starts again.
    @test largest(sensitivity.values[:, 1, 1]) > 1e-3
end

@testset "Errors of an event time" begin
    fault = sensitivity_fault()
    outputs = [(EVENT_GENERATOR, :ω)]
    get_values(p, events = [fault]) = get_output_sensitivity(
        event_simulation(MassMatrixModel, build_sensitivity_case(), events),
        Rodas5P(),
        [p],
        outputs;
        saveat = 0.5,
        TIGHT...,
    )
    @test_throws r"valid names are: :time, :clearing_time" get_values(
        EventTimeSensitivityParameter(fault, :r),
    )
    @test_throws r"not a perturbation of the simulation" get_values(
        EventTimeSensitivityParameter(line_trip(1.5), :time),
    )
    together = [fault, line_trip(1.1)]
    @test_throws r"at the same time" get_values(
        EventTimeSensitivityParameter(fault, :clearing_time),
        together,
    )
    # The start of the fault moves alone.
    @test !iszero(get_values(EventTimeSensitivityParameter(fault, :time), together).values)
    # An event after the end of the run
    late = line_trip(3.0)
    @test iszero(
        get_values(EventTimeSensitivityParameter(late, :time), [fault, late]).values,
    )
    # The two times of a fault stay apart at a large time.
    late_fault = BusFault(1e6, 1e6 + 0.01, 103; r = 0.05, x = 0.1)
    column = PSID.TimeColumn(EventTimeSensitivityParameter(late_fault, :time), Int[])
    @test PSID._get_move(column, PSID.PlannedChange(1e6, late_fault)) == 1.0
    @test PSID._get_move(column, PSID.PlannedChange(1e6 + 0.01, late_fault)) == 0.0
end

# The signal is a part of the torque that the relay measures, so the torque also has its own slope in time.
@testset "Series with a relay of a signal of the user" begin
    torque = (EVENT_GENERATOR, :τm)
    signal = InputSignal(ControlInput(torque), t -> 0.1 * t^2)
    relay = StateEvent(ControlOutput(torque), line_trip; above = 1.05)
    make(sys) = event_simulation(MassMatrixModel, sys, [signal, relay])
    parameters = [
        DeviceSensitivityParameter(EVENT_GENERATOR, :shaft, :H),
        DeviceSensitivityParameter(EVENT_GENERATOR, :turbine_governor_dynamics, :R),
    ]
    times = [0.5, 1.0, 1.5, 2.0]
    sys = build_sensitivity_case()
    sim = make(sys)
    sensitivity = get_output_sensitivity(
        sim, Rodas5P(), parameters, SENSITIVITY_OUTPUTS; saveat = times, TIGHT...,
    )
    @test 0.5 < last(only(get_state_event_times(sim.results))) < 1.5
    run(p) = only(get_parameter_values(sys, [p]))
    run(p, value) = run_series(
        make(with_parameter(build_sensitivity_case(), p, value)), SENSITIVITY_OUTPUTS,
        times,
    )
    test_series(run, sensitivity)
end
