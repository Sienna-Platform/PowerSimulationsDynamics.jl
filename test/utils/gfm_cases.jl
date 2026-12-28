# Test systems and series for the grid-forming inverters, which are a voltage source behind an
# impedance. A function `add_unit!(sys, generator)` gives the model to the generator.

using PowerSimulationsDynamics: _limited_source_current
using OrdinaryDiffEqRosenbrock: Rodas5P

const GFM = "generator-102-1"

gfm_impedance(unit) =
    complex(PSY.get_rf(PSY.get_filter(unit)), PSY.get_lf(PSY.get_filter(unit)))
const GFM_W0 = 2 * π * 60.0
const GFM_TOLERANCES = (abstol = 1e-9, reltol = 1e-9)

##################### Infinite bus: one unit, 1.02 pu, P = 0.6 pu ##########################

# Reactance of 0.2 pu to the infinite bus on the base of the unit, half of it in the source.
const GFM_XG = 0.2
function gfm_start(P; V = 1.02)
    θ = asin(P * GFM_XG / V)
    Q = (V^2 - V * cos(θ)) / GFM_XG
    return (P = P, Q = Q, V = V * cis(θ), I = conj(complex(P, Q) / (V * cis(θ))))
end
const GFM_START = gfm_start(0.6)

# With `parallel`, two equal lines have the same reactance together.
function infinite_bus_case(
    add_unit!::Function;
    base_power = 100.0,
    parallel = false,
    start = GFM_START,
)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "OMIB.raw"))
    x = GFM_XG / 2 * 100.0 / base_power
    add_source_to_ref(sys, x)
    line = only(get_components(Line, sys))
    PSY.set_x!(line, (parallel ? 2x : x) * u"SU")
    if parallel
        second = Line(;
            name = "parallel-line",
            available = true,
            arc = PSY.get_arc(line),
            r = 0.0,
            x = 2x,
            b = (from = 0.0, to = 0.0),
            rating = 2.0,
            angle_limits = (min = -π / 2, max = π / 2),
            input_basis = u"CU",
        )
        add_component!(sys, second)
    end
    V_middle = 1.0 + im * GFM_XG / 2 * start.I
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 101), abs(V_middle))
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 102), abs(start.V))
    generator = only(get_components(ThermalStandard, sys))
    PSY.rebase_component!(generator, base_power)
    PSY.set_active_power_setpoint!(generator, start.P * u"CU")
    add_unit!(sys, generator)
    return sys
end

function gfm_simulation(
    sys,
    perturbations = PSID.Perturbation[];
    model = MassMatrixModel,
    tspan = (0.0, 5.0),
    kwargs...,
)
    sim = Simulation(model, sys, mktempdir(), tspan, perturbations; kwargs...)
    @test sim.status == PSID.BUILT
    return sim
end

function run_gfm(args...; solver = Rodas5P(), tolerances = GFM_TOLERANCES, kwargs...)
    sim = gfm_simulation(args...; kwargs...)
    @test execute!(sim, solver; tolerances..., saveat = 0.01) == PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

# `Simulation!` writes the references in the system, and the second simulation starts from them.
function test_rest_without_initialization(sys)
    x0 = PSID.get_initial_conditions(
        Simulation!(MassMatrixModel, sys, mktempdir(), (0.0, 0.2)),
    )
    sim = gfm_simulation(
        sys;
        tspan = (0.0, 0.2),
        initialize_simulation = false,
        initial_conditions = x0,
    )
    @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
    @test maximum(u -> maximum(abs, u - x0), get_solution(read_results(sim)).u) < 1e-7
    return
end

# Largest derivative at the start
function gfm_start_residual(sim)
    residual = similar(sim.x0_init)
    model = PSID.ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)
    model(residual, zero(residual), sim.x0_init, nothing, 0.0)
    return maximum(abs, residual)
end

const GFM_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

gfm_unit(sys, name = GFM) = get_component(PSY.DynamicInjection, sys, name)

# Outputs of a unit in per unit on its own base; `E` is the internal voltage after the limit
function gfm_series(res, name = GFM; bus = 102)
    unit = gfm_unit(PSID.get_system(res), name)
    ratio = 100.0 / get_base_power(unit)
    ts, P = get_activepower_series(res, name)
    Q = last(get_reactivepower_series(res, name)) .* ratio
    V = last(get_voltage_magnitude_series(res, bus))
    ω = last(get_frequency_series(res, name))
    I_R = last(get_real_current_series(res, name)) .* ratio
    I_I = last(get_imaginary_current_series(res, name)) .* ratio
    θ = last(get_voltage_angle_series(res, bus))
    I = complex.(I_R, I_I)
    E = abs.(V .* cis.(θ) .+ gfm_impedance(unit) .* I)
    return (; ts, P = P .* ratio, Q, V, E, I = abs.(I), ω)
end

final(series) = map(last, series)
gfm_state(res, state, name = GFM) = last(get_state_series(res, (name, state)))

# Current behind an infinite bus. Limiting scales the current of (7), so it scales Re + j XL
# by 1/k in the loop; k comes from |(Re + j XL)/k + j Xg| ImaxF = |E - Vg|.
function reference_current(p, ΔE, Xg)
    Z = complex(p.Re, p.XL)
    I = ΔE / (Z + im * Xg)
    abs(I) <= p.ImaxF && return I
    a, b, c = abs2(Z), 2 * p.XL * Xg, Xg^2 - abs2(ΔE) / p.ImaxF^2
    inverse_k = (-b + sqrt(b^2 - 4 * a * c)) / (2 * a)
    return ΔE / (Z * inverse_k + im * Xg)
end

# One step of the fourth order Runge-Kutta method for `dx/dt = f(x)`
function runge_kutta_step(f::Function, x, h)
    k1 = f(x)
    k2 = f(x .+ h / 2 .* k1)
    k3 = f(x .+ h / 2 .* k2)
    k4 = f(x .+ h .* k3)
    return x .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

"""
Solve a model with `x = take_step(x, u, h)` and the inputs that each `(time, change)` of `events`
sets, and give `get_outputs(x, u)` at each 0.01 s until `t_end`. A point at the time of an event has
the state before it.
"""
function separate_solution(take_step, get_outputs, x, u, events, t_end; h = 2e-5)
    outputs = [get_outputs(x, u)]
    for k in 1:round(Int, t_end / 0.01)
        for _ in 1:round(Int, 0.01 / h)
            x = take_step(x, u, h)
        end
        push!(outputs, get_outputs(x, u))
        for (time, change) in events
            if round(Int, time / 0.01) == k
                u = merge(u, change)
            end
        end
    end
    return outputs
end

# Largest difference to `outputs`, and the time and signal where it is
function largest_difference(series, outputs)
    differences = [
        (maximum(abs, getproperty(series, s) .- getproperty.(outputs, s)), s) for
        s in (:P, :Q, :V, :E, :I, :ω)
    ]
    return maximum(differences)
end

# Perturbations of PSID, and the same change of the inputs `u` of a separate solution
function input_event(kind, sys, u; start = GFM_START)
    unit, source = gfm_unit(sys), get_component(Source, sys, "InfBus")
    # The slack bus of PSID has angle zero, and the infinite bus is behind half of Xg.
    θ = -angle(1.0 + im * GFM_XG / 2 * start.I)
    step_reference(signal, step) = (
        ControlReferenceChange(0.1, unit, signal, u[signal] + step),
        (0.1, NamedTuple{(signal,)}((u[signal] + step,))),
    )
    if kind == :fault
        return [
            SourceBusVoltageChange(0.1, source, :V_ref, 0.2),
            SourceBusVoltageChange(0.25, source, :V_ref, 1.0),
        ],
        [(0.1, (Vg = complex(0.2),)), (0.25, (Vg = complex(1.0),))]
    elseif kind == :angle_jump
        jump = -deg2rad(10)
        return [SourceBusVoltageChange(0.1, source, :θ_ref, θ + jump)],
        [(0.1, (Vg = cis(jump),))]
    elseif kind == :line_trip
        return [BranchTrip(0.1, Line, "parallel-line")], [(0.1, (Xg = 1.5 * GFM_XG,))]
    end
    change, event =
        Dict(
            :pref_up => () -> step_reference(:P_ref, 0.1),
            :pref_over => () -> step_reference(:P_ref, 0.5),
            :pref_under => () -> step_reference(:P_ref, -0.5),
            :vref_up => () -> step_reference(:V_ref, 0.02),
            :qref_up => () -> step_reference(:Q_ref, 0.2),
        )[kind]()
    return [change], [event]
end

const GFM_1 = "generator-101-1"

# Two units and a load without an infinite bus. The units have different base power and droops.
function island_case(add_unit!::Function)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "ThreeBusMultiLoad.raw"))
    transform_load_to_constant_impedance(only(get_components(StandardLoad, sys)))
    first_unit = get_component(ThermalStandard, sys, GFM_1)
    PSY.rebase_component!(first_unit, 200.0)
    add_unit!(sys, first_unit)
    add_unit!(sys, get_component(ThermalStandard, sys, GFM); mp = 0.02, mq = 0.1)
    return sys
end

################################# Smooth limit of the current ##############################

# Current of the model with the internal voltage that gives `I` without the limit
function limited_current(unit, I)
    E = gfm_impedance(unit) * I
    return complex(_limited_source_current(unit, abs(E), angle(E), 0.0, 0.0)...)
end

# Expected values: the parabola with the slopes 1 and 0 at the ends of the band
function test_smooth_current_limit(unit)
    I_max, b = get_ImaxF(PSY.get_converter(unit)), 1e-3
    size(r) = abs(limited_current(unit, r * I_max * cis(0.3))) / I_max
    slope(r) = PSID.ForwardDiff.derivative(size, r)
    for (r, limited, expected_slope) in (
        (0.5, 0.5, 1.0),
        (1 - 1.001b, 1 - 1.001b, 1.0),
        (1 - b / 2, 1 - 9b / 16, 0.75),
        (1.0, 1 - b / 4, 0.5),
        (1 + b / 2, 1 - b / 16, 0.25),
        (1 + 1.001b, 1.0, 0.0),
        (3.0, 1.0, 0.0),
    )
        @test size(r) ≈ limited atol = 1e-13
        @test slope(r) ≈ expected_slope atol = 1e-9
        @test angle(limited_current(unit, r * I_max * cis(0.3))) ≈ 0.3 atol = 1e-12
    end
    for r in (1 - b, 1 + b)
        @test slope(r * (1 - 1e-9)) ≈ slope(r * (1 + 1e-9)) atol = 1e-5
    end
    @test maximum(r -> min(r, 1.0) - size(r), range(0.99, 1.01; length = 2001)) ≈ b / 4 atol =
        1e-12
    return
end

# The Jacobians in the middle of the band, where the limit has the slope 0.5
function test_jacobians_in_the_band(sys)
    for (model, _) in GFM_SOLVERS
        sim = gfm_simulation(sys; model)
        x = PSID.get_initial_conditions(sim)
        free = forward_diff_jacobian(sim, x)
        device = PSID.get_device(only(PSID.get_dynamic_injectors(sim.inputs)))
        PSY.get_converter(device).ImaxF = abs(GFM_START.I)
        test_jacobians(sim; distances = (0.0, 1e-6, 1e-5))
        J = forward_diff_jacobian(sim, x)
        @test !isapprox(J, free; rtol = 1e-3)
        f = ResidualModel(sim.inputs, x, PSID.SimCache)
        rates(x) = (out = similar(x); f(out, zero(x), x, nothing, 0.0); out)
        differences = mapreduce(hcat, eachindex(x)) do n
            dx = 1e-7 .* (eachindex(x) .== n)
            return (rates(x .+ dx) .- rates(x .- dx)) ./ 2e-7
        end
        @test J ≈ differences rtol = 1e-6
    end
    return
end

# Start of the device alone, without the messages of the build
function gfm_device_start(sys)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
    device = only(PSID.get_dynamic_injectors(inputs))
    return PSID.initialize_dynamic_device!(
        device,
        get_component(ThermalStandard, sys, GFM),
        PSID.get_operating_point(inputs),
        zeros(PSID.get_inner_vars_count(PSID.get_device(device))),
    )
end

# `build_case(ImaxF)` gives a system with the start `GFM_START`
function test_start_at_the_smooth_limit(build_case)
    current, b = abs(GFM_START.I), 1e-3
    free = gfm_simulation(build_case(0.0))
    below = gfm_simulation(build_case(current / (1 - b) + 1e-6))
    @test below.x0_init == free.x0_init
    @test gfm_start_residual(below) < 1e-9
    for ImaxF in (current / (1 - b) - 1e-6, current, current / (1 + b))
        @test_throws "which is 0.999 of `ImaxF`" gfm_device_start(build_case(ImaxF))
    end
    return
end

"""
After the trip of the other unit, the current falls through the limit. `cases` has the values of
`(ImaxF, load)`, and each one runs with two trip times, because one run can pass by chance.
"""
function test_current_leaves_the_limit(add_unit!, cases; kwargs...)
    for (ImaxF, load) in cases, time in (0.1, 0.107)
        results = map(GFM_SOLVERS) do (model, solver)
            sys = island_case(
                (sys, unit; droops...) ->
                    add_unit!(sys, unit; ImaxF, kwargs..., droops...),
            )
            consumer = only(get_components(StandardLoad, sys))
            PSY.set_impedance_active_power!(consumer, load * u"CU")
            return run_gfm(
                sys,
                GeneratorTrip(time, gfm_unit(sys, GFM_1));
                model,
                solver,
                tspan = (0.0, 0.5),
                tolerances = (abstol = 1e-6, reltol = 1e-6),
            )
        end
        for res in results
            ts, I_R = get_real_current_series(res, GFM; unique_timestamps = false)
            I_I = last(get_imaginary_current_series(res, GFM; unique_timestamps = false))
            I = hypot.(I_R, I_I)
            # The second point at the time of the trip is after it.
            @test I[findlast(≈(time), ts)] ≈ ImaxF rtol = 1e-9
            @test last(I) < 0.999 * ImaxF
        end
        a, b = map(gfm_series, results)
        for s in (:P, :Q, :V, :I, :ω)
            # The tolerance of the runs gives up to 1.4e-4. At 1e-8 the difference is 1e-6.
            @test maximum(abs, a[s] .- b[s]) < 3e-4
        end
    end
    return
end

# The two power controls `outer` with VoltageModeControl and an LCLFilter
function detailed_case(outer; estimator = no_pll(), kwargs...)
    function add_inverter!(sys, generator)
        inverter = DynamicInverter(;
            name = get_name(generator),
            frequency_ref = 60.0,
            base_power = get_base_power(generator),
            converter = converter_high_power(),
            outer...,
            inner_control = inner_control(),
            dc_source = dc_source_lv(),
            reference_frame_rotation = estimator,
            filter = filt(),
        )
        return add_component!(sys, inverter, generator)
    end
    return infinite_bus_case(add_inverter!; kwargs...)
end

function detailed_series(res)
    return (
        P = last(get_activepower_series(res, GFM)),
        Q = last(get_reactivepower_series(res, GFM)),
        V = last(get_voltage_magnitude_series(res, 102)),
        ω = last(get_frequency_series(res, GFM)),
    )
end
