"""
Test the `DynamicExponentialLoad`: its characteristics, its transfer functions, and its response to
a voltage step and to faults.

The reference is a separate solution of a load behind a reactance to an infinite bus, from the
equations of the documentation, with a search for the voltage at each step.
"""

using OrdinaryDiffEqRosenbrock: Rodas5P

const LOAD_X = 0.2
const LOAD_LIMIT = 0.7
const LOAD_FAULT = (on = 0.1, off = 0.3)
const LOAD_DATA = (a = 0.4, b = 1.2, alpha = 1.6, beta = 2.5, T_p = 0.3, T_q = 0.2)

# The base of the model is not that of the static load, to test the change of base.
exponential_load(static; base_power = 50.0, data...) = PSY.DynamicExponentialLoad(;
    name = get_name(static),
    LOAD_DATA...,
    data...,
    base_power,
)

# Loads of `power` per unit at the end of a reactance of 0.2 pu from an infinite bus
function exponential_case(models...; power = 0.8 + 0.3im)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "OMIB.raw"))
    remove_component!(sys, only(get_components(ThermalStandard, sys)))
    add_source_to_ref(sys, LOAD_X / 2)
    PSY.set_x!(only(get_components(Line, sys)), LOAD_X / 2 * u"SU")
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 101), 1.0)
    bus = PSY.get_bus(sys, 102)
    PSY.set_bustype!(bus, ACBusTypes.PQ)
    for (n, model) in enumerate(models)
        load = PowerLoad(;
            name = "load-$n",
            available = true,
            bus,
            active_power = real(power) / length(models),
            reactive_power = imag(power) / length(models),
            base_power = 100.0,
            max_active_power = 1.0,
            max_reactive_power = 1.0,
            input_basis = u"CU",
        )
        add_component!(sys, load)
        # With `add_component!`, the model takes the base of the static load.
        PSY.set_dynamic_injector!(load, model(load))
    end
    return sys
end

function exponential_simulation(
    sys,
    perturbations = PSID.Perturbation[];
    model = MassMatrixModel,
    t_end = 1.0,
    kwargs...,
)
    sim = Simulation(model, sys, mktempdir(), (0.0, t_end), perturbations; kwargs...)
    @test sim.status == PSID.BUILT
    return sim
end

############################ Separate solution, on the system base ##########################

# Transient characteristic at the voltage `v`, in per unit of the start. The static one is `v^n`.
exponential_curve(v, exponent) =
    v >= LOAD_LIMIT ? v^exponent : LOAD_LIMIT^exponent * (v / LOAD_LIMIT)^2

"""
Voltage of the bus with the recovery factors `x`, behind the reactance from the source `E` and with
a fault of conductance `G`. It is the solution near `V0`, from a bisection.
"""
function exponential_voltage(x, S0, V0, E, G, p)
    function balance(V)
        P = real(S0) * x[1] * exponential_curve(V / V0, p.alpha)
        Q = imag(S0) * x[2] * exponential_curve(V / V0, p.beta)
        # |E| = |V + jX I| with the voltage of the bus as the reference
        I = complex(P, -Q) / V + G * V
        return abs(V + im * LOAD_X * I) - E
    end
    low, high = 1e-9, 2.0
    for _ in 1:60
        middle = (low + high) / 2
        low, high = balance(middle) > 0 ? (low, middle) : (middle, high)
    end
    return (low + high) / 2
end

function exponential_rates(x, S0, V0, E, G, p)
    v = exponential_voltage(x, S0, V0, E, G, p) / V0
    return [
        (v^p.a - x[1] * exponential_curve(v, p.alpha)) / p.T_p,
        (v^p.b - x[2] * exponential_curve(v, p.beta)) / p.T_q,
    ]
end

# Recovery factors and voltages at 101 points until `t_end`, with `E` and `G` as functions of the
# time
function exponential_solution(S0, V0, E, G, p; h = 5e-4, t_end = 1.0)
    x = [1.0, 1.0]
    states, voltages = [x], [V0]
    dt = t_end / 100
    for k in 1:100
        e, g = E(dt * (k - 0.5)), G(dt * (k - 0.5))
        rates(x) = exponential_rates(x, S0, V0, e, g, p)
        for _ in 1:round(Int, dt / h)
            k1 = rates(x)
            k2 = rates(x + h / 2 * k1)
            k3 = rates(x + h / 2 * k2)
            k4 = rates(x + h * k3)
            x = x + h / 6 * (k1 + 2k2 + 2k3 + k4)
        end
        push!(states, x)
        push!(voltages, exponential_voltage(x, S0, V0, e, g, p))
    end
    return states, voltages
end

######################################### Tests ############################################

@testset "The dynamic exponential load starts at rest" begin
    for model in (MassMatrixModel, ResidualModel), base_power in (50.0, 100.0)
        sys = exponential_case(load -> exponential_load(load; base_power))
        sim = exponential_simulation(sys; model)
        wrapper = PSID.get_dynamic_wrapper(sim.inputs, "load-1")
        @test sim.x0_init[PSID.get_ix_range(wrapper)] == [1.0, 1.0]
        @test PSID.get_P_ref(wrapper) ≈ 0.8 * 100.0 / base_power
        @test PSID.get_Q_ref(wrapper) ≈ 0.3 * 100.0 / base_power
        residual = similar(sim.x0_init)
        PSID.ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)(
            residual,
            zero(residual),
            sim.x0_init,
            nothing,
            0.0,
        )
        @test maximum(abs, residual) < 1e-9
        mass = PSID.get_mass_matrix(sim.inputs)
        ix = PSID.get_ix_range(wrapper)
        @test [mass[i, i] for i in ix] == [LOAD_DATA.T_p, LOAD_DATA.T_q]
    end
end

@testset "The dynamic exponential load has the transfer functions of its paper" begin
    # The reference of the second load moves the voltage.
    sys = exponential_case(
        exponential_load,
        load -> exponential_load(load; a = 2.0, alpha = 2.0, b = 2.0, beta = 2.0),
    )
    bus = get_name(PSY.get_bus(sys, 102))
    model = linearize(
        exponential_simulation(sys);
        inputs = [ControlInput("load-2", :P_ref)],
        outputs = [
            ControlOutput("load-1", :P),
            ControlOutput("load-1", :Q),
            ControlOutput(bus, :Vm),
        ],
    )
    V0 = last(get_operating_point(model).y)
    p = LOAD_DATA
    for s in im .* [0.0, 0.1, 1.0, 10.0, 100.0]
        ΔP, ΔQ, ΔV =
            get_output_matrix(model) *
            ((s * LinearAlgebra.I - get_state_matrix(model)) \ get_input_matrix(model)) +
            get_feedthrough_matrix(model)
        # The outputs are the power into the network.
        @test -ΔP / ΔV ≈ 0.4 / V0 * (p.a + p.alpha * s * p.T_p) / (1 + s * p.T_p) atol =
            1e-6
        @test -ΔQ / ΔV ≈ 0.15 / V0 * (p.b + p.beta * s * p.T_q) / (1 + s * p.T_q) atol =
            1e-6
    end
end

@testset "The dynamic exponential load is a constant impedance at low voltage" begin
    sys = exponential_case(exponential_load)
    sim = exponential_simulation(sys)
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, "load-1")
    V0 = PSID.get_V_ref(wrapper)
    # Current into the network and derivatives of the states times the time constants
    function evaluate(v, x)
        T = promote_type(eltype(v), eltype(x))
        Ir, Ii, rates = zeros(T, 1), zeros(T, 1), zeros(T, 2)
        PSID.device!(
            T.(x),
            rates,
            T(v[1]),
            T(v[2]),
            Ir,
            Ii,
            ones(T, 1),
            T[],
            wrapper,
            nothing,
            0.0,
        )
        return [Ir; Ii; rates]
    end
    x = [0.9, 1.1]
    direction = [0.6, 0.8]
    admittance(v) = evaluate(v * V0 * direction, x)[1:2] / v
    @test admittance(0.3) ≈ admittance(0.69) rtol = 1e-12
    @test !isapprox(admittance(0.8), admittance(0.71); rtol = 1e-3)
    # The current and the rates are continuous at the limit.
    below, above = (evaluate((LOAD_LIMIT + d) * V0 * direction, x) for d in (-1e-9, 1e-9))
    @test below ≈ above atol = 1e-7
    # A bolted fault has no current and no NaN.
    @test evaluate([0.0, 0.0], x) == zeros(4)
    jacobian = PSID.ForwardDiff.jacobian(z -> evaluate(z[1:2], z[3:4]), [0.0, 0.0, x...])
    @test all(isfinite, jacobian)
    @test jacobian[1:2, 1:2] * direction ≈ admittance(0.3) / V0 rtol = 1e-12
    # At the end of the recovery, the power is that of the static characteristic.
    p = LOAD_DATA
    for v in (0.9, 0.2, 1e-3)
        rest = [
            v^p.a / exponential_curve(v, p.alpha),
            v^p.b / exponential_curve(v, p.beta),
        ]
        values = evaluate(v * V0 * direction, rest)
        @test values[3:4] ≈ [0.0, 0.0] atol = 1e-15
        S = -v * V0 * complex(direction...) * conj(complex(values[1:2]...))
        @test S ≈ 0.8 * v^p.a + 0.3im * v^p.b rtol = 1e-12
    end
end

@testset "The dynamic exponential load at zero voltage, a = $a" for a in
                                                                    (-1.0, 0.0, 0.4, 2.0)
    sys = exponential_case(load -> exponential_load(load; a, b = a))
    wrapper = PSID.get_dynamic_wrapper(exponential_simulation(sys).inputs, "load-1")
    function rates(v)
        output = zeros(eltype(v), 2)
        zero_current() = zeros(eltype(v), 1)
        x, empty = ones(eltype(v), 2), eltype(v)[]
        currents = zero_current(), zero_current()
        PSID.device!(x, output, v..., currents..., empty, empty, wrapper, nothing, 0.0)
        return output
    end
    @test rates([0.0, 0.0]) == [0.0, 0.0]
    @test all(isfinite, PSID.ForwardDiff.jacobian(rates, [0.0, 0.0]))
end

# A load of constant power behind 0.2 pu has no static solution at a source voltage of 0.65 pu. The
# load then collapses at the speed of its recovery.
@testset "The dynamic exponential load follows a slow collapse, E = $E" for (E, V_end) in (
    (0.75, 0.611),
    (0.70, 0.541),
    (0.65, 0.470),
)
    data = (a = 0.0, b = 0.0, alpha = 2.0, beta = 2.0, T_p = 60.0, T_q = 60.0)
    for (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))
        sys = exponential_case(load -> exponential_load(load; data...))
        source = only(get_components(Source, sys))
        change = SourceBusVoltageChange(6.0, source, :V_ref, E)
        sim = exponential_simulation(sys, change; model, t_end = 600.0)
        E0 = PSID.get_V_ref(only(PSID.get_static_injectors(sim.inputs)))
        V0 = PSID.get_V_ref(PSID.get_dynamic_wrapper(sim.inputs, "load-1"))
        states, voltages = exponential_solution(
            0.8 + 0.3im,
            V0,
            t -> t > 6.0 ? E : E0,
            t -> 0.0,
            data;
            h = 0.5,
            t_end = 600.0,
        )
        @test last(voltages) ≈ V_end atol = 2e-3
        @test execute!(sim, solver; abstol = 1e-10, reltol = 1e-10) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        _, x_p = get_state_series(results, ("load-1", :x_p); dt = 6.0)
        @test maximum(abs, x_p - first.(states)) < 1e-6
        _, V = get_voltage_magnitude_series(results, 102; dt = 6.0)
        @test maximum(abs, V - voltages) < 1e-6
    end
end

# Data, voltage of the source after 0.1 s, resistance of the fault, and lowest voltage
const EXPONENTIAL_CASES = (
    ((;), 0.9, Inf, (0.7, 0.95)),
    ((;), 1.0, 0.1, (0.2, 0.6)),
    # Constant power that recovers from a constant impedance
    ((a = 0.0, alpha = 2.0, b = 0.0, beta = 2.0), 1.0, 0.1, (0.2, 0.6)),
    ((;), 1.0, 1e-4, (0.0, 0.01)),
)

@testset "Response of the dynamic exponential load, E = $E, r = $r, $data" for (
    data,
    E,
    r,
    range,
) in EXPONENTIAL_CASES
    p = merge(LOAD_DATA, data)
    for (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))
        sys = exponential_case(load -> exponential_load(load; data...))
        source = only(get_components(Source, sys))
        sim = exponential_simulation(sys; model)
        E0 = PSID.get_V_ref(only(PSID.get_static_injectors(sim.inputs)))
        V0 = PSID.get_V_ref(PSID.get_dynamic_wrapper(sim.inputs, "load-1"))
        change = if isfinite(r)
            BusFault(LOAD_FAULT.on, LOAD_FAULT.off, 102; r)
        else
            SourceBusVoltageChange(LOAD_FAULT.on, source, :V_ref, E * E0)
        end
        sim = exponential_simulation(sys, change; model)
        states, voltages = exponential_solution(
            0.8 + 0.3im,
            V0,
            t -> t > LOAD_FAULT.on ? E * E0 : E0,
            t -> LOAD_FAULT.on < t < LOAD_FAULT.off ? 1 / r : 0.0,
            p,
        )
        @test range[1] < minimum(voltages) < range[2]
        @test execute!(sim, solver; abstol = 1e-10, reltol = 1e-10) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        for (n, state) in enumerate((:x_p, :x_q))
            _, x = get_state_series(results, ("load-1", state); dt = 0.01)
            @test maximum(abs, x - getindex.(states, n)) < 1e-6
        end
        # At an event, the results have the voltage before it.
        _, V = get_voltage_magnitude_series(results, 102; dt = 0.01)
        @test maximum(abs, V - voltages) < 1e-6
    end
end

@testset "A dynamic exponential load without time constants is a static load" begin
    data = (T_p = 0.0, T_q = 0.0)
    fault = BusFault(LOAD_FAULT.on, LOAD_FAULT.off, 102; r = 0.2)
    for (model, solver) in ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))
        sys = exponential_case(load -> exponential_load(load; data...))
        sim = exponential_simulation(sys, fault; model)
        V0 = PSID.get_V_ref(PSID.get_dynamic_wrapper(sim.inputs, "load-1"))
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        v = last(get_voltage_magnitude_series(results, 102; dt = 0.01)) ./ V0
        P = last(get_activepower_series(results, "load-1"; dt = 0.01))
        @test minimum(v) < LOAD_LIMIT
        @test P ≈ -0.8 .* v .^ LOAD_DATA.a atol = 1e-6
    end
end

@testset "The dynamic exponential load follows the rules of the dynamic loads" begin
    sys = exponential_case(exponential_load)
    load = only(get_components(PowerLoad, sys))
    for change in (LoadTrip(0.1, load), LoadChange(0.1, load, :P_ref_power, 0.2))
        folder = mktempdir()
        sim = Simulation(
            MassMatrixModel,
            sys,
            folder,
            (0.0, 1.0),
            change;
            console_level = Logging.AboveMaxLevel,
        )
        @test sim.status == PSID.BUILD_FAILED
        log = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test occursin("load-1 has a dynamic model", log)
    end
    @test_throws "load-1 has the dynamic model DynamicExponentialLoad" Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0);
        use_constant_power_loads_in_pf = false,
    )
    # The references change the power of the load.
    change = ControlReferenceChange(0.1, PSY.get_dynamic_injector(load), :P_ref, 0.8)
    sim = exponential_simulation(sys, change)
    @test execute!(sim, Rodas5P(); abstol = 1e-9, reltol = 1e-9) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    v = last(last(get_voltage_magnitude_series(results, 102)))
    V0 = PSID.get_V_ref(PSID.get_dynamic_wrapper(sim.inputs, "load-1"))
    x_p = last(last(get_state_series(results, ("load-1", :x_p))))
    P = last(last(get_activepower_series(results, "load-1")))
    # The base of the model is 50 MVA.
    @test P ≈ -0.4 * x_p * (v / V0)^LOAD_DATA.alpha atol = 1e-8
end
