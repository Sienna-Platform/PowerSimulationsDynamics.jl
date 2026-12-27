"""
Test the `PriorityOutputCurrentLimiter`: its function, its start, and faults that take the current
reference of an inverter into the limit and out of it.

The reference is a separate solution of the droop inverter with a `VoltageModeControl`, from the
equations of the documentation for a band of zero, with Runge-Kutta steps. There the inverter is
free, limited, or moves along the limit with the average of the two sides.
"""

using OrdinaryDiffEqRosenbrock: Rodas5P

const PRIORITY_W0 = 2 * π * 60.0
const PRIORITY_X = 0.05
const PRIORITY_FAULT = (on = 0.05, off = 0.15)
# Parameters of `outer_control_droop`, `inner_control` and `filt`
const PRIORITY_DATA = (
    Rp = 0.05,
    ωz = 2 * π * 5.0,
    kq = 0.2,
    ωf = 1000.0,
    kpv = 0.59,
    kiv = 736.0,
    lv = 0.2,
    kpc = 1.27,
    kic = 14.3,
    kad = 0.2,
    ωad = 50.0,
    lf = 0.08,
    rf = 0.003,
    cf = 0.074,
    lg = 0.2,
    rg = 0.01,
)

priority_limiter(I_max, phi_I) = PriorityOutputCurrentLimiter(; I_max, phi_I)

# A droop inverter of 100 MVA behind a reactance of 0.05 pu to an infinite bus
function priority_case(current_limitation; P = 0.5)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "OMIB.raw"))
    add_source_to_ref(sys, PRIORITY_X / 2)
    PSY.set_x!(only(get_components(Line, sys)), PRIORITY_X / 2 * u"SU")
    foreach(bus -> PSY.set_voltage_setpoint!(bus, 1.0), get_components(ACBus, sys))
    generator = only(get_components(ThermalStandard, sys))
    PSY.set_active_power_setpoint!(generator, P * u"CU")
    inverter = PSY.DynamicInverter(;
        name = get_name(generator),
        frequency_ref = 60.0,
        converter = converter_high_power(),
        outer_control_droop()...,
        inner_control = inner_control(),
        dc_source = dc_source_lv(),
        reference_frame_rotation = no_pll(),
        filter = filt(),
        current_limitation,
    )
    add_component!(sys, inverter, generator)
    return sys
end

################### Separate solution. Complex numbers are `r + ji` or `d + jq` #############

# Current reference before the limit, voltage reference and frequency
function priority_reference(s, start, p)
    _, v, i_g, ξ, _, _, θ, P_m, Q_m = s
    ω = 1 + p.Rp * (start.P - real(P_m))
    to_dq = cis(-real(θ))
    v_ref = start.V + p.kq * (start.Q - real(Q_m)) - im * ω * p.lv * i_g * to_dq
    v_dq = v * to_dq
    return p.kpv * (v_ref - v_dq) + p.kiv * ξ + im * ω * p.cf * v_dq, v_ref, ω
end

# `λ` is the share of the limited current, and `1 - λ` that of the integrators
function priority_rates(s, start, p, λ, conductance)
    i, v, i_g, _, γ, φ, θ, P_m, Q_m = s
    i_free, v_ref, ω = priority_reference(s, start, p)
    i_ref = (1 - λ) * i_free + λ * start.I_max * cis(start.phi_I)
    to_dq = cis(-real(θ))
    i_dq, v_dq = i * to_dq, v * to_dq
    v_cnv =
        p.kpc * (i_ref - i_dq) + p.kic * γ + im * ω * p.lf * i_dq - p.kad * (v_dq - φ)
    y = 1 / (im * PRIORITY_X)
    v_bus = (i_g + y * start.E) / (y + conductance)
    S = v * conj(i_g)
    return (
        PRIORITY_W0 / p.lf * (v_cnv / to_dq - v - (p.rf + im * p.lf) * i),
        PRIORITY_W0 / p.cf * (i - i_g - im * p.cf * v),
        PRIORITY_W0 / p.lg * (v - v_bus - (p.rg + im * p.lg) * i_g),
        (1 - λ) * (v_ref - v_dq),
        i_ref - i_dq,
        p.ωad * (v_dq - φ),
        complex(PRIORITY_W0 * (ω - 1)),
        p.ωz * (real(S) - P_m),
        p.ωf * (imag(S) - Q_m),
    )
end

# States and references from the power `S` and the voltage `v_bus` at the bus
function priority_start(S, v_bus, limiter, p)
    i_g = conj(S / v_bus)
    v = v_bus + (p.rg + im * p.lg) * i_g
    i = i_g + im * p.cf * v
    v_cnv = v + (p.rf + im * p.lf) * i
    # The angle is that of the voltage behind the virtual reactance
    v_virtual = v + im * p.lv * i_g
    to_dq = cis(-angle(v_virtual))
    S_c = v * conj(i_g)
    s = (
        i,
        v,
        i_g,
        (i - im * p.cf * v) * to_dq / p.kiv,
        (v_cnv - im * p.lf * i) * to_dq / p.kic,
        v * to_dq,
        complex(angle(v_virtual)),
        complex(real(S_c)),
        complex(imag(S_c)),
    )
    return s,
    (;
        P = real(S_c),
        Q = imag(S_c),
        V = abs(v_virtual),
        E = v_bus - im * PRIORITY_X * i_g,
        I_max = get_I_max(limiter),
        phi_I = get_phi_I(limiter),
    )
end

function priority_step(s, h, rates)
    k1 = rates(s)
    k2 = rates(s .+ h / 2 .* k1)
    k3 = rates(s .+ h / 2 .* k2)
    k4 = rates(s .+ h .* k3)
    return s .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

"""
Solve the fault with the conductance `1 / r`. Return the states at each 1 ms, before an event at
that time, and the modes: `:free`, `:limited`, or `:slide` for a motion along the limit.
"""
function priority_solution(s, start, r, t_end; p = PRIORITY_DATA, h = 1e-5)
    excess(s) = abs2(first(priority_reference(s, start, p))) - start.I_max^2
    # Rates of the excess without the limit and with it
    function slopes(s, conductance)
        return map((0.0, 1.0)) do λ
            rates = priority_rates(s, start, p, λ, conductance)
            return PSID.ForwardDiff.derivative(e -> excess(s .+ e .* rates), 0.0)
        end
    end
    function share(s, mode, conductance)
        mode == :slide || return Float64(mode == :limited)
        free, limited = slopes(s, conductance)
        return clamp(free / (free - limited), 0.0, 1.0)
    end
    function has_left(s, mode, conductance)
        mode == :free && return excess(s) > 1e-11
        mode == :limited && return excess(s) < -1e-11
        free, limited = slopes(s, conductance)
        return free <= 0 || limited >= 0
    end
    function next_mode(s, mode, conductance)
        free, limited = slopes(s, conductance)
        mode == :slide && return free <= 0 ? :free : :limited
        return free > 0 && limited < 0 ? :slide : mode == :free ? :limited : :free
    end
    mode, modes, states = :free, [:free], [s]
    for k in 1:round(Int, t_end / 1e-3)
        t = (k - 1) * 1e-3
        is_faulted = PRIORITY_FAULT.on - 1e-9 < t < PRIORITY_FAULT.off - 1e-9
        conductance = is_faulted ? 1 / r : 0.0
        left = 1e-3
        while left > 1e-14
            step = min(h, left)
            advance(step) = priority_step(
                s,
                step,
                s -> priority_rates(s, start, p, share(s, mode, conductance), conductance),
            )
            is_change = has_left(advance(step), mode, conductance)
            if is_change
                # The step ends just after the change.
                low, high = 0.0, step
                for _ in 1:40
                    middle = (low + high) / 2
                    has_changed = has_left(advance(middle), mode, conductance)
                    low, high = has_changed ? (low, middle) : (middle, high)
                end
                step = high
            end
            s = advance(step)
            left -= step
            if is_change
                mode = next_mode(s, mode, conductance)
                push!(modes, mode)
            end
        end
        push!(states, s)
    end
    return states, modes
end

######################################### Tests ############################################

const PRIORITY_BAND = 0.001

@testset "The priority limiter sets the magnitude and the angle of the current" begin
    limit(limiter, I) = complex(PSID.limit_output_current(limiter, real(I), imag(I))...)
    I_max = 1.1
    for phi_I in (-π / 2, -0.4, 0.0, π / 3)
        limiter = priority_limiter(I_max, phi_I)
        limited = I_max * cis(phi_I)
        for direction in cis.(0.1:0.4:6.3)
            low = (1 - PRIORITY_BAND) * I_max * direction
            @test limit(limiter, 0.5 * low) === 0.5 * low
            @test limit(limiter, (1 - 1e-12) * low) === (1 - 1e-12) * low
            # The angle of the reference has no effect at the limit and above it.
            for magnitude in (I_max, 1.001 * I_max, 5.0 * I_max)
                @test limit(limiter, magnitude * direction) ≈ limited atol = 1e-12
            end
            for λ in (0.1, 0.5, 0.9)
                I = (1 - PRIORITY_BAND * (1 - λ)) * I_max * direction
                @test limit(limiter, I) ≈ (1 - λ) * I + λ * limited atol = 1e-12
            end
            # No jump at the two ends of the band
            for I in (low, I_max * direction)
                @test limit(limiter, (1 - 1e-9) * I) ≈ limit(limiter, (1 + 1e-9) * I) atol =
                    1e-5
            end
            magnitudes = range(0.998, 1.002; length = 101) .* I_max
            @test maximum(I -> abs(limit(limiter, I * direction)), magnitudes) <=
                  I_max * (1 + 4 * eps())
        end
    end
    gain(limiter, x) =
        PSID.ForwardDiff.jacobian(x -> [PSID.limit_output_current(limiter, x...)...], x)
    limiter = priority_limiter(1.0, -0.4)
    @test gain(limiter, [0.3, 0.4]) == [1.0 0.0; 0.0 1.0]
    @test gain(limiter, [0.0, 0.0]) == [1.0 0.0; 0.0 1.0]
    @test gain(limiter, [0.8, 0.8]) == zeros(2, 2)
    dual = PSID.ForwardDiff.Dual(0.8, 1.0)
    @test (@inferred PSID.limit_output_current(limiter, dual, 0.1)) isa Tuple
end

# Start of the separate solution from the operating point of `sim`
function priority_start(sim::Simulation, limiter, p)
    op = PSID.get_operating_point(sim.inputs)
    generator = get_component(ThermalStandard, sim.sys, "generator-102-1")
    V, θ = PSID.get_voltage(op, get_bus(generator))
    S = complex(PSID.get_power(op, generator)...)
    return priority_start(S, V * cis(θ), limiter, p)
end

@testset "The priority limiter stops the integrators of the voltage control" begin
    limiter = priority_limiter(1.1, -0.4)
    sim = Simulation(MassMatrixModel, priority_case(limiter), mktempdir(), (0.0, 1.0))
    ix = PSID.make_global_state_map(sim.inputs)["generator-102-1"]
    s, start = priority_start(sim, limiter, PRIORITY_DATA)
    model = PSID.MassMatrixModel(sim.inputs, sim.x0_init, PSID.SimCache)
    function rates(x)
        dx = similar(x)
        model(dx, x, nothing, 0.0)
        return dx
    end
    # Move the integrators, so the current reference has the magnitude `I` and a voltage error
    function state(I)
        x = copy(sim.x0_init)
        x[ix[:vr_filter]] -= 0.1
        moved = Base.setindex(s, complex(x[ix[:vr_filter]], x[ix[:vi_filter]]), 2)
        i_ref = first(priority_reference(moved, start, PRIORITY_DATA))
        ξ = s[4] + (I * cis(0.3) - i_ref) / PRIORITY_DATA.kiv
        x[ix[:ξd_ic]], x[ix[:ξq_ic]] = reim(ξ)
        return x, Base.setindex(moved, ξ, 4)
    end
    for (I, λ) in
        ((0.5, 0.0), (1.09, 0.0), (1.09945, 0.5), (1.09989, 0.9), (1.1, 1.0), (1.5, 1.0))
        x, moved = state(I)
        dx = rates(x)
        expected = priority_rates(moved, start, PRIORITY_DATA, λ, 0.0)
        @test complex(dx[ix[:ξd_ic]], dx[ix[:ξq_ic]]) ≈ expected[4] atol = 1e-6
        @test complex(dx[ix[:γd_ic]], dx[ix[:γq_ic]]) ≈ expected[5] atol = 1e-6
        λ == 1 && @test abs(complex(dx[ix[:ξd_ic]], dx[ix[:ξq_ic]])) < 1e-12
    end

    # The Jacobian in the band, against central differences
    x, _ = state(1.09945)
    J = zeros(length(x), length(x))
    PSID._get_jacobian(sim)(J, x)
    differences = mapreduce(hcat, eachindex(x)) do n
        dx = 1e-8 .* (eachindex(x) .== n)
        return (rates(x .+ dx) .- rates(x .- dx)) ./ 2e-8
    end
    @test J ≈ differences rtol = 1e-5
    integrators = [ix[:ξd_ic], ix[:ξq_ic]]
    @test maximum(abs, J[integrators, integrators]) > 1.0
    @test J[integrators, :] ≈ differences[integrators, :] rtol = 1e-5
end

# The integrators run slower in the band, so the start must be below it.
@testset "The build refuses a start at the limit of the priority limiter" begin
    free = Simulation(MassMatrixModel, priority_case(nothing), mktempdir(), (0.0, 1.0))
    states = read_initial_conditions(free)["generator-102-1"]
    current = hypot(states[:ir_cnv], states[:ii_cnv])
    @test current > 0.4
    function build(I_max)
        folder = mktempdir()
        sim = Simulation(
            MassMatrixModel,
            priority_case(priority_limiter(I_max, 0.0)),
            folder,
            (0.0, 1.0);
            console_level = Logging.AboveMaxLevel,
        )
        return sim.status, read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    end
    end_of_band = current / (1 - PRIORITY_BAND)
    for I_max in (0.4, current, current + 1e-5, end_of_band - 1e-8)
        status, log = build(I_max)
        @test status == PSID.BUILD_FAILED
        @test occursin("operating point of generator-102-1 is outside a limit", log)
        @test occursin("PriorityOutputCurrentLimiter = 0.", log)
    end
    @test first(build(end_of_band + 1e-8)) == PSID.BUILT
end

@testset "The priority limiter needs a filter with a capacitor voltage as a state" begin
    is_differential(value) =
        filter -> (PSY.get_ext(filter)["is_filter_differential"] = value)
    without_capacitor(filter) = PSY.set_cf!(filter, 0.0)
    magnitude = MagnitudeOutputCurrentLimiter(; I_max = 1.1)
    priority = priority_limiter(1.1, -0.4)
    for (limiter, change!, status) in (
        (priority, is_differential(0.0), PSID.BUILD_FAILED),
        (priority, is_differential(false), PSID.BUILD_FAILED),
        (priority, without_capacitor, PSID.BUILD_FAILED),
        (priority, is_differential(1.0), PSID.BUILT),
        (magnitude, is_differential(0.0), PSID.BUILT),
        (magnitude, without_capacitor, PSID.BUILT),
    )
        sys = priority_case(limiter)
        change!(PSY.get_filter(only(get_components(DynamicInverter, sys))))
        folder = mktempdir()
        console_level = Logging.AboveMaxLevel
        sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0); console_level)
        @test sim.status == status
        status == PSID.BUILT && continue
        log = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test occursin("PriorityOutputCurrentLimiter of generator-102-1 needs", log)
    end
end

@testset "The priority limiter has no effect below its limit" begin
    limited, free = map((priority_limiter(1.1, -0.4), nothing)) do limiter
        sys = priority_case(limiter)
        sims = [
            Simulation(model, sys, mktempdir(), (0.0, 1.0)) for
            model in (MassMatrixModel, ResidualModel)
        ]
        for sim in sims
            @test sim.status == PSID.BUILT
            residual = similar(sim.x0_init)
            PSID.ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)(
                residual,
                zero(residual),
                sim.x0_init,
                nothing,
                0.0,
            )
            @test maximum(abs, residual) < 1e-9
        end
        return linearize(
            first(sims);
            inputs = [ControlInput("generator-102-1", :P_ref)],
            outputs = [
                ControlOutput("generator-102-1", :P),
                ControlOutput("generator-102-1", :Q),
            ],
        )
    end
    for matrix in (:A, :B, :C, :D)
        @test getproperty(limited, matrix) ≈ getproperty(free, matrix) atol = 1e-10
    end
end

function run_priority_fault(
    model,
    solver;
    P,
    r,
    phi_I,
    kiv = PRIORITY_DATA.kiv,
    t_end = 0.5,
    kwargs...,
)
    sys = priority_case(priority_limiter(1.1, phi_I); P)
    inverter = only(get_components(DynamicInverter, sys))
    PSY.set_kiv!(PSY.get_inner_control(inverter), kiv)
    fault = BusFault(PRIORITY_FAULT.on, PRIORITY_FAULT.off, 102; r)
    sim = Simulation(model, sys, mktempdir(), (0.0, t_end), fault)
    @test execute!(sim, solver; kwargs...) == PSID.SIMULATION_FINALIZED
    return sim
end

const PRIORITY_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

# These faults pass the three modes, and a small change of the fault gives a small change of the
# result. The difference to the separate solution is in proportion to the band.
@testset "A fault into the limit, P = $P" for P in (0.3, 0.5)
    name = "generator-102-1"
    case = (; P, r = 0.2, phi_I = -0.4)
    for (model, solver) in PRIORITY_SOLVERS
        tolerances = (abstol = 1e-9, reltol = 1e-9)
        sim = run_priority_fault(model, solver; case..., tolerances..., saveat = 1e-3)
        s, start = priority_start(sim, priority_limiter(1.1, case.phi_I), PRIORITY_DATA)
        @test maximum(abs, priority_rates(s, start, PRIORITY_DATA, 0.0, 0.0)) < 1e-9
        states, modes = priority_solution(s, start, case.r, 0.5)
        @test issubset((:free, :slide, :limited), modes)
        results = read_results(sim)
        series(state) = last(get_state_series(results, (name, state)))
        for (k, pair) in ((1, (:ir_cnv, :ii_cnv)), (2, (:vr_filter, :vi_filter)))
            difference = abs.(complex.(series.(pair)...) .- getindex.(states, k))
            @test maximum(difference) < 0.01
            @test last(difference) < 1e-6
        end
    end
end

# If the integrators do not stop, the inverter stays at the limit after this fault.
@testset "The voltage returns to the start after a fault into the limit" begin
    for (model, solver) in PRIORITY_SOLVERS
        sim = run_priority_fault(
            model,
            solver;
            P = 0.5,
            r = 0.05,
            phi_I = -π / 2,
            t_end = 3.0,
        )
        voltage = last(get_voltage_magnitude_series(read_results(sim), 102))
        @test voltage[end] ≈ voltage[1] atol = 1e-4
    end
end

@testset "Both solvers finish faults into the limit, kiv = $kiv" for kiv in
                                                                     (10.0, 50.0, 736.0)
    for P in (0.3, 0.8), r in (0.02, 0.1), phi_I in (-π / 2, 0.0)
        for (model, solver) in PRIORITY_SOLVERS
            sim = run_priority_fault(
                model,
                solver;
                P,
                r,
                phi_I,
                kiv,
                abstol = 1e-8,
                reltol = 1e-8,
            )
            @test last(first(get_voltage_magnitude_series(read_results(sim), 102))) ≈ 0.5
        end
    end
end

# KLU works only with the entries of the prototype, and the band has more entries than its sides.
@testset "The sparse Jacobian has the entries of the band" begin
    runs = map((IDA(), IDA(; linear_solver = :KLU))) do solver
        sys = priority_case(priority_limiter(1.1, -0.4))
        step = ControlReferenceChange(
            0.1,
            only(get_components(DynamicInverter, sys)),
            :P_ref,
            1.4,
        )
        sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 0.5), step)
        @test execute!(sim, solver; abstol = 1e-9, reltol = 1e-9, saveat = 1e-3) ==
              PSID.SIMULATION_FINALIZED
        last(get_voltage_magnitude_series(read_results(sim), 102))
    end
    @test maximum(runs[1]) - minimum(runs[1]) > 0.01
    @test runs[1] ≈ runs[2] atol = 1e-6
end
