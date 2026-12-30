# Exciters written from their block diagrams, without the blocks of the package

const DC_UNIT = "generator-102-1"
# Operating point of the unit alone
const DC_VT0 = 1.020000000354169
const DC_EFD0 = 1.6473033143403975
const AVR_IFD0 = 1.6473033143403975

const DC_DATA = (
    Tr = 0.02,
    Ka = 50.0,
    Ta = 0.05,
    Vr_lim = (min = -6.0, max = 6.0),
    Ke = 1.0,
    Te = 0.5,
    Kf = 0.05,
    Tf = 1.0,
    switch = 0,
    E_sat = (1.5, 2.5),
    Se = (0.05, 0.3),
)

dc_ieeet1(; kwargs...) = PSY.IEEET1(; DC_DATA..., kwargs...)
dc_esdc1a(; kwargs...) = PSY.ESDC1A(; DC_DATA..., Tb = 1.0, Tc = 0.3, kwargs...)
dc_esdc2a(; kwargs...) = PSY.ESDC2A(; DC_DATA..., Tb = 1.0, Tc = 0.3, kwargs...)

# `lead_lag`: the model has the lead-lag block. `stop`: the field voltage stops at zero.
# `scaled`: the regulator limits follow the terminal voltage.
const DC_MODELS = (
    (name = "IEEET1", build = dc_ieeet1, lead_lag = false, stop = false, scaled = false),
    (name = "ESDC1A", build = dc_esdc1a, lead_lag = true, stop = true, scaled = false),
    (name = "ESDC2A", build = dc_esdc2a, lead_lag = true, stop = true, scaled = true),
)

dc_saturation(avr, Vf) =
    if Vf > avr.saturation_coeffs[1]
        avr.saturation_coeffs[2] * (Vf - avr.saturation_coeffs[1])^2
    else
        0.0
    end

# Input of the regulator of a DC exciter, before its gain
function dc_regulator_input(x, (avr, m, V_ref), t)
    V_in = V_ref(t) - x[1] - x[4] - avr.Kf / avr.Tf * x[3]
    return m.lead_lag ? x[5] + avr.Tc / avr.Tb * V_in : V_in
end

# States: measured voltage, regulator, field voltage, rate feedback, lead-lag
function dc_diagram!(du, x, p, t)
    avr, m, V_ref, Vt = p
    Vm, Vr, Vf, Vfb = x[1], x[2], x[3], x[4]
    V_F = Vfb + avr.Kf / avr.Tf * Vf
    if m.lead_lag
        du[5] = ((1 - avr.Tc / avr.Tb) * (V_ref(t) - Vm - V_F) - x[5]) / avr.Tb
    end
    du[1] = (Vt(t) - Vm) / avr.Tr
    # With Ta = 0, the limits set the regulator
    du[2] = iszero(avr.Ta) ? 0.0 : (avr.Ka * dc_regulator_input(x, p, t) - Vr) / avr.Ta
    du[3] = (Vr - avr.Ke * Vf - dc_saturation(avr, Vf)) / avr.Te
    du[4] = -V_F / avr.Tf
    return
end

function dc_limits!(x, p, t)
    avr, m, _, Vt = p
    scale = m.scaled ? Vt(t) : 1.0
    Vr = iszero(avr.Ta) ? avr.Ka * dc_regulator_input(x, p, t) : x[2]
    x[2] = clamp(Vr, scale * avr.Vr_lim.min, scale * avr.Vr_lim.max)
    m.stop && (x[3] = max(x[3], 0.0))
    return
end

# States: measured voltage, regulator, exciter voltage, rate feedback, lead-lag.
# Without the field current, because Kc = Kd = 0 in the PSS/E test data
function esac1a_diagram!(du, x, (avr, V_ref, Vt), t)
    A, B = avr.saturation_coeffs
    V_FE = avr.Ke * x[3] + B * (x[3] - A)^2
    V_F = x[4] + avr.Kf / avr.Tf * V_FE
    V_in = V_ref(t) - x[1] - V_F
    du[1] = (Vt(t) - x[1]) / avr.Tr
    du[2] = (avr.Ka * (x[5] + avr.Tc / avr.Tb * V_in) - x[2]) / avr.Ta
    du[3] = (x[2] - V_FE) / avr.Te
    du[4] = -V_F / avr.Tf
    du[5] = ((1 - avr.Tc / avr.Tb) * V_in - x[5]) / avr.Tb
    return
end

function esac1a_limits!(x, (avr,), t)
    x[2] = clamp(x[2], avr.Va_lim.min, avr.Va_lim.max)
    return
end

# States: field voltage, lead-lag
function sexs_diagram!(du, x, (avr, V_ref, Vt), t)
    V_in = V_ref(t) - Vt(t)
    du[1] = (avr.K * (x[2] + avr.Ta_Tb * V_in) - x[1]) / avr.Te
    du[2] = ((1 - avr.Ta_Tb) * V_in - x[2]) / avr.Tb
    return
end

sexs_limits!(x, (avr,), t) = (x[1] = clamp(x[1], avr.V_lim.min, avr.V_lim.max); return)

"""
Response of a diagram with hard non-windup limits, one column per entry of `times`. Small Euler
steps, and after each step `limits!` puts the states that are outside a limit on it.
"""
function hard_limit_response(diagram!, limits!, x0, p, times; steps = 500)
    x, du = copy(x0), zero(x0)
    columns = [copy(x)]
    for (a, b) in zip(times[1:(end - 1)], times[2:end])
        h = (b - a) / steps
        for k in 1:steps
            diagram!(du, x, p, a + (k - 1) * h)
            x .+= h .* du
            limits!(x, p, a + (k - 0.5) * h)
        end
        push!(columns, copy(x))
    end
    return reduce(hcat, columns)
end

"""
Times and states, one column per time, of a `block` with the start `x0` and the mass `mass`.
`rates!(du, u, t)` has inputs that are constant between the `edges`.
"""
function block_response(rates!, block, edges; saveat = 0.05)
    x = copy(block.x0)
    times, states = [0.0], [copy(x)]
    for (a, b) in zip(edges[1:(end - 1)], edges[2:end])
        fun = ODEFunction(
            (du, u, p, t) -> rates!(du, u, (a + b) / 2);
            mass_matrix = LinearAlgebra.Diagonal(block.mass),
        )
        solution = solve(
            ODEProblem(fun, x, (a, b)),
            Rodas5P();
            abstol = 1e-8,
            reltol = 1e-8,
            saveat = [t for t in 0.0:saveat:b if t > a + 1e-9],
            initializealg = BrownFullBasicInit(),
        )
        @test SciMLBase.successful_retcode(solution)
        append!(times, solution.t)
        append!(states, solution.u)
        x = solution.u[end]
    end
    return times, reduce(hcat, states)
end

pulse(a, b, d) = t -> a <= t < b ? d : 0.0

avr_state(avr, name) = findfirst(==(name), PSY.get_states(avr))

# The AVR of the unit alone, with the terminal voltage and the field current as inputs
function avr_block(avr; Vf0 = DC_EFD0)
    # A machine that has a field current
    sys = build_controls_case(; machine = machine_genrou(), avr = avr)
    inputs = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())
    wrapper = only(PSID.get_dynamic_injectors(inputs))
    ix = PSID.get_local_state_ix(wrapper, typeof(avr))
    inner_vars = zeros(PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.Vf_var] = Vf0
    inner_vars[PSID.VR_gen_var] = DC_VT0
    inner_vars[PSID.Xad_Ifd_var] = AVR_IFD0
    states = zeros(length(PSID.get_ix_range(wrapper)))
    static = only(get_components(ThermalStandard, sys))
    PSID.initialize_avr!(states, static, wrapper, inner_vars)
    mass = LinearAlgebra.diag(PSID.get_mass_matrix(inputs))
    return (
        wrapper = wrapper,
        ix = ix,
        x0 = local_values(states, ix),
        mass = local_mass(mass[PSID.get_ix_range(wrapper)], ix),
        V_ref = PSID.get_V_ref(wrapper),
    )
end

# Rates of the states `u` of the AVR, and its field voltage
function avr_rates(wrapper, ix, u, V_ref, Vt, Ifd)
    PSID.set_V_ref(wrapper, V_ref)
    n = length(PSID.get_ix_range(wrapper))
    device_states, output = zeros(eltype(u), n), zeros(eltype(u), n)
    PSID.LocalStates(device_states, ix) .= u
    inner_vars = zeros(eltype(u), PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.VR_gen_var] = Vt
    inner_vars[PSID.Xad_Ifd_var] = Ifd
    PSID.mdl_avr_ode!(device_states, output, inner_vars, wrapper, nothing, 0.0)
    return local_values(output, ix), inner_vars[PSID.Vf_var]
end

"""
Response of the block to changes of V_ref, of the terminal voltage and of the field current that
are constant between the `edges`. Returns the times, the states, one column per time, and the
field voltage. A sample at a change of the inputs is the one before it.
"""
function avr_block_response(
    block,
    edges;
    dV_ref = Returns(0.0),
    dVt = Returns(0.0),
    dIfd = Returns(0.0),
    saveat = 0.05,
)
    rates(u, t) = avr_rates(
        block.wrapper,
        block.ix,
        u,
        block.V_ref + dV_ref(t),
        DC_VT0 + dVt(t),
        AVR_IFD0 + dIfd(t),
    )
    rates!(du, u, t) = (du .= first(rates(u, t)); return)
    times, x = block_response(rates!, block, edges; saveat = saveat)
    Vf = [last(rates(x[:, k], t - 1e-9)) for (k, t) in enumerate(times)]
    return times, x, Vf
end
