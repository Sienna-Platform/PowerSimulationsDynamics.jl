# Exciters written from their block diagrams, without the blocks of the package

const DC_UNIT = "generator-102-1"
# Operating point of the unit alone
const DC_VT0 = 1.020000000354169
const DC_EFD0 = 1.6473033143403975
const AVR_IFD0 = 1.6473033143403975

# Quadratic saturation of an exciter or a machine
dc_saturation(avr, Vf) =
    if Vf > avr.saturation_coeffs[1]
        avr.saturation_coeffs[2] * (Vf - avr.saturation_coeffs[1])^2
    else
        0.0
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

pulse(a, b, d) = t -> a <= t < b ? d : 0.0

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
        x0 = states[ix],
        mass = mass[PSID.get_ix_range(wrapper)][ix],
        V_ref = PSID.get_V_ref(wrapper),
    )
end

# Rates of the states `u` of the AVR, and its field voltage
function avr_rates(wrapper, ix, u, V_ref, Vt, Ifd)
    PSID.set_V_ref(wrapper, V_ref)
    n = length(PSID.get_ix_range(wrapper))
    device_states, output = zeros(eltype(u), n), zeros(eltype(u), n)
    device_states[ix] = u
    inner_vars = zeros(eltype(u), PSID.GEN_INNER_VARS_SIZE)
    inner_vars[PSID.VR_gen_var] = Vt
    inner_vars[PSID.Xad_Ifd_var] = Ifd
    PSID.mdl_avr_ode!(device_states, output, inner_vars, wrapper, nothing, 0.0)
    return output[ix], inner_vars[PSID.Vf_var]
end
