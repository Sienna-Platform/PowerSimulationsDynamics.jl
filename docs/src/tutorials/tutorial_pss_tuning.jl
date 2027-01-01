# # Tuning a Power System Stabilizer
#
# ## Introduction
#
# This tutorial designs a power system stabilizer (PSS) with a linear model of the system, and
# checks the design with [`small_signal_analysis`](@ref) and with a nonlinear simulation.
#
# The system has 11 buses and two areas with two generators each, joined by a weak tie. The
# generators of one area swing against the other area with little damping, and no unit has a
# PSS. We use the case without changes and add one PSS. For the theory of small-signal
# stability, see [1].
#
# The steps are:
#
# 1. Find the mode with little damping, and the unit that can damp it best.
# 2. Get the transfer function from the PSS signal `:V_pss` to the speed `:ω` of that unit.
# 3. Compute the phase lead and the gain of the PSS from the residue of the mode.
# 4. Add the PSS and compare its damping with the prediction.
#
# ## Dependencies

using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using DataFrames
using LinearAlgebra
using OrdinaryDiffEq
using Plots

# !!! note
#     `PowerSystemCaseBuilder.jl` is a helper library that makes it easier to reproduce
#     examples in the documentation and tutorials. Normally you would pass your local files
#     to create the system data instead of calling the function [`PowerSystemCaseBuilder.build_system`](@extref).
#
# ## Find the mode with little damping

sys = build_system(PSIDSystems, "psid_11bus_andes")
sim = Simulation(ResidualModel, sys, mktempdir(), (0.0, 20.0))
sm = small_signal_analysis(sim);

# `get_damping(sm)` has one entry for each mode, with its damping ratio and the state that takes part
# the most in it. These are the modes with a damping ratio below 10%:

DataFrame(filter(mode -> mode.damping < 0.1, get_damping(sm)))

# The mode at 3.47 rad/s (0.55 Hz) has a damping ratio of only 1.8%. The mode shape shows which
# units move in it:

λ = argmin(mode -> mode.damping, get_damping(sm)).eigenvalue
mode = findfirst(==(λ), get_eigenvalues(sm))
summary_mode_shape(sm, mode)

# Units 3 and 4 move together, and units 1 and 2 move the other way with a small amplitude. So
# this is the mode between the two areas.
#
# ## Choose the unit
#
# [`linearize`](@ref) gives the linear model from the PSS signal of each unit to its speed. The
# units need no PSS for this, because `:V_pss` adds to the input of the exciter:

units = sort(collect(get_name.(get_components(DynamicGenerator, sys))))
model = linearize(
    sim;
    inputs = [ControlInput(unit, :V_pss) for unit in units],
    outputs = [ControlOutput(unit, :ω) for unit in units],
);

# With the right eigenvector ``v`` and the left eigenvector ``w`` of the mode, ``w v = 1``, the
# transfer function of a unit has the residue
#
# ```math
# R = (C v) (w B)
# ```
#
# If a PSS ``K(s)`` closes the loop from the speed to `:V_pss`, a small gain moves the
# eigenvalue by [2]
#
# ```math
# \Delta\lambda \approx R \, K(\lambda)
# ```
#
# So the unit with the largest residue needs the smallest gain:

modes = eigen(get_state_matrix(model))
k = argmin(abs.(modes.values .- λ))
v = modes.vectors[:, k]
w = transpose(inv(modes.vectors)[k, :])
residues = [
    (get_output_matrix(model)[i, :]' * v) * (w * get_input_matrix(model)[:, i]) for
    i in eachindex(units)
]
DataFrame(
    "Unit" => units,
    "Residue" => abs.(residues),
    "Angle [deg]" => rad2deg.(angle.(residues)),
)

# Unit 3 has the largest residue. The Bode plot of its transfer function has a peak at the mode:

unit_ix = argmax(abs.(residues))
unit = units[unit_ix]
R = residues[unit_ix]
ω = exp10.(range(-1, 2; length = 1000)) # rad/s
response = frequency_response(model, ω)[unit_ix, unit_ix, :]
plot(
    plot(ω, 20 .* log10.(abs.(response)); ylabel = "Gain [dB]"),
    plot(
        ω,
        rad2deg.(angle.(response));
        ylabel = "Phase [deg]",
        xlabel = "Frequency [rad/s]",
    );
    layout = (2, 1),
    xscale = :log10,
    legend = false,
)

# ## Compute the phase lead and the gain
#
# We use the [`PowerSystems.IEEEST`](@extref) model without its filter. Its transfer function has
# a gain, two equal lead stages and a washout:
#
# ```math
# K(s) = K_s \left(\frac{1 + s T_1}{1 + s T_2}\right)^2 \frac{s T_w}{1 + s T_w}
# ```
#
# To move the eigenvalue to the left without a change of its frequency, ``R K`` must have an
# angle of 180 degrees. The washout, with ``T_w = 2`` s, already gives some lead. The two lead
# stages give the rest:

ω_mode = imag(λ)
Tw = 2.0
washout(s) = s * Tw / (1 + s * Tw)
lead = π - angle(R) - angle(washout(im * ω_mode))
rad2deg(lead)

# This is 53 degrees for each stage, below 60 degrees, a common limit for one stage. With
# ``\alpha = T_2 / T_1``, a stage has its largest lead at the frequency
# ``1 / \sqrt{T_1 T_2}``. There ``\phi = \arctan(1 / \sqrt{\alpha}) - \arctan(\sqrt{\alpha})``,
# so ``\sin\phi = (1 - \alpha) / (1 + \alpha)`` and
#
# ```math
# \alpha = \frac{1 - \sin\phi}{1 + \sin\phi}
# ```
#
# With the largest lead at the frequency of the mode:

α = (1 - sin(lead / 2)) / (1 + sin(lead / 2))
T1 = 1 / (ω_mode * sqrt(α))
T2 = α * T1
(T1 = T1, T2 = T2)

# The gain comes from the size of the shift. For a damping ratio of 10%:

target = 0.10
shift = target * abs(λ) + real(λ)
stages(s) = ((1 + s * T1) / (1 + s * T2))^2 * washout(s)
Ks = shift / abs(R * stages(im * ω_mode))

# ## Predict the damping
#
# The estimate with the residue holds for small gains:

K(s) = Ks * stages(s)
damping(λ) = -100 * real(λ) / abs(λ) # in percent
λ_residue = λ + R * K(λ)
damping(λ_residue)

# The linear model also gives the exact eigenvalue with the PSS, as the solution of
# ``K(s) G(s) = 1``. We find it with the secant method, from the estimate:

G(s) =
    get_output_matrix(model)[unit_ix, :]' *
    ((s * I - get_state_matrix(model)) \ get_input_matrix(model)[:, unit_ix])
error_at(s) = K(s) * G(s) - 1
function secant(f, a, b)
    while abs(b - a) > 1e-10
        a, b = b, b - f(b) * (b - a) / (f(b) - f(a))
    end
    return b
end
λ_predicted = secant(error_at, λ_residue, λ_residue + 0.01)

#

damping(λ_predicted)

# The estimate gives 10.0% and the exact solution 10.7%. The difference is the effect of the gain
# on the shape of the mode, which the residue does not include.
#
# ## Add the stabilizer
#
# We replace the dynamic model of the unit with one that has the PSS. The input code 1 is the
# speed of the rotor:

pss = IEEEST(;
    input_code = 1,
    remote_bus_control = 0,
    A1 = 0.0,
    A2 = 0.0,
    A3 = 0.0,
    A4 = 0.0,
    A5 = 0.0,
    A6 = 0.0,
    T1 = T1,
    T2 = T2,
    T3 = T1,
    T4 = T2,
    T5 = Tw,
    T6 = Tw,
    Ks = Ks,
    Ls_lim = (-0.1, 0.1),
    Vcu = 0.0,
    Vcl = 0.0,
)

static_unit = get_component(ThermalStandard, sys, unit)
old_unit = get_dynamic_injector(static_unit)
new_unit = DynamicGenerator(;
    name = unit,
    frequency_ref = get_frequency_ref(old_unit),
    synchronous_machine_dynamics = get_synchronous_machine_dynamics(old_unit),
    shaft = get_shaft(old_unit),
    excitation_system_dynamics = get_excitation_system_dynamics(old_unit),
    turbine_governor_dynamics = get_turbine_governor_dynamics(old_unit),
    power_system_stabilizer_dynamics = pss,
    base_power = get_base_power(old_unit),
)

# We build the simulations before and after the change with the same small disturbance, a pulse
# of 0.02 per unit in the voltage reference of the unit for 0.2 s:

pulse = InputSignal(
    ControlInput(unit, :V_ref),
    t -> 1.0 <= t < 1.2 ? 0.02 : 0.0,
    [1.0, 1.2],
)
sim_without = Simulation(MassMatrixModel, deepcopy(sys), mktempdir(), (0.0, 20.0), pulse)
remove_component!(sys, old_unit)
add_component!(sys, new_unit, static_unit)
sim_with = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 20.0), pulse);

# ## Check the design with a small-signal analysis

sm_with = small_signal_analysis(Simulation(ResidualModel, sys, mktempdir(), (0.0, 20.0)))
λ_achieved = argmin(λ -> abs(λ - λ_predicted), get_eigenvalues(sm_with))
damping(λ_achieved)

# This is the 10.7% of the prediction. The other modes must not lose damping:

DataFrame(filter(mode -> mode.damping < 0.15, get_damping(sm_with)))

# The mode at 6.9 rad/s, between units 1 and 2, keeps its 8.6%, because the PSS is in the other
# area. The mode between units 3 and 4 goes from 8.4% to 13.7%. No oscillation has a damping
# ratio below 8.6% now.
#
# ## Check the design with a nonlinear simulation

function run_pulse(sim)
    execute!(
        sim,
        Rodas5P();
        abstol = 1e-9,
        reltol = 1e-9,
        saveat = 0.01,
        enable_progress_bar = false,
    )
    results = read_results(sim)
    t, ω_unit = get_state_series(results, (unit, :ω))
    _, ω_other = get_state_series(results, ("generator-1-1", :ω))
    return t, ω_unit .- ω_other
end

t, without_pss = run_pulse(sim_without)
t_with, with_pss = run_pulse(sim_with)
plot(t, without_pss; label = "Without PSS");
plot!(t_with, with_pss; label = "With PSS", xlabel = "Time [s]", ylabel = "ω3 - ω1 [pu]")

# To measure the damping, we take the swings between consecutive peaks. We start at 5 s, because
# the modes near 7 rad/s fall with a time constant of up to 1.7 s and must decay first. In a mode with the damping ratio ``\zeta``, each swing
# is smaller than the one before by the factor ``e^{-\pi \zeta / \sqrt{1 - \zeta^2}}``:

function measure_damping(t, x; from = 5.0, n_swings = 10)
    is_peak(i) = t[i] > from && (x[i] - x[i - 1]) * (x[i + 1] - x[i]) < 0
    peaks = filter(is_peak, 2:(length(x) - 1))
    swings = abs.(diff(x[peaks]))
    decrement = log(swings[1] / swings[1 + n_swings]) / n_swings
    return 100 * decrement / sqrt(π^2 + decrement^2)
end

DataFrame(
    "Case" => ["Without PSS", "With PSS"],
    "Predicted [%]" => [damping(λ), damping(λ_predicted)],
    "Small-signal analysis [%]" => [damping(λ), damping(λ_achieved)],
    "Nonlinear simulation [%]" =>
        [measure_damping(t, without_pss), measure_damping(t_with, with_pss)],
)

# The simulation gives 1.82% without the PSS and 10.66% with it, against predictions of 1.82% and
# 10.68%. With the start between 5 s and 7 s and 8 to 12 swings, the results stay between 1.80%
# and 1.82%, and between 10.4% and 10.9%.
#
# The design holds for this operating point and for small disturbances. Check other operating
# points, and a large disturbance, where the limits `Ls_lim` of the PSS act.
#
# ## References
#
# 1. P. Kundur, *Power System Stability and Control*, McGraw-Hill, 1994. Chapter 12 is about
#    small-signal stability.
# 2. F. L. Pagola, I. J. Pérez-Arriaga and G. C. Verghese, "On sensitivities, residues and
#    participations: applications to oscillatory stability analysis and control", *IEEE
#    Transactions on Power Systems*, vol. 4, no. 1, pp. 278-285, 1989.
