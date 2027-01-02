# # Current Limiters of a Grid-Forming Inverter
#
# ## Introduction
#
# A grid-forming inverter holds its voltage, so a fault near it asks for a current of several
# times its rating. The semiconductors cannot carry it, and a current limiter must act. The
# choice of the limiter decides how the inverter behaves in the fault, and whether it returns to
# normal after it.
#
# This tutorial applies the same fault to one inverter with each current limiter of
# [`PowerSystems.jl`](https://sienna-platform.github.io/PowerSystems.jl/stable/). It follows the
# questions of the review of Baeckeland et al. [1]:
#
# 1. How large is the current without a limiter?
# 2. Which current does each limiter give in the fault?
# 3. Does the inverter return to normal after the fault?
# 4. How long can the fault last?
#
# The equations of the limiters are in [Output Current Limiters](@ref).
#
# ## Dependencies

using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using DataFrames
using OrdinaryDiffEq
using Plots

## Disable Logging to avoid excessive information
using Logging
Logging.disable_logging(Logging.Warn);

# !!! note
#     `PowerSystemCaseBuilder.jl` is a helper library that makes it easier to reproduce
#     examples in the documentation and tutorials. Normally you would pass your local files
#     to create the system data instead of calling the function [`PowerSystemCaseBuilder.build_system`](@extref).
#
# ## Build the system with each limiter
#
# The system has one droop inverter at bus 102, connected to an infinite bus by a line:

sys = build_system(PSIDTestSystems, "psid_test_droop_inverter")
only(get_components(DynamicInverter, sys))

# The type of the limiter is part of the type of the inverter, so each limiter needs a new
# [`PowerSystems.DynamicInverter`](@extref). This function builds it from the parts of the old one.
# It also changes three things in the case:
#
# - The inverter has 100 MVA and gives 50 MW. A generator gets a new base power only without its
#   dynamic model, so the old inverter goes out first.
# - The line has a reactance of 0.4 pu, which gives a weak grid with a short-circuit ratio of 2.5.
# - `kffv = 1` adds the measured voltage to the output of the current controller, so the current
#   follows its reference in a few milliseconds.

function build_case(limiter)
    sys = build_system(PSIDTestSystems, "psid_test_droop_inverter")
    for bus in get_components(ACBus, sys)
        set_voltage_setpoint!(bus, 1.0)
    end
    set_x!(only(get_components(Line, sys)), 0.4 * u"SU")
    old = only(get_components(DynamicInverter, sys))
    generator = get_component(StaticInjection, sys, get_name(old))
    remove_component!(sys, old)
    rebase_component!(generator, 100.0) # MVA
    set_active_power_setpoint!(generator, 0.5 * u"CU")
    set_kffv!(get_inner_control(old), 1.0)
    inverter = DynamicInverter(;
        name = get_name(old),
        frequency_ref = get_frequency_ref(old),
        converter = get_converter(old),
        active_power_control = get_active_power_control(old),
        reactive_power_control = get_reactive_power_control(old),
        inner_control = get_inner_control(old),
        dc_source = get_dc_source(old),
        reference_frame_rotation = FixedFrequency(),
        filter = get_filter(old),
        current_limitation = limiter,
    )
    add_component!(sys, inverter, generator)
    return sys
end;

# If the base power stays the same, [`PowerSystems.replace_dynamic_injector!`](@extref) does this
# change in one call.
#
# All the limiters get the same limit of 1.2 pu:

I_max = 1.2
limiters = [
    "None" => nothing,
    "Instantaneous" => InstantaneousOutputCurrentLimiter(;
        Id_max = I_max / sqrt(2),
        Iq_max = I_max / sqrt(2),
    ),
    "Magnitude" => MagnitudeOutputCurrentLimiter(; I_max),
    "Priority, 0°" => PriorityOutputCurrentLimiter(; I_max, phi_I = 0.0),
    "Priority, -45°" => PriorityOutputCurrentLimiter(; I_max, phi_I = -π / 4),
    "Saturation" => SaturationOutputCurrentLimiter(; I_max, kw = 0.2),
    "Hybrid" => HybridOutputCurrentLimiter(; I_max, rv = 0.1, lv = 0.3),
];

# ## Run the same fault with each limiter
#
# The fault is at the bus of the inverter. It starts at 0.1 s and lasts 150 ms:

t_fault = 0.1
t_clear = 0.25
fault(duration) = BusFault(t_fault, t_fault + duration, 102; r = 0.1)

function run_fault(limiter)
    sim = Simulation(
        MassMatrixModel,
        build_case(limiter),
        mktempdir(),
        (0.0, 2.5),
        fault(t_clear - t_fault),
    )
    execute!(
        sim,
        Rodas5P();
        abstol = 1e-7,
        reltol = 1e-7,
        saveat = 1e-3,
        enable_progress_bar = false,
    )
    return read_results(sim)
end

labels = first.(limiters)
colors = Dict(labels .=> palette(:okabe_ito)[[8, 1, 2, 3, 7, 5, 6]])
results = Dict(label => run_fault(limiter) for (label, limiter) in limiters);

# We need the current of the converter in the ``dq`` frame of the inverter. The results have it in
# the frame of the network, so we turn it by the angle of the outer control:

inverter = "generator-102-1"
state(label, symbol) = last(get_state_series(results[label], (inverter, symbol)))
time_of(label) = first(get_state_series(results[label], (inverter, :θ_oc)))
voltage(label) = last(get_voltage_magnitude_series(results[label], 102))
function current(label)
    i_network = complex.(state(label, :ir_cnv), state(label, :ii_cnv))
    return i_network .* cis.(-state(label, :θ_oc))
end;

# ## The current without a limiter

plot(
    time_of("None"),
    abs.(current("None"));
    xlims = (0.05, 0.5),
    xlabel = "Time [s]",
    ylabel = "Converter current [pu]",
    label = "No limiter",
)
hline!([I_max]; label = "Limit of 1.2 pu", linestyle = :dash, color = :gray)

# The current has a peak of three times the rated one, and it is still 1.7 pu at the end of the
# fault. The controls return to normal without a problem, but a real converter would trip.
#
# ## The current in the fault
#
# This is the current of each limiter at the end of the fault, in the ``dq`` plane. The circle is
# the limit of 1.2 pu, and the square is the one of the instantaneous limiter:

end_of_fault(label) = findlast(<(t_clear - 1e-3), time_of(label))
circle = I_max .* cis.(range(0, 2π; length = 200))
corner = I_max / sqrt(2)
plot(
    real.(circle),
    imag.(circle);
    color = :gray,
    linestyle = :dash,
    label = "",
    aspect_ratio = :equal,
    xlabel = "d axis current [pu]",
    ylabel = "q axis current [pu]",
    legend = :outerright,
)
plot!(
    corner .* [1, 1, -1, -1, 1],
    corner .* [-1, 1, 1, -1, -1];
    color = :gray,
    linestyle = :dot,
    label = "",
)
for (label, markersize) in zip(labels[2:end], (11, 11, 6, 6, 6, 6))
    i = current(label)[end_of_fault(label)]
    scatter!([real(i)], [imag(i)]; label, markersize, color = colors[label])
end
plot!()

# The ``d`` axis is on the voltage reference, so a current on it gives active power, and a current
# below it gives reactive power:
#
# - **Instantaneous** limits each axis alone. Here both are at their limit, in a corner of the
#   square.
# - **Magnitude** and **saturation** keep the angle that the voltage controller asks for.
# - **Priority** sets the angle with `phi_I`, here 0° and -45°.
# - **Hybrid** also keeps the angle of the voltage controller. Its virtual impedance, which is
#   mostly a reactance, moves that angle towards reactive power.
#
# The table adds the peak of the current, and the voltage at the bus at the end of the fault:

function fault_row(label)
    k = end_of_fault(label)
    i = abs.(current(label))
    return (;
        Limiter = label,
        Peak = round(maximum(i); digits = 2),
        Current = round(i[k]; digits = 2),
        Voltage = round(voltage(label)[k]; digits = 2),
    )
end
DataFrame(fault_row.(labels))

# All the limiters hold the limit, but the peak is 2% to 11% above it: they limit the reference,
# and the current follows it with a small delay. So give `I_max` a margin to the rating of the
# converter.
#
# The voltage is different, although the current is the same. The hybrid limiter supports it
# best, and the priority on the ``d`` axis the least.
#
# ## The windup of the voltage controller
#
# A limiter cuts the current that the voltage controller asks for, so the voltage stays below its
# reference. The integrators of the controller add this error up during the whole fault:

plot(;
    xlabel = "Time [s]",
    ylabel = "Size of the integrators",
    legend = :outerright,
)
for label in labels[2:end]
    ξ = hypot.(state(label, :ξd_ic), state(label, :ξq_ic))
    plot!(
        time_of(label),
        ξ;
        label,
        color = colors[label],
        xlims = (0.0, 0.5),
        yscale = :log10,
    )
end
vline!([t_fault, t_clear]; color = :gray, linestyle = :dash, label = "")

# The instantaneous and the magnitude limiter have no anti-windup. At the end of
# the fault, their integrators are more than one hundred times their start value, and they do not
# return after it. The saturation and
# the hybrid limiter feed the cut part of the current back to the integrators, and the priority
# limiter stops them.
#
# ## After the fault

panels = map(labels) do label
    plot(
        time_of(label),
        abs.(current(label));
        title = label,
        titlefontsize = 9,
        xlims = (0.0, 1.5),
        ylims = (0.0, 3.0),
        label = "",
        color = colors[label],
    )
    vspan!([t_fault, t_clear]; color = :gray, alpha = 0.2, label = "")
    hline!([I_max]; linestyle = :dash, color = :gray, label = "")
end
plot(panels...; layout = (4, 2), size = (700, 800), plot_title = "Converter current [pu]")

# The gray band is the fault. Three inverters stay at their limit. This table has the end of
# the run, and the turns of the angle of the inverter against the infinite bus:

function recovery_row(label)
    θ = state(label, :θ_oc)
    i = abs.(current(label))
    return (;
        Limiter = label,
        Voltage = round(voltage(label)[end]; digits = 2),
        Current = round(i[end]; digits = 2),
        Turns = round((θ[end] - θ[1]) / 2π; digits = 2),
        Recovers = abs(i[end] - i[1]) < 0.01,
    )
end
DataFrame(recovery_row.(labels))

# - **Instantaneous and magnitude:** the inverter loses synchronism and keeps turning. The
#   magnitude limiter is the saturation limiter without the anti-windup, so its windup is the cause.
# - **Priority, 0°:** the inverter stops turning, but stays at its limit with a voltage of 1.5 pu.
#   This is a latch-up: the voltage controller keeps asking for more than the limit, and the
#   limiter keeps the angle of the current. Anti-windup alone does not prevent it.
# - **Priority, -45°:** the inverter returns to normal. Before that, its current goes in and out
#   of the limit many times. [Output Current Limiters](@ref) explains this oscillation.
# - **Saturation:** the inverter slips one turn, and then returns to normal.
# - **Hybrid:** the inverter returns to normal without a slip.
#
# A voltage of 1.5 pu would trip the protection, which is not in this model.
#
# ## The longest fault
#
# In a fault the inverter cannot give its power, so the droop raises its frequency and its angle
# moves away from the grid. [`critical_clearing_time`](@ref) finds the longest fault without a loss
# of synchronism. Without a limiter, the inverter is stable even for a fault of one second, so the
# search needs the limiters only:

function longest_fault(limiter)
    times = critical_clearing_time(
        fault,
        MassMatrixModel,
        build_case(limiter),
        Rodas5P(),
        (0.0, 2.5),
        (0.001, 1.0);
        abstol = 1e-7,
        reltol = 1e-7,
        enable_progress_bar = false,
    )
    return round(Int, 1000 * times.stable)
end
DataFrame(
    "Limiter" => labels[2:end],
    "Longest fault [ms]" => [longest_fault(limiter) for (_, limiter) in limiters[2:end]],
)

# The anti-windup gives the saturation limiter a much longer time than the magnitude limiter.
# A current with more reactive power gives a still longer time: compare the two angles of the
# priority limiter, and the hybrid limiter with the saturation limiter. The review [1] reports the
# same effect.
#
# ## Which limiter to use
#
# | Limiter       | In the fault                            | After the fault                          | Use it                                          |
# |:------------- |:--------------------------------------- |:---------------------------------------- |:----------------------------------------------- |
# | Instantaneous | Can change the angle of the current     | Windup, loses synchronism                | To show the effect of a simple limit            |
# | Magnitude     | Keeps the angle of the current          | Windup, loses synchronism                | To show the effect of a limit without anti-windup |
# | Priority      | Fixed angle, as some grid codes ask     | Depends on `phi_I`, can stay at its limit | If the angle of the fault current is given       |
# | Saturation    | Acts as a resistance                    | Returns, can slip a turn                 | If the controller has a simple anti-windup      |
# | Hybrid        | Acts as a virtual impedance             | Returns, with the longest clearing time  | As a start for a new design                     |
#
# These results are for one inverter, one fault and one set of gains. Another `kw`, `rv`, `lv`,
# `phi_I`, power or grid changes them, so run the same steps with your own data.
#
# The review [1] also has limiters that lower the voltage reference or the power set point, such
# as a virtual impedance that starts above a current threshold. `PowerSimulationsDynamics.jl` does
# not have them. The `rv` and `lv` of [`PowerSystems.VoltageModeControl`](@extref) are a virtual
# impedance that is always on, and not a limiter.
#
# ## Reference
#
# 1. N. Baeckeland, D. Chatterjee, M. Lu, B. Johnson and G.-S. Seo, "Overcurrent Limiting in
#    Grid-Forming Inverters: A Comprehensive Review and Discussion", *IEEE Transactions on Power
#    Electronics*, 2024, [doi:10.1109/TPEL.2024.3430316](https://doi.org/10.1109/TPEL.2024.3430316).
