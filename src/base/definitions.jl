#=
Inner variables are used for keeping track of internal variables
of different dynamic devices. These are not states, since can be computed
algebraically using states and parameters, and are only used internally in each
component. In such case, it is possible to avoid creating dummy states that
must be added to the vector of states, by handling those as inner variables.
In some cases, depending on the complexity of the model, some inner vars are
also defined as states, but for the sake of generality are also added as inner
variables, since some models may not treat such variables as states.
=#

abstract type Perturbation end

"""
What a device or an island can do without other sources, from the strongest to the weakest:

  - `HOLDS_FREQUENCY`: it has a voltage with its own speed.
  - `UNKNOWN_ROLE`: the simulation cannot say, so it gives no message.
  - `FOLLOWS_VOLTAGE`: it is a source, and its current follows the voltage of the bus.
  - `NEEDS_SOURCE`: it has no voltage of its own.
"""
@enum IslandRole HOLDS_FREQUENCY UNKNOWN_ROLE FOLLOWS_VOLTAGE NEEDS_SOURCE

"""
Generator Inner Vars:
*  `τe_var` :: Electric torque
*  `τm_var` :: Mechanical torque
*  `Vf_var` :: Field voltage
*  `V_pss_var` :: Additional PSS voltage
*  `VR_gen_var` :: Real part of the terminal voltage
*  `VI_gen_var` :: Imaginary part of the terminal voltage
*  `ψd_var` :: Stator Flux (if defined) in the d-axis
*  `ψq_var` :: Stator Flux (if defined) in the q-axis
*  `Xad_Ifd_var` :: Field current
*  `Pe_var` :: Electric power at the terminals, per unit of the machine
*  `V_comp_var` :: Voltage compensation of the exciter
"""
@enum generator_inner_vars begin
    τe_var = 1
    τm_var = 2
    Vf_var = 3
    V_pss_var = 4
    VR_gen_var = 5
    VI_gen_var = 6
    ψd_var = 7
    ψq_var = 8
    Xad_Ifd_var = 9
    Pe_var = 10
    V_comp_var = 11
end

Base.to_index(ix::generator_inner_vars) = Int(ix)

"""
Inverter Inner Vars:
* `md_var` :: Modulation signal on the d-component
* `mq_var` :: Modulation signal on the q-component
* `Vdc_var` :: DC voltage supplied by the DC source
* `Vr_filter_var` :: Voltage seen in the capacitor of the filter in the R-component
* `Vi_filter_var` :: Voltage seen in the capacitor of the filter in the I-component
* `θ_freq_estimator_var` :: Angle estimated by the frequency estimator.
* `ω_freq_estimator_var` :: Frequency estimated by the frequency estimator.
* `V_oc_var` :: Control voltage reference in the d-axis supplied from the outer loop control to the inner loop (for Voltage Mode Control)
* `Id_oc_var` :: Control current reference in the d-axis supplied from the outer loop control to the inner loop (for Current Mode Control)
* `Iq_oc_var` :: Control current reference in the q-axis supplied from the outer loop control to the inner loop (for Current Mode Control)
* `Id_ic_var` :: Control current reference in the d-axis supplied from the inner loop control to the converter (for Generic Models)
* `Iq_ic_var` :: Control current reference in the q-axis supplied from the inner loop control to the converter (for Generic Models)
* `Ir_cnv_var` :: Control current reference in the R-axis supplied from the converter to the filter (for Generic Models)
* `Ii_cnv_var` :: Control current reference in the I-axis supplied from the converter to the filter (for Generic Models)
* `ω_oc_var` :: Control frequency supplied from the outer loop control the inner loop
* `θ_oc_var` :: Variation of the angle (PLL or VSM) of the inverter
* `Vr_inv_var` :: Real terminal voltage on the inverter
* `Vi_inv_var` :: Imaginary terminal voltage on the inverter
* `Vr_cnv_var` :: Voltage supplied from the converter in the R-component
* `Vi_cnv_var` :: Voltage supplied from the converter in the I-component
* `P_ES_var` :: Power supplied from the Energy Source side
"""
@enum inverter_inner_vars begin
    md_var = 1
    mq_var = 2
    Vdc_var = 3
    Vr_filter_var = 4
    Vi_filter_var = 5
    θ_freq_estimator_var = 6
    ω_freq_estimator_var = 7
    V_oc_var = 8
    Id_oc_var = 9
    Iq_oc_var = 10
    Id_ic_var = 11
    Iq_ic_var = 12
    Ir_cnv_var = 13
    Ii_cnv_var = 14
    Ir_filter_var = 15
    Ii_filter_var = 16
    Ir_inv_var = 17
    Ii_inv_var = 18
    ω_oc_var = 19
    θ_oc_var = 20
    Vr_inv_var = 21
    Vi_inv_var = 22
    Vr_cnv_var = 23
    Vi_cnv_var = 24
    P_ES_var = 25
end

Base.to_index(ix::inverter_inner_vars) = Int(ix)

@enum dq_ref begin
    d = 1
    q = 2
end

@enum RI_ref begin
    R = 1
    I = 2
end

Base.to_index(ix::dq_ref) = Int(ix)
Base.to_index(ix::RI_ref) = Int(ix)

const MAPPING_DICT = Dict{String, OrderedDict{Symbol, Int}}
const DEVICE_INTERNAL_MAPPING = Base.ImmutableDict{Int, Vector{Int}}

const GEN_INNER_VARS_SIZE = 11
const INV_INNER_VARS_SIZE = 25
const PVS_INNER_VARS_SIZE = 0
const VOLTAGE_DIVISION_LOWER_BOUND = 0.01

const SIMULATION_ACCEPTED_KWARGS = [
    :initialize_simulation,
    :initial_conditions,
    :system_to_file,
    :file_level,
    :console_level,
    :frequency_reference,
    :power_flow,
    :use_constant_power_loads_in_pf,
    :dynamic_branches,
    :all_lines_dynamic,
    :all_branches_dynamic,
    :sparse_jacobian,
    :disable_timer_outputs,
]
# Location of the global vars in the Caches
const GLOBAL_VAR_SYS_FREQ_INDEX = 1
get_vars_ix() = Dict{Int, Int}(GLOBAL_VAR_SYS_FREQ_INDEX => -1)

const RELAXED_NLSOLVE_F_TOLERANCE = :1e-6
const STRICT_NLSOLVE_F_TOLERANCE = :1e-9
const NLSOLVE_X_TOLERANCE = :1e-9
# The Ybus has single precision, so above this condition number about one digit is left
const MAXIMAL_ALGEBRAIC_CONDITION = 1e6
const MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE = :1e-4
# Largest algebraic residual of given states without a warning. The states of a run at the default
# tolerances have about 1e-5, but some have 5e-3 in a network with very short lines. The states of
# another network have 1e-2 or more.
const MAX_GIVEN_STATES_RESIDUAL = 1e-3
# Voltage in per unit that no network reaches. The step at an event refuses a solution above it.
# The opening of an inductive branch can give some hundreds per unit in a model without capacitance.
const MAXIMAL_EVENT_VOLTAGE = 1e3
const MAX_INIT_RESIDUAL = 10.0
# Time that gives the equilibrium: a `PeriodicVariableSource` is at rest before t = 0
const REST_TIME = -Inf
# With this number of states, a run was twice as fast with a sparse Jacobian.
const SPARSE_JACOBIAN_SIZE = 100
# From this number of states, a sparse `Rodas5P` run was more than 8 times as fast.
const LARGE_SYSTEM_SIZE = 500
const BOUNDS_TOLERANCE = 1e-6
# Largest difference between `frequency_ref` and the frequency of the system without a warning
const FREQUENCY_REF_TOLERANCE = 0.05
# Band below the limit of a PriorityOutputCurrentLimiter, as a share of `I_max`
const PRIORITY_LIMITER_BAND = 1e-3

const INERTIA_CENTER_NAME = "CenterOfInertia"

const SIMULATION_LOG_FILENAME = "power-simulations-dynamics.log"

const ACCEPTED_CONTROL_REFS = [:V_ref, :ω_ref, :P_ref, :Q_ref]

# Signals of a device that a ControlInput can name
const CONTROL_SIGNALS = (:V_ref, :ω_ref, :P_ref, :Q_ref, :τm, :V_pss, :Vf)

# Loads without a dynamic model that the power flow holds at constant power.
const ConstantPowerLoads = Union{
    PSY.PowerLoad,
    PSY.InterruptiblePowerLoad,
    PSY.ShiftablePowerLoad,
    PSY.MotorLoad,
}
const ZIPLoads = Union{PSY.StandardLoad, PSY.InterruptibleStandardLoad}

# `save_idxs` is not here, because the results need all the states, in the order of the model.
const DIFFEQ_SOLVE_KWARGS = [
    :dense,
    :saveat,
    :tstops,
    :d_discontinuities,
    :save_everystep,
    :save_on,
    :save_start,
    :save_end,
    :initialize_save,
    :adaptive,
    :abstol,
    :reltol,
    :dt,
    :dtmax,
    :dtmin,
    :force_dtmin,
    :internalnorm,
    :controller,
    :failfactor,
    :calck,
    :alias_u0,
    :alias,
    :maxiters,
    :callback,
    :isoutofdomain,
    :unstable_check,
    :verbose,
    :merge_callbacks,
    :progress,
    :progress_steps,
    :progress_name,
    :progress_message,
    :timeseries_errors,
    :dense_errors,
    :weak_timeseries_errors,
    :weak_dense_errors,
    :calculate_error,
    :initializealg,
    :alg,
    :save_noise,
    :delta,
    :seed,
    :alg_hints,
    :kwargshandle,
    :trajectories,
    :batch_size,
    :sensealg,
    :advance_to_tstop,
    :stop_at_next_tstop,
    :default_set,
    :second_time,
    :prob_choice,
]
const EXECUTE_ACCEPTED_KWARGS = [
    DIFFEQ_SOLVE_KWARGS
    :angle_limit
    :auto_abstol
    :enable_progress_bar
    :console_level
    :file_level
]

"""
Defines the status of the simulation object
"""
@enum BUILD_STATUS begin
    BUILT = 0
    BUILD_IN_PROGRESS = 1
    BUILD_INCOMPLETE = 2
    BUILD_FAILED = 3
    SIMULATION_INITIALIZED = 4
    SIMULATION_STARTED = 5
    SIMULATION_FINALIZED = 6
    SIMULATION_FAILED = 7
end

const BUILD_TIMER = TimerOutputs.TimerOutput()

const ACCEPTED_REAL_TYPES = Union{Float64, ForwardDiff.Dual}

# Events closer than this, in seconds, happen together.
const EVENT_TIME_TOLERANCE = 1e-9

# Rounding error of the condition of a StateEvent at the time when it crosses its limit.
const CONDITION_TOLERANCE = 1e-12

# Voltage in per unit below which a bus has no frequency in the results, and the controls hold the
# frequency that they measure. The NERC guideline for DER_A has the same value. They measure again
# above the second one, which is a choice of this package.
const FREQUENCY_BLOCKING_VOLTAGE = 0.3
const FREQUENCY_RETURN_VOLTAGE = 0.33

# Time (s) above the second voltage before the controls measure again
const FREQUENCY_RETURN_DELAY = 0.05

# Time constant (s) of a measured frequency of a model without `T_freq`
const FREQUENCY_MEASUREMENT_TIME = 0.02

# Time constant (s) of the lag of the fuel signal that the acceleration limiter of GGOV1 starts from
const ACCELERATION_LIMIT_TIME = 1e-3

# Range in per unit of a measured frequency, on each side of nominal, below which the build warns
const SMALL_FREQUENCY_RANGE = 0.05

# Seconds on each side of a point for the slope of a frequency
const FREQUENCY_DIFFERENCE_STEP = 1e-5

# GGOV1 and GGOV3 have the same controls and the same turbine
const GeneralGovernor = Union{PSY.GeneralGovModel, PSY.GGOV3}

const HydroGovernor = Union{PSY.HYG3, PSY.HYGOV4, PSY.HYGOVR}
