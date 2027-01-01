isdefined(Base, :__precompile__) && __precompile__()
module PowerSimulationsDynamics

####################################### Structs Exports ####################################

# Base Exports
export ResidualModel
export MassMatrixModel

export Simulation
export Simulation!
export SimulationResults

export execute!
export critical_clearing_time
export read_results
export get_final_operating_point

# Frequency reference options
export ReferenceBus
export ConstantFrequency
export CenterOfInertia

# export perturbations
export NetworkSwitch
export ControlReferenceChange
export BranchTrip
export BranchImpedanceChange
export BusFault
export SourceBusVoltageChange
export GeneratorTrip
export LoadTrip
export LoadChange
export PerturbState
export ControlInput
export InputSignal
export StateEvent
# export BusTrip

# Export for routines
export get_jacobian
export small_signal_analysis
export continuation_small_signal_analysis
export has_margin
export get_margin
export get_critical_mode
export has_nose
export get_nose_transfer
export get_transfers
export get_small_signal_outputs
export get_modes
export get_stop_reason
export get_stop_message
export get_eigenvalues
export get_eigenvectors
export get_damping
export get_participation_factors
export get_reduced_jacobian
export get_operating_point
export is_stable
export summary_participation_factors
export summary_eigenvalues
export summary_mode_shape
export linearize
export LinearModel
export get_state_matrix
export get_input_matrix
export get_output_matrix
export get_feedthrough_matrix
export get_states
export get_inputs
export get_outputs
export ControlOutput
export frequency_response
export get_state_series
export get_state_index
export get_voltage_magnitude_series
export get_voltage_angle_series
export show_states_initial_value
export show_states_final_value
export read_initial_conditions
export get_real_current_series
export get_imaginary_current_series
export get_activepower_series
export get_reactivepower_series
export get_source_real_current_series
export get_source_imaginary_current_series
export get_field_current_series
export get_field_voltage_series
export get_pss_output_series
export get_mechanical_torque_series
export get_real_current_branch_flow
export get_imaginary_current_branch_flow
export get_activepower_branch_flow
export get_reactivepower_branch_flow
export get_frequency_series
export get_rocof_series
export get_coi_frequency_series
export get_coi_rocof_series
export get_state_event_times
export get_loss_of_synchronism
export get_islands
export get_setpoints
export get_solution
export AbstractSensitivityParameter
export DeviceSensitivityParameter
export EventTimeSensitivityParameter
export PowerFlowSensitivityParameter
export get_device_parameters
export get_loss_gradient
export get_output_sensitivity
export OutputSensitivity
export get_parameter_values
export set_parameter_values!
export is_valid
export transform_load_to_constant_impedance
export transform_load_to_constant_current
export transform_load_to_constant_power

####################################### Package Imports ####################################
import Logging
import InfrastructureSystems
import SciMLBase
import DataStructures: OrderedDict
import DataFrames: DataFrame
import PrecompileTools
import Random
import ForwardDiff
import SparseArrays
import LinearAlgebra
import Base.to_index
import PrettyTables
import Base.ImmutableDict
import PowerSystems
import PowerSystems: get_states
using PowerSystems: @u_str, PerUnit
import PowerFlows
import PowerFlows: has_nose, get_stop_reason
import PowerNetworkMatrices
import PowerNetworkMatrices: get_islands
import TimerOutputs
import FastClosures: @closure

const PSY = PowerSystems
const IS = InfrastructureSystems
const PSID = PowerSimulationsDynamics
const PF = PowerFlows
const PNM = PowerNetworkMatrices

using DocStringExtensions

#@template (FUNCTIONS, METHODS) = """
#                                 $(TYPEDSIGNATURES)
#                                 $(DOCSTRING)
#                                 """

#Structs for General Devices and System
include("base/definitions.jl")
include("base/ports.jl")
include("base/bus_categories.jl")
include("base/operating_point.jl")
include("base/voltage_compensation.jl")
include("base/device_wrapper.jl")
include("base/branch_wrapper.jl")
include("base/frequency_reference.jl")
include("base/simulation_model.jl")
include("base/algebraic_bus.jl")
include("base/simulation_inputs.jl")
include("base/auto_abstol.jl")
include("base/device_evaluation.jl")
include("base/perturbations.jl")
include("base/network_perturbations.jl")
include("base/load_perturbations.jl")
include("base/event_queue.jl")
include("base/run_recorder.jl")
include("base/branch_state.jl")
include("base/caches.jl")
include("base/system_model.jl")
include("base/jacobian.jl")
include("base/simulation_results.jl")
include("base/simulation.jl")
include("base/global_variables.jl")
include("base/trust_region.jl")
include("base/initial_condition_refinement.jl")
include("base/events.jl")
include("base/state_events.jl")
include("base/event_solve.jl")
include("base/failure_diagnosis.jl")
include("base/output_functions.jl")
include("base/switched_blocks.jl")
include("base/frequency_measurement.jl")
include("base/voltage_lag.jl")
include("base/disabled_blocks.jl")
include("base/islands.jl")
include("base/synchronism.jl")
include("base/simulation_initialization.jl")
include("base/small_signal.jl")
include("base/sparse_modes.jl")
include("base/linear_model.jl")
include("base/model_validation.jl")

#Common Models
include("models/device.jl")
include("models/network_model.jl")
include("models/dynline_model.jl")
include("models/ref_transformations.jl")
include("models/common_controls.jl")

#Generator Component Models
include("models/generator_models/machine_models.jl")
include("models/generator_models/pss_models.jl")
include("models/generator_models/avr_models.jl")
include("models/generator_models/tg_models.jl")
include("models/generator_models/shaft_models.jl")

#Inverter Component Models
include("models/inverter_models/DCside_models.jl")
include("models/inverter_models/filter_models.jl")
include("models/inverter_models/frequency_estimator_models.jl")
include("models/inverter_models/outer_control_models.jl")
include("models/inverter_models/inner_control_models.jl")
include("models/inverter_models/converter_models.jl")
include("models/inverter_models/output_current_limiter_models.jl")

#Injection Models
include("models/load_models.jl")
include("models/source_models.jl")
include("models/grid_forming_models.jl")

#Saturation Models
include("models/saturation_models.jl")

#Initialization Parameters
include("initialization/init_device.jl")
include("initialization/init_grid_forming.jl")

#Initialization Generator
include("initialization/generator_components/init_machine.jl")
include("initialization/generator_components/init_shaft.jl")
include("initialization/generator_components/init_avr.jl")
include("initialization/generator_components/init_tg.jl")
include("initialization/generator_components/init_pss.jl")

#Initialization Inverter
include("initialization/inverter_components/init_filter.jl")
include("initialization/inverter_components/init_DCside.jl")
include("initialization/inverter_components/init_converter.jl")
include("initialization/inverter_components/init_frequency_estimator.jl")
include("initialization/inverter_components/init_inner.jl")
include("initialization/inverter_components/init_outer.jl")

#System Model
include("models/system.jl")

#PostProcessing
include("post_processing/post_proc_common.jl")
include("post_processing/post_proc_branches.jl")
include("post_processing/post_proc_generator.jl")
include("post_processing/post_proc_inverter.jl")
include("post_processing/post_proc_results.jl")
include("post_processing/post_proc_loads.jl")
include("post_processing/post_proc_source.jl")
include("post_processing/post_proc_frequency.jl")

#Sensitivities
include("sensitivity/device_parameters.jl")
include("sensitivity/power_flow_parameters.jl")
include("sensitivity/recorded_run.jl")
include("sensitivity/step_method.jl")
include("sensitivity/moving_events.jl")
include("sensitivity/operating_point_slope.jl")
include("sensitivity/network_columns.jl")
include("sensitivity/point_columns.jl")
include("sensitivity/output_sensitivity.jl")
include("sensitivity/loss_gradient.jl")

# Uses the parameters of the power flow
include("base/continuation_small_signal.jl")

#Utils
include("utils/psy_utils.jl")
include("utils/pf_utils.jl")
include("utils/immutable_dicts.jl")
include("utils/print.jl")
include("utils/kwargs_check.jl")
include("utils/logging.jl")

include("precompile.jl")

end # module
