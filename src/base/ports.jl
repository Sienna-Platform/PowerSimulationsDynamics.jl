"""
Active and reactive power controls of an inverter, which the outer control models solve together.
"""
struct OuterControl{A <: PSY.ActivePowerControl, R <: PSY.ReactivePowerControl} <:
       PSY.DynamicInverterComponent
    active_power_control::A
    reactive_power_control::R
end

get_active_power_control(c::OuterControl) = c.active_power_control
get_reactive_power_control(c::OuterControl) = c.reactive_power_control
PSY.get_states(c::OuterControl) =
    vcat(PSY.get_states(c.active_power_control), PSY.get_states(c.reactive_power_control))
PSY.get_n_states(c::OuterControl) =
    PSY.get_n_states(c.active_power_control) + PSY.get_n_states(c.reactive_power_control)

function Ports(states::Vector{Symbol}, inner::Vector)
    return Dict(:states => states, :inner => Int.(inner))
end

#### AVR Ports ####
function Ports(::PSY.ExcitationSystemDynamics)
    state_input = Vector{Symbol}()
    inner_input = [V_pss_var, VI_gen_var, VR_gen_var]
    return Ports(state_input, inner_input)
end

# The field voltage of a REXS can depend on the speed
Ports(::PSY.REXS) = Ports([:ω], [V_pss_var, VI_gen_var, VR_gen_var])

#### Machine Ports ####
function Ports(::PSY.SynchronousMachineDynamics)
    state_input = [:δ, :ω, :Vf]
    inner_input = [VI_gen_var, VR_gen_var]
    return Ports(state_input, inner_input)
end

#### PSS Ports ####
function Ports(::PSY.PowerSystemStabilizerDynamics)
    state_input = [:ω]
    inner_input = [τe_var, VR_gen_var]
    return Ports(state_input, inner_input)
end

#### Shaft Ports ####
function Ports(::PSY.Shaft)
    state_input = Vector{Symbol}()
    inner_input = [τe_var, τm_var]
    return Ports(state_input, inner_input)
end

#### Turbine Governor Ports ####
function Ports(::PSY.TurbineGovernorDynamics)
    state_input = [:ω]
    inner_input = Vector{Int}()
    return Ports(state_input, inner_input)
end

##################################################
############ Inverter Components ################

#### Converter Ports ####
function Ports(::PSY.Converter)
    state_input = Vector{Symbol}()
    inner_input = [md_var, mq_var, Vdc_var, Vr_cnv_var, Vi_cnv_var]
    return Ports(state_input, inner_input)
end

#### DC Source Ports ####
function Ports(::PSY.DCSource)
    state_input = Vector{Symbol}()
    inner_input = Vector{Int}()
    return Ports(state_input, inner_input)
end

#### Filter Ports ####
function Ports(::PSY.Filter)
    #TODO: If converter has dynamics, need to connect state_input
    state_input = [:θ_oc] #[:Vd_c, :Vq_c] #, :Id_c, :Iq_c]
    inner_input = [
        Vr_inv_var,
        Vi_inv_var,
        Vr_cnv_var,
        Vi_cnv_var,
        θ_oc_var,
        Vr_filter_var,
        Vi_filter_var,
    ]
    return Ports(state_input, inner_input)
end

#### Freq. Estimator Ports ####

function Ports(::PSY.ReferenceFrameRotation)
    state_input = [:vr_filter, :vi_filter, :θ_oc]
    #TODO: Move PLL to PCC, i.e. move v_cap (D'Arco v_o), to inner inputs
    inner_input = [Vr_filter_var, Vi_filter_var, θ_oc_var, ω_freq_estimator_var]
    return Ports(state_input, inner_input)
end

#### Outer Control Ports ####
function Ports(::OuterControl)
    state_input =
        [:vr_filter, :vi_filter, :ir_filter, :ii_filter, :ir_cnv, :ii_cnv, :Vt_filt]
    inner_input = [Vr_filter_var, Vi_filter_var, ω_freq_estimator_var]
    return Ports(state_input, inner_input)
end

#### Inner Control Ports ####
function Ports(::PSY.InnerControl)
    state_input = [:ir_filter, :ii_filter, :ir_cnv, :ii_cnv, :vr_filter, :vi_filter]
    inner_input = [Vr_filter_var, Vi_filter_var, V_oc_var, ω_oc_var]
    return Ports(state_input, inner_input)
end

# The outer controls that have the plant control REPC_A
const PlantActiveControl =
    Union{PSY.ActiveRenewableControllerAB, PSY.ActiveRenewableControllerAD}

const PlantReactiveControl =
    Union{PSY.ReactiveRenewableControllerAB, PSY.ReactiveRenewableControllerAD}

const RECDOuterControl =
    OuterControl{PSY.ActiveRenewableControllerAD, PSY.ReactiveRenewableControllerAD}

const RECDInverter = PSY.DynamicInverter{
    <:PSY.Converter,
    PSY.ActiveRenewableControllerAD,
    PSY.ReactiveRenewableControllerAD,
    PSY.RECurrentControlD,
}

const BESSOuterControl =
    OuterControl{PSY.ActiveOuterBESSController, PSY.ReactiveOuterBESSController}

const BESSInverter = PSY.DynamicInverter{
    <:PSY.Converter,
    PSY.ActiveOuterBESSController,
    PSY.ReactiveOuterBESSController,
}

const GridFormingOuterControlA =
    OuterControl{PSY.ActiveGridFormingControllerA, PSY.ReactiveGridFormingControllerA}

const DroopInverterA = PSY.DynamicInverter{
    <:PSY.Converter,
    PSY.ActiveGridFormingControllerA,
    PSY.ReactiveGridFormingControllerA,
}

# The complete REGFM_A1
const REGFMA1Inverter = PSY.DynamicInverter{
    PSY.GridFormingConverter,
    PSY.ActiveGridFormingControllerA,
    PSY.ReactiveGridFormingControllerA,
    PSY.GridFormingVoltageControllerA,
    <:PSY.DCSource,
    <:PSY.ReferenceFrameRotation,
    PSY.RLFilter,
}

const GridFormingOuterControlB =
    OuterControl{PSY.ActiveGridFormingControllerB, PSY.ReactiveGridFormingControllerB}

const VirtualMachineInverterB = PSY.DynamicInverter{
    <:PSY.Converter,
    PSY.ActiveGridFormingControllerB,
    PSY.ReactiveGridFormingControllerB,
}

# The complete REGFM_B1
const REGFMB1Inverter = PSY.DynamicInverter{
    PSY.GridFormingConverter,
    PSY.ActiveGridFormingControllerB,
    PSY.ReactiveGridFormingControllerB,
    PSY.GridFormingVoltageControllerB,
    <:PSY.DCSource,
    PSY.LimitedPLL,
    PSY.RLFilter,
}

const GridFormingSourceInverter = Union{REGFMA1Inverter, REGFMB1Inverter}

const LimitedPLLInverter = PSY.DynamicInverter{
    <:PSY.Converter,
    <:PSY.ActivePowerControl,
    <:PSY.ReactivePowerControl,
    <:PSY.InnerControl,
    <:PSY.DCSource,
    PSY.LimitedPLL,
}

const REGCInverter = PSY.DynamicInverter{
    PSY.RenewableEnergyConverterTypeC,
    <:PSY.ActivePowerControl,
    <:PSY.ReactivePowerControl,
    <:PSY.InnerControl,
    <:PSY.DCSource,
    <:PSY.ReferenceFrameRotation,
    PSY.RLFilter,
}
