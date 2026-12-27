"""
Wraps an AC branch that the simulation models with current states. Holds the electrical data of
the branch in per unit on the system base and the indexes of its states.

The series element has the states `Il_R` and `Il_I`, the current that leaves the ideal
transformer at the `from` end. Each end with an inductive shunt adds two states, the current of
that shunt. Capacitance and conductance go to the total shunts of the bus.
"""
struct BranchWrapper
    branch::PSY.ACTransmission
    system_base_power::Float64
    system_base_frequency::Float64
    bus_ix_from::Int
    bus_ix_to::Int
    r::Float64
    x::Float64
    # Voltage at the series element for each unit of voltage at the from bus.
    inverse_tap::ComplexF64
    # Susceptance of the inductive shunt at each end; 0.0 when the end has none.
    b_magnetizing::PSY.FromTo
    # Conductance and capacitive susceptance at each end.
    bus_shunts::NamedTuple{(:from, :to), NTuple{2, ComplexF64}}
    states::Vector{Symbol}
    ix_range::Vector{Int}
    ode_range::Vector{Int}
    global_index::Base.ImmutableDict{Symbol, Int}
end

function BranchWrapper(
    branch::PSY.ACTransmission,
    data::PNM.EquivalentBranch,
    bus_ix_from::Int,
    bus_ix_to::Int,
    branches_start::Int,
    branches_count::Int,
    sys_base_power::Float64,
    sys_base_freq::Float64,
)
    b_from = PNM.get_equivalent_b_from(data)
    b_to = PNM.get_equivalent_b_to(data)
    states = [:Il_R, :Il_I]
    b_from < 0.0 && push!(states, :Im_from_R, :Im_from_I)
    b_to < 0.0 && push!(states, :Im_to_R, :Im_to_I)
    ix_range = range(branches_start; length = length(states))
    ode_range = range(branches_count; length = length(states))
    return BranchWrapper(
        branch,
        sys_base_power,
        sys_base_freq,
        bus_ix_from,
        bus_ix_to,
        PNM.get_equivalent_r(data),
        PNM.get_equivalent_x(data),
        1.0 / _complex_tap(data),
        (from = min(b_from, 0.0), to = min(b_to, 0.0)),
        (
            from = complex(PNM.get_equivalent_g_from(data), max(b_from, 0.0)),
            to = complex(PNM.get_equivalent_g_to(data), max(b_to, 0.0)),
        ),
        states,
        ix_range,
        ode_range,
        Base.ImmutableDict(Dict(states .=> ix_range)...),
    )
end

_complex_tap(data::PNM.EquivalentBranch) =
    PNM.get_equivalent_tap(data) * cis(PNM.get_equivalent_shift(data))

get_bus_ix_from(wrapper::BranchWrapper) = wrapper.bus_ix_from
get_bus_ix_to(wrapper::BranchWrapper) = wrapper.bus_ix_to
get_ix_range(wrapper::BranchWrapper) = wrapper.ix_range
get_ode_ouput_range(wrapper::BranchWrapper) = wrapper.ode_range
get_global_index(wrapper::BranchWrapper) = wrapper.global_index
get_branch(wrapper::BranchWrapper) = wrapper.branch
get_r(wrapper::BranchWrapper) = wrapper.r
get_x(wrapper::BranchWrapper) = wrapper.x
get_inverse_tap(wrapper::BranchWrapper) = wrapper.inverse_tap
get_b_magnetizing(wrapper::BranchWrapper) = wrapper.b_magnetizing
get_bus_shunts(wrapper::BranchWrapper) = wrapper.bus_shunts

get_system_base_power(wrapper::BranchWrapper) = wrapper.system_base_power
get_system_base_frequency(wrapper::BranchWrapper) = wrapper.system_base_frequency

PSY.get_name(wrapper::BranchWrapper) = PSY.get_name(wrapper.branch)
PSY.get_available(wrapper::BranchWrapper) = PSY.get_available(wrapper.branch)
PSY.get_arc(wrapper::BranchWrapper) = PSY.get_arc(wrapper.branch)
PSY.get_states(wrapper::BranchWrapper) = wrapper.states
PSY.get_n_states(wrapper::BranchWrapper) = length(wrapper.states)
