abstract type ModelVariations end

abstract type SimulationModel <: ModelVariations end
struct MassMatrixModel <: SimulationModel end
struct ResidualModel <: SimulationModel end

abstract type DelayModel <: ModelVariations end
struct HasDelays <: DelayModel end
struct NoDelays <: DelayModel end

"""
History of a system at rest: each past state is the present one, also its dual numbers.
"""
struct RestHistory end

# The states before a run are the ones at its start.
_get_past_states(x::AbstractVector{Float64}, ::Nothing) = x
_get_past_states(x::AbstractVector{Float64}, ix::Number) = x[ix]
