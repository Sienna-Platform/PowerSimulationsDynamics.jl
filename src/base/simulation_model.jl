abstract type ModelVariations end

abstract type SimulationModel <: ModelVariations end
struct MassMatrixModel <: SimulationModel end
struct ResidualModel <: SimulationModel end

abstract type DelayModel <: ModelVariations end
struct HasDelays <: DelayModel end
struct NoDelays <: DelayModel end

# At rest, the past states are the present ones.
_get_past_states(x::AbstractVector{Float64}, ::Nothing) = x
_get_past_states(x::AbstractVector{Float64}, ix::Number) = x[ix]
