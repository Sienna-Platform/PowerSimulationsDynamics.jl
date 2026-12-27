function network_model(
    inputs::SimulationInputs,
    I_balance::AbstractArray{T},
    voltages::AbstractArray{T},
) where {T <: ACCEPTED_REAL_TYPES}
    # Each matrix on its own, because their sum allocates memory in each call.
    _subtract_network_current!(I_balance, get_ybus(inputs), voltages)
    _subtract_network_current!(I_balance, get_total_shunts(inputs), voltages)
    return I_balance
end

# Column n of `ybus_rectangular` has the equation n.
function _subtract_network_current!(
    I_balance::AbstractArray,
    ybus::SparseArrays.SparseMatrixCSC,
    voltages::AbstractArray,
)
    rows_vals = SparseArrays.rowvals(ybus)
    ybus_vals = SparseArrays.nonzeros(ybus)
    for n in axes(ybus, 2), i in SparseArrays.nzrange(ybus, n)
        I_balance[n] -= ybus_vals[i] * voltages[rows_vals[i]]
    end
    return
end
