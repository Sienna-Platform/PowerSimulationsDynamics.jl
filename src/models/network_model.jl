"""
Replace the current balance `Σ I` of each differentiated bus by `Σ dI/dt / Ω + k Σ I`, with the
base speed `Ω` and `k = BALANCE_GAIN`. It runs after all devices and branches.
"""
function _differentiate_balances!(
    current_balance::AbstractVector,
    inputs::SimulationInputs,
    cache::Cache,
    x,
    ::Type{V},
    ::Type{T},
    buses = get_differentiated_buses(inputs),
) where {V <: ACCEPTED_REAL_TYPES, T <: ACCEPTED_REAL_TYPES}
    for bus in buses
        ix_r, ix_i = _get_voltage_ix(inputs, bus.bus_ix)
        _differentiate_balance!(
            view(current_balance, ix_r),
            view(current_balance, ix_i),
            x,
            get_ode_output(cache, V),
            get_branches_ode(cache, T),
            bus,
        )
    end
    return
end

function _differentiate_balance!(
    balance_r,
    balance_i,
    x,
    injectors_ode,
    branches_ode,
    bus::AlgebraicBus,
)
    balance_r[1] *= BALANCE_GAIN
    balance_i[1] *= BALANCE_GAIN
    for injector in bus.injectors
        states = @view x[get_ix_range(injector)]
        output_ode = @view injectors_ode[get_ode_ouput_range(injector)]
        mdl_current_derivative!(balance_r, balance_i, states, output_ode, injector)
    end
    for branch in bus.branches
        output_ode = @view branches_ode[get_ode_ouput_range(branch)]
        mdl_current_derivative!(balance_r, balance_i, output_ode, branch, bus.bus_ix)
    end
    return
end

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
