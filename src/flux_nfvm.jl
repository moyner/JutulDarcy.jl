function darcy_permeability_potential_differences(
        face,
        state,
        model,
        flux_type,
        mpfa::D,
        upw,
        phases = eachphase(model.system)
    ) where {D<:Jutul.NFVM.NFVMDiscretization}
    m = if haskey(state, :PermeabilityMultiplier)
        K_mul = state.PermeabilityMultiplier
        get_kval(c) = @inbounds K_mul[c]
        face_average(get_kval, mpfa)
    else
        1.0
    end
    pressure = state.Pressure
    pc, ref_index = capillary_pressure(model, state)
    z = state.AdjustedCellDepths
    l, r = Jutul.cell_pair(mpfa)
    z_avg = (z[l] + z[r])/2.0
    function phase_flux(phase)
        # Use the same phase-density average as TPFA, including the
        # saturation weighting needed when a phase is absent in one cell.
        rho_face = face_average_density(model, state, mpfa, phase)
        @inline function face_potential(cell, ph)
            @inbounds p = pressure[cell]
            if !isnothing(pc) && phase != ref_index
                pos = phase - (phase > ref_index)
                @inbounds p += pc[pos, cell]
            end
            # A local gravity reference keeps nonlinear weights independent
            # of the arbitrary origin of AdjustedCellDepths.
            @inbounds return p - gravity_constant*rho_face*(z[cell] - z_avg)
        end
        return -m*Jutul.NFVM.evaluate_flux(face_potential, mpfa, phase)
    end
    return map(phase_flux, phases)
end

@inline function Jutul.gradient(F, hf::Jutul.NFVM.NFVMDiscretization)
    l, r = Jutul.cell_pair(hf)
    return F(r) - F(l)
end

@inline function Jutul.gradient(X::AbstractVector, hf::Jutul.NFVM.NFVMDiscretization)
    l, r = Jutul.cell_pair(hf)
    return @inbounds X[r] - X[l]
end

@inline function Jutul.gradient(X::AbstractMatrix, i, hf::Jutul.NFVM.NFVMDiscretization)
    l, r = Jutul.cell_pair(hf)
    return @inbounds X[i, r] - X[i, l]
end

function Jutul.get_dependencies(pot::PhasePotentials, model)
    deps = Symbol[:Pressure, :AdjustedCellDepths, :PhaseMassDensities]
    has_pc = !isnothing(get_variable(model, :CapillaryPressure, throw = false))
    if has_pc
        push!(deps, :CapillaryPressure)
    end
    return tuple(deps...)
end

function update_secondary_variable!(pot, pot_def::PhasePotentials, model, state, ix = entity_eachindex(pot))
    pc, ref_index = capillary_pressure(model, state)
    AdjustedCellDepths = state.AdjustedCellDepths
    Pressure = state.Pressure
    PhaseMassDensities = state.PhaseMassDensities
    g = gravity_constant
    for i in ix
        for ph in axes(pot, 1)
            z = AdjustedCellDepths[i]
            p = Pressure[i]
            rho = PhaseMassDensities[ph, i]
            if isnothing(pc) || ref_index == ph
                p_ph = p
            else
                pos = ph - (ph > ref_index)
                p_ph = p + pc[pos, i]
            end
            pot[ph, i] = p_ph - g*z*rho
        end
    end
    return pot
end

function Jutul.default_values(model, ::AdjustedCellDepths)
    data_domain = model.data_domain
    nc = number_of_cells(data_domain)
    v = missing
    if haskey(data_domain, :cell_centroids)
        fc = data_domain[:cell_centroids]
        if size(fc, 1) == 3
            # Make sure that this depth is always negative
            z = fc[3, :]
            zmax = maximum(z)
            v = @. z - zmax
            @assert all(x -> x <= 0, v)
        end
    end
    if ismissing(v)
        v = zeros(nc)
    end
    return v
end
