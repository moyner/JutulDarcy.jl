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
        rho_face = face_average_density(model, state, TPFA(l, r, 1), phase)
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

function nfvm_permeability(d::DataDomain)
    permeability = d[:permeability]
    if !haskey(d, :net_to_gross)
        return permeability
    end
    ntg = d[:net_to_gross]
    if size(d[:normals], 1) < 3
        if permeability isa AbstractVector
            return permeability .* ntg
        end
        return permeability .* permutedims(ntg)
    end
    # Apply S*K*S, S = diag(sqrt(NTG), sqrt(NTG), 1), once per cell.
    # Scaling K independently by face orientation can turn an SPD Cartesian
    # tensor into a nonsymmetric, non-elliptic operator on tilted cells.
    if permeability isa AbstractVector
        nperm, nc = 1, length(permeability)
    else
        nperm, nc = size(permeability)
    end
    T = promote_type(eltype(permeability), eltype(ntg))
    if nperm == 6
        T = promote_type(T, typeof(sqrt(one(eltype(ntg)))))
    end
    out = similar(permeability, T, max(nperm, 3), nc)
    for cell in 1:nc
        m = ntg[cell]
        if nperm == 1
            k = permeability[cell]
            out[1, cell] = out[2, cell] = m*k
            out[3, cell] = k
        elseif nperm == 3
            out[1, cell] = m*permeability[1, cell]
            out[2, cell] = m*permeability[2, cell]
            out[3, cell] = permeability[3, cell]
        elseif nperm == 6
            root_m = sqrt(m)
            out[1, cell] = m*permeability[1, cell]
            out[2, cell] = m*permeability[2, cell]
            out[3, cell] = root_m*permeability[3, cell]
            out[4, cell] = m*permeability[4, cell]
            out[5, cell] = root_m*permeability[5, cell]
            out[6, cell] = permeability[6, cell]
        else
            throw(ArgumentError("Three-dimensional permeability must have 1, 3 or 6 components, got $nperm"))
        end
    end
    return out
end
