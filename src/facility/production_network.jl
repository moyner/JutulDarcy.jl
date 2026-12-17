struct Manifolds <: JutulEntity end
struct ManifoldPressure <: ScalarVariable end
struct ManifoldSurfacePhaseRates <: JutulVariables end
struct ManifoldPressureEquation <: JutulEquation end
struct ManifoldPhaseBalance <: JutulEquation end

Jutul.count_entities(d::WellGroup, ::Manifolds) = isnothing(d.network) ? 0 : length(d.network.members)
Jutul.associated_entity(::Union{ManifoldPressure, ManifoldSurfacePhaseRates, ManifoldPressureEquation, ManifoldPhaseBalance}) = Manifolds()
Jutul.need_default_primary(model, ::Union{ManifoldPressure, ManifoldSurfacePhaseRates}) = false
Jutul.variable_scale(::ManifoldPressure) = si_unit(:bar)
# Keep trial pressures positive for gas volume and other pressure-dependent laws.
Jutul.relative_increment_limit(::ManifoldPressure) = 0.9
Jutul.default_value(model, ::ManifoldPressure) = value(model.domain.network.topology.separator_pressure)
Jutul.values_per_entity(model, ::ManifoldSurfacePhaseRates) = length(get_phases(model.system))
Jutul.number_of_equations_per_entity(model::SimulationModel, ::ManifoldPhaseBalance) = length(get_phases(model.system))
Jutul.local_discretization(::Union{ManifoldPressureEquation, ManifoldPhaseBalance}, i) = nothing

function check_network_controls(domain, controls, schedule)
    for (i, well) in enumerate(domain.well_symbols)
        domain.network.node[i] == 0 && continue
        ctrl = controls[well]
        ctrl isa DisabledControl && continue
        ctrl isa ProducerControl || throw(ArgumentError("Network well $well must be a producer."))
        if isnothing(schedule) || isnothing(schedule.vfp[i])
            throw(ArgumentError("Network producer $well requires a VFP table."))
        end
    end
end

function network_thp(network, state, i)
    if isnothing(network) || network.node[i] == 0
        return nothing
    end
    return state.ManifoldPressure[network.node[i]] + network.choke[i]
end

function Jutul.update_equation_in_entity!(out, i, state, state0, eq::ManifoldPhaseBalance, model, dt, ldisc = nothing)
    net = model.domain.network
    rates = state.ManifoldSurfacePhaseRates
    for ph in eachindex(out)
        r = rates[ph, i]
        # Production is negative at the well and positive towards the separator.
        # The potential solve isolates wells from all network backpressure.
        if !state.WellGroupConfiguration.solving_potentials
            for w in net.members[i]
                r += state.SurfacePhaseRates[ph, w]
            end
            for c in net.topology.children[i]
                r -= rates[ph, c]
            end
        end
        out[ph] = r*si_unit(:day)
    end
    return out
end

function Jutul.update_equation_in_entity!(out, i, state, state0, eq::ManifoldPressureEquation, model, dt, ldisc = nothing)
    net = model.domain.network.topology
    p = state.ManifoldPressure
    if state.WellGroupConfiguration.solving_potentials
        target = net.separator_pressure
    else
        j = net.downstream[i]
        downstream = j == 0 ? net.separator_pressure : p[j]
        q = ntuple(ph -> state.ManifoldSurfacePhaseRates[ph, i], length(get_phases(model.system)))
        target = downstream + net.losses[i](downstream, q)
    end
    out[1] = (p[i] - target)/si_unit(:bar)
    return out
end

# Rebuild rates from wells and pressures from the separator. Do not use a
# potentially inconsistent intermediate node to validate its neighbours.
function audit_manifolds!(ctx, model, f)
    network = model.domain.network
    net = network.topology
    rates = zeros(size(f.ManifoldSurfacePhaseRates))
    for i in Iterators.reverse(net.order)
        for ph in axes(rates, 1)
            for w in network.members[i]
                rates[ph, i] -= f.SurfacePhaseRates[ph, w]
            end
            for c in net.children[i]
                rates[ph, i] += rates[ph, c]
            end
            audit_bound!(ctx, net.names[i], Symbol(:manifold_phase_, ph),
                f.ManifoldSurfacePhaseRates[ph, i], :eq, rates[ph, i])
        end
    end
    pressures = zeros(length(net.names))
    for i in net.order
        j = net.downstream[i]
        p = j == 0 ? net.separator_pressure : pressures[j]
        pressures[i] = value(p + net.losses[i](p, Tuple(view(rates, :, i))))
        audit_bound!(ctx, net.names[i], :manifold_pressure, f.ManifoldPressure[i], :eq, pressures[i], :pressure)
    end
    return pressures
end
