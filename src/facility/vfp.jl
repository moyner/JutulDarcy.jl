"""
Settings for one well with a vertical flow performance table.

The table gives bottom-hole pressure at its datum as a function of tubing head
pressure and flowing rates. All pressures, rates and depths are in SI units.
"""
struct WellVFP{T}
    table::T
    lift::Float64
    depth::Float64
    pressure_offset::Float64
    loss_scale::Float64
    thp_limit::Float64
end

const VFP_MIN_FLOWING_MASS_RATE = 1e-8

function vfp_interval(axis, x; bounded = false)
    if length(axis) == 1
        return ((1, one(x)),)
    end
    i = clamp(searchsortedlast(axis, value(x)), 1, length(axis) - 1)
    if bounded
        x = clamp(x, first(axis), last(axis))
    end
    fraction = (x - axis[i])/(axis[i + 1] - axis[i])
    return ((i, 1 - fraction), (i + 1, fraction))
end

function vfp_flow(table, qw, qo, qg)
    table.rate_type == :WAT && return abs(qw)
    table.rate_type == :OIL && return abs(qo)
    table.rate_type == :GAS && return abs(qg)
    return abs(qw) + abs(qo)
end

function vfp_curve(vfp::WellVFP, qw, qo, qg; flow = vfp_flow(vfp.table, qw, qo, qg))
    table = vfp.table
    qw, qo, qg = abs(qw), abs(qo), abs(qg)
    flow_weights = vfp_interval(table.flow, flow)
    if hasproperty(table, :wfr)
        wden = table.wfr_type == :WCT ? qw + qo : table.wfr_type == :WOR ? qo : qg
        wfr = qw / max(wden, 1e-15)
        if table.gfr_type == :OGR
            gfr = qo / max(qg, 1e-15)
        else
            gden = table.gfr_type == :GLR ? qw + qo : qo
            gfr = qg / max(gden, 1e-15)
        end
        wfr_weights = vfp_interval(table.wfr, wfr; bounded = true)
        gfr_weights = vfp_interval(table.gfr, gfr; bounded = true)
        alq_weights = vfp_interval(table.alq, vfp.lift; bounded = true)
        return t -> sum(wf*ww*wg*wa*table.values[f, t, w, g, a]
            for (f, wf) in flow_weights, (w, ww) in wfr_weights,
                (g, wg) in gfr_weights, (a, wa) in alq_weights)
    else
        return t -> sum(wf*table.values[f, t] for (f, wf) in flow_weights)
    end
end

function vfp_datum_correction(vfp::WellVFP, density)
    return (vfp.depth - vfp.table.datum_depth)*Jutul.gravity_constant*density
end

function vfp_mixture_density(cond, volume_rate, system)
    qv = abs(volume_rate)
    if value(qv) > 1e-12
        # Bound the initial hydrostatic correction while the mass and
        # volume rate equations are being resolved.
        return clamp(abs(cond.total_mass_rate)/qv, 1.0, 2500.0)
    end
    return maximum(reference_densities(system))
end

# Evaluate the well curve at the limiting THP. Keep the manifold pressure
# dual here so that changes of downstream pressure enter the control row.
function facility_thp_limit(vfp, ctrl, network, state, i)
    limit = ctrl.target isa TubingHeadPressureTarget ? ctrl.target.value : vfp.thp_limit
    p = network_thp(network, state, i)
    isnothing(p) && return limit
    return isfinite(limit) ? facility_max(p, limit) : p
end

function vfp_pressure_excess(vfp, thp_limit, cond, state, model, direction)
    density = vfp_mixture_density(cond, state.WellReservoirVolumeRate[cond.idx], model.system.multiphase)
    # Apply the tubing-head constraint on the BHP/flow curve at the
    # prescribed THP. Its Jacobian does not require inverting the table.
    bound = vfp_bhp(vfp, thp_limit, cond.surface_aqueous_rate, cond.surface_liquid_rate,
        cond.surface_vapor_rate, density)
    return direction*(cond.bottom_hole_pressure - bound)/si_unit(:bar)
end

function vfp_bhp(vfp::WellVFP, thp, qw, qo, qg, density; kwarg...)
    at_thp = vfp_curve(vfp, qw, qo, qg; kwarg...)
    axis = vfp.table.thp
    if length(axis) == 1
        pressure = at_thp(1) + thp - only(axis)
    else
        pressure = sum(weight*at_thp(i) for (i, weight) in vfp_interval(axis, thp))
    end
    return vfp.loss_scale*pressure + (1 - vfp.loss_scale)*thp +
        vfp.pressure_offset + vfp_datum_correction(vfp, density)
end

function vfp_shut_pressure(previous, bhp_limit, capacity, direction)
    iszero(previous.flow) && return previous.bhp
    # Use the last operating point and the BHP-potential point to estimate
    # the shut pressure of a well that was flowing before a VFP change.
    # A nearly coincident or reversed secant provides no usable estimate.
    dp = previous.bhp - bhp_limit
    dq = capacity - previous.flow
    if dq > 0.01*capacity && direction*dp < 0
        return previous.bhp + previous.flow*dp/dq
    end
    return nothing
end

function vfp_flow_fraction(vfp::WellVFP, thp, qw, qo, qg, density, shut_bhp, limit_bhp, direction)
    capacity = vfp_flow(vfp.table, qw, qo, qg)
    capacity <= 0 && return 0.0
    function excess(fraction)
        well_bhp = shut_bhp + fraction*(limit_bhp - shut_bhp)
        tubing_bhp = vfp_bhp(vfp, thp, qw, qo, qg, density; flow = fraction*capacity)
        return direction*(well_bhp - tubing_bhp)
    end
    # With the phase ratios fixed, the linear inflow approximation and VFP
    # outflow can intersect only once per flow interval. Find the largest
    # feasible flow, including solutions past a low-rate lift instability.
    fraction = 0.0
    left = 0.0
    low = excess(left)
    for flow in Iterators.flatten((vfp.table.flow, (capacity,)))
        right = min(flow/capacity, 1.0)
        right > left || continue
        high = excess(right)
        if high <= 0
            fraction = right
        elseif low < 0
            fraction = left - low*(right - left)/(high - low)
        end
        right == 1 && break
        left, low = right, high
    end
    return fraction
end

"""
Invert the VFP curve in tubing head pressure at a fixed set of phase rates.

The interpolant is piecewise affine in THP. Search all intervals for a root,
including the end extrapolations. Minimize violation of the THP bound
first, then distance to the last accepted THP. The selected affine formula
retains derivatives with respect to BHP and the rates. A unit-slope extension
handles a single THP row and gives a finite continuation when a completely
flat or folded curve has no root.
"""
function vfp_thp(vfp::WellVFP, bhp, qw, qo, qg, density, previous; direction = 0, limit = vfp.thp_limit)
    at_thp = vfp_curve(vfp, qw, qo, qg)
    axis = vfp.table.thp
    target = bhp - vfp.pressure_offset - vfp_datum_correction(vfp, density)
    pressure(i) = vfp.loss_scale*at_thp(i) + (1 - vfp.loss_scale)*axis[i]
    p = pressure(1)
    closest = axis[1] + target - p
    closest_root = closest
    bounded = direction != 0 && isfinite(limit)
    function score(root)
        violation = bounded ? max(0.0, direction*(value(root) - limit)) : 0.0
        return (violation, abs(value(root) - previous))
    end
    best = (Inf, Inf)
    pressure_distance = abs(value(target - p))
    for i in 1:length(axis)-1
        plo, phi = axis[i], axis[i + 1]
        next = pressure(i + 1)
        if abs(value(target - next)) < pressure_distance
            closest = phi + target - next
            pressure_distance = abs(value(target - next))
        end
        slope = (next - p)/(phi - plo)
        if abs(value(slope)) > 1e-10
            root = plo + (target - p)/slope
            in_segment = plo <= value(root) <= phi
            at_end = value(slope) > 0 &&
                ((i == 1 && value(root) < plo) || (i == length(axis) - 1 && value(root) > phi))
            if (in_segment || at_end) && score(root) < best
                best = score(root)
                closest_root = root
            end
        elseif abs(value(target - p)) <= 1e-5
            preferred = bounded && direction*(previous - limit) > 0 ? limit : previous
            root = clamp(preferred, plo, phi)
            if score(root) < best
                best = score(root)
                closest_root = root + target - p
            end
        end
        p = next
    end
    return isfinite(last(best)) ? closest_root : closest
end

function Jutul.update_equation_in_entity!(out, i, state, state0, eq::TubingHeadPressureEquation, model, dt, ldisc = nothing)
    cfg = state.WellGroupConfiguration
    well = model.domain.well_symbols[i]
    vfp = isnothing(cfg.schedule) ? nothing : cfg.schedule.vfp[i]
    bhp = state.BottomHolePressure[i]
    thp = state.TubingHeadPressure[i]
    ctrl = operating_control(cfg, well)
    if isnothing(vfp) || cfg.solving_potentials
        reference = bhp
    elseif ctrl isa DisabledControl || abs(value(state.TotalSurfaceMassRate[i])) < VFP_MIN_FLOWING_MASS_RATE
        # A flowing VFP curve cannot give a shut-in tubing pressure.
        reference = zero(bhp)
    else
        cond = FacilityVariablesForWell(model, state, i)
        limit = value(facility_thp_limit(vfp, ctrl, model.domain.network, state, i))
        previous = value(state0.TubingHeadPressure[i])
        if previous <= 0
            previous = isfinite(limit) ? limit : first(vfp.table.thp)
        end
        density = vfp_mixture_density(cond, state.WellReservoirVolumeRate[i], model.system.multiphase)
        reference = vfp_thp(vfp, bhp, cond.surface_aqueous_rate, cond.surface_liquid_rate,
            cond.surface_vapor_rate, density, previous; limit, direction = ctrl isa ProducerControl ? -1 : 1)
    end
    out[1] = (thp - reference)/si_unit(:bar) + 0*state.SurfacePhaseRates[1, i] +
        0*state.WellReservoirVolumeRate[i] + 0*state.TotalSurfaceMassRate[i]
    return out
end
