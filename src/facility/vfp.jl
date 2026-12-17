"""
    WellVFP(table; lift = 0, depth = table.datum_depth, pressure_offset = 0,
        loss_scale = 1, thp_limit = Inf)

Vertical flow performance settings for one well, in SI units. Use a parsed
VFPINJ or VFPPROD record or a named tuple with `datum_depth`, `rate_type`,
`flow`, `thp` and a matrix of BHP `values` indexed by flow, then THP.
For production tables with ratios, append dimensions `wfr`, `gfr`, `alq`
in that order and provide `wfr_type` and `gfr_type`. The axes and table
are shared between wells. Treat them as read-only after construction.
"""
struct WellVFP{T,L,D,P,S,H}
    table::T
    lift::L
    depth::D
    pressure_offset::P
    loss_scale::S
    thp_limit::H
end

function WellVFP(table; lift = 0.0, depth = table.datum_depth, pressure_offset = 0.0,
        loss_scale = 1.0, thp_limit = Inf)
    table.rate_type in (:OIL, :LIQ, :WAT, :GAS) || throw(ArgumentError("Unknown VFP flow type."))
    axes = if hasproperty(table, :wfr)
        table.wfr_type in (:WCT, :WOR, :WGR) || throw(ArgumentError("Unknown VFP water ratio."))
        table.gfr_type in (:GOR, :GLR, :OGR) || throw(ArgumentError("Unknown VFP gas ratio."))
        (table.flow, table.thp, table.wfr, table.gfr, table.alq)
    else
        (table.flow, table.thp)
    end
    Base.require_one_based_indexing(table.values, axes...)
    size(table.values) == length.(axes) || throw(DimensionMismatch("VFP table dimensions must match its axes."))
    for axis in axes
        !isempty(axis) && all(isfinite, axis) && all(i -> axis[i] > axis[i-1], 2:length(axis)) ||
            throw(ArgumentError("VFP axes must be finite and strictly increasing."))
    end
    all(isfinite, table.values) || throw(ArgumentError("VFP pressures must be finite."))
    all(isfinite, (table.datum_depth, depth, lift, pressure_offset, loss_scale)) &&
        (isfinite(thp_limit) || thp_limit == Inf) || throw(ArgumentError("Invalid VFP settings."))
    return WellVFP(table, lift, depth, pressure_offset, loss_scale, thp_limit)
end

const VFP_MIN_FLOWING_MASS_RATE = 1e-8

# Use the same concrete interval type for singleton and varying axes. The
# interpolator can skip singleton dimensions without allocating a product
# iterator for each THP row.
struct VFPInterval{T}
    lo::Int
    hi::Int
    fraction::T
end

@inline function vfp_interval(axis, x; bounded = false)
    if length(axis) == 1
        return VFPInterval(1, 1, zero(x/one(eltype(axis))))
    end
    i = clamp(searchsortedlast(axis, value(x)), 1, length(axis) - 1)
    if bounded
        x = clamp(x, first(axis), last(axis))
    end
    return VFPInterval(i, i+1, (x - axis[i])/(axis[i+1] - axis[i]))
end

@inline function vfp_interpolate(f, interval)
    a = f(interval.lo)
    if interval.lo == interval.hi
        return a + zero(interval.fraction)
    end
    b = f(interval.hi)
    return (1 - interval.fraction)*a + interval.fraction*b
end

function vfp_flow(table, qw, qo, qg)
    table.rate_type == :WAT && return abs(qw)
    table.rate_type == :OIL && return abs(qo)
    table.rate_type == :GAS && return abs(qg)
    return abs(qw) + abs(qo)
end

function vfp_curve(vfp::WellVFP, qw, qo, qg; flow = nothing)
    table = vfp.table
    # Keep a single type when differentiating just one phase rate.
    qw, qo, qg = promote(abs(qw), abs(qo), abs(qg))
    isnothing(flow) && (flow = vfp_flow(table, qw, qo, qg))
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
        return t -> vfp_interpolate(alq_weights) do a
            vfp_interpolate(gfr_weights) do g
                vfp_interpolate(wfr_weights) do w
                    vfp_interpolate(f -> table.values[f, t, w, g, a], flow_weights)
                end
            end
        end
    else
        return t -> vfp_interpolate(f -> table.values[f, t], flow_weights)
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
function facility_thp_limit(vfp, ctrl, domain, state, i)
    limit = ctrl.target isa TubingHeadPressureTarget ? ctrl.target.value : vfp.thp_limit
    limits = current_limits(state.WellGroupConfiguration, domain.well_symbols[i])
    if !isnothing(limits) && haskey(limits, :thp)
        bound = limits[:thp]
        if !isfinite(value(limit))
            limit = bound
        elseif ctrl isa ProducerControl
            limit = facility_max(limit, bound)
        else
            limit = facility_min(limit, bound)
        end
    end
    p = network_thp(domain.network, state, i)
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
        pressure = vfp_interpolate(at_thp, vfp_interval(axis, thp))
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

function vfp_flow_fraction(vfp::WellVFP, thp, qw, qo, qg, density, shut_bhp, limit_bhp, direction;
        require_natural_start = false)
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
    require_natural_start && low > 0 && return 0.0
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
first, prefer roots within the table, then minimize distance to the last
accepted THP. The selected affine formula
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
    closest = axis[1] + (target - p)
    length(axis) == 1 && return closest
    closest_root = closest
    bounded = direction != 0 && isfinite(value(limit))
    best = (Inf, true, Inf)
    preferred = bounded && direction*value(previous - limit) > 0 ? limit : previous
    nearest = (abs(value(target - p)), abs(value(axis[1] - preferred)))
    for i in 1:length(axis)-1
        plo, phi = axis[i], axis[i + 1]
        next = pressure(i + 1)
        distance = abs(value(target - next))
        dp = next - p
        offset = target - p
        flat = iszero(value(dp))
        # On a flat row the nearest continuation can lie between knots.
        anchor = flat ? clamp(preferred, plo, phi) : phi
        proximity = (distance, abs(value(anchor - preferred)))
        if proximity < nearest
            closest = anchor + (target - next)
            nearest = proximity
        end
        extrapolated = false
        if flat
            # A plateau has an interval of solutions. Project the previous
            # pressure onto the feasible part, retaining the bound's AD type.
            if abs(value(offset)) > 4*eps(float(value(p)))
                p = next
                continue
            end
            root = anchor + offset
        else
            # Test the pressure bracket before division. Even an almost flat
            # segment can have a well-defined root inside its interval.
            delta = value(offset)
            span = value(dp)
            if !(min(zero(span), span) <= delta <= max(zero(span), span))
                below = (delta < 0) != (span < 0)
                if !(below ? i == 1 : i == length(axis) - 1)
                    p = next
                    continue
                end
                # A slope within roundoff of a plateau can still bracket
                # a root inside the table, but cannot support extrapolation.
                if abs(span) <= 4*max(eps(float(value(p))), eps(float(value(next))))
                    p = next
                    continue
                end
                extrapolated = true
            end
            root = plo + (offset/dp)*(phi - plo)
        end
        if isfinite(value(root))
            violation = bounded ? max(0.0, direction*value(root - limit)) : 0.0
            score = (violation, extrapolated, abs(value(root - previous)))
            if score < best
                best = score
                closest_root = root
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
        limit = facility_thp_limit(vfp, ctrl, model.domain, state, i)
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
    # On a flat interval the inverse can be pinned to the manifold bound.
    p = network_thp(model.domain.network, state, i)
    isnothing(p) || (out[1] += 0*p)
    return out
end

"""
    VFPBranch(table, phases; lift = 0.0)

Create a `ProductionNetwork` line law from a production VFP table and
the model's phase order. The table gives upstream pressure directly at
the line inlet. No well datum correction is applied. Lift is in SI units.
"""
struct VFPBranch{V}
    vfp::V
    water::Int
    oil::Int
    gas::Int
end

function VFPBranch(table, phases; lift = 0.0)
    index(T) = something(findfirst(ph -> ph isa T, phases), 0)
    return VFPBranch(WellVFP(table; lift), index(AqueousPhase), index(LiquidPhase), index(VaporPhase))
end

function (line::VFPBranch)(p, rates)
    rate(i) = iszero(i) ? zero(first(rates)) : rates[i]
    return vfp_bhp(line.vfp, p, rate(line.water), rate(line.oil), rate(line.gas), zero(p)) - p
end
