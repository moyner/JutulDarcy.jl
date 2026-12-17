struct FacilityGroupLimit{T,F}
    quantity::Symbol
    value::T
    source::Int
    source_factor::F
    other_injection::Vector{Int}
end

Base.@kwdef struct FacilityGuideRate
    phase::Symbol
    coefficients::NTuple{6, Float64}
    interval::Float64 = 0.0
    allow_increase::Bool = true
    damping::Float64 = 1.0
    liquid_unit::Float64 = 1.0
    gas_unit::Float64 = 1.0
end

function FacilityGroupLimit(quantity, value; source = 0, source_factor = 0.0, other_injection = Int[])
    return FacilityGroupLimit(quantity, value, source, source_factor, other_injection)
end

struct GroupShutdownRule
    group::Int
    quantity::Symbol
    limit::Float64
    wells::Vector{Int}
end

struct FacilitySchedule{E,G,W} <: AbstractFacilitySchedule
    members::Vector{Vector{Int}}
    children::Vector{Vector{Int}}
    group_order::Vector{Int} # Physical parents precede children, across all streams.
    efficiency::Vector{E}
    # Product of the physical ancestor efficiencies, independent of whether
    # those groups participate in allocation.
    well_group_efficiency::Vector{E}
    direction::Vector{Int}
    control_parent::Vector{Int}
    limits::Vector{Vector{FacilityGroupLimit}}
    group_guide::Vector{G}
    well_group::Vector{Int}
    well_basis::Vector{Symbol}
    well_guide::Vector{W}
    well_guide_scale::Vector{Float64}
    vfp::Vector{Union{Nothing, WellVFP}}
    guide_formula::Union{Nothing, FacilityGuideRate}
    shutdown_rules::Vector{GroupShutdownRule}
    preferred_rate::Vector{Symbol}
    open_wells::Set{Symbol}
    stop_wells::Set{Symbol}
    step::Int
    shutdown_interval::Symbol
end

facility_max(a, b) = value(a) >= value(b) ? a : b
facility_min(a, b) = value(a) <= value(b) ? a : b

function facility_well_group_stencil(model, well)
    return model.domain.well_group_stencils[well]
end

# Keep the structural dependencies of the two equations separate. Rate
# balances read children. Allocation reads the parent multiplier and the
# rates of any other streams participating in a constraint.
function facility_member_stencil!(domain, group, well)
    push!(domain.group_well_stencils[group], well)
    push!(domain.well_group_stencils[well], group)
end

function facility_parent_stencil!(domain, child, parent)
    push!(domain.child_stencils[parent], child)
    push!(domain.allocation_stencils[child], parent)
end

function finalize_facility_stencils!(domain)
    for stencils in (domain.child_stencils, domain.allocation_stencils,
            domain.group_well_stencils, domain.well_group_stencils)
        for indices in stencils
            sort!(unique!(indices))
        end
    end
    return domain
end

function facility_limit_stencil!(domain, g, limit)
    # Voidage is lagged. Only fully implicit targets add Jacobian entries.
    limit.quantity == :vrep && return
    limit.source != 0 && push!(domain.allocation_stencils[g], limit.source)
    append!(domain.allocation_stencils[g], limit.other_injection)
end

function facility_schedule_stencils!(domain::WellGroup, schedules)
    for schedule in schedules, g in eachindex(domain.group_symbols)
        for w in schedule.members[g]
            facility_member_stencil!(domain, g, w)
        end
        for child in schedule.children[g]
            facility_parent_stencil!(domain, child, g)
        end
        for limit in schedule.limits[g]
            facility_limit_stencil!(domain, g, limit)
        end
    end
    return finalize_facility_stencils!(domain)
end

group_rate_count(system, ::Val{:component}) = number_of_components(system.multiphase)
group_rate_count(system, ::Val{:phase}) = length(get_phases(system))
group_rate_count(system, ::Val{:reservoir}) = 1

Jutul.values_per_entity(model, ::GroupSurfaceRates{K}) where K = group_rate_count(model.system, Val(K))
Jutul.number_of_equations_per_entity(model::SimulationModel, ::GroupRateBalance{K}) where K =
    group_rate_count(model.system, Val(K))

group_rates(state, ::Val{:component}) = state.GroupSurfaceComponentRates
group_rates(state, ::Val{:phase}) = state.GroupSurfacePhaseRates
group_rates(state, ::Val{:reservoir}) = state.GroupReservoirRates
well_rate_for_group(state, ::Val{:component}, c, i) = state.SurfaceComponentRates[c, i]
well_rate_for_group(state, ::Val{:phase}, ph, i) = state.SurfacePhaseRates[ph, i]
well_rate_for_group(state, ::Val{:reservoir}, _, i) = state.WellReservoirVolumeRate[i]

group_rate_scale(::Val{:component}) = 1.0
group_rate_scale(::Union{Val{:phase}, Val{:reservoir}}) = si_unit(:day)

function local_well_efficiency(cfg, domain, i)
    control = operating_control(cfg, domain.well_symbols[i])
    control isa DisabledControl && return 0.0
    # The flow cross term uses the full uptime to FIELD. Each group balance
    # applies the child group's own uptime, so only WEFAC belongs here.
    schedule = cfg.schedule
    return isnothing(schedule) ? control.factor : control.factor/schedule.well_group_efficiency[i]
end

function Jutul.update_equation_in_entity!(out, g, state, state0, eq::GroupRateBalance{K}, model, dt, ldisc = nothing) where K
    kind = Val(K)
    cfg = state.WellGroupConfiguration
    domain = model.domain
    schedule = cfg.schedule
    rates = group_rates(state, kind)
    wells = if cfg.solving_potentials
        ()
    elseif isnothing(schedule)
        get(domain.group_to_well_numbers, domain.group_symbols[g], ())
    else
        schedule.members[g]
    end
    for c in eachindex(out)
        r = rates[c, g]
        for w in wells
            # Legacy component rates already include the well factor.
            ctrl = operating_control(cfg, domain.well_symbols[w])
            ctrl isa DisabledControl && continue
            factor = K == :component && !domain.advanced ? 1.0 : local_well_efficiency(cfg, domain, w)
            r -= factor*well_rate_for_group(state, kind, c, w)
        end
        if !isnothing(schedule) && !cfg.solving_potentials
            for child in schedule.children[g]
                r -= schedule.efficiency[child]*rates[c, child]
            end
        end
        # At sparsity detection the schedule and operating controls are empty.
        # Include every connection that can be activated by the schedule.
        for w in domain.group_well_stencils[g]
            r += 0*well_rate_for_group(state, kind, c, w)
        end
        for child in domain.child_stencils[g]
            r += 0*rates[c, child]
        end
        out[c] = r*group_rate_scale(kind)
    end
    return out
end

function facility_guide_rate(formula::FacilityGuideRate, qw, qo, qg, qr)
    # The coefficients (including exponents) are fitted to deck rates
    # and ratios. In particular a FIELD GOR is in Mscf/STB.
    qw /= formula.liquid_unit
    qo /= formula.liquid_unit
    qg /= formula.gas_unit
    if formula.phase in (:OIL, :RES)
        rate = formula.phase == :OIL ? qo : qr/formula.liquid_unit
        water, other = qw/max(qo, 1e-15), qg/max(qo, 1e-15)
    elseif formula.phase == :LIQ
        rate = qo + qw
        water, other = qw/max(rate, 1e-15), qg/max(rate, 1e-15)
    else
        rate = qg
        water, other = qw/max(qw + qo, 1e-15), qo/max(qg, 1e-15)
    end
    rate <= 0 && return 0.0
    a, b, c, d, e, f = formula.coefficients
    denom = b
    !iszero(c) && (denom += c*water^d)
    !iszero(e) && (denom += e*other^f)
    unit = formula.phase == :GAS ? formula.gas_unit : formula.liquid_unit
    return denom > 0 ? unit*rate^a/denom : 0.0
end

function guide_rate_sample(formula, time, current, previous)
    if !isnothing(previous)
        elapsed = time - previous.time
        # Retrying an outer step must not damp a second time.
        (elapsed == 0 || elapsed < formula.interval) && return previous
        if !formula.allow_increase
            current = min(previous.rate, current)
        end
        current = previous.rate + formula.damping*(current - previous.rate)
    end
    return GuideRateSample(time, current)
end

function facility_allocation_guides(state, domain, schedule)
    cfg = state.WellGroupConfiguration
    T = promote_type(eltype(schedule.efficiency), eltype(schedule.group_guide), eltype(schedule.well_guide))
    guides = zeros(T, length(domain.well_symbols))
    for (well, name) in enumerate(domain.well_symbols)
        schedule.well_group[well] == 0 && continue
        control = operating_control(cfg, name)
        (control isa DisabledControl || is_zero_rate_control(control)) && continue
        specified = schedule.well_guide[well]
        if specified > 0
            guide = specified
        elseif haskey(cfg.guide_samples, name)
            guide = cfg.guide_samples[name].rate
        else
            guide = guide_potential(state, well)
        end
        guides[well] = guide*schedule.well_guide_scale[well]
    end
    explicit_guides = !isempty(cfg.guide_samples) || any(>(0), schedule.group_guide) || any(>(0), schedule.well_guide)
    explicit_guides || return guides

    # A group's specified guide sets its share at the parent. Rescale its
    # participating wells together to preserve the allocation within it.
    factors = ones(T, length(schedule.children))
    physical = zeros(T, length(factors))
    total = zeros(T, length(factors))
    # Bottom up for potential, then propagate the root reference down each
    # participating tree. A group declining parent control starts a new tree.
    for g in Iterators.reverse(schedule.group_order)
        for w in schedule.members[g]
            guides[w] > 0 || continue
            efficiency = local_well_efficiency(cfg, domain, w)
            physical[g] += efficiency*guide_potential(state, w)
            total[g] += efficiency*guides[w]
        end
        parent = schedule.control_parent[g]
        parent == 0 || (physical[parent] += schedule.efficiency[g]*physical[g])
    end
    for g in schedule.group_order
        parent = schedule.control_parent[g]
        parent == 0 || (physical[g] = physical[parent])
    end
    for g in Iterators.reverse(schedule.group_order)
        specified = schedule.group_guide[g]*physical[g]
        if specified > 0 && total[g] > 0
            factors[g] = specified/total[g]
            total[g] = specified
        end
        parent = schedule.control_parent[g]
        if parent != 0
            total[parent] += schedule.efficiency[g]*total[g]
        elseif physical[g] > 0 && total[g] > 0
            factors[g] *= physical[g]/total[g]
        end
    end
    for g in schedule.group_order
        parent = schedule.control_parent[g]
        parent == 0 || (factors[g] *= factors[parent])
    end
    for (w, g) in enumerate(schedule.well_group)
        g == 0 || (guides[w] *= factors[g])
    end
    return guides
end

function seed_group_multipliers!(state, model)
    cfg = state.WellGroupConfiguration
    schedule = cfg.schedule
    (isnothing(schedule) || isempty(schedule.group_order)) && return nothing
    well_guides = facility_allocation_guides(state, model.domain, schedule)
    cfg.well_allocation_guides = well_guides
    isempty(cfg.group_control_scale) || return nothing
    m = state.GroupRateMultiplier
    guides = zeros(length(m))
    basis = fill(:rate, length(m))
    for (well, g) in enumerate(schedule.well_group)
        g == 0 && continue
        guides[g] += value(local_well_efficiency(cfg, model.domain, well)*well_guides[well])
        basis[g] = schedule.well_basis[well]
    end
    for g in Iterators.reverse(schedule.group_order)
        parent = schedule.control_parent[g]
        if parent != 0 && guides[g] > 0
            guides[parent] += value(schedule.efficiency[g])*guides[g]
            basis[parent] = basis[g]
        end
    end
    guess = ones(length(m))
    scale = ones(length(m))
    for g in eachindex(m)
        guide = guides[g]
        guide <= 0 && continue
        for limit in schedule.limits[g]
            target = value(group_target_rate(limit, g, state, model))
            if limit.quantity == :resv
                target -= value(other_injection_rate(state, limit))
            end
            # A secondary gas cap on an oil allocation, for example, must
            # be compared to the guide in oil units. Use the last flowing
            # composition for this initial guess only. Each constraint is
            # still evaluated on its own phase in the Newton system.
            quantity = limit.quantity == :vrep ? :resv : limit.quantity
            if quantity != basis[g]
                q = abs(value(advanced_group_rate(model, state, g, quantity)))
                ref = abs(value(advanced_group_rate(model, state, g, basis[g])))
                if q > 0 && ref > 0
                    target *= ref/q
                elseif target > 0
                    continue
                end
            end
            target = max(target, 0.0)
            guess[g] = min(guess[g], target/(guide + target))
        end
        scale[g] = clamp(guess[g], 1e-4, 1.0)
    end
    for g in schedule.group_order
        parent = schedule.control_parent[g]
        parent == 0 || (guess[g] = min(guess[g], guess[parent]))
        m[g] = Jutul.replace_value(m[g], guess[g])
    end
    cfg.group_control_scale = scale
    return nothing
end

facility_phase_in_rate(::AqueousPhase, kind) = kind in (:wrat, :lrat, :rate)
facility_phase_in_rate(::LiquidPhase, kind) = kind in (:orat, :lrat, :rate)
facility_phase_in_rate(::VaporPhase, kind) = kind in (:grat, :rate)
facility_phase_in_rate(::Any, kind) = kind == :rate

function facility_phase_rate(model, rates, i, quantity)
    r = zero(rates[1, i])
    for (ph, phase) in enumerate(get_phases(model.system))
        if facility_phase_in_rate(phase, quantity)
            r += rates[ph, i]
        end
    end
    return r
end

function advanced_well_rate(model, state, i, quantity)
    if quantity in (:resv, :resv_rate)
        return well_rate_for_group(state, Val(:reservoir), 1, i)
    elseif quantity == :mrat
        return state.TotalSurfaceMassRate[i]
    end
    return facility_phase_rate(model, state.SurfacePhaseRates, i, quantity)
end

function advanced_group_rate(model, state, g, quantity)
    if quantity == :resv
        return state.GroupReservoirRates[1, g]
    end
    return facility_phase_rate(model, state.GroupSurfacePhaseRates, g, quantity)
end

function group_target_rate(limit, g, state, model)
    if limit.quantity == :vrep
        return state.VoidageReplacementRate[g]
    elseif limit.source == 0
        return limit.value
    end
    # Reinjection and net sales are affine in another group's signed rate.
    # Keep that dependency in the Jacobian, including across streams.
    source = advanced_group_rate(model, state, limit.source, limit.quantity)
    return max(limit.value + limit.source_factor*source, 0.0)
end

function group_limit_excess(limit, g, state, model, direction)
    target = group_target_rate(limit, g, state, model)
    quantity = limit.quantity == :vrep ? :resv : limit.quantity
    rate = direction*advanced_group_rate(model, state, g, quantity)
    if limit.quantity == :resv
        # Other phases count against the total reservoir-volume cap. The
        # group multiplier allocates the remaining capacity to the make-up phase.
        rate += other_injection_rate(state, limit)
    end
    # A source-dependent target changes both the constraint and its
    # normalization. The fixed-reservoir solver can lag the normalization
    # in its Jacobian without changing the residual or the physical target.
    scale = state.WellGroupConfiguration.freeze_group_scale ? value(target) : target
    return (rate - target)/max(abs(scale), 1/si_unit(:day))
end

function other_injection_rate(state, limit)
    return sum(j -> state.GroupReservoirRates[1, j], limit.other_injection; init = 0.0)
end

function group_allocation_residual(excess, gap, multiplier, scale)
    # Smooth the upper-bound complementarity on its feasible side. A small
    # interior product keeps the allocation determined when other controls
    # already hold the group's rate at its limit.
    a = excess*scale
    interior_product = scale*1e-8
    b = gap
    radius = sqrt(a^2 + b^2 + 2*interior_product)
    sum_ab = a + b
    upper = if value(sum_ab) < 0
        2*(interior_product - a*b)/(radius - sum_ab)
    else
        radius + sum_ab
    end

    # The lower bound remains exact. An overcommitted group can close its
    # participating wells even when some of its rate is uncontrollable.
    sum_mu = multiplier + upper
    radius = sqrt(multiplier^2 + upper^2)
    residual = if value(sum_mu) > 0
        2*multiplier*upper/(sum_mu + radius)
    elseif iszero(value(radius))
        multiplier
    else
        sum_mu - radius
    end
    return residual/scale
end

function Jutul.update_equation_in_entity!(out, g, state, state0, eq::GroupAllocationEquation, model, dt, ldisc = nothing)
    cfg = state.WellGroupConfiguration
    schedule = cfg.schedule
    multipliers = state.GroupRateMultiplier
    multiplier = multipliers[g]
    r = multiplier - 1
    if !isnothing(schedule) && !cfg.solving_potentials
        parent = schedule.control_parent[g]
        if parent != 0
            r = multiplier - multipliers[parent]
        end
        limits = schedule.limits[g]
        if !isempty(limits)
            direction = schedule.direction[g]
            excess = mapreduce(limit -> group_limit_excess(limit, g, state, model, direction), facility_max, limits)
            scale = isempty(cfg.group_control_scale) ? 1.0 : cfg.group_control_scale[g]
            r = group_allocation_residual(excess, r, multiplier, scale)
        end
    end
    r += 0*state.GroupSurfacePhaseRates[1, g] + 0*state.GroupReservoirRates[1, g]
    for other in model.domain.allocation_stencils[g]
        r += 0*multipliers[other] + 0*state.GroupSurfacePhaseRates[1, other] +
            0*state.GroupReservoirRates[1, other]
    end
    out[1] = r
    return out
end

function Jutul.update_equation_in_entity!(out, i, state, state0, eq::WellReservoirVolumeRateEquation, model, dt, ldisc = nothing)
    out[1] = state.WellReservoirVolumeRate[i]*si_unit(:day)
    return out
end

function rate_limit_excess(rate, limit)
    return (rate - limit)/max(abs(value(limit)), 1/si_unit(:day))
end

function group_allowance_excess(rate, guide, multiplier)
    # In the interior this bounds the rate by guide*m/(1-m). Use the
    # equivalent inequality that is regular at both ends of the interval.
    # Scale by the allowance numerator so a zero allocation has an absolute
    # rate tolerance even for a well with a large BHP potential.
    allocation = multiplier*guide
    return ((1 - multiplier)*rate - allocation)/max(value(allocation), 1/si_unit(:day))
end

function advanced_well_control_equation(ctrl, cond, well, model, state)
    cfg = state.WellGroupConfiguration
    schedule = cfg.schedule
    i = cond.idx
    if ctrl isa DisabledControl || is_zero_rate_control(ctrl)
        return cond.total_mass_rate
    elseif isnothing(schedule) && ctrl.target isa GroupRateTarget
        return well_control_equation(ctrl, cond, well, model, state)
    end
    direction = ctrl isa ProducerControl ? -1 : 1
    target = ctrl.target
    vfp = isnothing(schedule) ? nothing : schedule.vfp[i]
    requested = translate_target_to_symbol(target, shortname = true)
    pressure_excess = -Inf
    rate_excess = -Inf
    if target isa BottomHolePressureTarget
        pressure_excess = direction*(cond.bottom_hole_pressure - target.value)/si_unit(:bar)
    elseif target isa Union{TotalReservoirRateTarget, ReservoirVoidageTarget}
        rate_excess = rate_limit_excess(direction*advanced_well_rate(model, state, i, :resv), direction*target.value)
    elseif target isa TubingHeadPressureTarget
        isnothing(vfp) && throw(ArgumentError("THP control for $well requires a VFP table."))
        # The tubing target and the network bound are combined below.
    else
        v = well_target_value(ctrl, target, cond, well, model, state)
        t = get_control_target_value(ctrl, target, cond, well, model, state)
        rate_excess = rate_limit_excess(direction*v, direction*t)
    end
    limits = current_limits(cfg, well)
    if !isnothing(limits)
        for (key, limit) in pairs(limits)
            key == requested && continue
            if key == :bhp
                pressure_excess = facility_max(pressure_excess,
                    direction*(cond.bottom_hole_pressure - limit)/si_unit(:bar))
            elseif key == :thp && isnothing(vfp)
                throw(ArgumentError("THP limit for $well requires a VFP table."))
            elseif key in (:rate, :mrat, :orat, :wrat, :grat, :lrat, :resv_rate)
                q = advanced_well_rate(model, state, i, key)
                rate_excess = facility_max(rate_excess, rate_limit_excess(direction*q, abs(limit)))
            end
        end
    end
    if !isnothing(schedule)
        if !isnothing(vfp)
            thp = facility_thp_limit(vfp, ctrl, model.domain, state, i)
            if isfinite(value(thp))
                pressure_excess = facility_max(pressure_excess,
                    vfp_pressure_excess(vfp, thp, cond, state, model, direction))
            end
        end
        g = schedule.well_group[i]
        if g != 0
            m = state.GroupRateMultiplier[g]
            q = advanced_well_rate(model, state, i, schedule.well_basis[i])
            guide = isempty(cfg.well_allocation_guides) ? guide_potential(state, i) : cfg.well_allocation_guides[i]
            rate_excess = facility_max(rate_excess, group_allowance_excess(direction*q, guide, m))
        end
    end
    # A pressure bound that would reverse the well direction permits zero
    # flow. Rate violations remain active even when the well is close to shut.
    pressure_or_shut = facility_min(pressure_excess, direction*cond.total_mass_rate)
    return facility_max(rate_excess, pressure_or_shut)
end

function update_voidage_replacement!(state, schedule::FacilitySchedule)
    for (g, limits) in enumerate(schedule.limits)
        for limit in limits
            if limit.quantity == :vrep
                production = value(state.GroupReservoirRates[1, limit.source])
                other_injection = value(other_injection_rate(state, limit))
                target = max(value(limit.source_factor)*production - other_injection, 0.0)
                r = state.VoidageReplacementRate[g]
                state.VoidageReplacementRate[g] = Jutul.replace_value(r, target)
            end
        end
    end
    return nothing
end
