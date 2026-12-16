struct FacilityGroupLimit
    quantity::Symbol
    value::Float64
    source::Int
    other_injection::Vector{Int}
end

struct FacilityGuideRate
    phase::Symbol
    coefficients::NTuple{6, Float64}
end

FacilityGroupLimit(quantity, value, source = 0) = FacilityGroupLimit(quantity, value, source, Int[])

struct FacilitySchedule <: AbstractFacilitySchedule
    members::Vector{Vector{Int}}
    children::Vector{Vector{Int}}
    efficiency::Vector{Float64}
    control_parent::Vector{Int}
    limits::Vector{Vector{FacilityGroupLimit}}
    well_group::Vector{Int}
    well_basis::Vector{Symbol}
    well_guide::Vector{Float64}
    well_guide_scale::Vector{Float64}
    vfp::Vector{Union{Nothing, WellVFP}}
    guide_formula::Union{Nothing, FacilityGuideRate}
end

facility_max(a, b) = value(a) >= value(b) ? a : b
facility_min(a, b) = value(a) <= value(b) ? a : b

function facility_well_group_stencil(model, well)
    return model.domain.well_group_stencils[well]
end

function facility_schedule_stencils!(domain::WellGroup, schedules)
    for schedule in schedules
        for g in eachindex(domain.group_symbols)
            union!(domain.group_well_stencils[g], schedule.members[g])
            union!(domain.group_stencils[g], schedule.children[g])
            parent = schedule.control_parent[g]
            parent != 0 && union!(domain.group_stencils[g], (parent,))
            for limit in schedule.limits[g]
                limit.source != 0 && union!(domain.group_stencils[g], (limit.source,))
            end
        end
        for (i, g) in enumerate(schedule.well_group)
            g != 0 && union!(domain.well_group_stencils[i], (g,))
        end
    end
    return domain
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
            if !(operating_control(cfg, domain.well_symbols[w]) isa DisabledControl)
                r -= well_rate_for_group(state, kind, c, w)
            end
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
        for child in domain.group_stencils[g]
            r += 0*rates[c, child]
        end
        out[c] = r*group_rate_scale(kind)
    end
    return out
end

function facility_guide_rate(formula::FacilityGuideRate, qw, qo, qg)
    if formula.phase == :OIL
        rate, water, other = qo, qw, qg
    elseif formula.phase == :LIQ
        rate, water, other = qo + qw, qw, qg
    else
        rate, water, other = qg, qw, qo
    end
    rate <= 0 && return 0.0
    a, b, c, d, e, f = formula.coefficients
    denom = b
    !iszero(c) && (denom += c*(water/rate)^d)
    !iszero(e) && (denom += e*(other/rate)^f)
    return denom > 0 ? rate^a/denom : 0.0
end

function seed_group_multipliers!(state, model)
    cfg = state.WellGroupConfiguration
    schedule = cfg.schedule
    isnothing(schedule) && return nothing
    isempty(cfg.group_control_scale) || return nothing
    m = state.GroupRateMultiplier
    guides = zeros(length(m))
    for (well, g) in enumerate(schedule.well_group)
        control = operating_control(cfg, model.domain.well_symbols[well])
        control isa DisabledControl && continue
        while g != 0
            guides[g] += guide_potential(state, well)
            g = schedule.control_parent[g]
        end
    end
    guess = ones(length(m))
    scale = ones(length(m))
    for g in eachindex(m)
        guide = guides[g]
        guide <= 0 && continue
        for limit in schedule.limits[g]
            if limit.quantity == :vrep
                target = value(state.VoidageReplacementRate[g])
            elseif limit.source != 0
                target = -limit.value*value(advanced_group_rate(model, state, limit.source, limit.quantity))
            else
                target = limit.value
            end
            target = max(target, 0.0)
            guess[g] = min(guess[g], target/(guide + target))
        end
        scale[g] = clamp(guess[g], 1e-4, 1.0)
    end
    for g in eachindex(m)
        initial = guess[g]
        parent = schedule.control_parent[g]
        while parent != 0
            initial = min(initial, guess[parent])
            parent = schedule.control_parent[parent]
        end
        m[g] = Jutul.replace_value(m[g], initial)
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

function group_limit_excess(limit, g, state, model, direction)
    quantity = limit.quantity
    if quantity == :vrep
        target = state.VoidageReplacementRate[g]
        quantity = :resv
    elseif limit.source != 0
        # Reinjection follows the source group's current surface production.
        target = -limit.value*advanced_group_rate(model, state, limit.source, quantity)
    else
        target = limit.value
    end
    rate = direction*advanced_group_rate(model, state, g, quantity)
    return (rate - target)/max(abs(target), 1/si_unit(:day))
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
            name = model.domain.group_symbols[g]
            direction = endswith(String(name), "_PRODUCTION") ? -1 : 1
            excess = mapreduce(limit -> group_limit_excess(limit, g, state, model, direction), facility_max, limits)
            scale = isempty(cfg.group_control_scale) ? 1.0 : cfg.group_control_scale[g]
            excess *= scale
            norm_squared = excess^2 + r^2
            if !iszero(value(norm_squared))
                r = sqrt(norm_squared) + excess + r
            end
            # Complementarity at the lower bound allows an overcommitted
            # group to set participating wells to zero allocation.
            norm_squared = multiplier^2 + r^2
            r = if iszero(value(norm_squared))
                multiplier/scale
            else
                (multiplier + r - sqrt(norm_squared))/scale
            end
        end
    end
    r += 0*state.GroupSurfacePhaseRates[1, g] + 0*state.GroupReservoirRates[1, g]
    for other in model.domain.group_stencils[g]
        r += 0*multipliers[other] + 0*state.GroupSurfacePhaseRates[1, other]
    end
    out[1] = r
    return out
end

function Jutul.update_equation_in_entity!(out, i, state, state0, eq::WellReservoirVolumeRateEquation, model, dt, ldisc = nothing)
    out[1] = state.WellReservoirVolumeRate[i]*si_unit(:day)
    return out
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
    requested = translate_target_to_symbol(target, shortname = true)
    pressure_excess = -Inf
    rate_excess = -Inf
    if target isa BottomHolePressureTarget
        pressure_excess = direction*(cond.bottom_hole_pressure - target.value)/si_unit(:bar)
    elseif target isa Union{TotalReservoirRateTarget, ReservoirVoidageTarget}
        rate_excess = direction*(advanced_well_rate(model, state, i, :resv) - target.value)*si_unit(:day)
    elseif target isa TubingHeadPressureTarget
        pressure_excess = direction*(state.TubingHeadPressure[i] - target.value)/si_unit(:bar)
    else
        v = well_target_value(ctrl, target, cond, well, model, state)
        t = get_control_target_value(ctrl, target, cond, well, model, state)
        rate_excess = direction*(v - t)/target_scaling(target)
    end
    limits = current_limits(cfg, well)
    if !isnothing(limits)
        for (key, limit) in pairs(limits)
            key == requested && continue
            if key == :bhp
                pressure_excess = facility_max(pressure_excess,
                    direction*(cond.bottom_hole_pressure - limit)/si_unit(:bar))
            elseif key in (:rate, :mrat, :orat, :wrat, :grat, :lrat, :resv_rate)
                q = advanced_well_rate(model, state, i, key)
                rate_excess = facility_max(rate_excess, (direction*q - abs(limit))*si_unit(:day))
            end
        end
    end
    if !isnothing(schedule)
        vfp = schedule.vfp[i]
        if !isnothing(vfp) && isfinite(vfp.thp_limit)
            pressure_excess = facility_max(pressure_excess,
                direction*(state.TubingHeadPressure[i] - vfp.thp_limit)/si_unit(:bar))
        end
        g = schedule.well_group[i]
        if g != 0
            m = state.GroupRateMultiplier[g]
            if value(m) < 1 - 1e-10
                q = advanced_well_rate(model, state, i, schedule.well_basis[i])
                guide = max(value(state.WellPotential[i]), 1e-12)
                allowed = guide*m/(1 - m)
                rate_excess = facility_max(rate_excess, (direction*q - allowed)*si_unit(:day))
            end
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
                other_injection = sum(j -> value(state.GroupReservoirRates[1, j]), limit.other_injection; init = 0.0)
                target = max(-limit.value*production - other_injection, 0.0)
                r = state.VoidageReplacementRate[g]
                state.VoidageReplacementRate[g] = Jutul.replace_value(r, target)
            end
        end
    end
    return nothing
end
