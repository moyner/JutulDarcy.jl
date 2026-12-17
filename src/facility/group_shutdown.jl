# Shutdown checks follow physical membership, including wells operating under
# individual constraints and child groups that decline parent allocation.
function group_shutdown_rules(shutdown, members, children, parent)
    rules = GroupShutdownRule[]
    isempty(shutdown) && return rules
    function depth(g)
        d = 0
        while parent[g] != 0
            d += 1
            g = parent[g]
        end
        return d
    end
    function collect_wells!(indices, g)
        append!(indices, members[g])
        for child in children[g]
            collect_wells!(indices, child)
        end
        return indices
    end
    # The more specific group acts first. Preserve deck phase order for
    # concurrent violations in the same group.
    sort!(shutdown; by = pair -> -depth(first(pair)))
    for (g, limit) in shutdown
        wells = collect_wells!(Int[], g)
        push!(rules, GroupShutdownRule(g, limit.quantity, limit.value, wells))
    end
    return rules
end

is_group_minimum(quantity) = quantity in (:min_orat, :min_grat)

function shutdown_ratio_phases(quantity)
    quantity == :wct && return (:wrat, :lrat)
    quantity == :gor && return (:grat, :orat)
    quantity == :wgr && return (:wrat, :grat)
    return nothing
end

function production_ratio(q, reference)
    q > 0 || return 0.0
    return reference > 0 ? q/reference : Inf
end

function shutdown_measurement(model, state, rule)
    production(q) = -value(advanced_group_rate(model, state, rule.group, q))
    quantity = rule.quantity
    phases = shutdown_ratio_phases(quantity)
    if !isnothing(phases)
        return production_ratio(production(first(phases)), production(last(phases)))
    elseif is_group_minimum(quantity)
        return production(quantity == :min_orat ? :orat : :grat)
    end
    return production(quantity)
end

function worst_group_producer(model, state, rule)
    cfg = state.WellGroupConfiguration
    phases = shutdown_ratio_phases(rule.quantity)
    best = nothing
    best_score = (-Inf, -Inf)
    for i in rule.wells
        well = model.domain.well_symbols[i]
        ctrl = operating_control(cfg, well)
        ctrl isa ProducerControl && !is_zero_rate_control(ctrl) || continue
        # A still-operating producer in the shutdown set was just selected
        # by a child or an earlier phase. Let this subtree redistribute
        # before acting on the same production a second time.
        haskey(cfg.group_shutdowns, well) && return nothing
        # GECON compares the same ratio at group and well level. GCONPROD
        # ranks an offending phase relative to each well's preferred phase.
        numerator, denominator = isnothing(phases) ?
            (rule.quantity, cfg.schedule.preferred_rate[i]) : phases
        q = -value(advanced_well_rate(model, state, i, numerator))
        q > 0 || continue
        reference = -value(advanced_well_rate(model, state, i, denominator))
        score = (production_ratio(q, reference), q)
        if score > best_score || (score == best_score && isless(well, best))
            best, best_score = well, score
        end
    end
    return best
end

function Jutul.update_after_step!(storage, domain::WellGroup, model, dt, forces; time = NaN, kwarg...)
    state = storage.state
    cfg = state.WellGroupConfiguration
    schedule = cfg.schedule
    cfg.check_group_shutdown || return nothing
    # Commit only on acceptance. The just-solved interval retains its
    # flowing rates and controls. The following interval sees the closure.
    for rule in schedule.shutdown_rules
        rate = shutdown_measurement(model, state, rule)
        group = domain.group_symbols[rule.group]
        event(well) = GroupWellShutdown(group, rule.quantity, rate, rule.limit, time,
            well in schedule.stop_wells)
        if is_group_minimum(rule.quantity)
            rate < rule.limit || continue
            for i in rule.wells
                well = domain.well_symbols[i]
                operating_control(cfg, well) isa DisabledControl && continue
                get!(cfg.group_shutdowns, well, event(well))
            end
        elseif rate > rule.limit
            well = worst_group_producer(model, state, rule)
            isnothing(well) || (cfg.group_shutdowns[well] = event(well))
        end
    end
    return nothing
end

function apply_group_shutdowns(wsol, storage, model, forces)
    # Disable perforations as well as the surface connection. Otherwise a
    # zero-rate producer may still transfer fluid between reservoir layers.
    # The scheduled forces can be shared by many steps and simulation runs.
    result = forces
    for key in wsol.facilities
        s, = Jutul.submodel_evaluation_pair(storage, model, key)
        cfg = s.state.WellGroupConfiguration
        if !isnothing(cfg.action_state) && !isnothing(cfg.action_state.overrides)
            result = merge(result, cfg.action_state.overrides)
        end
        mask_source = result
        for (well, shutdown) in cfg.group_shutdowns
            shutdown.stop && continue # STOP permits crossflow. SHUT isolates the well.
            result === mask_source && (result = copy(mask_source))
            k = WellMerging.merged_well_key(model, well)
            domain = physical_representation(model[k])
            wf = result[k]
            if wf.mask === mask_source[k].mask
                # Copy only once even when several wells share a model.
                mask = isnothing(wf.mask) ? PerforationMask(ones(length(domain.perforations.self))) : copy(wf.mask)
                result[k] = merge(wf, (; mask))
            end
            result[k].mask.values[WellMerging.well_perforations(domain, well)] .= 0
        end
    end
    return result
end
