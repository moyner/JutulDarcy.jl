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

function worst_group_producer(model, state, rule)
    cfg = state.WellGroupConfiguration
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
        q = -value(advanced_well_rate(model, state, i, rule.quantity))
        q > 0 || continue
        preferred = -value(advanced_well_rate(model, state, i, cfg.schedule.preferred_rate[i]))
        # Rank by offending production per unit of the well's preferred
        # product. For equal ratios remove the larger contributor first.
        score = (preferred > 0 ? q/preferred : Inf, q)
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
        rate = -value(advanced_group_rate(model, state, rule.group, rule.quantity))
        rate > rule.limit || continue
        well = worst_group_producer(model, state, rule)
        isnothing(well) && continue
        group = domain.group_symbols[rule.group]
        cfg.group_shutdowns[well] = GroupWellShutdown(group, rule.quantity, rate, rule.limit, time)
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
        for well in keys(cfg.group_shutdowns)
            result === forces && (result = copy(forces))
            k = WellMerging.merged_well_key(model, well)
            domain = physical_representation(model[k])
            wf = result[k]
            if wf.mask === forces[k].mask
                # Copy only once even when several wells share a model.
                mask = isnothing(wf.mask) ? PerforationMask(ones(length(domain.perforations.self))) : copy(wf.mask)
                result[k] = merge(wf, (; mask))
            end
            result[k].mask.values[WellMerging.well_perforations(domain, well)] .= 0
        end
    end
    return result
end
