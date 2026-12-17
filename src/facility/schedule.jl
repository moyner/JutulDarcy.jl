# Topology and allocation are shared by Julia schedules and the DATA reader.
function facility_group_order(parent, children, names; label = "group hierarchy")
    order = findall(iszero, parent)
    depth = zeros(Int, length(parent))
    cursor = 1
    while cursor <= length(order)
        g = order[cursor]
        for child in children[g]
            depth[child] = depth[g] + 1
            push!(order, child)
        end
        cursor += 1
    end
    if length(order) != length(parent)
        missing = setdiff(eachindex(parent), order)
        throw(ArgumentError("Cycle in $label involving $(names[first(missing)])."))
    end
    return order, depth
end

function facility_allocation_basis(order, control_parent, limits, basis)
    allocation = Vector{Union{Nothing, Symbol}}(nothing, length(order))
    for g in order
        p = control_parent[g]
        if p != 0 && !isnothing(allocation[p])
            allocation[g] = allocation[p]
        elseif !isempty(limits[g])
            allocation[g] = basis[g]
        end
    end
    return allocation
end

function facility_index(names, label)
    lookup = Dict(name => i for (i, name) in enumerate(names))
    length(lookup) == length(names) || throw(ArgumentError("Duplicate $label names."))
    return name -> get(lookup, name) do
        throw(ArgumentError("Unknown $label $name."))
    end
end

const FACILITY_RATE_BASES = (:rate, :orat, :grat, :wrat, :lrat, :resv)

function native_group_limit(q, spec, group, direction, g)
    q in FACILITY_RATE_BASES || q == :vrep || throw(ArgumentError("Unknown group rate $q."))
    if spec isa Real
        q == :vrep && throw(ArgumentError("Voidage replacement requires a production source."))
        isfinite(spec) && spec >= 0 || throw(ArgumentError("Invalid group limit $spec."))
        return FacilityGroupLimit(q, spec)
    end
    # Recycle a fraction of the positive production volume. Production
    # rates enter the facility equations with a negative sign.
    direction[g] == 1 || throw(ArgumentError("Recycling requires an injection group."))
    source = group(spec.source)
    direction[source] == -1 || throw(ArgumentError("Recycling requires a production source."))
    factor = spec.fraction
    isfinite(factor) && factor >= 0 || throw(ArgumentError("Invalid replacement fraction."))
    other = Int[group(name) for name in get(spec, :other_injection, ())]
    allunique(other) && all(i -> i != g && direction[i] == 1, other) &&
        (isempty(other) || q in (:resv, :vrep)) || throw(ArgumentError("Invalid other injection streams."))
    return FacilityGroupLimit(q, zero(factor); source, source_factor = -factor, other_injection = other)
end

"""
    FacilitySchedule(model; members, parents, limits, injection_groups, vfp, ...)

Construct one advanced facility report from well and group names. Pass the
result to `setup_reservoir_forces` as `facility_schedule`. Build all reports
before initializing the simulator so their combined sparsity is known.
Use SI units and positive group limits. An omitted group is unrestricted.
Each group is a production stream unless listed in `injection_groups`.

`members` defaults to the model's well groups. `parents` maps child to parent.
Set `basis` explicitly for allocation with multiple caps. Use `independent_wells`
or `independent_groups` to keep accounting without parent allocation.
`shutdown` maps production groups to named limits for discrete closures.
Use distinct `step` numbers for successive reports with reopening events.
"""
function FacilitySchedule(model::MultiModel; kwarg...)
    return FacilitySchedule(model[:Facility].domain; kwarg...)
end

function FacilitySchedule(domain::WellGroup;
        members = domain.group_to_wells, parents = (;), injection_groups = (),
        limits = (;), basis = (;), vfp = (;), efficiencies = (;),
        well_guides = (;), group_guides = (;), independent_wells = (), independent_groups = (),
        shutdown = (;), preferred_rate = (;), open_wells = (), stop_wells = (),
        step = 1, shutdown_interval = :report)
    domain.advanced || throw(ArgumentError("FacilitySchedule requires advanced_facility = true."))
    shutdown_interval in (:report, :ministep) || throw(ArgumentError("Invalid shutdown interval."))
    step > 0 || throw(ArgumentError("Report indices start at one."))
    group = facility_index(domain.group_symbols, "group")
    well = facility_index(domain.well_symbols, "well")
    ng, nw = length(domain.group_symbols), length(domain.well_symbols)
    direction = fill(-1, ng)
    for name in injection_groups
        direction[group(name)] = 1
    end
    physical = zeros(Int, ng)
    children = [Int[] for _ in 1:ng]
    for (name, parent) in pairs(parents)
        child, p = group(name), group(parent)
        direction[child] == direction[p] || throw(ArgumentError("Mixed production and injection hierarchy."))
        physical[child] = p
        push!(children[p], child)
    end
    order, depth = facility_group_order(physical, children, domain.group_symbols)
    control_parent = copy(physical)
    for name in independent_groups
        control_parent[group(name)] = 0
    end
    coefficient_type(settings) = mapreduce(typeof, promote_type, values(settings); init = Float64)
    efficiency = ones(coefficient_type(efficiencies), ng)
    for (name, factor) in pairs(efficiencies)
        0 < factor <= 1 || throw(ArgumentError("Invalid efficiency for $name."))
        efficiency[group(name)] = factor
    end
    uptime = copy(efficiency)
    for g in order
        p = physical[g]
        p == 0 || (uptime[g] *= uptime[p])
    end
    caps = [FacilityGroupLimit[] for _ in 1:ng]
    allocation = fill(:rate, ng)
    for (name, rates) in pairs(limits)
        g = group(name)
        for (q, spec) in pairs(rates)
            push!(caps[g], native_group_limit(q, spec, group, direction, g))
        end
        if !isempty(caps[g])
            q = first(caps[g]).quantity
            allocation[g] = q == :vrep ? :resv : q
        end
    end
    for (name, q) in pairs(basis)
        q in FACILITY_RATE_BASES || throw(ArgumentError("Unknown allocation basis $q."))
        allocation[group(name)] = q
    end
    inherited = facility_allocation_basis(order, control_parent, caps, allocation)
    direct = [Int[] for _ in 1:ng]
    assigned = falses(nw)
    well_group = zeros(Int, nw)
    well_basis = fill(:rate, nw)
    well_efficiency = ones(eltype(efficiency), nw)
    for (name, wells) in pairs(members)
        g = group(name)
        for w in wells
            i = well(w)
            assigned[i] && throw(ArgumentError("Duplicate group membership for $w."))
            assigned[i] = true
            push!(direct[g], i)
            well_efficiency[i] = uptime[g]
            if !isnothing(inherited[g])
                well_group[i] = g
                well_basis[i] = inherited[g]
            end
        end
    end
    for name in independent_wells
        well_group[well(name)] = 0
    end
    tables = Union{Nothing, WellVFP}[nothing for _ in 1:nw]
    for (name, table) in pairs(vfp)
        tables[well(name)] = table
    end
    guides = fill(-one(coefficient_type(well_guides)), nw)
    shares = zeros(coefficient_type(group_guides), ng)
    for (settings, lookup, target) in ((well_guides, well, guides), (group_guides, group, shares))
        for (name, rate) in pairs(settings)
            isfinite(rate) && rate > 0 || throw(ArgumentError("Invalid guide for $name."))
            target[lookup(name)] = rate
        end
    end
    discrete = Tuple{Int, FacilityGroupLimit}[]
    for (name, rules) in pairs(shutdown)
        g = group(name)
        direction[g] == -1 || throw(ArgumentError("Shutdown rules require a production group."))
        for (q, rate) in pairs(rules)
            (q in FACILITY_RATE_BASES || is_group_minimum(q) || !isnothing(shutdown_ratio_phases(q))) &&
                isfinite(rate) && rate >= 0 || throw(ArgumentError("Invalid shutdown rule $q for $name."))
            push!(discrete, (g, FacilityGroupLimit(q, rate)))
        end
    end
    rules = group_shutdown_rules(discrete, direct, children, depth)
    preferred = fill(:orat, nw)
    for (name, q) in pairs(preferred_rate)
        q in (:orat, :wrat, :grat) || throw(ArgumentError("Unknown preferred phase $q."))
        preferred[well(name)] = q
    end
    foreach(well, open_wells)
    foreach(well, stop_wells)
    schedule = FacilitySchedule(direct, children, order, efficiency, well_efficiency, direction,
        control_parent, caps, shares, well_group, well_basis, guides, ones(nw), tables,
        nothing, rules, preferred, Set{Symbol}(open_wells), Set{Symbol}(stop_wells), step, shutdown_interval)
    facility_schedule_stencils!(domain, (schedule,))
    return schedule
end

# Apply each group's uptime to both the connection and surface source.
# Flowing drawdown is unchanged while reservoir withdrawal is time averaged.
function apply_group_efficiencies!(wforce, model, controls, schedule)
    for (i, name) in enumerate(model[:Facility].domain.well_symbols)
        factor = schedule.well_group_efficiency[i]
        control = get(controls, name, DisabledControl())
        (isone(factor) || control isa DisabledControl) && continue
        controls[name] = replace_target(control, control.target; factor = factor*control.factor)
        key = WellMerging.merged_well_key(model, name)
        domain = physical_representation(model[key])
        wf = get(wforce, key, (mask = nothing,))
        old = get(wf, :mask, nothing)
        T = isnothing(old) ? typeof(factor) : promote_type(eltype(old.values), typeof(factor))
        weights = isnothing(old) ? ones(T, length(domain.perforations.reservoir)) : T.(old.values)
        weights[WellMerging.well_perforations(domain, name)] .*= factor
        wforce[key] = merge(wf, (mask = PerforationMask(weights),))
    end
    return wforce
end
