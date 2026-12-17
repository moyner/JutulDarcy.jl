const DECK_PRODUCTION = :PRODUCTION
const DECK_FACILITY_STREAMS = (DECK_PRODUCTION, :WATER, :OIL, :GAS)

deck_injection_stream(phase) = phase == "WAT" ? :WATER : Symbol(phase)
unspecified_shut_stream(rec) = rec[2] == "Default" && rec[3] in ("SHUT", "STOP")
deck_group_symbol(group, stream) = Symbol(group, "_", stream)

# Build the union of possible connections before allocating primary variables.
# Flow direction, membership and ancestry can change independently. Taking the
# closure over possible parents is conservative even when actions are conditional.
function deck_facility_topology(schedule, actions = nothing; streams = :reachable)
    streams in (:reachable, :all) || throw(ArgumentError("facility_streams must be :reachable or :all."))
    names = Set([:FIELD])
    parents = Dict{Symbol, Set{Symbol}}()
    memberships = Dict{Symbol, Set{Symbol}}()
    roles = Dict{Symbol, Set{Symbol}}()
    required = Set{Tuple{Symbol, Symbol}}()
    for (well, spec) in schedule["WELSPECS"]
        group = Symbol(spec.group)
        push!(names, group)
        memberships[Symbol(well)] = Set([group])
        roles[Symbol(well)] = Set([DECK_PRODUCTION])
    end
    steps = schedule["STEPS"]
    for step in (isnothing(actions) ? steps : Iterators.flatten((steps, actions.structure)))
        for record in get(step, "GRUPTREE", ())
            child, parent = Symbol.(record[1:2])
            push!(names, child, parent)
            push!(get!(Set{Symbol}, parents, child), parent)
        end
        for record in get(step, "WELSPECS", ())
            group = Symbol(record[2])
            push!(names, group)
            push!(memberships[Symbol(record[1])], group)
        end
        for key in ("WCONINJE", "WCONINJH", "WCONINJ"), rec in get(step, key, ())
            haskey(roles, Symbol(rec[1])) || throw(ArgumentError("$key references unknown well $(rec[1])."))
            unspecified_shut_stream(rec) && continue
            push!(roles[Symbol(rec[1])], deck_injection_stream(rec[2]))
        end
        for key in ("GCONPROD", "GCONINJE", "GEFAC", "GCONSALE", "GCONSUMP", "GECON")
            for record in get(step, key, ())
                group = Symbol(record[1])
                push!(names, group)
                if key == "GCONINJE"
                    push!(required, (group, deck_injection_stream(record[2])))
                    for source in record[11:12]
                        isempty(source) || push!(names, Symbol(source))
                    end
                elseif key == "GCONSALE"
                    push!(required, (group, :GAS))
                end
            end
        end
    end
    for (well, groups) in memberships, group in groups, stream in roles[well]
        push!(required, (group, stream))
    end
    # Production is the physical group index, including for mixed-stream
    # economic shutdowns and for wells awaiting their first control.
    for name in names
        push!(required, (name, DECK_PRODUCTION))
    end
    pending = collect(required)
    while !isempty(pending)
        group, stream = pop!(pending)
        stream in DECK_FACILITY_STREAMS || throw(ArgumentError("Unsupported injection stream $stream."))
        group == :FIELD && continue
        push!(required, (:FIELD, stream))
        for parent in get(parents, group, ())
            link = (parent, stream)
            if !(link in required)
                push!(required, link)
                push!(pending, link)
            end
        end
    end
    symbols = [deck_group_symbol(g, s) for g in sort!(collect(names)) for s in DECK_FACILITY_STREAMS
        if streams == :all || (g, s) in required]
    return (; symbols, memberships, roles)
end

function deck_economic_limits(record)
    name, oil, gas, wct, gor, wgr, action, end_run, max_open = record
    end_run == "NO" || throw(ArgumentError("GECON END_RUN=$end_run for $name is unsupported."))
    max_open == 0 || throw(ArgumentError("GECON MAX_OPEN_WELLS for $name is unsupported."))
    limits = FacilityGroupLimit[]
    # Minimum production always closes the group. WORKOVER only applies
    # to ratio limits. A replacement record may disable all criteria.
    oil > 0 && push!(limits, FacilityGroupLimit(:min_orat, oil))
    gas > 0 && push!(limits, FacilityGroupLimit(:min_grat, gas))
    if action == "WELL"
        for (quantity, limit) in ((:wct, wct), (:gor, gor), (:wgr, wgr))
            limit > 0 && push!(limits, FacilityGroupLimit(quantity, limit))
        end
    elseif action != "NONE"
        throw(ArgumentError("GECON workover $action for $name is unsupported."))
    end
    return limits
end

function deck_production_limits(record)
    group, mode = record[1:2]
    modes = ("ORAT", "WRAT", "GRAT", "LRAT", "RESV")
    quantities = (:orat, :wrat, :grat, :lrat, :resv)
    mode in ("NONE", "FLD", modes...) ||
        throw(ArgumentError("Unsupported GCONPROD mode $mode for $group."))
    chosen = findfirst(==(mode), modes)
    limits = FacilityGroupLimit[]
    shutdown = FacilityGroupLimit[]
    for (i, q) in enumerate(quantities)
        rate = record[i == 5 ? 14 : i + 2]
        action = 2 <= i <= 4 && !isempty(record[9 + i]) ? record[9 + i] : record[7]
        if chosen == i || (action in ("RATE", "WELL") && isfinite(rate))
            isfinite(rate) && rate >= 0 ||
                throw(ArgumentError("GCONPROD $group $mode needs a finite nonnegative target."))
            # An explicitly selected target always remains a rate equation.
            # Resolve inherited FLD targets against the current tree below.
            discrete = action == "WELL" && chosen != i && q != :resv
            push!(discrete ? shutdown : limits, FacilityGroupLimit(q, rate))
        end
    end
    basis = isnothing(chosen) ? :rate : quantities[chosen]
    guide = record[10] in ("OIL", "WAT", "GAS", "LIQ") && isfinite(record[9]) ? record[9] : 0.0
    return (; limits, basis, responds = record[8] != "NO", guide, shutdown, inherit = mode == "FLD")
end

function deck_injection_limits(record, group_position)
    group, stream, mode = record[1:3]
    stream = deck_injection_stream(stream)
    surface = stream == :WATER ? :wrat : stream == :OIL ? :orat : :grat
    modes = ("RATE", "RESV", "REIN", "VREP")
    mode in ("NONE", "FLD", modes...) ||
        throw(ArgumentError("Unsupported GCONINJE mode $mode for $group."))
    limits = FacilityGroupLimit[]
    for (i, quantity) in enumerate((surface, :resv, surface, :vrep))
        v = record[3 + i]
        if !isfinite(v)
            mode != modes[i] || throw(ArgumentError("GCONINJE $group $mode needs a finite target."))
            continue
        end
        v >= 0 || throw(ArgumentError("GCONINJE $group $mode needs a nonnegative target."))
        source = 0
        if i >= 3
            name = record[8 + i]
            name = isempty(name) ? group : name
            source = group_position[deck_group_symbol(name, DECK_PRODUCTION)]
        end
        other = Int[]
        if quantity in (:resv, :vrep)
            for ph in DECK_FACILITY_STREAMS
                ph in (stream, DECK_PRODUCTION) && continue
                j = get(group_position, deck_group_symbol(group, ph), 0)
                j == 0 || push!(other, j)
            end
        end
        push!(limits, FacilityGroupLimit(quantity, source == 0 ? v : 0.0;
            source, source_factor = source == 0 ? 0.0 : -v, other_injection = other))
    end
    basis = mode in ("RESV", "VREP") ? :resv : surface
    guide = record[10] in ("RATE", "RESV") ? record[9] : 0.0
    return (; limits, basis, responds = record[8] != "NO" || mode == "FLD", guide)
end

function apply_gas_sales!(limits, positions, sales, consumption)
    # For signed production P <= 0 and injection I >= 0, net sales are
    # -available*P + imports - fuel - I. Use injection to meet the sales
    # target and curtail production only if the upper sales bound binds.
    for intervals in limits
        for (i, limit) in enumerate(intervals)
            if limit.quantity == :grat && limit.source != 0
                available, net = get(consumption, limit.source, (1.0, 0.0))
                fraction = -limit.source_factor
                intervals[i] = FacilityGroupLimit(:grat, fraction*net;
                    source = limit.source, source_factor = -fraction*available)
            end
        end
    end
    for (name, rec) in sales
        _, target, upper, lower, action = rec
        prod = positions[deck_group_symbol(name, DECK_PRODUCTION)]
        inj = positions[deck_group_symbol(name, :GAS)]
        if target < 0
            push!(limits[inj], FacilityGroupLimit(:grat, 0.0))
            continue
        end
        isfinite(target) && 0 <= lower <= target <= upper ||
            throw(ArgumentError("Invalid sales target or bounds for $name."))
        action in ("NONE", "RATE") || throw(ArgumentError("Unsupported GCONSALE action $action."))
        available, net = get(consumption, prod, (1.0, 0.0))
        push!(limits[inj], FacilityGroupLimit(:grat, net - target;
            source = prod, source_factor = -available))
        if action == "RATE" && isfinite(upper) && available > 0
            push!(limits[prod], FacilityGroupLimit(:grat, (upper - net)/available;
                source = inj, source_factor = 1/available))
        end
    end
end

function deck_well_vfp_record(key, rec)
    if key == "WCONPROD"
        return (injection = false, table = Int(rec[11]), lift = rec[12], limit = rec[10],
            thp_control = rec[2] == "OPEN" && rec[3] == "THP")
    elseif key == "WCONHIST"
        lift = rec[8] isa Number ? rec[8] : something(tryparse(Float64, rec[8]), 0.0)
        limit = rec[3] == "THP" ? rec[9] : Inf
        return (injection = false, table = Int(rec[7]), lift, limit,
            thp_control = rec[2] == "OPEN" && rec[3] == "THP")
    elseif key == "WCONINJE"
        return (injection = true, table = Int(rec[9]), lift = 0.0, limit = rec[8],
            thp_control = rec[3] == "OPEN" && rec[4] == "THP")
    elseif key == "WCONINJH"
        # Observed THP is a history match output, not an operating limit.
        limit = rec[12] == "THP" ? rec[6] : Inf
        return (injection = true, table = Int(rec[7]), lift = 0.0, limit,
            thp_control = rec[3] == "OPEN" && rec[12] == "THP")
    end
    return (injection = true, table = 0, lift = 0.0, limit = Inf, thp_control = false)
end

# Each stream has its own FIELD root. A node with one physical parent is
# reachable from exactly one root unless its chain contains a cycle.
function facility_group_order(parent, children, names)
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
        throw(ArgumentError("Cycle in GRUPTREE prevents $(names[first(missing)]) from reaching FIELD."))
    end
    return order, depth
end

function parse_facility_schedules(model, data; group_shutdown_interval = :report, replay_from = nothing)
    group_shutdown_interval in (:report, :ministep) ||
        throw(ArgumentError("group_shutdown_interval must be :report or :ministep."))
    facility = model[:Facility]
    domain = facility.domain
    positions = Dict(s => i for (i, s) in enumerate(domain.group_symbols))
    nw = length(domain.well_symbols)
    ng = length(domain.group_symbols)
    schedule = data["SCHEDULE"]
    membership = Dict(Symbol(name) => Symbol(spec.group) for (name, spec) in schedule["WELSPECS"])
    tree = Dict{Symbol, Symbol}()
    factors = Dict{Symbol, Float64}()
    streams = Dict{Symbol, Symbol}()
    production = Dict{Symbol, Any}()
    economics = Dict{Int, Vector{FacilityGroupLimit}}()
    stop_wells = Set{Symbol}()
    injection = Dict{Symbol, Any}()
    sales = Dict{Symbol, Vector{Any}}()
    consumption = Dict{Int, Tuple{Float64, Float64}}()
    guides = Dict{Symbol, Any}()
    guide_formula = nothing
    table_by_well = Dict{Symbol, Any}()
    adjustments = Dict{Symbol, Tuple{Float64, Float64}}()
    prod_tables = Dict{Int, Any}()
    inj_tables = Dict{Int, Any}()
    for name in ("PROPS", "SOLUTION", "SCHEDULE")
        section = get(data, name, (;))
        haskey(section, "VFPPROD") && merge!(prod_tables, section["VFPPROD"])
        haskey(section, "VFPINJ") && merge!(inj_tables, section["VFPINJ"])
    end
    depth = map(domain.well_symbols) do w
        centers = model[w].data_domain[:cell_centroids]
        return size(centers, 1) < 3 ? 0.0 : centers[3, 1]
    end
    out = FacilitySchedule[]
    preferred = Dict(Symbol(name) => spec.preferred_phase for (name, spec) in schedule["WELSPECS"])
    open_wells = Set{Symbol}()
    for (step_index, step) in enumerate(schedule["STEPS"])
        haskey(step, "VFPPROD") && merge!(prod_tables, step["VFPPROD"])
        haskey(step, "VFPINJ") && merge!(inj_tables, step["VFPINJ"])
        if haskey(step, "GUIDERAT")
            rec = step["GUIDERAT"]
            phase = Symbol(rec[2])
            phase in (:NONE, :OIL, :LIQ, :GAS, :RES) ||
                throw(ArgumentError("GUIDERAT phase $phase is unsupported."))
            rec[1] >= 0 && 0 <= rec[10] <= 1 ||
                throw(ArgumentError("Invalid GUIDERAT calculation interval or damping factor."))
            units = GeoEnergyIO.InputParser.current_unit_system(data)
            guide_formula = phase == :NONE ? nothing : FacilityGuideRate(;
                phase, coefficients = Tuple(Float64.(rec[3:8])), interval = rec[1],
                allow_increase = rec[9] == "YES", damping = rec[10],
                liquid_unit = convert_between_unit_systems(1.0, :liquid_rate_surface; from = units),
                gas_unit = convert_between_unit_systems(1.0, :gas_rate_surface; from = units))
        end
        for rec in get(step, "GRUPTREE", [])
            rec[1] == "FIELD" && throw(ArgumentError("GRUPTREE cannot assign a parent to FIELD."))
            tree[Symbol(rec[1])] = Symbol(rec[2])
        end
        for rec in get(step, "WELSPECS", [])
            membership[Symbol(rec[1])] = Symbol(rec[2])
            preferred[Symbol(rec[1])] = rec[6]
            well = Symbol(rec[1])
            rec[9] == "STOP" ? push!(stop_wells, well) : delete!(stop_wells, well)
        end
        for rec in get(step, "GEFAC", [])
            0 < rec[2] <= 1 || throw(ArgumentError("GEFAC for $(rec[1]) must be in (0, 1]."))
            factors[Symbol(rec[1])] = rec[2]
        end
        for rec in get(step, "GCONPROD", [])
            production[deck_group_symbol(rec[1], DECK_PRODUCTION)] = deck_production_limits(rec)
        end
        for rec in get(step, "GECON", [])
            g = positions[deck_group_symbol(rec[1], DECK_PRODUCTION)]
            economics[g] = deck_economic_limits(rec)
        end
        for rec in get(step, "GCONINJE", [])
            id = deck_group_symbol(rec[1], deck_injection_stream(rec[2]))
            injection[id] = deck_injection_limits(rec, positions)
            name = Symbol(rec[1])
            if rec[2] == "GAS" && haskey(sales, name) && sales[name][2] < 0
                delete!(sales, name)
            end
        end
        for rec in get(step, "GCONSALE", [])
            sales[Symbol(rec[1])] = rec
        end
        for (name, fuel, imports, node) in get(step, "GCONSUMP", [])
            isempty(node) || throw(ArgumentError("GCONSUMP network nodes are unsupported."))
            fuel >= -1 && imports >= 0 || throw(ArgumentError("Invalid GCONSUMP rates for $name."))
            prod = positions[deck_group_symbol(name, DECK_PRODUCTION)]
            consumption[prod] = (1 + min(fuel, 0.0), imports - max(fuel, 0.0))
        end
        for rec in get(step, "WGRUPCON", [])
            guides[Symbol(rec[1])] = rec
        end
        # OPEN events from preceding commands in this same transition
        # must survive even when another command follows them.
        if isnothing(replay_from) || step_index <= replay_from
            open_wells = Set{Symbol}()
        end
        for (key, records) in pairs(step)
            if key in ("WCONPROD", "WCONHIST", "WCONINJE", "WCONINJ", "WCONINJH")
                for rec in records
                    well = Symbol(rec[1])
                    spec = deck_well_vfp_record(key, rec)
                    rec[spec.injection ? 3 : 2] == "OPEN" && push!(open_wells, well)
                    # A status-only closure has no new fluid. Keep the
                    # previous stream for the balance and any later reopen.
                    if !(spec.injection && unspecified_shut_stream(rec))
                        streams[well] = spec.injection ? deck_injection_stream(rec[2]) : DECK_PRODUCTION
                    end
                    table_by_well[well] = spec
                end
            elseif key == "WELOPEN"
                for rec in records
                    if rec[2] == "OPEN" && all(==(-1), rec[3:7])
                        push!(open_wells, Symbol(rec[1]))
                    end
                end
            elseif key == "WELTARG"
                for rec in records
                    well = Symbol(rec[1])
                    mode, setting = rec[2:3]
                    mode in ("THP", "VFP", "LIFT") || continue
                    spec = get(table_by_well, well, nothing)
                    isnothing(spec) && throw(ArgumentError("WELTARG $mode for $well requires a previous well control."))
                    if mode == "VFP"
                        isinteger(setting) && setting >= 0 ||
                            throw(ArgumentError("Invalid WELTARG VFP table number $setting for $well."))
                        spec = merge(spec, (table = Int(setting),))
                    elseif mode == "LIFT"
                        spec.injection && throw(ArgumentError("WELTARG LIFT is only valid for producers."))
                        spec = merge(spec, (lift = setting,))
                    else
                        spec = merge(spec, (limit = setting,))
                    end
                    table_by_well[well] = spec
                end
            end
        end
        for rec in get(step, "WVFPDP", [])
            adjustments[Symbol(rec[1])] = (rec[2], rec[3])
        end
        !isnothing(replay_from) && step_index < length(schedule["STEPS"]) && continue
        group_limits = [FacilityGroupLimit[] for _ in 1:ng]
        group_guide = zeros(ng)
        basis = fill(:rate, ng)
        control_parent = zeros(Int, ng)
        physical_parent = zeros(Int, ng)
        children = [Int[] for _ in 1:ng]
        efficiency = ones(ng)
        for (g, group_key) in enumerate(domain.group_symbols)
            split_at = findlast(==('_'), String(group_key))
            name = Symbol(String(group_key)[1:prevind(String(group_key), split_at)])
            stream = Symbol(String(group_key)[nextind(String(group_key), split_at):end])
            entry = get(stream == DECK_PRODUCTION ? production : injection, group_key, nothing)
            if !isnothing(entry)
                append!(group_limits[g], entry.limits)
                basis[g] = entry.basis
                group_guide[g] = entry.guide
            end
            if name != :FIELD
                parent = positions[deck_group_symbol(get(tree, name, :FIELD), stream)]
                physical_parent[g] = parent
                push!(children[parent], g)
                if isnothing(entry) || entry.responds
                    control_parent[g] = parent
                end
                efficiency[g] = get(factors, name, 1.0)
            end
        end
        apply_gas_sales!(group_limits, positions, sales, consumption)
        order, group_depth = facility_group_order(physical_parent, children, domain.group_symbols)
        # Physical ancestry determines uptime and inherited FLD actions.
        # A control break only cuts the chain used for guide allocation.
        uptime = copy(efficiency)
        inherited = fill(:rate, ng)
        for g in order
            p = physical_parent[g]
            if p != 0
                uptime[g] *= uptime[p]
                inherited[g] = basis[p] == :rate ? inherited[p] : basis[p]
            end
        end
        shutdown = Tuple{Int, FacilityGroupLimit}[]
        for (g, key) in enumerate(domain.group_symbols)
            if haskey(economics, g)
                append!(shutdown, ((g, limit) for limit in economics[g]))
            end
            entry = get(production, key, nothing)
            isnothing(entry) && continue
            for limit in entry.shutdown
                if entry.inherit && inherited[g] == limit.quantity
                    push!(group_limits[g], limit)
                else
                    push!(shutdown, (g, limit))
                end
            end
        end
        allocation_basis = Vector{Union{Nothing, Symbol}}(nothing, ng)
        for g in order
            p = control_parent[g]
            if p != 0 && !isnothing(allocation_basis[p])
                allocation_basis[g] = allocation_basis[p]
            elseif !isempty(group_limits[g])
                allocation_basis[g] = basis[g]
            end
        end
        members = [Int[] for _ in 1:ng]
        well_group = zeros(Int, nw)
        well_group_efficiency = ones(nw)
        well_basis = fill(:rate, nw)
        well_guide = fill(-1.0, nw)
        well_guide_scale = ones(nw)
        vfp = Union{Nothing, WellVFP}[nothing for _ in 1:nw]
        for (w, name) in enumerate(domain.well_symbols)
            stream = get(streams, name, DECK_PRODUCTION)
            g = positions[deck_group_symbol(membership[name], stream)]
            push!(members[g], w)
            well_group_efficiency[w] = uptime[g]
            guide = get(guides, name, nothing)
            if !isnothing(allocation_basis[g]) && (isnothing(guide) || guide[2] != "NO")
                well_group[w] = g
                well_basis[w] = allocation_basis[g]
                if !isnothing(guide)
                    well_guide[w] = guide[3]
                    well_guide_scale[w] = guide[5]
                end
            end
            settings = get(table_by_well, name, nothing)
            if !isnothing(settings) && settings.thp_control && settings.table <= 0
                throw(ArgumentError("THP control for $name requires a VFP table."))
            elseif !isnothing(settings) && settings.table > 0
                tables = settings.injection ? inj_tables : prod_tables
                table = get(tables, settings.table, nothing)
                isnothing(table) && throw(ArgumentError("Undefined VFP table $(settings.table) for well $name."))
                lift = settings.lift*get(table, :alq_scale, 1.0)
                dp, scale = get(adjustments, name, (0.0, 1.0))
                limit = settings.limit > 0 ? settings.limit : Inf
                vfp[w] = WellVFP(table, lift, depth[w], dp, scale, limit)
            end
        end
        # A minimum-rate breach closes the entire physical group, including
        # injectors whose balances belong to a different stream.
        shutdown_members = members
        if any(pair -> is_group_minimum(last(pair).quantity), shutdown)
            shutdown_members = [Int[] for _ in 1:ng]
            for (w, name) in enumerate(domain.well_symbols)
                g = positions[deck_group_symbol(membership[name], DECK_PRODUCTION)]
                push!(shutdown_members[g], w)
            end
        end
        rules = group_shutdown_rules(shutdown, shutdown_members, children, group_depth)
        preferred_rate = map(domain.well_symbols) do name
            phase = preferred[name]
            phase == "GAS" ? :grat : phase in ("WAT", "WATER") ? :wrat : :orat
        end
        push!(out, FacilitySchedule(members, children, order, efficiency, well_group_efficiency,
            control_parent, group_limits, group_guide,
            well_group, well_basis, well_guide, well_guide_scale, vfp, guide_formula,
            rules, preferred_rate, open_wells, copy(stop_wells), step_index, group_shutdown_interval))
    end
    isnothing(replay_from) && facility_schedule_stencils!(domain, out)
    return out
end
