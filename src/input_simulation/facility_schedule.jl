const DECK_PRODUCTION = :PRODUCTION
const DECK_FACILITY_STREAMS = (DECK_PRODUCTION, :WATER, :OIL, :GAS)

deck_injection_stream(phase) = phase == "WAT" ? :WATER : Symbol(phase)
deck_group_symbol(group, stream) = Symbol(group, "_", stream)

function deck_facility_group_symbols(schedule)
    names = Set([:FIELD])
    for spec in values(schedule["WELSPECS"])
        push!(names, Symbol(spec.group))
    end
    for step in schedule["STEPS"]
        for record in get(step, "GRUPTREE", [])
            union!(names, Symbol.(record[1:2]))
        end
        for key in ("WELSPECS", "GCONPROD", "GCONINJE", "GEFAC")
            ix = key == "WELSPECS" ? 2 : 1
            for record in get(step, key, [])
                push!(names, Symbol(record[ix]))
                if key == "GCONINJE"
                    for name in record[11:12]
                        isempty(name) || push!(names, Symbol(name))
                    end
                end
            end
        end
    end
    return vec([deck_group_symbol(name, stream) for stream in DECK_FACILITY_STREAMS, name in sort!(collect(names))])
end

function deck_production_limits(record)
    group, mode = record[1:2]
    modes = ("ORAT", "WRAT", "GRAT", "LRAT", "RESV")
    quantities = (:orat, :wrat, :grat, :lrat, :resv)
    mode in ("NONE", "FLD", modes...) ||
        throw(ArgumentError("Unsupported GCONPROD mode $mode for $group."))
    chosen = findfirst(==(mode), modes)
    limits = FacilityGroupLimit[]
    for (i, q) in enumerate(quantities)
        rate = record[i == 5 ? 14 : i + 2]
        action = 2 <= i <= 4 && !isempty(record[9 + i]) ? record[9 + i] : record[7]
        if chosen == i || (action in ("RATE", "WELL") && isfinite(rate))
            isfinite(rate) && rate >= 0 ||
                throw(ArgumentError("GCONPROD $group $mode needs a finite nonnegative target."))
            push!(limits, FacilityGroupLimit(q, rate))
        end
    end
    basis = isnothing(chosen) ? :rate : quantities[chosen]
    guide = record[10] in ("OIL", "WAT", "GAS", "LIQ") && isfinite(record[9]) ? record[9] : 0.0
    return (; limits, basis, responds = record[8] != "NO", guide)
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
        if quantity in (:resv, :vrep)
            other = [group_position[deck_group_symbol(group, ph)]
                for ph in DECK_FACILITY_STREAMS if ph != stream && ph != DECK_PRODUCTION]
            push!(limits, FacilityGroupLimit(quantity, v, source, other))
        else
            push!(limits, FacilityGroupLimit(quantity, v, source))
        end
    end
    basis = mode in ("RESV", "VREP") ? :resv : surface
    guide = record[10] in ("RATE", "RESV") ? record[9] : 0.0
    return (; limits, basis, responds = record[8] != "NO" || mode == "FLD", guide)
end

function deck_well_vfp_record(key, rec)
    if key == "WCONPROD"
        return (injection = false, table = Int(rec[11]), lift = rec[12], limit = rec[10],
            thp_control = rec[2] == "OPEN" && rec[3] == "THP")
    elseif key == "WCONHIST"
        lift = rec[8] isa Number ? rec[8] : something(tryparse(Float64, rec[8]), 0.0)
        return (injection = false, table = Int(rec[7]), lift, limit = Inf,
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

function parse_facility_schedules(model, data)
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
    injection = Dict{Symbol, Any}()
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
    for step in schedule["STEPS"]
        haskey(step, "VFPPROD") && merge!(prod_tables, step["VFPPROD"])
        haskey(step, "VFPINJ") && merge!(inj_tables, step["VFPINJ"])
        if haskey(step, "GUIDERAT")
            rec = step["GUIDERAT"]
            phase = Symbol(rec[2])
            phase in (:NONE, :OIL, :LIQ, :GAS) ||
                throw(ArgumentError("GUIDERAT phase $phase is unsupported."))
            guide_formula = phase == :NONE ? nothing : FacilityGuideRate(phase, Tuple(Float64.(rec[3:8])))
        end
        for rec in get(step, "GRUPTREE", [])
            tree[Symbol(rec[1])] = Symbol(rec[2])
        end
        for rec in get(step, "WELSPECS", [])
            membership[Symbol(rec[1])] = Symbol(rec[2])
        end
        for rec in get(step, "GEFAC", [])
            factors[Symbol(rec[1])] = rec[2]
        end
        for rec in get(step, "GCONPROD", [])
            production[deck_group_symbol(rec[1], DECK_PRODUCTION)] = deck_production_limits(rec)
        end
        for rec in get(step, "GCONINJE", [])
            id = deck_group_symbol(rec[1], deck_injection_stream(rec[2]))
            injection[id] = deck_injection_limits(rec, positions)
        end
        for rec in get(step, "WGRUPCON", [])
            guides[Symbol(rec[1])] = rec
        end
        for (key, records) in pairs(step)
            if key in ("WCONPROD", "WCONHIST", "WCONINJE", "WCONINJ", "WCONINJH")
                for rec in records
                    well = Symbol(rec[1])
                    spec = deck_well_vfp_record(key, rec)
                    streams[well] = spec.injection ? deck_injection_stream(rec[2]) : DECK_PRODUCTION
                    table_by_well[well] = spec
                end
            elseif key == "WELTARG"
                for rec in records
                    well = Symbol(rec[1])
                    if rec[2] == "THP" && haskey(table_by_well, well)
                        table_by_well[well] = merge(table_by_well[well], (limit = rec[3],))
                    end
                end
            end
        end
        for rec in get(step, "WVFPDP", [])
            adjustments[Symbol(rec[1])] = (rec[2], rec[3])
        end
        group_limits = [FacilityGroupLimit[] for _ in 1:ng]
        group_guide = zeros(ng)
        basis = fill(:rate, ng)
        control_parent = zeros(Int, ng)
        children = [Int[] for _ in 1:ng]
        efficiency = ones(ng)
        for (g, group_key) in enumerate(domain.group_symbols)
            split_at = findlast(==('_'), String(group_key))
            name = Symbol(String(group_key)[1:prevind(String(group_key), split_at)])
            stream = Symbol(String(group_key)[nextind(String(group_key), split_at):end])
            entry = get(stream == DECK_PRODUCTION ? production : injection, group_key, nothing)
            if !isnothing(entry)
                group_limits[g] = entry.limits
                basis[g] = entry.basis
                group_guide[g] = entry.guide
            end
            if name != :FIELD
                parent = positions[deck_group_symbol(get(tree, name, :FIELD), stream)]
                push!(children[parent], g)
                if isnothing(entry) || entry.responds
                    control_parent[g] = parent
                end
                efficiency[g] = get(factors, name, 1.0)
            end
        end
        for name in keys(tree)
            visited = Set([name])
            parent = get(tree, name, :FIELD)
            while parent != :FIELD
                parent in visited && throw(ArgumentError("Cycle in GRUPTREE at $parent."))
                push!(visited, parent)
                parent = get(tree, parent, :FIELD)
            end
        end
        members = [Int[] for _ in 1:ng]
        well_group = zeros(Int, nw)
        well_basis = fill(:rate, nw)
        well_guide = fill(-1.0, nw)
        well_guide_scale = ones(nw)
        vfp = Union{Nothing, WellVFP}[nothing for _ in 1:nw]
        for (w, name) in enumerate(domain.well_symbols)
            stream = get(streams, name, DECK_PRODUCTION)
            g = positions[deck_group_symbol(membership[name], stream)]
            push!(members[g], w)
            guide = get(guides, name, nothing)
            if isnothing(guide) || guide[2] != "NO"
                parent = g
                has_constraint = false
                while parent != 0
                    if !isempty(group_limits[parent])
                        has_constraint = true
                        well_basis[w] = basis[parent]
                    end
                    parent = control_parent[parent]
                end
                if has_constraint
                    well_group[w] = g
                    if !isnothing(guide)
                        well_guide[w] = guide[3]
                        well_guide_scale[w] = guide[5]
                    end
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
        push!(out, FacilitySchedule(members, children, efficiency, control_parent, group_limits, group_guide,
            well_group, well_basis, well_guide, well_guide_scale, vfp, guide_formula))
    end
    facility_schedule_stencils!(domain, out)
    return out
end
