# A fixed gathering network. BRANPROP runs from the downtree (well-side)
# node to its uptree outlet. Node names identify accounting groups only
# when resolving well connections. The hydraulic graph is independent.
function deck_production_network(data, system, wells)
    schedule = data["SCHEDULE"]
    steps = schedule["STEPS"]
    has_network(step) = haskey(step, "BRANPROP") || haskey(step, "NODEPROP")
    any(has_network, steps) || return nothing
    any(has_network, Iterators.drop(steps, 1)) &&
        throw(ArgumentError("Scheduled changes to BRANPROP or NODEPROP require a dynamic network."))
    step = first(steps)
    nodes = Dict{Symbol, Float64}()
    for (node, pressure, choke, lift, group, source, kind) in get(step, "NODEPROP", ())
        choke == "NO" && lift == "NO" && all(isempty, (group, source, kind)) ||
            throw(ArgumentError("Unsupported automatic choke, lift gas or source settings at node $node."))
        haskey(nodes, Symbol(node)) && throw(ArgumentError("Duplicate NODEPROP for $node."))
        nodes[Symbol(node)] = pressure
    end
    terminals = [node for (node, pressure) in nodes if isfinite(pressure)]
    length(terminals) == 1 || throw(ArgumentError("Expected one fixed NODEPROP separator pressure."))
    terminal = only(terminals)
    branches = get(step, "BRANPROP", ())
    connections = Dict(Symbol(r[1]) => Symbol[] for r in branches)
    haskey(connections, terminal) && throw(ArgumentError("The separator cannot have an outlet."))
    for node in keys(nodes)
        node == terminal || haskey(connections, node) || throw(ArgumentError("No outlet for node $node."))
    end
    tables = deck_vfp_tables(data, "VFPPROD")
    merge!(tables, get(step, "VFPPROD", Dict()))
    used = Set(r[3] for r in branches)
    for later in Iterators.drop(steps, 1)
        any(id -> id in used, keys(get(later, "VFPPROD", Dict()))) &&
            throw(ArgumentError("Replacing a network branch VFP table during simulation is unsupported."))
    end
    parents = Dict(Symbol(r[1]) => Symbol(r[2]) for r in get(step, "GRUPTREE", ()))
    producers = Set(Symbol(r[1]) for s in steps for key in ("WCONPROD", "WCONHIST") for r in get(s, key, ()))
    for well in wells
        name = physical_representation(well).name
        name in producers || continue
        group = Symbol(schedule["WELSPECS"][String(name)].group)
        visited = Set{Symbol}()
        while !haskey(connections, group) && haskey(parents, group)
            group in visited && throw(ArgumentError("Cycle in GRUPTREE at $group."))
            push!(visited, group)
            group = parents[group]
        end
        haskey(connections, group) && push!(connections[group], name)
    end
    phases = get_phases(system)
    lines = map(branches) do r
        node, outlet = Symbol(r[1]), Symbol(r[2])
        id, lift, density = r[3:5]
        density == "NONE" || throw(ArgumentError("BRANPROP density adjustment is unsupported at $node."))
        if id == 9999
            loss = zero_branch_loss
        else
            table = get(tables, id, nothing)
            isnothing(table) && throw(ArgumentError("Undefined branch VFP table $id at $node."))
            loss = VFPBranch(table, phases; lift = lift*get(table, :alq_scale, 1.0))
        end
        return (name = node, outlet = outlet == terminal ? nothing : outlet,
            wells = connections[node], pressure_drop = loss)
    end
    return ProductionNetwork(nodes[terminal], lines)
end

zero_branch_loss(p, rates) = zero(p)
