"""
    ProductionNetwork(separator_pressure, manifolds; minimum_choke_drop = Dict())

A fixed gathering tree for the advanced facility. Each manifold has a unique
Symbol `name`, a collection of producer `wells`, an `outlet` (another name,
or `nothing` for the separator), and a callable `pressure_drop(p, q)`.
It returns upstream minus downstream pressure in Pa given downstream pressure
in Pa and a tuple of positive produced surface rates in phase order (m³/s).
The function must support automatic differentiation. Include static head in
this function if required. Multiple lines can discharge to the same outlet.

Each connected producer needs a VFP table when open. The well's minimum THP
is the manifold pressure plus its optional minimum choke drop in Pa. Other
controls can throttle the well further. Hydraulic balances use simultaneous
flowing rates, before applying well or group uptime factors.
"""
struct ProductionNetwork{L,P,C}
    separator_pressure::P
    names::Vector{Symbol}
    downstream::Vector{Int}
    children::Vector{Vector{Int}}
    order::Vector{Int}
    losses::Vector{L}
    connections::Dict{Symbol, Int}
    minimum_choke_drop::Dict{Symbol, C}
end

function ProductionNetwork(separator_pressure, manifolds; minimum_choke_drop = Dict())
    isfinite(separator_pressure) && separator_pressure > 0 ||
        throw(ArgumentError("Separator pressure must be positive and finite."))
    nodes = collect(manifolds)
    isempty(nodes) && throw(ArgumentError("A production network needs at least one manifold."))
    names = Symbol[n.name for n in nodes]
    allunique(names) || throw(ArgumentError("Duplicate manifold name."))
    positions = Dict(name => i for (i, name) in enumerate(names))
    downstream = zeros(Int, length(nodes))
    children = [Int[] for _ in nodes]
    connections = Dict{Symbol, Int}()
    for (i, n) in enumerate(nodes)
        if !isnothing(n.outlet)
            j = get(positions, n.outlet, 0)
            j > 0 || throw(ArgumentError("Unknown outlet $(n.outlet) for $(n.name)."))
            downstream[i] = j
            push!(children[j], i)
        end
        for well in n.wells
            haskey(connections, well) && throw(ArgumentError("Duplicate connection for $well."))
            connections[well] = i
        end
    end
    # Every node has exactly one outlet. Unreachable nodes imply a cycle.
    order = findall(iszero, downstream)
    pos = 1
    while pos <= length(order)
        append!(order, children[order[pos]])
        pos += 1
    end
    length(order) == length(nodes) || throw(ArgumentError("Cycle in production network."))
    C = mapreduce(typeof, promote_type, values(minimum_choke_drop); init = typeof(separator_pressure))
    chokes = Dict{Symbol, C}(pairs(minimum_choke_drop))
    for (well, dp) in chokes
        haskey(connections, well) || throw(ArgumentError("No network connection for $well."))
        isfinite(dp) && dp >= 0 || throw(ArgumentError("Invalid minimum choke drop for $well."))
    end
    losses = [n.pressure_drop for n in nodes]
    return ProductionNetwork(separator_pressure, names, downstream, children,
        order, losses, connections, chokes)
end

# Resolve well names once, in the simulator's order (also for merged wells).
struct ManifoldConnections{N<:ProductionNetwork,C}
    topology::N
    members::Vector{Vector{Int}}
    node::Vector{Int}
    choke::Vector{C}
end

function ManifoldConnections(net::ProductionNetwork, wells)
    members = [Int[] for _ in net.names]
    node = zeros(Int, length(wells))
    choke = zeros(valtype(net.minimum_choke_drop), length(wells))
    positions = Dict(w => i for (i, w) in enumerate(wells))
    for (name, m) in net.connections
        i = get(positions, name, 0)
        i > 0 || throw(ArgumentError("Unknown producer $name in production network."))
        node[i] = m
        choke[i] = get(net.minimum_choke_drop, name, zero(eltype(choke)))
        push!(members[m], i)
    end
    foreach(sort!, members)
    return ManifoldConnections(net, members, node, choke)
end
