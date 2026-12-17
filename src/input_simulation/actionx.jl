# ACTIONX is a change to the schedule, not an extra equation. Keep immutable
# accepted events in the facility state, never in the (shared) case forces.
struct DeckActionEvent
    name::String
    definition::Int
    step::Int
    time::Float64
    wells::Vector{Symbol}
    commands::Vector{OrderedDict{String, Any}}
end

struct DeckActionState <: AbstractActionState
    step::Int
    events::Vector{DeckActionEvent}
    overrides::Union{Nothing, Dict{Symbol, Any}}
end

const ACTION_UDQ_ARGUMENT = r"(?<!\S)'?[FWG]U[\w_]+'?(?!\S)"
const ACTION_WELL_KEYS = ("WCONPROD", "WCONINJE", "WCONHIST", "WCONINJH",
    "WELOPEN", "WELTARG", "WEFAC", "WGRUPCON", "WPIMULT", "WVFPDP", "WELSPECS")
const ACTION_GROUP_KEYS = ("GCONPROD", "GCONINJE", "GECON", "GCONSUMP", "GCONSALE", "GEFAC", "GRUPTREE")
const ACTION_MONTHS = ("JAN", "FEB", "MAR", "APR", "MAY", "JUN",
    "JUL", "AUG", "SEP", "OCT", "NOV", "DEC")
const ACTION_COMPARISONS = Dict("=" => (==), "==" => (==), "!=" => (!=), "<>" => (!=),
    "<" => (<), ">" => (>), "<=" => (<=), ">=" => (>=),
    ".EQ." => (==), ".NE." => (!=), ".LT." => (<), ".GT." => (>), ".LE." => (<=), ".GE." => (>=))

function action_commands(action)
    input = IOBuffer(join(action.body, "\n"))
    commands = NamedTuple[]
    while !eof(input)
        keyword = GeoEnergyIO.InputParser.next_keyword!(input)
        isnothing(keyword) && break
        key = String(keyword)
        key in ACTION_WELL_KEYS || key in ACTION_GROUP_KEYS || key == "UDQ" ||
            throw(ArgumentError("ACTIONX $(action.name): unsupported command $key."))
        records = String[]
        while true
            record = key == "UDQ" ? GeoEnergyIO.InputParser.read_udq_record(input) : GeoEnergyIO.InputParser.read_record(input)
            isempty(record) && break
            push!(records, strip(join(record, " ")))
        end
        isempty(records) && throw(ArgumentError("ACTIONX $(action.name): missing records for $key."))
        push!(commands, (; key, records))
    end
    return commands
end

# Parse the restricted condition grammar once. No Julia expression from
# the deck is ever evaluated. AND binds more tightly than OR.
function action_condition(action)
    tokens = [String(m.match) for m in eachmatch(r"'[^']*'|[()]|<>|[<>!=]=?|[^\s<>=!()]+",
        join(action.conditions, " "))]
    pos = Ref(1)
    peek() = pos[] > length(tokens) ? "" : tokens[pos[]]
    invalid() = throw(ArgumentError("Invalid ACTIONX $(action.name) condition near '$(peek())': $(action.conditions)"))
    function take()
        isempty(peek()) && invalid()
        x = peek()
        pos[] += 1
        return String(strip(x, [' ', '\'']))
    end
    function operand()
        name = take()
        selector = nothing
        if startswith(name, "G") || startswith(name, "W")
            selector = take()
        end
        return (; name, selector)
    end
    function atom()
        if peek() == "("
            take()
            result = disjunction()
            take() == ")" || invalid()
            return result
        end
        left = operand()
        op = take()
        haskey(ACTION_COMPARISONS, op) || invalid()
        right = operand()
        return (; op, left, right)
    end
    function conjunction()
        left = atom()
        while peek() in ("AND", ".AND.")
            take()
            left = (op = "AND", left = left, right = atom())
        end
        return left
    end
    function disjunction()
        left = conjunction()
        while peek() in ("OR", ".OR.")
            take()
            left = (op = "OR", left = left, right = conjunction())
        end
        return left
    end
    result = disjunction()
    isempty(peek()) || invalid()
    return result
end

function parse_action_command(data, key, records)
    if key == "WELSPECS"
        # Parsing WELSPECS also updates the global well registry. An
        # existing well may change group, preferred phase or closure
        # policy, but the simulation grid and well geometry are fixed.
        original = data["SCHEDULE"]["WELSPECS"]
        data = copy(data)
        data["SCHEDULE"] = copy(data["SCHEDULE"])
        data["SCHEDULE"]["WELSPECS"] = copy(original)
        command = GeoEnergyIO.InputParser.parse_action_records(data, key, records)
        for rec in command[key]
            name = rec[1]
            haskey(original, name) || throw(ArgumentError("ACTIONX cannot create well $name."))
            spec = original[name]
            head = Tuple(rec[3:4])
            head == spec.head && (isnan(rec[5]) || rec[5] == spec.ref_depth) ||
                throw(ArgumentError("ACTIONX cannot change the geometry of well $name."))
        end
        return command
    end
    return GeoEnergyIO.InputParser.parse_action_records(data, key, records)
end

function setup_deck_actions(data, advanced)
    steps = data["SCHEDULE"]["STEPS"]
    any(s -> haskey(s, "ACTIONX"), steps) || return nothing
    advanced || throw(ArgumentError("ACTIONX requires advanced_facility = true."))
    definitions = NamedTuple[]
    for (i, step) in enumerate(steps), a in get(step, "ACTIONX", ())
        push!(definitions, (; a.name, a.count, a.wait, step = i,
            condition = action_condition(a), commands = action_commands(a)))
    end
    units = GeoEnergyIO.InputParser.current_unit_system(data)
    scale(key) = convert_between_unit_systems(1.0, key; from = units)
    scales = (liquid = scale(:liquid_rate_surface), gas = scale(:gas_rate_surface),
        pressure = scale(:pressure), time = scale(:time))
    start = get(data["RUNSPEC"], "START", DateTime(1983, 1, 1))
    # Resolve structural references before building the model. Only names
    # and stream dependencies matter here, never the dynamic target value.
    structure = OrderedDict{String, Any}[]
    for action in definitions, (key, records) in action.commands
        key in ACTION_GROUP_KEYS || key == "WELSPECS" || continue
        raw = [replace(r, ACTION_UDQ_ARGUMENT => "0") for r in records]
        push!(structure, parse_action_command(data, key, raw))
    end
    return (; definitions, start, scales, data, connections = Dict{Symbol, Any}(), structure)
end

function attach_deck_actions!(model, forces, program)
    haskey(model.models, :Facility) || throw(ArgumentError("ACTIONX requires a facility."))
    domain = model[:Facility].domain
    mesh = physical_representation(model[:Reservoir].data_domain)
    lookup = Dict{NTuple{3, Int}, Int}()
    for (cells, _) in values(program.connections), c in cells
        lookup[cell_ijk(mesh, c)] = c
    end
    program = merge(program, (; lookup))
    # A well may switch stream, or come under control of a group that
    # initially had no limits. Register those couplings before AD tracing.
    groups = domain.group_symbols
    membership = Dict(Symbol(w) => Set([Symbol(spec.group)]) for (w, spec) in program.data["SCHEDULE"]["WELSPECS"])
    for step in Iterators.flatten((program.data["SCHEDULE"]["STEPS"], program.structure)), rec in get(step, "WELSPECS", ())
        push!(membership[Symbol(rec[1])], Symbol(rec[2]))
    end
    for (i, name) in enumerate(domain.well_symbols), group in membership[name], stream in DECK_FACILITY_STREAMS
        g = findfirst(==(deck_group_symbol(group, stream)), groups)
        union!(domain.group_well_stencils[g], (i,))
        union!(domain.well_group_stencils[i], (g,))
    end
    positions = Dict(name => i for (i, name) in enumerate(groups))
    index(name, stream) = positions[deck_group_symbol(name, stream)]
    for step in program.structure
        for (child, parent) in get(step, "GRUPTREE", ()), stream in DECK_FACILITY_STREAMS
            g, p = index(child, stream), index(parent, stream)
            union!(domain.group_stencils[g], (p,))
            union!(domain.group_stencils[p], (g,))
        end
        for rec in get(step, "GCONSALE", ())
            prod, inj = index(first(rec), DECK_PRODUCTION), index(first(rec), :GAS)
            union!(domain.group_stencils[prod], (inj,))
            union!(domain.group_stencils[inj], (prod,))
        end
        for rec in get(step, "GCONINJE", ())
            g = index(rec[1], deck_injection_stream(rec[2]))
            for l in deck_injection_limits(rec, positions).limits
                l.source != 0 && union!(domain.group_stencils[g], (l.source,))
                union!(domain.group_stencils[g], l.other_injection)
            end
        end
    end
    for f in forces
        f[:Facility] = merge(f[:Facility], (; actionx = program))
    end
end

# Glob syntax is deliberately independent of regular expression syntax.
function action_match(pattern, well)
    chars = collect(String(well))
    matches = falses(length(chars)+1)
    matches[1] = true
    for p in pattern
        if p == '*'
            for i in eachindex(chars)
                matches[i+1] |= matches[i]
            end
        else
            for i in reverse(eachindex(chars))
                matches[i+1] = matches[i] && (p == '?' || p == chars[i])
            end
            matches[1] = false
        end
    end
    return last(matches)
end

function action_summary(ctx, key, selector)
    scales = ctx.program.scales
    key == "YEAR" && return year(ctx.date)
    key == "MNTH" && return month(ctx.date)
    key == "DAY" && return day(ctx.date)
    key == "TIME" && return ctx.time/scales.time
    key == "JLY" && return 7
    month_number = findfirst(==(key), ACTION_MONTHS)
    isnothing(month_number) || return month_number
    x = tryparse(Float64, key)
    isnothing(x) || return x
    if key == "FPR"
        r = ctx.reservoir
        # Hydrocarbon pore-volume average, falling back to pore volume
        # for a water-only reservoir.
        water = findfirst(p -> p isa AqueousPhase, get_phases(ctx.model.system))
        pv = r.FluidVolume
        weights = isnothing(water) ? pv : pv.*(1 .- view(r.Saturations, water, :))
        sum(weights) > 0 || (weights = pv)
        return sum(weights.*r.Pressure)/sum(weights)/scales.pressure
    end
    model, f = ctx.model, ctx.state
    prefix = first(key)
    q = key[2:end]
    if prefix == 'W'
        i = findfirst(==(Symbol(selector)), model.domain.well_symbols)
        isnothing(i) && throw(ArgumentError("Unknown ACTIONX well $selector."))
        q == "BHP" && return f.BottomHolePressure[i]/scales.pressure
        q == "THP" && return f.TubingHeadPressure[i]/scales.pressure
    elseif prefix == 'F' || prefix == 'G'
        selector = prefix == 'F' ? "FIELD" : selector
    else
        throw(ArgumentError("Unsupported ACTIONX quantity $key."))
    end
    if prefix != 'W' && q in ("MWPR", "MWIN")
        s = f.WellGroupConfiguration.schedule
        function flowing(g)
            count = sum(i -> abs(f.TotalSurfaceMassRate[i]) > MIN_INITIAL_WELL_RATE, s.members[g]; init = 0)
            return count + sum(flowing, s.children[g]; init = 0)
        end
        streams = q == "MWPR" ? (:PRODUCTION,) : (:WATER, :GAS, :OIL)
        total = 0
        for stream in streams
            g = findfirst(==(deck_group_symbol(selector, stream)), model.domain.group_symbols)
            isnothing(g) && throw(ArgumentError("Unknown ACTIONX group $selector."))
            total += flowing(g)
        end
        return total
    end
    function rate(phase, injection = false)
        if prefix == 'W'
            v = advanced_well_rate(model, f, i, phase)
        else
            stream = injection ? (phase == :grat ? :GAS : phase == :orat ? :OIL : :WATER) : DECK_PRODUCTION
            g = findfirst(==(deck_group_symbol(selector, stream)), model.domain.group_symbols)
            isnothing(g) && throw(ArgumentError("Unknown ACTIONX group $selector."))
            v = advanced_group_rate(model, f, g, phase)
        end
        return max(0.0, injection ? v : -v)/(phase == :grat ? scales.gas : scales.liquid)
    end
    if q in ("OPR", "GPR", "WPR", "LPR", "OIR", "GIR", "WIR")
        phase = q[1] == 'O' ? :orat : q[1] == 'G' ? :grat : q[1] == 'W' ? :wrat : :lrat
        return rate(phase, q[2] == 'I')
    end
    ratio(a, b) = b > 0 ? a/b : 0.0
    q == "WCT" && return ratio(rate(:wrat), rate(:lrat))
    q == "GOR" && return ratio(rate(:grat), rate(:orat))
    q == "WGR" && return ratio(rate(:wrat), rate(:grat))
    q == "WOR" && return ratio(rate(:wrat), rate(:orat))
    q == "GLR" && return ratio(rate(:grat), rate(:lrat))
    throw(ArgumentError("Unsupported ACTIONX summary quantity $key."))
end

# UDQs in ACTIONX use deck units. Keep the expression language small and
# explicit. In particular a selector on a well quantity restricts the
# vector of candidates before SORTA/SORTD ranks its defined entries.
function parse_action_expression(source)
    tokens = String[]
    for m in eachmatch(r"'[^']*'|(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?|[A-Za-z_]\w*|\S", source)
        push!(tokens, m.match)
    end
    pos = Ref(1)
    invalid() = throw(ArgumentError("Unsupported ACTIONX expression: $source"))
    peek() = pos[] <= length(tokens) ? tokens[pos[]] : ""
    function take()
        token = peek()
        isempty(token) && invalid()
        pos[] += 1
        return token
    end
    function atom()
        token = take()
        if token == "("
            result = expression()
            take() == ")" || invalid()
            return result
        elseif token in ("SORTA", "SORTD")
            peek() == "(" || invalid()
            return (token, atom())
        elseif token == "-"
            return ("*", "-1", atom())
        elseif startswith(peek(), "'")
            return ("select", token, strip(take(), [' ', '\'']))
        end
        return token
    end
    function product()
        left = atom()
        while peek() in ("*", "/")
            left = (take(), left, atom())
        end
        return left
    end
    function expression()
        left = product()
        while peek() in ("+", "-")
            left = (take(), left, product())
        end
        return left
    end
    result = expression()
    isempty(peek()) || invalid()
    return result
end

function action_value(ctx, key, selector, stack = String[])
    occursin(r"^[FWG]U", key) || return action_summary(ctx, key, selector)
    key in stack && throw(ArgumentError("Circular ACTIONX UDQ definition for $key."))
    haskey(ctx.udq, key) || throw(ArgumentError("Undefined ACTIONX quantity $key."))
    expr = get!(ctx.expressions, key) do
        parse_action_expression(ctx.udq[key])
    end
    return eval_action_expression(ctx, expr, selector, [stack; key])
end

function eval_action_expression(ctx, expr, selector, stack)
    expr isa AbstractString && return action_value(ctx, expr, selector, stack)
    op = expr[1]
    if op == "select"
        key, pattern = expr[2:3]
        if startswith(key, "W") && any(in(('*', '?')), pattern)
            action_match(pattern, selector) || return NaN
            return action_value(ctx, key, selector, stack)
        end
        return action_value(ctx, key, pattern, stack)
    elseif op in ("SORTA", "SORTD")
        ranks = get!(ctx.ranks, expr) do
            wells = ctx.model.domain.well_symbols
            values = [eval_action_expression(ctx, expr[2], w, stack) for w in wells]
            indices = filter(i -> isfinite(values[i]), eachindex(wells))
            sort!(indices; by = i -> (op == "SORTA" ? values[i] : -values[i], wells[i]))
            Dict(wells[i] => rank for (rank, i) in enumerate(indices))
        end
        return get(ranks, Symbol(selector), NaN)
    end
    a = eval_action_expression(ctx, expr[2], selector, stack)
    b = eval_action_expression(ctx, expr[3], selector, stack)
    op == "*" && return a*b
    op == "+" && return a+b
    op == "-" && return a-b
    op == "/" && return iszero(b) ? NaN : a/b
    error("Invalid ACTIONX operator $op.")
end

function match_action(ctx, expr)
    op, left, right = expr.op, expr.left, expr.right
    if op in ("AND", "OR")
        a, wa = match_action(ctx, left)
        b, wb = match_action(ctx, right)
        if op == "OR"
            return a || b, union(wa, wb)
        end
        a && b || return false, Symbol[]
        if !isempty(wa) && !isempty(wb) && (occursin_wildcard(left) || occursin_wildcard(right))
            wells = intersect(wa, wb)
            return !isempty(wells), wells
        end
        return true, union(wa, wb)
    end
    cmp = ACTION_COMPARISONS[op]
    if startswith(left.name, "W")
        wells = Symbol[]
        for well in ctx.model.domain.well_symbols
            action_match(left.selector, well) || continue
            lhs = action_value(ctx, left.name, well)
            rhs = action_value(ctx, right.name, something(right.selector, well))
            isfinite(lhs) && isfinite(rhs) && cmp(lhs, rhs) && push!(wells, well)
        end
        return !isempty(wells), wells
    end
    lhs = action_value(ctx, left.name, left.selector)
    rhs = action_value(ctx, right.name, right.selector)
    return isfinite(lhs) && isfinite(rhs) && cmp(lhs, rhs), Symbol[]
end

function occursin_wildcard(expr)
    if expr.op in ("AND", "OR")
        return occursin_wildcard(expr.left) || occursin_wildcard(expr.right)
    end
    return startswith(expr.left.name, "W") && any(in(('*', '?')), expr.left.selector)
end

function resolve_action(ctx, action, wells)
    commands = OrderedDict{String, Any}[]
    for (key, records) in action.commands
        if key == "UDQ"
            push!(commands, OrderedDict{String, Any}("UDQ" => records))
            continue
        end
        resolved = String[]
        for record in records
            fields = split(GeoEnergyIO.InputParser.replace_quotes(record), r"[,\s]+"; limit = 2)
            name = strip(fields[1], [' ', '\''])
            names = if key in ACTION_WELL_KEYS
                if name == "?"
                    isempty(wells) && throw(ArgumentError("ACTIONX $(action.name) has '?' without a well match."))
                    wells
                else
                    matches = filter(w -> action_match(name, w), ctx.model.domain.well_symbols)
                    isempty(matches) && throw(ArgumentError("ACTIONX $(action.name): no wells match $name."))
                    matches
                end
            else
                (Symbol(name),)
            end
            for target in names
                rest = length(fields) == 1 ? "" : fields[2]
                # Only numeric arguments may contain a UDQ reference.
                rest = replace(rest, ACTION_UDQ_ARGUMENT => function(token)
                    x = action_value(ctx, strip(token, '\''), target)
                    isfinite(x) || throw(ArgumentError("Nonfinite ACTIONX argument $token."))
                    return string(x)
                end)
                push!(resolved, "'$target' $rest")
            end
        end
        push!(commands, parse_action_command(ctx.program.data, key, resolved))
    end
    return commands
end

# Insert accepted actions between deck steps. Multiple reports from one
# DATES or TSTEP record retain the changes until a later record supersedes
# them. Each command is distinct to preserve order and repeated keywords.
function action_steps(program, step, events)
    input = program.data["SCHEDULE"]["STEPS"]
    steps = OrderedDict{String, Any}[]
    j = 1
    for i in 1:step
        push!(steps, input[i])
        while j <= length(events) && events[j].step == i
            append!(steps, events[j].commands)
            j += 1
        end
    end
    return steps
end

function action_context(program, prior, model, storage, time)
    udq = Dict{String, String}()
    for step in action_steps(program, prior.step, prior.events), record in get(step, "UDQ", ())
        fields = split(record, r"\s+"; limit = 3)
        fields[1] == "UNITS" && continue
        # DEFINE values are evaluated against each new accepted state.
        fields[1] == "UPDATE" && length(fields) == 3 && fields[3] == "ON" && continue
        fields[1] in ("ASSIGN", "DEFINE") && length(fields) == 3 ||
            throw(ArgumentError("Unsupported ACTIONX UDQ record $record."))
        udq[strip(fields[2], '\'')] = fields[3]
    end
    date = program.start + Millisecond(round(Int, 1000time))
    return (; program, time, date, model = model[:Facility], udq,
        state = storage[:Facility].state0, reservoir = storage[:Reservoir].state0,
        expressions = Dict{String, Any}(), ranks = Dict{Tuple, Dict{Symbol, Int}}())
end

function evaluate_actions(program, prior, model, storage, time)
    events = prior.events
    ctx = nothing
    for (j, a) in enumerate(program.definitions)
        a.step <= prior.step || continue
        # A later definition with the same name starts a new counter.
        any(k -> k > j && program.definitions[k].step <= prior.step &&
            program.definitions[k].name == a.name, eachindex(program.definitions)) && continue
        runs = filter(e -> e.definition == j, prior.events)
        length(runs) < a.count || continue
        !isempty(runs) && time - last(runs).time + 8eps(time) < a.wait && continue
        isnothing(ctx) && (ctx = action_context(program, prior, model, storage, time))
        fire, wells = match_action(ctx, a.condition)
        fire || continue
        commands = resolve_action(ctx, a, wells)
        events === prior.events && (events = copy(events))
        push!(events, DeckActionEvent(a.name, j, prior.step, time, wells, commands))
    end
    return events
end

function action_overrides(program, current, events, model, forces, replay_from)
    data = copy(program.data)
    schedule = copy(data["SCHEDULE"])
    data["SCHEDULE"] = schedule
    steps = action_steps(program, current.step, events)
    schedule["STEPS"] = steps
    facility = model[:Facility]
    sys = facility.system.multiphase
    parsed = parse_control_steps(data["RUNSPEC"], data["PROPS"], schedule, sys; advanced_facility = true, final_only = true)
    active = only(parse_facility_schedules(model, data;
        group_shutdown_interval = current.shutdown_interval, replay_from))
    domain = model[:Reservoir].data_domain
    ctrl, status = last(parsed.controls), last(parsed.status)
    limits, completions = last(parsed.limits), last(parsed.completions)
    result = Dict{Symbol, Any}()
    for name in facility.domain.well_symbols
        k = String(name)
        wc, wi = program.connections[name]
        spec = schedule["WELSPECS"][k]
        comp = completions[k]
        filter!(pair -> haskey(program.lookup, first(pair)), comp)
        mask = deck_perforation_mask(domain, spec, comp, length(steps), program.lookup, ctrl[k], status[k], wc, wi)
        result[name] = merge(forces[name], (; mask))
    end
    filter!(pair -> haskey(result, Symbol(first(pair))), ctrl)
    control, lim = deck_force_controls!(result, model, ctrl, limits, active, current.step)
    result[:Facility] = setup_forces(facility; control, limits = lim, facility_schedule = active)
    return result
end

function action_forces_before_step!(storage, model, forces, key, recorder)
    force = forces[key]
    program = force.actionx
    all(w -> haskey(model.models, w), model[key].domain.well_symbols) ||
        throw(ArgumentError("ACTIONX currently requires unmerged wells."))
    schedule = force.facility_schedule
    prior = storage[key].state0.WellGroupConfiguration.action_state
    time = Jutul.recorder_current_time(recorder, :global)
    events = isnothing(prior) ? DeckActionEvent[] : evaluate_actions(program, prior, model, storage, time)
    if !isnothing(prior) && prior.step == schedule.step && events === prior.events
        state = prior
    else
        overrides = isempty(events) ? nothing : action_overrides(program, schedule, events, model, forces,
            storage[key].state0.WellGroupConfiguration.schedule.step + 1)
        state = DeckActionState(schedule.step, events, overrides)
    end
    storage[key].state.WellGroupConfiguration.action_state = state
    return isnothing(state.overrides) ? forces : merge(forces, state.overrides)
end
