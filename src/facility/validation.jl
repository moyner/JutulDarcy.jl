"""
    validate_facility_constraints(case, result; io = stdout, rtol = 1e-3,
        rate_atol = 1/86400, mass_atol = 1e-4, pressure_atol = 5000.0,
        ratio_atol = 1e-10)

Check every saved report of an advanced facility simulation against the
scheduled controls. Pass the result of `simulate_reservoir`, its raw Jutul
result, or a vector of full states such as the output of `simulate_facility`.
One state per report is required. Internal steps without saved states
cannot be checked.

Returns `(; valid, states, checks, deviations, actions)`. Prints significant
deviations and shutdown decisions. Set `io = nothing` for a silent audit. Values, times
and absolute tolerances are in SI. Pressure uses the absolute tolerance
alone. For rates and ratios the tolerance is the larger of the absolute
tolerance and `rtol*abs(limit)`. A producer's rates are positive in limit
checks. Balance checks retain the signed simulation convention.

A limit need not bind when another control restricts flow. Discrete
exceedances with the required shutdown are reported in `actions`, separately
from violations. Checks use the case and solution only.
"""
function validate_facility_constraints(case::JutulCase, result::Union{ReservoirSimResult, Jutul.SimResult}; kwarg...)
    states = result isa ReservoirSimResult ? result.result.states : result.states
    return validate_facility_constraints(case, states; kwarg...)
end

function validate_facility_constraints(case::JutulCase, states::AbstractVector;
        io = stdout, rtol = 1e-3, rate_atol = 1/86400, mass_atol = 1e-4,
        pressure_atol = 5000.0, ratio_atol = 1e-10)
    length(states) == length(case.dt) && !isempty(states) ||
        throw(ArgumentError("Expected one full state per report, got $(length(states)) for $(length(case.dt)) reports."))
    case.model isa MultiModel && haskey(case.model.models, :Facility) ||
        throw(ArgumentError("Expected a case with a Facility model."))
    model = case.model[:Facility]
    model.domain.advanced || throw(ArgumentError("Constraint validation requires advanced_facility = true."))
    atol = (rate = rate_atol, mass = mass_atol, pressure = pressure_atol,
        ratio = ratio_atol, status = 0.0)
    all(x -> isfinite(x) && x >= 0, (rtol, values(atol)...)) ||
        throw(ArgumentError("Constraint tolerances must be finite and nonnegative."))
    deviations = NamedTuple[]
    actions = NamedTuple[]
    checks = 0
    time = 0.0
    previous = nothing
    sales = Dict{Symbol, Any}()
    consumption = Dict{Symbol, Tuple{Float64, Float64}}()
    deck_step = 0
    for (step, report) in enumerate(states)
        time += case.dt[step]
        forces = case.forces isa AbstractVector ? case.forces[step] : case.forces
        force = forces[:Facility]
        haskey(report, :Facility) || throw(ArgumentError("Missing Facility at report $step. Pass the full result instead of reservoir-only states."))
        f = JutulStorage(report[:Facility])
        ctx = (; step, time, deviations, actions, atol, rtol, checks = Ref(0))
        action = f.WellGroupConfiguration.action_state
        if haskey(force, :actionx)
            prior = isnothing(previous) ? nothing : previous.action_state
            current = force.facility_schedule
            audit_action_history!(ctx, force.actionx, current.step, action, prior)
            if !isnothing(action) && !isempty(action.events)
                # Reconstruct controls from the case and accepted commands.
                # The solver's cached overrides are not an independent reference.
                replay = action_overrides(force.actionx, current, action.events, case.model, forces, deck_step + 1)
                force = replay[:Facility]
            end
        end
        schedule = force.facility_schedule
        pressures = isnothing(model.domain.network) ? nothing : audit_manifolds!(ctx, model, f)
        audit_well_constraints!(ctx, model, f, force, previous, pressures)
        if !isnothing(schedule) && !isempty(schedule.group_order)
            totals = audit_group_balances!(ctx, model, f, force)
            audit_group_limits!(ctx, model, f, schedule, totals)
            if case.input_data isa AbstractDict && haskey(case.input_data, "SCHEDULE")
                steps = case.input_data["SCHEDULE"]["STEPS"]
                if haskey(forces[:Facility], :actionx) && !isnothing(action)
                    steps = action_steps(forces[:Facility].actionx, forces[:Facility].facility_schedule.step, action.events)
                end
                for j in (deck_step + 1):schedule.step
                    for rec in get(steps[j], "GCONSALE", ())
                        sales[Symbol(rec[1])] = rec
                    end
                    for (name, fuel, imports, _) in get(steps[j], "GCONSUMP", ())
                        consumption[Symbol(name)] = (fuel, imports)
                    end
                end
                deck_step = schedule.step
                audit_gas_sales!(ctx, model, totals, sales, consumption)
            end
            audit_group_shutdowns!(ctx, model, f, schedule, totals)
        end
        checks += ctx.checks[]
        previous = f.WellGroupConfiguration
    end
    if !isnothing(io)
        for d in deviations
            print_facility_deviation(io, d)
        end
        for a in actions
            scale, unit = facility_display_units(a.unit)
            actual = round(a.actual*scale; sigdigits = 7)
            limit = round(a.limit*scale; sigdigits = 7)
            status = a.verified ? "verified" : "between reports"
            println(io, "Report $(a.step) (day $(round(a.time/86400; digits = 5))) ",
                "$(a.group) $(a.constraint): $actual$unit, limit $limit$unit, ",
                "shut $(a.well) ($status)")
        end
        println(io, "Facility constraints over $(length(states)) reports: $checks checks, ",
            "$(length(deviations)) deviations, $(length(actions)) shutdown decisions.")
    end
    return (; valid = isempty(deviations), states = length(states), checks, deviations, actions)
end

function facility_display_units(unit)
    return if unit == :rate
        (86400.0, " m³/day")
    elseif unit == :pressure
        (1e-5, " bar")
    elseif unit == :mass
        (1.0, " kg/s")
    else
        (1.0, "")
    end
end

function print_facility_deviation(io, d)
    scale, unit = facility_display_units(d.unit)
    fmt(x) = round(scale*x; sigdigits = 7)
    op = d.relation == :max ? "≤" : d.relation == :min ? "≥" : "="
    print(io, "Report $(d.step) (day $(round(d.time/86400; digits = 5))) ",
        "$(d.name) $(d.constraint): actual $(fmt(d.actual))$unit, required $op $(fmt(d.limit))$unit")
    if d.unit != :status
        print(io, ", deviation $(fmt(d.error))$unit, tolerance $(fmt(d.tolerance))$unit")
    end
    println(io)
end

# Return whether the bound is active or exceeded. This lets competing
# constraints explain a shortfall without counting it as a violation.
function audit_bound!(ctx, name, constraint, actual, relation, limit, unit = :rate)
    ctx.checks[] += 1
    tol = ctx.atol[unit]
    if unit ∉ (:pressure, :status)
        tol = max(tol, ctx.rtol*abs(limit))
    end
    gap = actual - limit
    error = relation == :max ? gap : relation == :min ? -gap : abs(gap)
    if !isfinite(actual) || !isfinite(limit) || error > tol
        push!(ctx.deviations, (; step = ctx.step, time = ctx.time, name, constraint,
            actual, relation, limit, unit, error, tolerance = tol))
        return true
    end
    return error >= -tol
end

# Intermediate accepted states need not be saved. We can still verify the
# event log's continuity, definition lifetimes, repetition limits and delays.
function audit_action_history!(ctx, program, step, action, prior)
    check(key, valid) = audit_bound!(ctx, :ACTIONX, key, valid, :eq, true, :status)
    check(:schedule_step, !isnothing(action) && action.step == step)
    isnothing(action) && return
    events = action.events
    if !isnothing(prior)
        consistent = length(events) >= length(prior.events) && all(eachindex(prior.events)) do i
            a, b = events[i], prior.events[i]
            a.definition == b.definition && a.time == b.time && a.step == b.step &&
                a.name == b.name && a.wells == b.wells && isequal(a.commands, b.commands)
        end
        check(:history, consistent)
    end
    counts = zeros(Int, length(program.definitions))
    last_run = fill(-Inf, length(counts))
    last_time = 0.0
    last_step = 1
    for event in events
        j = event.definition
        t = event.time
        check(:chronology, last_time <= t <= ctx.time + 8eps(ctx.time) && last_step <= event.step <= step)
        last_time, last_step = t, event.step
        if !checkbounds(Bool, counts, j)
            check(:definition, false)
            continue
        end
        a = program.definitions[j]
        check(:definition, event.name == a.name && a.step <= event.step < program.expires[j])
        counts[j] += 1
        check(:run_count, counts[j] <= a.count)
        check(:minimum_wait, t - last_run[j] + 8eps(t) >= a.wait)
        last_run[j] = t
    end
end

function audit_well_constraints!(ctx, model, f, force, previous, pressures)
    cfg = f.WellGroupConfiguration
    schedule = force.facility_schedule
    for (i, well) in enumerate(model.domain.well_symbols)
        ctrl = force.control[well]
        op = operating_control(cfg, well)
        # Follow accepted closures forward even if a later state loses
        # its shutdown history. An explicit OPEN is a one-time event.
        prior = !isnothing(previous) && haskey(previous.group_shutdowns, well)
        if prior && !isnothing(schedule) && (isnothing(previous.schedule) || previous.schedule.step != schedule.step) &&
                well in schedule.open_wells
            prior = false
        end
        event = get(cfg.group_shutdowns, well, nothing)
        closed = prior || (!isnothing(event) && event.time < ctx.time && !isapprox(event.time, ctx.time; rtol = 1e-12))
        if closed && !prior && !isnothing(event)
            # The event survives in the report, but the rates used to
            # rank the wells at an internal step are no longer available.
            unit = isnothing(shutdown_ratio_phases(event.quantity)) ? :rate : :ratio
            push!(ctx.actions, (; step = ctx.step, time = event.time, group = event.group, well,
                constraint = event.quantity, actual = event.rate, limit = event.limit, unit, verified = false))
        end
        disabled = closed || ctrl isa DisabledControl
        audit_bound!(ctx, well, :disabled, op isa DisabledControl, :eq, disabled, :status)
        mass = f.TotalSurfaceMassRate[i]
        if disabled || op isa DisabledControl || is_zero_rate_control(ctrl)
            audit_bound!(ctx, well, :shut_mass, mass, :eq, 0.0, :mass)
            audit_bound!(ctx, well, :shut_surface, maximum(abs, view(f.SurfacePhaseRates, :, i)), :eq, 0.0)
            audit_bound!(ctx, well, :shut_component, maximum(abs, view(f.SurfaceComponentRates, :, i)), :eq, 0.0, :mass)
            audit_bound!(ctx, well, :shut_reservoir, f.WellReservoirVolumeRate[i], :eq, 0.0)
            continue
        end
        direction = ctrl isa ProducerControl ? -1 : 1
        audit_bound!(ctx, well, :component_mass, sum(view(f.SurfaceComponentRates, :, i)), :eq, mass, :mass)
        if ctrl isa InjectorControl
            for ph in axes(f.SurfacePhaseRates, 1)
                fraction = sum(x -> first(x) == ph ? last(x) : 0.0, ctrl.phases; init = 0.0)
                audit_bound!(ctx, well, Symbol(:injection_phase_, ph),
                    f.SurfacePhaseRates[ph, i], :eq, mass*fraction/ctrl.mixture_density)
            end
        elseif direct_surface_conversion(model.system.multiphase)
            for (ph, rho) in enumerate(reference_densities(model.system.multiphase))
                audit_bound!(ctx, well, Symbol(:surface_conversion_, ph),
                    f.SurfacePhaseRates[ph, i], :eq, f.SurfaceComponentRates[ph, i]/rho)
            end
        end
        audit_bound!(ctx, well, :flow_direction, direction*mass, :min, 0.0, :mass)
        flowing = abs(mass) > ctx.atol.mass
        pressure_bound = direction == -1 ? :min : :max
        vfp = isnothing(schedule) ? nothing : schedule.vfp[i]
        target = ctrl.target isa HistoricalReservoirVoidageTarget ? cfg.requested_controls[well].target : ctrl.target
        requested = translate_target_to_symbol(target)
        limits = something(force.limits[well], (;))
        active = false
        for (key, limit) in pairs(merge(limits, as_limit(target)))
            key == :rate_lower && continue # Numerical direction safeguard.
            if key in (:bhp, :thp)
                flowing || continue
                p = key == :bhp ? f.BottomHolePressure[i] : f.TubingHeadPressure[i]
                active |= audit_bound!(ctx, well, key, p, pressure_bound, limit, :pressure)
            elseif key in (:rate, :orat, :grat, :wrat, :lrat, :mrat, :resv, :resv_rate)
                q = direction*advanced_well_rate(model, f, i, key)
                bound = key == :resv && limit isa Tuple ? first(limit) : limit
                active |= audit_bound!(ctx, well, key, q, :max, abs(bound), key == :mrat ? :mass : :rate)
            else
                throw(ArgumentError("Unsupported facility constraint $key on $well at report $(ctx.step)."))
            end
        end
        net = model.domain.network
        connected = !isnothing(net) && net.node[i] != 0
        if !isnothing(vfp) && flowing
            thp = f.TubingHeadPressure[i]
            if connected
                active |= audit_bound!(ctx, well, :backpressure, thp, :min,
                    pressures[net.node[i]] + net.choke[i], :pressure)
            end
            if isfinite(vfp.thp_limit) && requested != :thp
                active |= audit_bound!(ctx, well, :thp, thp, pressure_bound, vfp.thp_limit, :pressure)
            end
            cond = FacilityVariablesForWell(model, f, i)
            rho = vfp_mixture_density(cond, f.WellReservoirVolumeRate[i], model.system.multiphase)
            bhp = vfp_bhp(vfp, thp, cond.surface_aqueous_rate, cond.surface_liquid_rate,
                cond.surface_vapor_rate, rho)
            audit_bound!(ctx, well, :vfp, cond.bottom_hole_pressure, :eq, bhp, :pressure)
        end
        if !isnothing(schedule) && schedule.well_group[i] != 0
            m = f.GroupRateMultiplier[schedule.well_group[i]]
            if 0 <= m < 1
                guide = cfg.well_allocation_guides[i]
                q = direction*advanced_well_rate(model, f, i, schedule.well_basis[i])
                active |= audit_bound!(ctx, well, :allocation, q, :max, guide*m/(1-m))
            end
        end
        if !flowing && !active
            # Without a binding rate or allocation cap, zero flow requires
            # a pressure bound that would force flow in the wrong direction.
            # At shut-in THP itself is undefined. Convert the prescribed
            # tubing limit to a BHP on the forward curve.
            bhp = f.BottomHolePressure[i]
            bound = requested == :bhp ? target.value : get(limits, :bhp, nothing)
            margin = isnothing(bound) ? -Inf : direction*(bhp - bound)
            if !isnothing(vfp)
                thp = requested == :thp ? target.value : vfp.thp_limit
                if haskey(limits, :thp)
                    bound_thp = limits[:thp]
                    thp = !isfinite(thp) ? bound_thp : direction == -1 ? max(thp, bound_thp) : min(thp, bound_thp)
                end
                if connected
                    p = pressures[net.node[i]] + net.choke[i]
                    thp = isfinite(thp) ? max(thp, p) : p
                end
                if isfinite(thp)
                    cond = FacilityVariablesForWell(model, f, i)
                    rho = vfp_mixture_density(cond, f.WellReservoirVolumeRate[i], model.system.multiphase)
                    bound = vfp_bhp(vfp, thp, cond.surface_aqueous_rate, cond.surface_liquid_rate,
                        cond.surface_vapor_rate, rho)
                    margin = max(margin, direction*(bhp - bound))
                end
            end
            audit_bound!(ctx, well, :shut_pressure_margin, margin, :min, 0.0, :pressure)
        elseif !active
            # A flowing well must be held by at least one well or group bound.
            if requested in (:bhp, :thp)
                actual = requested == :bhp ? f.BottomHolePressure[i] : f.TubingHeadPressure[i]
                audit_bound!(ctx, well, requested, actual, :eq, target.value, :pressure)
            else
                actual = direction*advanced_well_rate(model, f, i, requested)
                unit = requested == :mrat ? :mass : :rate
                audit_bound!(ctx, well, requested, actual, :eq, abs(target.value), unit)
            end
        end
    end
end

# Build physical totals bottom-up from well outputs, never from the group's
# own primary variables. Reparenting and efficiency changes are per report.
function audit_group_balances!(ctx, model, f, force)
    s = force.facility_schedule
    names = model.domain.group_symbols
    function totals(wells, stored, label, unit)
        expected = zeros(size(stored))
        for (g, members) in enumerate(s.members), i in members
            well = model.domain.well_symbols[i]
            ctrl = force.control[well]
            ctrl isa DisabledControl && continue
            factor = ctrl.factor/s.well_group_efficiency[i]
            for c in axes(expected, 1)
                expected[c, g] += factor*wells[c, i]
            end
        end
        for g in Iterators.reverse(s.group_order), child in s.children[g]
            for c in axes(expected, 1)
                expected[c, g] += s.efficiency[child]*expected[c, child]
            end
        end
        for g in eachindex(names), c in axes(stored, 1)
            audit_bound!(ctx, names[g], Symbol(label, "_", c), stored[c, g], :eq, expected[c, g], unit)
        end
        return expected
    end
    phase = totals(f.SurfacePhaseRates, f.GroupSurfacePhaseRates, :phase_balance, :rate)
    totals(f.SurfaceComponentRates, f.GroupSurfaceComponentRates, :component_balance, :mass)
    resv = totals(reshape(f.WellReservoirVolumeRate, 1, :), f.GroupReservoirRates, :reservoir_balance, :rate)
    return (GroupSurfacePhaseRates = phase, GroupReservoirRates = resv)
end

function audit_group_limits!(ctx, model, f, schedule, totals)
    multipliers = f.GroupRateMultiplier
    for (g, name) in enumerate(model.domain.group_symbols)
        parent = schedule.control_parent[g]
        inherited = parent == 0 ? 1.0 : multipliers[parent]
        m = multipliers[g]
        limits = schedule.limits[g]
        audit_bound!(ctx, name, :multiplier, m, :min, 0.0, :ratio)
        inherited_active = audit_bound!(ctx, name, :parent_multiplier, m,
            isempty(limits) ? :eq : :max, inherited, :ratio)
        direction = schedule.direction[g]
        active = false
        for l in limits
            q = l.quantity == :vrep ? :resv : l.quantity
            actual = direction*advanced_group_rate(model, totals, g, q)
            label = l.quantity
            cap = l.value
            if l.source != 0
                source = advanced_group_rate(model, totals, l.source, q)
                cap = max(0.0, cap + l.source_factor*source)
                if l.quantity != :vrep
                    label = Symbol(q, "_from_", model.domain.group_symbols[l.source])
                end
            end
            if l.quantity == :vrep
                # Only the make-up stream can be curtailed by this rule.
                # Derive its allowance from the converged production.
                cap = max(0.0, cap - other_injection_rate(totals, l))
            elseif l.quantity == :resv
                actual += other_injection_rate(totals, l)
            end
            active |= audit_bound!(ctx, name, label, actual, :max, cap)
        end
        if !isempty(limits) && !inherited_active && !active
            audit_bound!(ctx, name, :unexplained_curtailment, m, :eq, inherited, :ratio)
        end
    end
end

function audit_gas_sales!(ctx, model, totals, sales, consumption)
    groups = model.domain.group_symbols
    for (name, (_, target, upper, lower, action)) in sales
        target < 0 && continue
        prod = findfirst(==(Symbol(name, "_PRODUCTION")), groups)
        inj = findfirst(==(Symbol(name, "_GAS")), groups)
        produced = -advanced_group_rate(model, totals, prod, :grat)
        injected = advanced_group_rate(model, totals, inj, :grat)
        fuel, imports = get(consumption, name, (0.0, 0.0))
        fuel < 0 && (fuel = -fuel*produced)
        available = produced + imports - fuel
        net = available - injected
        if action == "RATE" && isfinite(upper)
            audit_bound!(ctx, name, :sales_maximum, net, :max, upper)
        end
        audit_bound!(ctx, name, :sales_minimum, net, :min, max(lower, min(target, available)))
    end
end

function audit_group_shutdowns!(ctx, model, f, schedule, totals)
    isempty(schedule.shutdown_rules) && return
    cfg = f.WellGroupConfiguration
    names = model.domain.well_symbols
    selected = Set{Symbol}()
    # Replay the decision in child-first order, without consulting the
    # recorded choice until after ranking the eligible producers.
    for rule in schedule.shutdown_rules
        q = rule.quantity
        group = model.domain.group_symbols[rule.group]
        rate = shutdown_measurement(model, totals, rule)
        minimum_rate = is_group_minimum(q)
        ctx.checks[] += 1
        (minimum_rate ? rate < rule.limit : rate > rule.limit) || continue
        if minimum_rate
            expected = [names[i] for i in rule.wells if !(names[i] in selected) &&
                !(operating_control(cfg, names[i]) isa DisabledControl)]
        else
            any(i -> names[i] in selected, rule.wells) && continue
            scores = Tuple{Float64, Float64, Symbol}[]
            for i in rule.wells
                well = names[i]
                ctrl = operating_control(cfg, well)
                ctrl isa ProducerControl && !is_zero_rate_control(ctrl) || continue
                num, den = something(shutdown_ratio_phases(q), (q, schedule.preferred_rate[i]))
                contribution = -advanced_well_rate(model, f, i, num)
                contribution > 0 || continue
                ratio = production_ratio(contribution, -advanced_well_rate(model, f, i, den))
                push!(scores, (-ratio, -contribution, well))
            end
            isempty(scores) && continue
            expected = [last(minimum(scores))]
        end
        for well in expected
            push!(selected, well)
            event = get(cfg.group_shutdowns, well, nothing)
            correct = !isnothing(event) && event.group == group && event.quantity == q &&
                isapprox(event.time, ctx.time; rtol = 1e-12) && event.stop == (well in schedule.stop_wells)
            if correct
                unit = isnothing(shutdown_ratio_phases(q)) ? :rate : :ratio
                push!(ctx.actions, (; step = ctx.step, time = ctx.time, group, well,
                    constraint = q, actual = rate, limit = rule.limit, unit, verified = true))
            else
                audit_bound!(ctx, well, Symbol(group, "_", q, "_shutdown"), 0, :eq, 1, :status)
            end
        end
    end
    for (well, event) in cfg.group_shutdowns
        if isapprox(event.time, ctx.time; rtol = 1e-12) && !(well in selected)
            audit_bound!(ctx, well, :unexpected_shutdown, 1, :eq, 0, :status)
        end
    end
end
