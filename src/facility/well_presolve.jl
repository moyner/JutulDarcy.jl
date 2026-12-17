function Jutul.prepare_step_storage(p::PrepareStepWellSolver, storage, model::MultiModel)
    Jutul.has_groups(model) || throw(ArgumentError("The fixed-reservoir well solve requires a separate reservoir solver block."))
    submodels = collect(Jutul.submodels_symbols(model))
    is_facility_model(key) = model[key].domain isa WellControllerDomain
    is_well_model(key) = model_or_domain_is_well(model[key])
    selected = map(key -> is_facility_model(key) || is_well_model(key), submodels)
    targets = submodels[selected]
    groups = unique(model.groups[selected])
    any(in(groups), model.groups[.!selected]) &&
        throw(ArgumentError("The fixed-reservoir well solve requires solver blocks containing only wells and their controls."))
    well_solver_storage = JutulStorage()
    primary = JutulStorage()
    for target in targets
        primary[target] = deepcopy(storage[target].primary_variables)
    end
    well_solver_storage[:targets] = targets
    well_solver_storage[:well_primary_variables] = primary
    well_solver_storage[:groups_and_linear_solvers] = [(g, LUSolver()) for g in groups]
    well_solver_storage[:facilities] = [k for k in targets if model[k].domain isa WellGroup]
    return well_solver_storage
end

function Jutul.simulator_config!(cfg, sim, ::PrepareStepWellSolver, storage)
    add_option!(cfg, :well_iterations, 25, "Iterations per fixed-reservoir solve attempt. Source-dependent group limits can trigger one retry.", types = Int, values = 0:10000)
    # On a gathering network the first reservoir correction changes the
    # inflow curves of every producer sharing the line. Re-equilibrate
    # the coupled wells and manifolds against that updated reservoir.
    model = Jutul.get_simulator_model(sim)
    network = any(k -> !isnothing(model[k].domain.network), storage.facilities)
    add_option!(cfg, :well_outer_iterations_limit, network ? 2 : 1,
        "Number of outer Newton iterations with a fixed-reservoir well solve.", types = Union{Int, Float64})
    add_option!(cfg, :well_acceptance_factor, 10.0, "Accept well pre-solve results at this relaxed factor.", types = Float64)
    add_option!(cfg, :well_info_level, -1, "Info level for well solver.", types = Int)
    add_option!(cfg, :well_potential_iterations, 35, "Maximum iterations for BHP-limited well potentials.", types = Int, values = 1:10000)
end

function Jutul.prepare_step!(wsol_storage, wsol::PrepareStepWellSolver, storage, model::MultiModel, dt, forces, config;
        executor = DefaultExecutor(),
        iteration = 0,
        relaxation = 1.0
    )
    forces = apply_group_shutdowns(wsol_storage, storage, model, forces)
    if iteration == 1
        update_well_potentials!(wsol_storage, storage, model, dt, forces, config, executor)
    else
        restart_unliftable_wells!(wsol_storage, storage, model, forces)
    end
    update_facility_voidage!(wsol_storage, storage, model)
    if iteration == 1
        seed_group_multipliers!(wsol_storage, storage, model)
    end
    if wsol.presolve_operating_controls && iteration <= config[:well_outer_iterations_limit]
        max_well_iterations = config[:well_iterations]
        targets = wsol_storage.targets
        il = config[:well_info_level]

        advanced = any(k -> model[k].domain.advanced, wsol_storage.facilities)
        well_relaxation = advanced ? min(relaxation, 0.7) : relaxation
        converged, num_its = solve_operating_wells!(wsol_storage, storage, model, dt, forces,
            executor, iteration, well_relaxation, max_well_iterations, config)
        if converged
            if il > 0
                jutul_message("Well solver", "Converged in $num_its iterations.")
            end
        else
            Jutul.update_state_dependents!(storage, model, dt, forces,
                update_secondary = true, targets = targets)
            if il > 0
                jutul_message("Well solver", "Did not converge in $num_its iterations.", color = :yellow)
            end
        end
    end

    return (nothing, forces)
end

function solve_operating_wells!(wsol, storage, model, dt, forces, executor, iteration,
        relaxation, max_iterations, config; update_first = false)
    # Source-dependent bounds can produce a Newton cycle when the target
    # and the active constraint change together. Retry from the same state
    # using the Jacobian of the unscaled balance divided by the current
    # scale. Both attempts must satisfy the original convergence criteria.
    dynamic = WellGroupConfiguration[]
    for key in wsol.facilities
        substorage, = Jutul.submodel_evaluation_pair(storage, model, key)
        cfg = substorage.state.WellGroupConfiguration
        schedule = cfg.schedule
        if !isnothing(schedule) && any(l.source != 0 && l.quantity != :vrep
                for limits in schedule.limits for l in limits)
            push!(dynamic, cfg)
        end
    end
    copy_well_primary_variables!(wsol, storage, model)
    refresh() = update_facility_voidage!(wsol, storage, model)
    total = 0
    ok = false
    try
        for attempt in 1:(isempty(dynamic) ? 1 : 2)
            if attempt == 2
                copy_well_primary_variables!(wsol, storage, model; restore = true)
                for cfg in dynamic
                    cfg.freeze_group_scale = true
                end
            end
            ok, count = solve_well_system_with_fixed_reservoir(
                storage, model, dt, forces, executor, wsol.groups_and_linear_solvers,
                wsol.targets, iteration, relaxation, config[:well_info_level], max_iterations, config;
                update_first = update_first || attempt == 2, update_voidage = refresh)
            total += count
            ok && break
        end
    finally
        for cfg in dynamic
            cfg.freeze_group_scale = false
        end
        if !ok
            copy_well_primary_variables!(wsol, storage, model; restore = true)
            refresh()
        end
    end
    return ok, total
end

function copy_well_primary_variables!(wsol, storage, model; restore = false)
    primary = wsol.well_primary_variables
    for target in wsol.targets
        substorage, = Jutul.submodel_evaluation_pair(storage, model, target)
        for (k, v) in pairs(substorage.primary_variables)
            if restore
                Jutul.backend_copyto!(v, primary[target][k])
            else
                Jutul.backend_copyto!(primary[target][k], v)
            end
        end
    end
    Jutul.synchronize(model.context)
end

function potential_basis(facility, state, i, well)
    cfg = state.WellGroupConfiguration
    schedule = cfg.schedule
    target = cfg.requested_controls[well].target
    if !isnothing(schedule) && schedule.well_group[i] != 0
        return schedule.well_basis[i]
    elseif facility.domain.advanced
        target = target isa GroupRateTarget ? individual_rate_target(target) : target
        basis = translate_target_to_symbol(target; shortname = true)
        return basis in (:rate, :resv_rate, :wrat, :orat, :grat, :lrat) ? basis : :mrat
    end
    group = get(facility.domain.well_to_group, well, nothing)
    if isnothing(group) || !facility.domain.use_potentials[group]
        return nothing
    end
    if target isa GroupRateTarget
        return translate_target_to_symbol(individual_rate_target(target), shortname = true)
    end
    for (name, val) in pairs(something(current_limits(cfg, well), (;)))
        if startswith(String(name), "group_")
            t = well_target_information(name).type(val)
            return translate_target_to_symbol(individual_rate_target(t), shortname = true)
        end
    end
    return nothing
end

function potential_control(cfg, well)
    return haskey(cfg.group_shutdowns, well) ? DisabledControl() : cfg.requested_controls[well]
end

# A closed well can retain its last flowing BHP when its perforations are
# isolated. Estimate the zero-flow intercept of the inflow curve from the
# current open connections. Hold mobilities and the well pressure profile
# fixed, then solve for the common pressure shift giving zero net inflow.
function estimate_shut_bhp(storage, model, forces, well, fallback)
    key = WellMerging.merged_well_key(model, well)
    wstorage, wmodel = Jutul.submodel_evaluation_pair(storage, model, key)
    rstorage, = Jutul.submodel_evaluation_pair(storage, model, :Reservoir)
    ws, rs = wstorage.state, rstorage.state
    haskey(rs, :PhaseMobilities) || return fallback
    domain = physical_representation(wmodel)
    top = WellMerging.well_top_node(domain, well)
    p_top = value(ws.Pressure[top])
    mask = isnothing(forces[key]) ? nothing : get(forces[key], :mask, nothing)
    weighted_pressure = productivity = 0.0
    for j in WellMerging.well_perforations(domain, well)
        wi = value(ws.WellIndices[j])
        isnothing(mask) || (wi *= value(mask.values[j]))
        wi > 0 || continue
        c = domain.perforations.reservoir[j]
        k = domain.perforations.self[j]
        p = value(rs.Pressure[c]) - (value(ws.Pressure[k]) - p_top)
        for ph in axes(rs.PhaseMobilities, 1)
            weight = wi*value(rs.PhaseMobilities[ph, c])
            head = if haskey(ws, :ConnectionPressureDrop)
                value(ws.ConnectionPressureDrop[j])
            else
                value(rs.PhaseMassDensities[ph, c])*value(ws.PerforationGravityDifference[j])
            end
            weighted_pressure += weight*(p - head)
            productivity += weight
        end
    end
    return productivity > 0 ? weighted_pressure/productivity : fallback
end

# During a coupled solve the reservoir can move the inflow curve beyond a
# fold of the VFP curve. Newton then alternates on either side of the fold.
# Test all the knots of a local linear inflow approximation before trying
# the zero-flow branch. This changes only the iterate, never the controls.
function vfp_lost_flowing_branch(vfp, thp, cond, density, shut, bhp_min)
    qw, qo, qg = cond.surface_aqueous_rate, cond.surface_liquid_rate, cond.surface_vapor_rate
    flow = vfp_flow(vfp.table, qw, qo, qg)
    bhp = cond.bottom_hole_pressure
    flow > 0 && shut > bhp > bhp_min || return false
    gradient = (shut - bhp)/flow
    capacity = (shut - bhp_min)/gradient
    required(q) = vfp_bhp(vfp, thp, qw, qo, qg, density; flow = q)
    previous = required(0.0)
    previous > shut || return false
    falling = false
    for knot in Iterators.flatten((vfp.table.flow, (capacity,)))
        q = min(knot, capacity)
        p = required(q)
        p > shut - gradient*q || return false
        falling |= p < previous
        previous = p
        q == capacity && break
    end
    return falling
end

function restart_unliftable_wells!(wsol, storage, model, forces)
    restarted = false
    for key in wsol.facilities
        substorage, facility = Jutul.submodel_evaluation_pair(storage, model, key)
        state = substorage.state
        cfg = state.WellGroupConfiguration
        isnothing(cfg.schedule) && continue
        for (i, well) in enumerate(facility.domain.well_symbols)
            vfp = cfg.schedule.vfp[i]
            isnothing(vfp) && continue
            ctrl = operating_control(cfg, well)
            ctrl isa ProducerControl || continue
            value(state.TotalSurfaceMassRate[i]) < -VFP_MIN_FLOWING_MASS_RATE || continue
            thp = value(facility_thp_limit(vfp, ctrl, facility.domain, state, i))
            isfinite(thp) || continue
            cond = FacilityVariablesForWell(facility, state, i; drop_ad = true)
            value(vfp_pressure_excess(vfp, thp, cond, state, facility, -1)) > 0 || continue
            shut = estimate_shut_bhp(storage, model, forces, well, cond.bottom_hole_pressure)
            limits = something(current_limits(cfg, well), (;))
            bhp_min = ctrl.target isa BottomHolePressureTarget ? ctrl.target.value :
                get(limits, :bhp, DEFAULT_MINIMUM_PRESSURE)
            density = vfp_mixture_density(cond, value(state.WellReservoirVolumeRate[i]), facility.system.multiphase)
            vfp_lost_flowing_branch(vfp, thp, cond, density, shut, bhp_min) || continue
            phase = zeros(size(state.SurfacePhaseRates, 1))
            component = zeros(size(state.SurfaceComponentRates, 1))
            seed_vfp_solution!(storage, model, (; key, i, well, bhp = shut, thp = 0.0,
                phase, component, mass = 0.0, volume = 0.0))
            restarted = true
        end
    end
    restarted && Jutul.update_secondary_variables!(storage, model; targets = wsol.targets)
    return nothing
end

function update_well_potentials!(wsol, storage, model, dt, forces, config, executor)
    selected = Tuple{Symbol, Int, Symbol}[]
    vfp_starts = Dict{Tuple{Symbol, Int}, NamedTuple{(:bhp, :flow, :thp), NTuple{3, Float64}}}()
    vfp_guesses = NamedTuple[]
    saved = Dict{Symbol, Any}()
    for key in wsol.facilities
        substorage, facility = Jutul.submodel_evaluation_pair(storage, model, key)
        state = substorage.state
        haskey(state, :WellPotential) || continue
        for (i, well) in enumerate(facility.domain.well_symbols)
            cfg = state.WellGroupConfiguration
            ctrl = potential_control(cfg, well)
            if !(ctrl isa ProducerControl) || isnothing(cfg.schedule) || cfg.schedule.well_group[i] == 0
                delete!(cfg.guide_samples, well)
            end
            if ctrl isa DisabledControl
                state.WellPotential[i] = Jutul.replace_value(state.WellPotential[i], 0.0)
                continue
            end
            basis = potential_basis(facility, state, i, well)
            schedule = cfg.schedule
            vfp = isnothing(schedule) ? nothing : schedule.vfp[i]
            thp = isnothing(vfp) ? Inf : value(facility_thp_limit(vfp, ctrl, facility.domain, state, i))
            if isfinite(thp) && !is_zero_rate_control(ctrl)
                cond = FacilityVariablesForWell(facility, state, i; drop_ad = true)
                direction = ctrl isa ProducerControl ? -1 : 1
                # A previously throttled producer can be far from the new
                # operating branch when the rate cap changes. Use the accepted
                # network pressure only as an initial estimate. The operating
                # equations always evaluate the live manifold pressure.
                prior = substorage.state0.WellGroupConfiguration
                changed = !isnothing(network_thp(facility.domain.network, state, i)) &&
                    ctrl.target != prior.requested_controls[well].target
                if abs(cond.total_mass_rate) < VFP_MIN_FLOWING_MASS_RATE
                    bhp = cond.bottom_hole_pressure
                    if ctrl isa ProducerControl && prior.operating_controls[well] isa DisabledControl
                        bhp = estimate_shut_bhp(storage, model, forces, well, bhp)
                    end
                    vfp_starts[(key, i)] = (bhp = bhp, flow = 0.0, thp = thp)
                elseif changed || value(vfp_pressure_excess(vfp, thp, cond, state, facility, direction)) > 1e-3
                    flow = vfp_flow(vfp.table, cond.surface_aqueous_rate, cond.surface_liquid_rate, cond.surface_vapor_rate)
                    vfp_starts[(key, i)] = (bhp = cond.bottom_hole_pressure, flow = flow, thp = thp)
                end
            end
            if !isnothing(basis)
                push!(selected, (key, i, basis))
            end
        end
    end
    isempty(selected) && return nothing
    copy_well_primary_variables!(wsol, storage, model)
    try
        for key in wsol.facilities
            substorage, facility = Jutul.submodel_evaluation_pair(storage, model, key)
            state = substorage.state
            cfg = state.WellGroupConfiguration
            saved[key] = copy(cfg.operating_controls)
            cfg.solving_potentials = true
            for (i, well) in enumerate(facility.domain.well_symbols)
                ctrl = potential_control(cfg, well)
                if ctrl isa DisabledControl
                    cfg.operating_controls[well] = ctrl
                    continue
                end
                default_bhp = if ctrl.target isa BottomHolePressureTarget
                    ctrl.target.value
                elseif ctrl isa ProducerControl
                    DEFAULT_MINIMUM_PRESSURE
                else
                    6895*si_unit(:bar)
                end
                limits = something(current_limits(cfg, well), (;))
                bhp = get(limits, :bhp, default_bhp)
                cfg.operating_controls[well] = replace_target(ctrl, BottomHolePressureTarget(bhp))
                wkey = WellMerging.merged_well_key(model, well)
                # Initialize near the prescribed BHP so a distant default
                # injection limit does not consume the pressure step budget.
                if wkey == well
                    wstorage, _ = Jutul.submodel_evaluation_pair(storage, model, wkey)
                    pressure = wstorage.state.Pressure
                    shift = bhp - value(first(pressure))
                    for j in eachindex(pressure)
                        pressure[j] = Jutul.replace_value(pressure[j], max(value(pressure[j]) + shift, DEFAULT_MINIMUM_PRESSURE))
                    end
                    state.BottomHolePressure[i] = Jutul.replace_value(state.BottomHolePressure[i], bhp)
                end
            end
        end
        ok, _ = solve_well_system_with_fixed_reservoir(
            storage, model, dt, forces, executor, wsol.groups_and_linear_solvers, wsol.targets,
            1, 1.0, config[:well_info_level], config[:well_potential_iterations], config;
            update_first = true)
        if ok
            for (key, i, basis) in selected
                substorage, facility = Jutul.submodel_evaluation_pair(storage, model, key)
                state = substorage.state
                cfg = state.WellGroupConfiguration
                schedule = cfg.schedule
                well = facility.domain.well_symbols[i]
                producer = cfg.requested_controls[well] isa ProducerControl
                direction = producer ? -1 : 1
                potential = max(direction*value(advanced_well_rate(facility, state, i, basis)), 0.0)
                if producer && !isnothing(schedule) && schedule.well_group[i] != 0 && !isnothing(schedule.guide_formula)
                    cond = FacilityVariablesForWell(facility, state, i; drop_ad = true)
                    formula = schedule.guide_formula
                    guide = facility_guide_rate(formula, max(-cond.surface_aqueous_rate, 0.0),
                        max(-cond.surface_liquid_rate, 0.0), max(-cond.surface_vapor_rate, 0.0),
                        max(-value(state.WellReservoirVolumeRate[i]), 0.0))
                    time = Jutul.recorder_current_time(storage.recorder, :global)
                    previous = get(cfg.guide_samples, well, nothing)
                    cfg.guide_samples[well] = guide_rate_sample(formula, time, guide, previous)
                end
                state.WellPotential[i] = Jutul.replace_value(state.WellPotential[i], potential)
                if haskey(vfp_starts, (key, i))
                    cond = FacilityVariablesForWell(facility, state, i; drop_ad = true)
                    vfp = schedule.vfp[i]
                    qv = value(state.WellReservoirVolumeRate[i])
                    density = vfp_mixture_density(cond, qv, facility.system.multiphase)
                    previous = vfp_starts[(key, i)]
                    capacity = vfp_flow(vfp.table, cond.surface_aqueous_rate, cond.surface_liquid_rate, cond.surface_vapor_rate)
                    shut_bhp = vfp_shut_pressure(previous, cond.bottom_hole_pressure, capacity, direction)
                    isnothing(shut_bhp) && continue
                    # A loaded producer may admit both zero flow and a second,
                    # disconnected flowing interval. Continue the accepted
                    # zero-flow branch until it can start against the static
                    # head, or the operator explicitly reopens it.
                    prior = substorage.state0.WellGroupConfiguration
                    loaded = producer && iszero(previous.flow) && !isnothing(prior.schedule) &&
                        prior.operating_controls[well] isa ProducerControl &&
                        !is_zero_rate_control(prior.operating_controls[well]) &&
                        !(schedule.step != prior.schedule.step && well in schedule.open_wells)
                    fraction = vfp_flow_fraction(vfp, previous.thp,
                        cond.surface_aqueous_rate, cond.surface_liquid_rate, cond.surface_vapor_rate,
                        density, shut_bhp, cond.bottom_hole_pressure, direction;
                        require_natural_start = loaded)
                    if fraction > 0 || previous.flow > 0
                        bhp = shut_bhp + fraction*(cond.bottom_hole_pressure - shut_bhp)
                        phase = fraction.*value.(state.SurfacePhaseRates[:, i])
                        component = fraction.*value.(state.SurfaceComponentRates[:, i])
                        push!(vfp_guesses, (; key, i, well, bhp, phase, component,
                            mass = fraction*cond.total_mass_rate, volume = fraction*qv, thp = previous.thp))
                    end
                end
            end
        elseif config[:well_info_level] >= 0
            jutul_message("Well potentials", "The BHP-limited solve did not converge. Keeping the previous potentials.", color = :yellow)
        end
    catch e
        if e isa LinearAlgebra.SingularException
            if config[:well_info_level] >= 0
                jutul_message("Well potentials", "The BHP-limited Jacobian was singular. Keeping the previous potentials.", color = :yellow)
            end
        else
            rethrow()
        end
    finally
        for (key, operating) in saved
            substorage, = Jutul.submodel_evaluation_pair(storage, model, key)
            cfg = substorage.state.WellGroupConfiguration
            merge!(cfg.operating_controls, operating)
            cfg.solving_potentials = false
        end
        copy_well_primary_variables!(wsol, storage, model; restore = true)
    end
    for guess in vfp_guesses
        seed_vfp_solution!(storage, model, guess)
    end
    Jutul.update_secondary_variables!(storage, model; targets = wsol.targets)
    return nothing
end

function seed_vfp_solution!(storage, model, guess)
    (; key, i, well, bhp, thp, phase, component, mass, volume) = guess
    substorage, = Jutul.submodel_evaluation_pair(storage, model, key)
    state = substorage.state
    for (k, v) in ((:BottomHolePressure, bhp), (:TubingHeadPressure, thp),
            (:TotalSurfaceMassRate, mass), (:WellReservoirVolumeRate, volume))
        state[k][i] = Jutul.replace_value(state[k][i], v)
    end
    for (rates, reference) in ((state.SurfacePhaseRates, phase), (state.SurfaceComponentRates, component))
        for j in eachindex(reference)
            rates[j, i] = Jutul.replace_value(rates[j, i], reference[j])
        end
    end
    if WellMerging.merged_well_key(model, well) == well
        wstorage, = Jutul.submodel_evaluation_pair(storage, model, well)
        pressure = wstorage.state.Pressure
        start = value(first(pressure))
        for j in eachindex(pressure)
            p = max(value(pressure[j]) + bhp - start, DEFAULT_MINIMUM_PRESSURE)
            pressure[j] = Jutul.replace_value(pressure[j], p)
        end
    end
    return nothing
end

function seed_group_multipliers!(wsol, storage, model)
    for key in wsol.facilities
        substorage, facility = Jutul.submodel_evaluation_pair(storage, model, key)
        seed_group_multipliers!(substorage.state, facility)
    end
    return nothing
end

function update_facility_voidage!(wsol, storage, model)
    for key in wsol.facilities
        substorage, = Jutul.submodel_evaluation_pair(storage, model, key)
        state = substorage.state
        schedule = state.WellGroupConfiguration.schedule
        if !isnothing(schedule)
            update_voidage_replacement!(state, schedule)
        end
    end
    return nothing
end

function solve_well_system_with_fixed_reservoir(storage, model, dt, forces, executor,
        groups_and_lsolve, targets, iteration, relaxation, il, max_well_iterations, config;
        update_first = false, update_voidage = nothing)
    advanced = any(k -> model[k].domain isa WellGroup && model[k].domain.advanced, targets)
    for well_it in 1:max_well_iterations
        !isnothing(update_voidage) && update_voidage()
        Jutul.update_state_dependents!(storage, model, dt, forces,
            update_secondary = update_first || well_it > 1,
            targets = targets
        )
        Jutul.update_linearized_system!(storage, model, executor, targets = targets)
        if well_it == max_well_iterations
            tol_factor = config[:well_acceptance_factor]
        else
            tol_factor = 1.0
        end
        # Host-evaluated wells and facilities need their assembled residuals
        # copied back before applying the usual convergence criteria.
        for target in targets
            Jutul.synchronize_backend_residual_to_host!(storage, target)
        end
        Jutul.synchronize(model.context)
        ok = map(targets) do k
            substorage, submodel = Jutul.submodel_evaluation_pair(storage, model, k)
            check_convergence(substorage, submodel, config[:tolerances][k],
                iteration = iteration,
                dt = dt,
                tol_factor = tol_factor
            )
        end
        if il > 0
            jutul_message("Well solver #$well_it/$max_well_iterations", "$(sum(ok))/$(length(ok)) well and facility models are converged.", color = :cyan)
            if il > 1
                for (k, ok_i) in zip(targets, ok)
                    if !ok_i
                        jutul_message("$k", "Not converged", color = :dark_gray)
                        if il > 2
                            substorage, _ = Jutul.submodel_evaluation_pair(storage, model, k)
                            for (name, residual) in pairs(substorage.views.equations)
                                jutul_message("$name", string(maximum(abs, residual)), color = :dark_gray)
                            end
                        end
                    end
                end
            end
        end
        if all(ok)
            return (true, well_it)
        end
        for (g, lsolve) in groups_and_lsolve
            lsys = storage.LinearizedSystem[g, g]
            recorder = storage.recorder
            try
                linear_solve!(lsys, lsolve, model, storage, dt, recorder, executor)
            catch e
                if !(advanced && e isa LinearAlgebra.SingularException && lsys.jac isa SparseMatrixCSC)
                    rethrow()
                end
                # A change of active constraints can leave a multiplier
                # locally undetermined. A rank-revealing solve still takes
                # the step determined by the remaining equations.
                lsolve.F = nothing
                lsys.dx .= -(qr(lsys.jac) \ lsys.r)
                all(isfinite, lsys.dx) || return (false, well_it)
            end
        end
        update = Jutul.update_primary_variables!(storage, model; targets = targets, relaxation = relaxation)
    end
    return (false, max_well_iterations)
end

"""
    simulate_facility(case; well_iterations = 60, kwarg...)

Run the well and facility equations over the case schedule with the reservoir
primary variables held at their initial values. Each schedule step returns
the usual output state, including the group rates and, when configured, tubing
head pressures. The well state is advanced between steps.

The iteration limit applies per attempt. If a group's target depends on a
different stream, a failed solve is retried once with the normalization
held fixed during differentiation.

Additional keywords are passed to [`setup_reservoir_simulator`](@ref).
"""
function simulate_facility(case::JutulCase; well_iterations = 60, kwarg...)
    sim, config = setup_reservoir_simulator(case; presolve_wells = true, well_iterations, kwarg...)
    model = sim.model
    storage = sim.storage
    _, wsol = Jutul.get_prepare_step_handler(storage)
    executor = Jutul.default_executor()
    recorder = storage.recorder
    forces, per_step = Jutul.preprocess_forces(sim, case.forces)
    Jutul.initialize_before_first_timestep!(sim, first(case.dt))
    states = []
    for (i, dt) in enumerate(case.dt)
        force = Jutul.forces_for_timestep(sim, forces, case.dt, i; per_step)
        Jutul.recorder_start_step!(recorder, dt, :global)
        Jutul.recorder_start_step!(recorder, dt, :local)
        time = Jutul.recorder_current_time(recorder, :global) + dt
        Jutul.update_before_step!(sim, dt, force; time, recorder)
        force = apply_group_shutdowns(wsol, storage, model, force)
        update_well_potentials!(wsol, storage, model, dt, force, config, executor)
        update_facility_voidage!(wsol, storage, model)
        seed_group_multipliers!(wsol, storage, model)
        ok, _ = solve_operating_wells!(wsol, storage, model, dt, force, executor,
            1, 0.7, well_iterations, config; update_first = true)
        ok || error("The facility solve with a fixed reservoir did not converge at schedule step $i.")
        Jutul.update_after_step!(storage, model, dt, force; time, targets = wsol.targets)
        push!(states, Jutul.get_output_state(sim))
        Jutul.recorder_log_step!(recorder, true, :local)
        Jutul.recorder_log_step!(recorder, true, :global)
    end
    return states
end
