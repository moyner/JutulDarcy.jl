function Jutul.active_entities(wg::WellGroup, ::Jutul.TrivialGlobalMap, e; for_variables = false)
    return 1:count_entities(wg, e)
end

function Jutul.count_entities(wg::WellGroup, ::Wells)
    return length(wg.well_symbols)
end

Jutul.count_entities(wg::WellGroup, ::FacilityGroups) = length(wg.group_symbols)

function get_well_position(d, symbol)
    return findfirst(isequal(symbol), d.well_symbols)
end

function Jutul.associated_entity(::SurfaceTemperature)
    return Wells()
end

function Jutul.associated_entity(::SurfaceEnthalpy)
    return Wells()
end

function Jutul.associated_entity(::TotalSurfaceMassRate)
    return Wells()
end

Jutul.associated_entity(::SurfaceWellConditions) = Wells()

function Jutul.update_primary_variable!(state, massrate::TotalSurfaceMassRate, state_symbol, model, dx, w)
    v = state[state_symbol]
    symbols = model.domain.well_symbols
    cfg = state.WellGroupConfiguration
    # Injectors can only have strictly positive injection rates,
    # producers can only have strictly negative and disabled controls give zero rate.
    abs_max = Jutul.absolute_increment_limit(massrate)
    rel_max = Jutul.relative_increment_limit(massrate)
    function do_update!(wcfg, s, v, dx, ctrl)
        return Jutul.update_value(v, dx)
    end
    function do_update!(wcfg, s, v, dx, ctrl::InjectorControl)
        if is_zero_rate_control(ctrl)
            return Jutul.update_value(v, -value(v))
        end
        # Compare primal rates: AD partials must not affect the shut decision.
        v_val = value(v)
        if model.domain.advanced || wcfg.solving_potentials
            return Jutul.update_value(v, dx, abs_max, rel_max, 0.0, nothing)
        end
        limit_rate = MIN_INITIAL_WELL_RATE
        if v_val <= limit_rate && v_val + value(dx) < limit_rate && model.domain.can_shut_injectors
            @debug "$s Approaching zero rate, setting zero-rate injector target for current step"
            wcfg.operating_controls[s] = replace_target(ctrl, TotalRateTarget(0.0))
            next = Jutul.update_value(v, -v_val)
        else
            next = Jutul.update_value(v, dx, abs_max, rel_max, limit_rate, nothing)
        end
        return next
    end
    function do_update!(wcfg, s, v, dx, ctrl::ProducerControl)
        if is_zero_rate_control(ctrl)
            return Jutul.update_value(v, -value(v))
        end
        # A significant negative rate is the valid producer control
        v_val = value(v)
        if model.domain.advanced || wcfg.solving_potentials
            return Jutul.update_value(v, dx, abs_max, rel_max, nothing, 0.0)
        end
        limit_rate = -MIN_INITIAL_WELL_RATE
        if v_val >= limit_rate && v_val + value(dx) > limit_rate && model.domain.can_shut_producers
            @debug "$s Approaching zero rate, setting zero-rate producer target for current step"
            wcfg.operating_controls[s] = replace_target(ctrl, TotalRateTarget(0.0))
            next = Jutul.update_value(v, -v_val)
        else
            next = Jutul.update_value(v, dx, abs_max, rel_max, nothing, limit_rate)
        end
        return next
    end
    function do_update!(wcfg, s, v, dx, ctrl::DisabledControl)
        # Set value to zero since we know it is correct.
        return Jutul.update_value(v, -value(v))
    end
    @inbounds for i in eachindex(v)
        s = symbols[i]
        v[i] = do_update!(cfg, s, v[i], w*dx[i], operating_control(cfg, s))
    end
end

function Jutul.update_primary_variable!(state, var::Union{SurfacePhaseRates, SurfaceComponentRates}, state_symbol, model, dx, w)
    v = state[state_symbol]
    symbols = model.domain.well_symbols
    cfg = state.WellGroupConfiguration
    # Injectors can only have strictly positive injection rates,
    # producers can only have strictly negative and disabled controls give zero rate.
    abs_max = Jutul.absolute_increment_limit(var)
    rel_max = Jutul.relative_increment_limit(var)
    function do_update!(wcfg, s, v, dx, ctrl)
        return Jutul.update_value(v, dx)
    end
    function do_update!(wcfg, s, v, dx, ctrl::InjectorControl)
        limit_rate = 0.0
        next = Jutul.update_value(v, dx, abs_max, rel_max, limit_rate, nothing)
        return next
    end
    function do_update!(wcfg, s, v, dx, ctrl::ProducerControl)
        # A significant negative rate is the valid producer control
        limit_rate = 0.0
        next = Jutul.update_value(v, dx, abs_max, rel_max, nothing, limit_rate)
        return next
    end
    function do_update!(wcfg, s, v, dx, ctrl::DisabledControl)
        # Set value to zero since we know it is correct.
        return Jutul.update_value(v, -value(v))
    end
    for i in eachindex(symbols)
        s = symbols[i]
        for ph in axes(v, 1)
            v[ph, i] = do_update!(cfg, s, v[ph, i], w*dx[ph, i], operating_control(cfg, s))
        end
    end
    return state
end


rate_weighted(t) = true
rate_weighted(::BottomHolePressureTarget) = false
rate_weighted(::TubingHeadPressureTarget) = false
rate_weighted(::DisabledTarget) = false


target_scaling(::Any) = 1.0
target_scaling(::BottomHolePressureTarget) = 1e5
target_scaling(::TubingHeadPressureTarget) = 1e5
target_scaling(::SurfaceVolumeTarget) = 1.0/(3600*24.0) # weight by day
target_scaling(t::GroupRateTarget) = target_scaling(individual_rate_target(t))
target_scaling(::TotalMassRateTarget) = 1.0/(3600*24.0) # weight by day

Jutul.associated_entity(::ControlEquationWell) = Wells()
Jutul.local_discretization(::ControlEquationWell, i) = nothing

function Jutul.prepare_equation_in_entity!(i, eq::ControlEquationWell, eq_s, state, state0, model, dt)
    cfg = state.WellGroupConfiguration
    (model.domain.advanced || cfg.solving_potentials) && return nothing
    well = model.domain.well_symbols[i]
    cond = FacilityVariablesForWell(model, state, i, drop_ad = true)
    ctrl = operating_control(cfg, well)
    limits = current_limits(cfg, well)
    apply_well_limits!(cfg, model, state, limits, ctrl, well, cond)
end

function Jutul.update_equation_in_entity!(v, i, state, state0, eq::ControlEquationWell, model, dt, ldisc = local_discretization(eq, i))
    wcontroller = model.domain
    wcontroller::WellGroup
    well = wcontroller.well_symbols[i]
    cond = FacilityVariablesForWell(model, state, i)
    cfg = state.WellGroupConfiguration
    ctrl = operating_control(cfg, well)
    if cfg.solving_potentials && !(ctrl isa DisabledControl)
        direction = ctrl isa ProducerControl ? -1 : 1
        # The BHP-limited capacity is zero if the pressure limit cannot
        # sustain flow in the well's operating direction.
        pressure = direction*(cond.bottom_hole_pressure - ctrl.target.value)/si_unit(:bar)
        eq_val = facility_min(pressure, direction*cond.total_mass_rate)
    elseif wcontroller.advanced
        eq_val = advanced_well_control_equation(ctrl, cond, well, model, state)
    else
        eq_val = well_control_equation(ctrl, cond, well, model, state)
    end
    eq_val += 0*state.BottomHolePressure[i] + 0*state.SurfacePhaseRates[1, i]
    group = get(wcontroller.well_to_group, well, missing)
    if !ismissing(group)
        g = findfirst(==(group), wcontroller.group_symbols)
        eq_val += 0*state.GroupSurfacePhaseRates[1, g]
        for w_idx in wcontroller.group_to_well_numbers[group]
            eq_val += 0*state.BottomHolePressure[w_idx] + 0*state.SurfacePhaseRates[1, w_idx]
        end
    end
    if wcontroller.advanced
        eq_val += 0*state.TubingHeadPressure[i] + 0*state.WellReservoirVolumeRate[i]
        # Register the pressure dependency even when the well starts shut.
        p = network_thp(wcontroller.network, state, i)
        isnothing(p) || (eq_val += 0*p)
        for g in facility_well_group_stencil(model, i)
            eq_val += 0*state.GroupRateMultiplier[g]
        end
    end
    v[1] = eq_val
end

Jutul.associated_entity(::SurfaceTemperatureEquation) = Wells()
Jutul.local_discretization(::SurfaceTemperatureEquation, i) = nothing
function Jutul.update_equation_in_entity!(v, i, state, state0, eq::SurfaceTemperatureEquation, model, dt, ldisc = local_discretization(eq, i))
    # Set equal to surface temperature. Corresponding well temperatures will be
    # subtracted using cross terms
    v[1] = state.SurfaceTemperature[i]
end

Jutul.associated_entity(::SurfaceEnthalpyEquation) = Wells()
Jutul.local_discretization(::SurfaceEnthalpyEquation, i) = nothing
function Jutul.update_equation_in_entity!(v, i, state, state0, eq::SurfaceEnthalpyEquation, model, dt, ldisc = local_discretization(eq, i))
    # Set equal to surface enthalpy. Corresponding well enthalpies will be
    # subtracted using cross terms
    v[1] = state.SurfaceEnthalpy[i]*eq.scale
end

Jutul.associated_entity(::BottomHolePressureEquation) = Wells()
Jutul.local_discretization(::BottomHolePressureEquation, i) = nothing
function Jutul.update_equation_in_entity!(v, i, state, state0, eq::BottomHolePressureEquation, model, dt, ldisc = local_discretization(eq, i))
    # Set equal to bhp. Corresponding well top cell pressures will be
    # subtracted using cross terms
    bhp = @inbounds state.BottomHolePressure[i]
    v[1] = bhp*eq.scale
end

# Each stock-tank component occupies one surface phase in these systems.
direct_surface_conversion(sys) = sys isa Union{SinglePhaseSystem, ImmiscibleSystem, StandardBlackOilSystem}

Jutul.associated_entity(::SurfacePhaseRatesEquation) = Wells()
Jutul.local_discretization(::SurfacePhaseRatesEquation, i) = nothing
Jutul.number_of_equations_per_entity(fmodel::SimulationModel, eq::SurfacePhaseRatesEquation) = length(get_phases(fmodel.system))

function Jutul.update_equation_in_entity!(v, i, state, state0, eq::SurfacePhaseRatesEquation, model, dt, ldisc = local_discretization(eq, i))
    cfg = state.WellGroupConfiguration
    ctrl = operating_control(cfg, model.domain.well_symbols[i])
    q_t = state.TotalSurfaceMassRate[i]
    for ph in eachindex(v)
        v[ph] = state.SurfacePhaseRates[ph, i]*eq.scale
    end
    if ctrl isa InjectorControl
        volume_rate = q_t/ctrl.mixture_density
        for (ph, phase_fraction) in ctrl.phases
            v[ph] -= volume_rate*phase_fraction*eq.scale
        end
    elseif ctrl isa ProducerControl && model.domain.advanced && direct_surface_conversion(model.system.multiphase)
        # The component balance already imposes q_c = mass_fraction_c*q_t.
        # Avoid normalizing by total flow, which is singular at shut-in.
        rhoS = reference_densities(model.system.multiphase)
        for ph in eachindex(v)
            v[ph] -= state.SurfaceComponentRates[ph, i]*eq.scale/rhoS[ph]
        end
    elseif !(ctrl isa DisabledControl)
        rhoS, S = surface_density_and_volume_fractions(state, i)
        total_density = sum(S[ph]*rhoS[ph] for ph in eachindex(rhoS, S))
        q_vol = q_t/total_density
        for ph in eachindex(rhoS, S)
            v[ph] -= S[ph]*q_vol*eq.scale
        end
    end
    return v
end

Jutul.associated_entity(::SurfaceComponentRatesEquation) = Wells()
Jutul.local_discretization(::SurfaceComponentRatesEquation, i) = nothing
Jutul.number_of_equations_per_entity(fmodel::SimulationModel, eq::SurfaceComponentRatesEquation) = number_of_components(fmodel.system.multiphase)

function Jutul.update_equation_in_entity!(v, i, state, state0, eq::SurfaceComponentRatesEquation, model, dt, ldisc = local_discretization(eq, i))
    for component in eachindex(v)
        v[component] = state.SurfaceComponentRates[component, i]*eq.scale
    end
    return v
end

# Selection of primary variables
function select_primary_variables!(S, system::FacilitySystem, model::FacilityModel)
    ph = get_phases(system.multiphase)
    S[:BottomHolePressure] = BottomHolePressure()
    S[:SurfacePhaseRates] = SurfacePhaseRates(ph)
    S[:SurfaceComponentRates] = SurfaceComponentRates(component_names(system.multiphase))
    S[:TotalSurfaceMassRate] = TotalSurfaceMassRate()
    if model.domain.advanced
        S[:WellReservoirVolumeRate] = WellReservoirVolumeRate()
        S[:TubingHeadPressure] = TubingHeadPressure()
        if !isnothing(model.domain.network)
            S[:ManifoldPressure] = ManifoldPressure()
            S[:ManifoldSurfacePhaseRates] = ManifoldSurfacePhaseRates()
        end
    end
    if !isempty(model.domain.group_symbols)
        S[:GroupSurfaceComponentRates] = GroupSurfaceRates{:component}()
        S[:GroupSurfacePhaseRates] = GroupSurfaceRates{:phase}()
        if model.domain.advanced
            S[:GroupReservoirRates] = GroupSurfaceRates{:reservoir}()
            S[:GroupRateMultiplier] = GroupRateMultiplier()
        end
    end
end

function Jutul.select_parameters!(S, system::FacilitySystem, model::FacilityModel)
    if model.domain.advanced || !isempty(model.domain.group_symbols)
        S[:WellPotential] = WellPotential()
    end
    if model.domain.advanced && !isempty(model.domain.group_symbols)
        S[:VoidageReplacementRate] = VoidageReplacementRate()
    end
end

function select_secondary_variables!(S, system::FacilitySystem, model::FacilityModel)
    nw = count_entities(model.domain, Wells())
    S[:SurfaceWellConditions] = SurfaceWellConditions(system, nw)
end

function select_equations!(eqs, system::FacilitySystem, model::FacilityModel)
    eqs[:bottom_hole_pressure_equation] = BottomHolePressureEquation()
    phase = SurfacePhaseRatesEquation()
    component = SurfaceComponentRatesEquation()
    if model.domain.advanced
        # Use the same residual units for the well rows and the group sums.
        phase = SurfacePhaseRatesEquation(scale = group_rate_scale(Val(:phase)))
        component = SurfaceComponentRatesEquation(scale = group_rate_scale(Val(:component)))
    end
    eqs[:surface_phase_rates_equation] = phase
    eqs[:surface_component_rates_equation] = component
    eqs[:control_equation] = ControlEquationWell()
    if model.domain.advanced
        eqs[:well_reservoir_volume_rate] = WellReservoirVolumeRateEquation()
        eqs[:tubing_head_pressure] = TubingHeadPressureEquation()
        if !isnothing(model.domain.network)
            eqs[:manifold_pressure] = ManifoldPressureEquation()
            eqs[:manifold_phase_balance] = ManifoldPhaseBalance()
        end
    end
    if !isempty(model.domain.group_symbols)
        eqs[:group_component_balance] = GroupRateBalance{:component}()
        eqs[:group_phase_balance] = GroupRateBalance{:phase}()
        if model.domain.advanced
            eqs[:group_reservoir_balance] = GroupRateBalance{:reservoir}()
            eqs[:group_allocation] = GroupAllocationEquation()
        end
    end
end

function setup_forces(model::SimulationModel{D}; control = nothing, limits = nothing,
        facility_schedule = nothing, set_default_limits = true, check = false) where {D <: WellGroup}
    T = Dict{Symbol, Any}
    if isnothing(control)
        control = T()
    elseif !(control isa T)
        control = T(pairs(control))
    end
    wells = model.domain.well_symbols
    for w in wells
        if !haskey(control, w)
            control[w] = DisabledControl()
        end
    end
    if !isnothing(facility_schedule)
        schedule = facility_schedule
        model.domain.advanced || throw(ArgumentError("A facility schedule requires advanced_facility = true."))
        length(schedule.members) == length(model.domain.group_symbols) &&
            length(schedule.well_group) == length(wells) ||
            throw(DimensionMismatch("The facility schedule does not match this model."))
        for (g, members) in enumerate(schedule.members), i in members
            c = control[wells[i]]
            c isa DisabledControl && continue
            if (c isa InjectorControl) != (schedule.direction[g] == 1)
                group = model.domain.group_symbols[g]
                throw(ArgumentError("Control direction for $(wells[i]) disagrees with group $group."))
            end
        end
    end
    # Initialize limits
    if isnothing(limits)
        limits = T()
    elseif !(limits isa T)
        limits = T(pairs(limits))
    end
    for w in wells
        if set_default_limits
            # Set default limits with reasonable values (e.g. minimum rate limit on bhp producers)
            defaults = default_limits(control[w])
            if haskey(limits, w)
                if !isnothing(defaults)
                    if isnothing(limits[w])
                        limits[w] = defaults
                    else
                        limits[w] = merge(defaults, limits[w])
                    end
                end
            else
                limits[w] = defaults
            end
        else
            # Ensure that all limits exist, but set to nothing if not already present
            if !haskey(limits, w)
                limits[w] = nothing
            end
        end
        c = control[w]
        is_inj = c isa InjectorControl
        is_prod = c isa ProducerControl
        if is_inj || is_prod
            if is_inj
                sgn = 1.0
            else
                sgn = -1.0
            end
            if check && !isnothing(limits[w])
                for l in [:rate, :orat, :wrat, :grat, :lrat, :resv]
                    if haskey(limits[w], l)
                        val = limits[w][l]
                        if sign(val) != sgn && sign(val) != zero(val)
                            @warn "Well '$w' has $(l) limit with wrong sign ($(val)) for its control type ($(typeof(c)))."
                        end
                    end
                end
            end
        end
    end
    forces = (control = control::AbstractDict, limits = limits::AbstractDict)
    return model.domain.advanced ? merge(forces, (; facility_schedule)) : forces
end

function convergence_criterion(model, storage, eq::ControlEquationWell, eq_s, r; dt = 1.0, update_report = missing)
    wells = model.domain.well_symbols
    cfg = storage.state.WellGroupConfiguration
    e = abs.(vec(r))
    names = map(w -> name_equation(w, cfg), wells)
    R = (Abs = (errors = e, names = names), )
    return R
end

function name_equation(name, cfg::WellGroupConfiguration)
    ctrl = cfg.operating_controls[name]
    if ctrl isa InjectorControl
        cs = "I"
    elseif ctrl isa ProducerControl
        cs = "P"
    else
        cs = "X"
    end
    t = translate_target_to_symbol(ctrl.target)
    return "$name ($cs) $t"
end
