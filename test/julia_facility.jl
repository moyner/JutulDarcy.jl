using JutulDarcy, Jutul, Test

@testset "VFP roots, degeneracies and parameter derivatives" begin
    JD = JutulDarcy
    D = JD.ForwardDiff
    function curve(y; x = 1.0:length(y))
        return (datum_depth = 0.0, flow = [0.0], thp = collect(x), rate_type = :OIL,
            values = reshape(y, 1, :))
    end
    solve(v, p, x; kw...) = JD.vfp_thp(v, p, 0.0, -1.0, 0.0, 800.0, x; kw...)
    forward(v, x) = JD.vfp_bhp(v, x, 0.0, -1.0, 0.0, 800.0)
    # All four roots must be reachable by continuation. Both signs of the
    # slope are valid and the derivative must follow the selected segment.
    v = WellVFP(curve([2., 6., 2., 6., 2.]); thp_limit = 3.0)
    for (i, root) in enumerate((1.5, 2.5, 3.5, 4.5))
        x = root - 0.1
        @test solve(v, 4.0, x) ≈ root
        @test D.derivative(p -> solve(v, p, x), 4.0) ≈ (isodd(i) ? 0.25 : -0.25)
    end
    @test solve(v, 4., 1.; direction = -1) ≈ 3.5
    @test solve(v, 4., 5.; direction = 1) ≈ 2.5
    @test solve(v, 4., 3.) == 2.5
    @test solve(v, 6., 3.9) == 4.0
    @test isfinite(solve(v, 7., 2.))
    plateau = WellVFP(curve([2., 4., 4., 4., 6.]))
    @test solve(plateau, 4., 3.2) == 3.2
    @test solve(plateau, 4., 1.; direction = -1, limit = 3.25) == 3.25
    @test solve(plateau, 4., 5.; direction = 1, limit = 2.25) == 2.25
    @test D.derivative(x -> solve(plateau, 4., 1.; direction = -1, limit = x), 3.25) == 1
    tiny = WellVFP(curve([1e6, 1e6 + 2.0^-18]; x = [1e5, 2e5]))
    @test solve(tiny, 1e6 + 2.0^-19, 1e5) ≈ 1.5e5
    noise = WellVFP(curve([1e6, nextfloat(1e6)]; x = [1e5, 2e5]))
    @test solve(noise, 1e6 + 1, 2e5) ≈ 2e5 + 1
    @test solve(noise, 1e6, 2e5) == 1e5
    flat = WellVFP(curve(fill(2., 4)))
    @test solve(flat, 2.1, 3.25) ≈ 3.35
    decreasing = WellVFP(curve([6., 4., 2.]))
    for p in (1., 3., 5., 7.)
        @test forward(decreasing, solve(decreasing, p, 2.)) ≈ p
    end
    @test_throws ArgumentError WellVFP(curve([2., 3.]; x = [2., 2.]))
    @test_throws ArgumentError WellVFP(curve([2., NaN]))
    @test_throws DimensionMismatch WellVFP(curve([1., 2.]; x = [1.]))
    # Differentiate table data and settings as well as pressures and rates.
    function inverse_parameters(z)
        p, offset, scale, depth, lift = z
        table = merge(curve([2., 6.]), (wfr_type = :WCT, gfr_type = :GOR,
            wfr = [0.], gfr = [0.], alq = [0., 1.],
            values = reshape([p, 6., 3., 7.], 1, 2, 1, 1, 2)))
        v = WellVFP(table; lift, pressure_offset = offset, loss_scale = scale, depth)
        return solve(v, 4., 1.5)
    end
    z = [2., 0., 0.9, 0., 0.25]
    grad = D.gradient(inverse_parameters, z)
    for i in eachindex(z)
        h = zeros(length(z))
        h[i] = 1e-6
        fd = (inverse_parameters(z + h) - inverse_parameters(z - h))/2e-6
        @test grad[i] ≈ fd rtol = 1e-6
    end
    @test D.derivative(x -> TubingHeadPressureTarget(x).value, 1e5) == 1
    function network_bound(x)
        line = (name = :A, outlet = nothing, wells = [:P], pressure_drop = (p, q) -> zero(p))
        net = ProductionNetwork(2x, [line]; minimum_choke_drop = (P = x,))
        links = JD.ManifoldConnections(net, [:P])
        return JD.network_thp(links, (ManifoldPressure = [net.separator_pressure],), 1)
    end
    @test D.derivative(network_bound, 1e5) == 3

    # A tangent at the bottom of a lift curve is still a valid intersection.
    folded = WellVFP((datum_depth = 0., rate_type = :OIL, thp = [2.],
        flow = [0., 1., 2.], values = reshape([6., 2., 6.], 3, 1)))
    function lost(shut)
        cond = (surface_aqueous_rate = 0., surface_liquid_rate = -1.,
            surface_vapor_rate = 0., bottom_hole_pressure = shut - 3.)
        return JD.vfp_lost_flowing_branch(folded, 2., cond, 800., shut, 1.)
    end
    @test !lost(5.1)
    @test !lost(5.0)
    @test lost(4.9)
    start(shut, loaded) = JD.vfp_flow_fraction(folded, 2., 0., -2., 0., 800., shut, 3., -1;
        require_natural_start = loaded)
    @test start(5., false) ≈ 0.7
    @test start(5., true) == 0
    @test start(6.1, true) ≈ start(6.1, false)
    @test start(6.1, true) > 0
end

function native_facility_case(grouped)
    grid = CartesianMesh((5, 3, 1), (500.0, 300.0, 30.0))
    domain = reservoir_domain(grid; permeability = 2e-13, porosity = 0.2)
    wells = [setup_vertical_well(domain, i, j; name, simple_well = true)
        for (name, i, j) in ((:P2, 5, 3), (:I, 1, 2), (:P1, 5, 1))]
    system = ImmiscibleSystem((AqueousPhase(), LiquidPhase()); reference_densities = [1000.0, 800.0])
    line(p, q) = 1e5*(4 + 1e4*sum(q)^2)
    net = ProductionNetwork(25e5, [(name = :Gather, outlet = nothing,
        wells = [:P1, :P2], pressure_drop = line)])
    names = grouped ? [:Return, :Field, :Pad] : Symbol[]
    model = setup_reservoir_model(domain, system; wells, advanced_facility = true,
        facility_group_symbols = names, production_network = net)
    state0 = setup_reservoir_state(model; Pressure = 200e5, Saturations = [0.2, 0.8])
    table = (datum_depth = 15.0, rate_type = :LIQ, flow = [0.0, 0.1],
        thp = [20e5, 90e5], values = 1e5.*[70 140; 170 240])
    v = WellVFP(table)
    vfp = (P1 = v, P2 = v)
    prod = ProducerControl(SurfaceLiquidRateTarget(-0.05))
    inj = InjectorControl(TotalRateTarget(0.05), [1.0, 0.0]; density = 1000.0, phases = ((1, 1.0),))
    control = (P1 = prod, P2 = prod, I = grouped ? inj : DisabledControl())
    limits = (P1 = (bhp = 100e5,), P2 = (bhp = 100e5,), I = (bhp = 350e5,))
    forces = map(1:2) do step
        if grouped
            schedule = FacilitySchedule(model; vfp, step, parents = (Pad = :Field,),
                members = (Pad = [:P1, :P2], Return = [:I]), injection_groups = [:Return],
                efficiencies = (Pad = 0.8,), well_guides = (P1 = 2.0, P2 = 1.0),
                limits = (Field = (lrat = 0.003*step,), Return = (vrep = (source = :Field, fraction = 0.75),)))
        else
            schedule = FacilitySchedule(model; vfp, step)
        end
        bounds = !grouped && step == 2 ? merge(limits, (P1 = (bhp = 100e5, thp = 95e5),)) : limits
        setup_reservoir_forces(model; control, limits = bounds, facility_schedule = schedule)
    end
    return JutulCase(model, fill(0.05*86400, 2), forces; state0)
end

@testset "Named Julia schedules with and without allocation" begin
    for grouped in (true, false)
        case = native_facility_case(grouped)
        model = case.model
        names = model[:Facility].domain.well_symbols
        p1, p2, inj = [only(findall(==(w), names)) for w in (:P1, :P2, :I)]
        if grouped
            @test_throws ArgumentError FacilitySchedule(model; parents = (Field = :Pad, Pad = :Field))
            @test_throws ArgumentError FacilitySchedule(model; members = (Pad = [:P2], Field = [:P2]))
            @test_throws ArgumentError FacilitySchedule(model; limits = (Field = (lrat = -1.0,),))
            @test_throws ArgumentError FacilitySchedule(model; limits = (Unknown = (lrat = 1.0,),))
            wrong = FacilitySchedule(model; members = (Return = [:I],))
            @test_throws ArgumentError setup_reservoir_forces(model;
                control = case.forces[1][:Facility].control, facility_schedule = wrong)
            function cap(x)
                s = FacilitySchedule(model; limits = (Field = (lrat = x,),))
                return only(only(filter(!isempty, s.limits))).value
            end
            @test JutulDarcy.ForwardDiff.derivative(cap, 0.01) == 1
            function coefficients(z)
                s = FacilitySchedule(model; parents = (Pad = :Field,), members = (Pad = [:P2],),
                    efficiencies = (Pad = z[1],), well_guides = (P2 = z[2],),
                    group_guides = (Pad = z[3],), injection_groups = [:Return],
                    limits = (Return = (wrat = (source = :Field, fraction = z[4]),),))
                rate = only(only(filter(!isempty, s.limits)))
                return s.well_group_efficiency[p2]*s.well_guide[p2] + sum(s.group_guide) + rate.source_factor
            end
            grad = JutulDarcy.ForwardDiff.gradient(coefficients, [0.8, 2.0, 0.6, 0.75])
            @test grad ≈ [2.0, 0.8, 1.0, -1.0]
        end
        static = simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5,
            well_acceptance_factor = 1.0)
        coupled = simulate_reservoir(case; info_level = -1, nonlinear_tolerance = 1e-5,
            error_on_incomplete = true).result.states
        for states in (static, coupled)
            @test validate_facility_constraints(case, states).valid
            for (step, state) in enumerate(states)
                f = state[:Facility]
                q = -vec(sum(f[:SurfacePhaseRates]; dims = 1))
                flow = q[p1] + q[p2]
                pressure = only(f[:ManifoldPressure])
                @test pressure/1e5 ≈ 29 + 1e4*flow^2 atol = 1e-3
                if grouped
                    @test 0.8*flow ≈ 0.003*step atol = 1e-7
                    @test q[p1] ≈ 2*q[p2] atol = 1e-7
                    qr = f[:WellReservoirVolumeRate]
                    @test -qr[inj]/(0.8*(qr[p1] + qr[p2])) ≈ 0.75 atol = 1e-4
                else
                    @test all(>(0), q[[p1, p2]])
                    @test f[:TubingHeadPressure][p1] ≈ (step == 2 ? 95e5 : pressure) atol = 100
                    @test f[:TubingHeadPressure][p2] ≈ pressure atol = 100
                end
            end
        end
    end
end

# Compare the DATA conversion with independent analytic pressure laws.
include("fixtures/nested_facility_decks.jl")

function facility_network_deck()
    return mktempdir() do dir
        path = joinpath(dir, "GATHER.DATA")
        open(path, "w") do io
            buffer = IOBuffer()
            write_facility_reservoir(buffer)
            write(io, replace(String(take!(buffer)), "GRID\n" => "NETWORK\n4 3 /\nGRID\n"; count = 1))
            write_nested_vfp(io)
            println(io, """
            VFPPROD
            8 0 LIQ WCT GOR THP GRAT METRIC BHP /
            0 5000 /
            20 60 /
            0 /
            0 /
            0 /
            1 1 1 1 30 40 /
            2 1 1 1 70 80 /
            WELSPECS
            P1 A 1 1 2390 OIL /
            P2 B 2 1 2390 OIL /
            /
            COMPDAT
            'P*' 2* 1 1 OPEN 2* 0.21 /
            /
            WCONPROD
            P1 OPEN ORAT 4400 4* 125 25 1 75 /
            P2 OPEN ORAT 4400 4* 125 25 2 95 /
            /
            BRANPROP
            A R 8 /
            B R 9999 /
            R SEP 8 /
            /
            NODEPROP
            A 1* /
            B 1* /
            R 1* /
            SEP 25 /
            /
            TSTEP
            0.05 /
            END
            """)
        end
        return GeoEnergyIO.parse_data_file(path; silent = true)
    end
end

@testset "Deck VFP lines and Julia pressure functions" begin
    data = facility_network_deck()
    drop(p, q) = 1e5*(10 + 0.002*86400*(q[1] + q[2]))
    net = ProductionNetwork(25e5, [
        (name = :A, outlet = :R, wells = [:P1], pressure_drop = drop),
        (name = :B, outlet = :R, wells = [:P2], pressure_drop = (p, q) -> zero(p)),
        (name = :R, outlet = nothing, wells = Symbol[], pressure_drop = drop)
    ])
    deck = setup_case_from_data_file(data; advanced_facility = true)
    manual = setup_case_from_data_file(data; advanced_facility = true, production_network = net)
    for coupled in (false, true)
        solutions = map((deck, manual)) do case
            if coupled
                states = simulate_reservoir(case; info_level = -1, nonlinear_tolerance = 1e-5,
                    error_on_incomplete = true).result.states
            else
                states = simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5,
                    well_acceptance_factor = 1.0)
            end
            @test validate_facility_constraints(case, states).valid
            return only(states)[:Facility]
        end
        a, b = solutions
        for key in (:ManifoldPressure, :ManifoldSurfacePhaseRates, :SurfacePhaseRates,
                :TubingHeadPressure, :BottomHolePressure)
            @test a[key] ≈ b[key] rtol = 1e-7
        end
    end
end

@testset "Restart across a disconnected lift interval" begin
    base = native_facility_case(false)
    model = base.model
    # At 40 bar THP both zero flow and a high-rate operating point are
    # feasible. At 140 bar THP the entire curve is above reservoir pressure.
    table = (datum_depth = 15.0, rate_type = :LIQ, flow = [0., 0.003, 0.008],
        thp = [40e5], values = reshape(1e5.*[230, 130, 250], 3, 1))
    producer = ProducerControl(SurfaceLiquidRateTarget(-0.01))
    injector = InjectorControl(BottomHolePressureTarget(200e5), [1.0, 0.0];
        density = 1000.0, phases = ((1, 1.0),))
    forces = map(1:4) do step
        well = WellVFP(table; thp_limit = step == 1 ? 140e5 : 40e5)
        schedule = FacilitySchedule(model; step, vfp = (P1 = well,),
            open_wells = step == 3 ? [:P1] : Symbol[])
        setup_reservoir_forces(model; facility_schedule = schedule,
            control = (P1 = producer, I = injector), limits = (P1 = (bhp = 100e5,),))
    end
    case = JutulCase(model, fill(0.05*86400, 4), forces; state0 = base.state0)
    i = findfirst(==(:P1), model[:Facility].domain.well_symbols)
    for coupled in (false, true)
        if coupled
            states = simulate_reservoir(case; info_level = -1, nonlinear_tolerance = 1e-5,
                error_on_incomplete = true).result.states
        else
            states = simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5,
                well_acceptance_factor = 1.0)
        end
        @test validate_facility_constraints(case, states).valid
        q = [-sum(s[:Facility][:SurfacePhaseRates][:, i]) for s in states]
        @test all(x -> abs(x) < 1e-8, q[1:2])
        @test all(x -> 0.003 < x < 0.008, q[3:4])
    end
end
