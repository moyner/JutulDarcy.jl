using Jutul, JutulDarcy, GeoEnergyIO, Test

include("fixtures/nested_facility_decks.jl")

# Two two-well templates discharge through the same riser. The hydraulic
# topology crosses the two accounting groups. Use the three-phase VFP
# tables from the nested allocation cases.
function subsea_case(; choke = 0.0, group_cap = nothing)
    function line(head, friction)
        return function (p, rates)
            qw, qo, qg = rates
            # Ideal gas volume at downstream pressure and fixed temperature.
            q = qw + qo + qg*1e5/p
            return 1e5*(head + friction*q*abs(q))
        end
    end
    nodes = [
        (name = :East, outlet = :Riser, wells = [:P1, :P2], pressure_drop = line(3, 300)),
        (name = :Riser, outlet = nothing, wells = Symbol[], pressure_drop = line(18, 65)),
        (name = :West, outlet = :Riser, wells = [:P3, :P4], pressure_drop = line(4, 350))
    ]
    net = ProductionNetwork(25e5, nodes; minimum_choke_drop = Dict(:P1 => choke))
    return mktempdir() do dir
        path = joinpath(dir, "SUBSEA.DATA")
        open(path, "w") do io
            write_facility_reservoir(io)
            write_nested_vfp(io)
            mode = isnothing(group_cap) ? "ORAT" : "GRUP"
            println(io, """
            WELSPECS
            P1 A 1 1 2390 OIL /
            P2 B 2 1 2390 OIL /
            P3 A 3 1 2390 OIL /
            P4 B 4 1 2390 OIL /
            /
            COMPDAT
            'P*' 2* 1 1 OPEN 2* 0.21 /
            /
            WCONPROD
            P1 OPEN ORAT 4400 4* 125 25 1 75 /
            P2 OPEN $mode 4400 4* 125 25 2 95 /
            P3 OPEN ORAT 4400 4* 125 25 1 115 /
            P4 OPEN $mode 4400 4* 125 25 2 55 /
            /
            """)
            if !isnothing(group_cap)
                println(io, "GCONPROD\nB ORAT $group_cap /\n/")
            end
            println(io, """
            TSTEP
            0.05 /
            WELTARG
            P1 ORAT 200 /
            /
            TSTEP
            0.05 /
            WELTARG
            P1 ORAT 4400 /
            /
            TSTEP
            0.05 /
            WELOPEN
            P1 SHUT /
            P2 SHUT /
            /
            TSTEP
            0.05 /
            WELOPEN
            P1 OPEN /
            P2 OPEN /
            /
            TSTEP
            0.05 /
            END
            """)
        end
        data = GeoEnergyIO.parse_data_file(path; silent = true)
        setup_case_from_data_file(data; advanced_facility = true, production_network = net)
    end
end

@testset "Gathering topology" begin
    east = (name = :East, outlet = nothing, wells = [:P1], pressure_drop = (p, q) -> 0.0)
    west = merge(east, (name = :West, outlet = :East, wells = [:P2]))
    @test_throws ArgumentError ProductionNetwork(0, [east])
    @test_throws ArgumentError ProductionNetwork(25e5, [east, east])
    @test_throws ArgumentError ProductionNetwork(25e5, [west])
    @test_throws ArgumentError ProductionNetwork(25e5, [merge(east, (outlet = :West,)), west])
    @test_throws ArgumentError ProductionNetwork(25e5, [east, merge(west, (wells = [:P1],))])
    @test_throws ArgumentError ProductionNetwork(25e5, [east]; minimum_choke_drop = Dict(:P1 => -1))
    @test_throws ArgumentError ProductionNetwork(25e5, [east]; minimum_choke_drop = Dict(:P2 => 1))
    net = ProductionNetwork(25e5, [east])
    @test_throws ArgumentError JutulDarcy.WellGroup([:P2]; advanced = true, production_network = net)
end

# Differentiate the actual pressure and control residuals with the rest of
# the state held fixed. A lagged backpressure gives zero in the second test.
function verify_subsea_jacobian(model, f, producer)
    p = f[:ManifoldPressure]
    function residual(eq, row, col, x)
        pressures = [i == col ? x : p[i] for i in eachindex(p)]
        state = Jutul.JutulStorage(merge(Dict{Symbol, Any}(f), Dict(:ManifoldPressure => pressures)))
        out = zeros(typeof(x), 1)
        Jutul.update_equation_in_entity!(out, row, state, state, eq, model, 1.0, nothing)
        return only(out)
    end
    for (eq, row, col) in ((JutulDarcy.ManifoldPressureEquation(), 1, 2),
                           (JutulDarcy.ControlEquationWell(), producer, 1))
        fun = x -> residual(eq, row, col, x)
        ad = JutulDarcy.ForwardDiff.derivative(fun, p[col])
        fd = (fun(p[col] + 10) - fun(p[col] - 10))/20
        @test abs(ad)*1e5 > 0.1
        @test ad ≈ fd rtol = 1e-6
    end
end

function verify_subsea(case, states, coupled, choke)
    @test length(states) == 5
    @test validate_facility_constraints(case, states).valid
    model = case.model[:Facility]
    idx = [only(findall(==(w), model.domain.well_symbols)) for w in (:P1, :P2, :P3, :P4)]
    verify_subsea_jacobian(model, first(states)[:Facility], first(idx))
    for (step, state) in enumerate(states)
        @test (state[:Reservoir][:Pressure] != case.state0[:Reservoir][:Pressure]) == coupled
        f = state[:Facility]
        east, riser, west = f[:ManifoldPressure]/1e5
        q = -f[:SurfacePhaseRates][:, idx]
        thp = f[:TubingHeadPressure][idx]/1e5
        qe = q[:, 1] + q[:, 2]
        qw = q[:, 3] + q[:, 4]
        # Reconstruct the pressure profile from individual well rates in bar.
        volume(rates, p) = rates[1] + rates[2] + rates[3]/p
        pr = 25 + 18 + 65*volume(qe + qw, 25)^2
        @test f[:ManifoldSurfacePhaseRates] ≈ hcat(qe, qe + qw, qw) atol = 1e-8
        @test riser ≈ pr atol = 1e-3
        @test east ≈ pr + 3 + 300*volume(qe, pr)^2 atol = 1e-3
        @test west ≈ pr + 4 + 350*volume(qw, pr)^2 atol = 1e-3
        @test thp[3] ≈ west atol = 1e-3
        @test thp[4] ≈ west atol = 1e-3
        if step == 4
            @test maximum(abs, q[:, 1:2]) < 1e-8
            @test east ≈ riser + 3 atol = 1e-3
        else
            @test thp[2] ≈ east atol = 1e-3
            if step == 2
                @test thp[1] > east + choke/1e5
                @test q[2, 1]*86400 ≈ 200 atol = 0.01
            else
                @test thp[1] ≈ east + choke/1e5 atol = 1e-3
                @test q[2, 1]*86400 > 200
            end
        end
    end
    first_open, throttled, reopened, isolated, restored = [s[:Facility] for s in states]
    @test all(throttled[:ManifoldPressure] .< first_open[:ManifoldPressure])
    @test all(throttled[:ManifoldPressure] .< reopened[:ManifoldPressure])
    @test all(isolated[:ManifoldPressure] .< reopened[:ManifoldPressure])
    @test all(isolated[:ManifoldPressure] .< restored[:ManifoldPressure])
    @test -throttled[:SurfacePhaseRates][2, idx[3]] > -first_open[:SurfacePhaseRates][2, idx[3]]
    # Corrupt three separate quantities in one saved report.
    damaged = deepcopy(states)
    f = damaged[3][:Facility]
    f[:ManifoldPressure][2] += 1e5
    f[:ManifoldSurfacePhaseRates][1, 1] += 0.1
    f[:TubingHeadPressure][idx[1]] -= 1e5
    errors = validate_facility_constraints(case, damaged; io = nothing).deviations
    for what in (:manifold_phase_1, :manifold_pressure, :backpressure)
        @test any(d -> d.step == 3 && d.constraint == what, errors)
    end
end

@testset "Two subsea templates on a shared riser" begin
    responses = map((0.0, 5e5)) do choke
        case = subsea_case(; choke)
        static = simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5,
            well_acceptance_factor = 1.0)
        verify_subsea(case, static, false, choke)
        coupled = simulate_reservoir(case; info_level = -1, nonlinear_tolerance = 1e-5,
            error_on_incomplete = true)
        verify_subsea(case, coupled.result.states, true, choke)
        names = case.model[:Facility].domain.well_symbols
        map((static, coupled.result.states)) do states
            f = first(states)[:Facility]
            oil(well) = -f[:SurfacePhaseRates][2, only(findall(==(well), names))]
            return (east = oil(:P1), west = oil(:P3), pressure = f[:ManifoldPressure],
                potential = f[:WellPotential])
        end
    end
    # Compare the same initial conditions to isolate hydraulic feedback from
    # transient wellbore storage and reservoir depletion.
    for (open, choked) in zip(responses...)
        @test choked.east < open.east
        @test choked.west > open.west
        @test all(choked.pressure .< open.pressure)
    end
    # With fixed reservoir conditions the BHP potentials are independent
    # of the choke, even though the operating point moves.
    @test all(>(0), responses[1][1].potential)
    @test responses[1][1].potential ≈ responses[2][1].potential
end

@testset "One allocation group spanning both templates" begin
    cap = 1850
    case = subsea_case(; group_cap = cap)
    names = case.model[:Facility].domain.well_symbols
    east, west = [only(findall(==(w), names)) for w in (:P2, :P4)]
    for coupled in (false, true)
        if coupled
            states = simulate_reservoir(case; info_level = -1, nonlinear_tolerance = 1e-5,
                error_on_incomplete = true).result.states
        else
            states = simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5,
                well_acceptance_factor = 1.0)
        end
        @test validate_facility_constraints(case, states).valid
        for (step, state) in enumerate(states)
            f = state[:Facility]
            q = -86400*f[:SurfacePhaseRates][2, [east, west]]
            @test sum(q) <= cap + 0.05
            if step <= 3
                @test sum(q) ≈ cap atol = 0.05
                @test all(>(0), q)
            elseif step == 4
                @test abs(first(q)) < 0.01
                @test 0 < last(q) < cap
                @test f[:TubingHeadPressure][west] ≈ f[:ManifoldPressure][3] atol = 100
            else
                @test all(>(0), q)
            end
        end
    end
end
