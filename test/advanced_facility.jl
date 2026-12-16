using Jutul, JutulDarcy, Test

@testset "VFP interpolation and inversion" begin
    JD = JutulDarcy
    scale = 1.0e5
    table = (rate_type = :WAT, datum_depth = 1000.0, flow = [0.0, 2.0],
        thp = scale.*[1.0, 2.0, 3.0], values = scale.*[1.0 4.0 1.0; 2.0 5.0 2.0])
    vfp = JD.WellVFP(table, 0.0, 1000.0, 0.0, 1.0, Inf)
    low = JD.vfp_thp(vfp, 3scale, 1.0, 0.0, 0.0, 1000.0, scale)
    high = JD.vfp_thp(vfp, 3scale, 1.0, 0.0, 0.0, 1000.0, 3scale)
    @test low ≈ 1.5scale
    @test high ≈ 2.5scale
    @test JD.vfp_bhp(vfp, low, 1.0, 0.0, 0.0, 1000.0) ≈ 3scale
    @test JD.vfp_bhp(vfp, high, 1.0, 0.0, 0.0, 1000.0) ≈ 3scale
    @test JD.ForwardDiff.derivative(p -> JD.vfp_thp(vfp, p, 1.0, 0.0, 0.0, 1000.0, scale), 3scale) ≈ 1/3
    @test JD.ForwardDiff.derivative(q -> JD.vfp_thp(vfp, 3scale, q, 0.0, 0.0, 1000.0, 3scale), 1.0) ≈ scale/6
    @test isfinite(JD.vfp_thp(vfp, 10scale, 1.0, 0.0, 0.0, 1000.0, 2scale))

    one_row = merge(table, (thp = [2scale], values = reshape([3scale, 4scale], 2, 1)))
    adjusted = JD.WellVFP(one_row, 0.0, 1010.0, -scale/2, 0.8, Inf)
    pressure = JD.vfp_bhp(adjusted, 3scale, 1.0, 0.0, 0.0, 1000.0)
    @test pressure ≈ 3.7scale + 10000*Jutul.gravity_constant
    @test JD.vfp_thp(adjusted, pressure, 1.0, 0.0, 0.0, 1000.0, 2scale) ≈ 3scale

    producer_table = (rate_type = :LIQ, datum_depth = 1000.0, flow = [0.0, 2.0],
        thp = [scale, 2scale], wfr = [0.0, 1.0], gfr = [0.0, 10.0], alq = [0.0, 2.0],
        wfr_type = :WCT, gfr_type = :GOR,
        values = [scale*(f + 2t + 4w + 8g + 16a) for f in 0:1, t in 0:1, w in 0:1, g in 0:1, a in 0:1])
    prod_vfp = JD.WellVFP(producer_table, 1.0, 1000.0, 0.0, 1.0, Inf)
    @test JD.vfp_bhp(prod_vfp, 1.5scale, -0.5, -0.5, -2.5, 1000.0) ≈ 15.5scale

    folded = merge(one_row, (rate_type = :OIL, flow = [0.0, 1.0, 2.0],
        values = reshape(scale.*[6.0, 2.0, 6.0], 3, 1)))
    lift = JD.WellVFP(folded, 0.0, 1000.0, 0.0, 1.0, 2scale)
    fraction = JD.vfp_flow_fraction(lift, 2scale, 0.0, -2.0, 0.0, 1000.0, 5scale, 3scale, -1)
    @test fraction ≈ 0.7
end

@testset "Advanced facility with a fixed reservoir" begin
    data = deck_group_test_data("""
WELSPECS
P2 PROD 6 4 1015 OIL /
/
GCONPROD
PROD ORAT 86.4 /
CHILD FLD 21.6 3* RATE /
/
GCONINJE
INJ WATER VREP 3* 0.75 4* PROD /
/
WCONPROD
P1 OPEN GRUP 5* 100 /
P2 OPEN GRUP 5* 100 /
/
WCONINJE
I1 WATER OPEN GRUP 2* 300 /
I2 WATER OPEN GRUP 2* 300 /
/
TSTEP
0.1 /
GEFAC
CHILD 0.5 /
/
GRUPTREE
CHILD FIELD /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    @test length(states) == 2
    groups = case.model[:Facility].domain.group_symbols
    prod, child, field, inj = map(g -> findfirst(==(g), groups),
        (:PROD_PRODUCTION, :CHILD_PRODUCTION, :FIELD_PRODUCTION, :INJ_WATER))
    f = states[1][:Facility]
    @test f[:GroupSurfacePhaseRates][2, prod] ≈ -86.4/86400 rtol = 0.01
    @test f[:GroupSurfacePhaseRates][2, child] ≈ -21.6/86400 rtol = 0.01
    @test f[:GroupReservoirRates][1, inj] ≈ -0.75*f[:GroupReservoirRates][1, prod] rtol = 0.01
    @test f[:GroupSurfaceComponentRates][:, field] ≈ f[:GroupSurfaceComponentRates][:, prod]
    f2 = states[2][:Facility]
    @test f2[:GroupSurfaceComponentRates][:, field] ≈
        f2[:GroupSurfaceComponentRates][:, prod] + 0.5*f2[:GroupSurfaceComponentRates][:, child] rtol = 1e-4
    @test f2[:GroupSurfacePhaseRates][2, prod] ≈ -86.4/86400 rtol = 0.01
    @test all(s -> s[:Reservoir][:Pressure] == case.state0[:Reservoir][:Pressure], states)
    @test all(s -> s[:Reservoir][:Saturations] == case.state0[:Reservoir][:Saturations], states)
end

@testset "BHP-limited well potentials and group allocation" begin
    data = deck_group_test_data("""
GCONPROD
PROD ORAT 86.4 /
/
WCONPROD
P1 OPEN GRUP 5* 150 /
P2 OPEN GRUP 5* 100 /
/
TSTEP
0.1 /
""")
    for advanced in (false, true)
        case = setup_case_from_data_file(data; advanced_facility = advanced)
        states = simulate_facility(case; info_level = -1)
        rates = only(states)[:Facility][:SurfacePhaseRates]
        names = case.model[:Facility].domain.well_symbols
        p1 = findfirst(==(:P1), names)
        p2 = findfirst(==(:P2), names)
        @test rates[2, p1] + rates[2, p2] ≈ -1e-3 rtol = 0.01
        @test rates[2, p2]/rates[2, p1] ≈ 2 rtol = 0.035
    end
end

@testset "THP control and schedule pressure-loss updates" begin
    data = deck_group_test_data("""
VFPPROD
1 1015 OIL WCT GOR THP 1* METRIC /
0 1000 /
50 120 /
0 /
0 /
0 /
1 1 1 1 70 170 /
2 1 1 1 140 240 /
WCONPROD
P1 OPEN THP 6* 120 1 /
/
TSTEP
0.01 /
WVFPDP
P1 10 1.25 /
/
TSTEP
0.01 /
""")
    @test_throws ArgumentError setup_case_from_data_file(data)
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    thp = well_output(case.model, states, :P1, case.forces, :thp)
    @test thp ≈ fill(120e5, 2) rtol = 1e-4
    rates = well_output(case.model, states, :P1, case.forces, SurfaceOilRateTarget)
    @test rates[1] < rates[2] < 0
    bhp = well_output(case.model, states, :P1, case.forces)
    @test bhp[1] < bhp[2] < 200e5
end

@testset "Reservoir-rate production and scheduled connection skin" begin
    data = deck_group_test_data("""
WCONPROD
P1 OPEN RESV 4* 86.4 100 /
/
TSTEP
0.1 /
CSKIN
P1 4* 5 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    target = case.forces[1][:Facility].control[:P1].target
    @test target isa JutulDarcy.TotalReservoirRateTarget
    @test target.value ≈ -1e-3
    multiplier(force) = isnothing(force.mask) ? 1.0 : only(force.mask.values)
    @test 0.0 < multiplier(case.forces[2][:P1]) < multiplier(case.forces[1][:P1])
    states = simulate_facility(case; info_level = -1)
    i = findfirst(==(:P1), case.model[:Facility].domain.well_symbols)
    @test [s[:Facility][:WellReservoirVolumeRate][i] for s in states] ≈ fill(-1e-3, 2) rtol = 1e-3
    p = well_output(case.model, states, :P1, case.forces)
    @test p[2] < p[1]
end
