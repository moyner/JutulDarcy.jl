import GeoEnergyIO, JutulDarcy

# Generate the table records from separate terms for liquid loading, hydrostatic
# head, gas lift and friction. The axes and pressures here are in deck units.
function nested_production_tables()
    return (
        (id = 1, depth = 2380.0, flow_type = "LIQ", water_type = "WCT", gas_type = "GLR",
            flow = [0, 180, 400, 800, 1400, 2200, 3400, 4800],
            water = [0, 0.2, 0.45, 0.7, 0.92], gas = [0, 45, 150, 400, 950, 2500], head = 182.0),
        (id = 2, depth = 2420.0, flow_type = "OIL", water_type = "WOR", gas_type = "GOR",
            flow = [0, 140, 320, 640, 1150, 1850, 3000, 4400],
            water = [0, 0.25, 0.8, 2, 5, 12], gas = [0, 60, 200, 600, 1600, 4000], head = 175.0)
    )
end

const NESTED_PROD_THP = [15, 28, 46, 72, 105, 150]
const NESTED_GAS_LIFT = [0, 55, 110, 180]

production_surface_pressure(thp) = thp + 2*log1p(thp/50)
production_loading(flow) = 18*exp(-flow/350)
production_friction(flow) = 9*(flow/1500)^1.8
production_water_head(water_cut) = 48*water_cut
production_gas_head(gas_ratio) = -17*log1p(gas_ratio/75)
production_lift_head(lift) = -18*log1p(lift/70)

function nested_injection_tables()
    return (
        (id = 1, depth = 2400.0, stream = "WAT", head = 226.0,
            flow = [0, 300, 750, 1500, 2500, 4200, 6800], thp = [35, 65, 100, 145, 200, 260]),
        (id = 2, depth = 2375.0, stream = "GAS", head = 55.0,
            flow = [0, 20000, 65000, 145000, 290000, 510000, 820000, 1200000],
            thp = [155, 205, 250, 300, 350, 415])
    )
end

function injection_friction(table, flow)
    reference = table.stream == "GAS" ? 250000 : 1500
    return 4.5*(flow/reference)^1.72
end

function write_nested_vfp(io)
    record(values) = println(io, join(values, ' '), " /")
    for table in nested_production_tables()
        println(io, "VFPPROD")
        record((table.id, table.depth, table.flow_type, table.water_type, table.gas_type,
            "THP", "IGLR", "METRIC", "BHP"))
        for axis in (table.flow, NESTED_PROD_THP, table.water, table.gas, NESTED_GAS_LIFT)
            record(axis)
        end
        for (a, lift) in enumerate(NESTED_GAS_LIFT), (g, gas) in enumerate(table.gas),
                (w, water) in enumerate(table.water), (t, thp) in enumerate(NESTED_PROD_THP)
            cut = table.water_type == "WCT" ? water : water/(1 + water)
            head = table.head + production_water_head(cut) + production_gas_head(gas) + production_lift_head(lift)
            pressures = [production_surface_pressure(thp) + head + production_loading(q) +
                (1 + 0.55*cut)*production_friction(q) for q in table.flow]
            record((t, w, g, a, pressures...))
        end
    end
    for table in nested_injection_tables()
        println(io, "VFPINJ")
        record((table.id, table.depth, table.stream, "THP", "METRIC", "BHP"))
        record(table.flow)
        record(table.thp)
        for (t, thp) in enumerate(table.thp)
            pressures = [thp + table.head - injection_friction(table, q) for q in table.flow]
            record((t, pressures...))
        end
    end
end

const NESTED_GROUP_PARENTS = [
    :NORTH => :FIELD, :SOUTH => :FIELD, :RETURN => :FIELD,
    :NPLAT => :NORTH, :SPLAT => :SOUTH, :BOOST => :RETURN,
    :NMAN1 => :NPLAT, :NMAN2 => :NPLAT, :SMAN1 => :SPLAT, :SMAN2 => :SPLAT, :IMAN => :BOOST,
    :NPAD1 => :NMAN1, :NPAD2 => :NMAN1, :NPAD3 => :NMAN2,
    :SPAD1 => :SMAN1, :SPAD2 => :SMAN1, :SPAD3 => :SMAN2,
    :WINJ => :IMAN, :GINJ => :IMAN
]
const NESTED_EFFICIENCIES = [:NPLAT => 0.96, :NPAD2 => 0.92, :SMAN1 => 0.94, :BOOST => 0.97]
const NESTED_PADS = (:NPAD1, :NPAD2, :NPAD3, :SPAD1, :SPAD2, :SPAD3)

function nested_facility_wells()
    producers = [(name = Symbol("P", i), group = NESTED_PADS[cld(i, 2)], stream = :OIL)
        for i in 1:12]
    water = [(name = Symbol("W", i), group = :WINJ, stream = :WAT) for i in 1:3]
    gas = [(name = Symbol("G", i), group = :GINJ, stream = :GAS) for i in 1:3]
    return vcat(producers, water, gas)
end

function write_nested_wells(io)
    wells = nested_facility_wells()
    println(io, "WELSPECS")
    for (i, well) in enumerate(wells)
        location = CartesianIndices((9, 2))[i]
        println(io, "$(well.name) $(well.group) $(location[1]) $(location[2]) 2390 $(well.stream) /")
    end
    println(io, "/\nCOMPDAT")
    for well in wells
        println(io, "$(well.name) 2* 1 1 OPEN 2* 0.21 /")
    end
    println(io, "/")
end

function write_facility_reservoir(io)
    println(io, """
RUNSPEC
METRIC
OIL
WATER
GAS
DIMENS
9 2 1 /
GRID
DX
18*170 /
DY
18*160 /
DZ
18*20 /
TOPS
18*2380 /
PORO
18*0.22 /
PERMX
220 290 360 415 310 375 245 340 410 310 250 370 430 300 500 520 390 435 /
COPY
PERMX PERMY /
PERMX PERMZ /
/
MULTIPLY
PERMZ 0.12 /
/
PROPS
DENSITY
825 1010 0.84 /
PVTW
290 1.025 3.8e-5 0.48 0 /
PVDO
100 1.18 0.92
200 1.15 0.98
300 1.12 1.06
450 1.08 1.18 /
PVDG
100 0.0105 0.014
200 0.0058 0.0175
300 0.00425 0.021
450 0.0031 0.026 /
ROCK
290 5e-5 /
SWOF
0.15 0 1 0
0.30 0.03 0.72 0
0.50 0.16 0.38 0
0.70 0.38 0.12 0
0.85 1 0 0 /
SGOF
0 0 1 0
0.03 0 0.93 0
0.08 0.006 0.78 0
0.16 0.034 0.56 0
0.32 0.16 0.30 0
0.64 0.51 0.07 0
0.85 1 0 0 /
SOLUTION
PRESSURE
287 298 285 307 294 276 302 290 285 314 300 279 285 273 297 267 290 278 /
SWAT
0.22 0.35 0.48 0.62 0.33 0.22 0.42 0.25 0.57 0.29 0.37 0.22 0.36 0.24 0.38 0.25 0.21 0.29 /
SGAS
0.07 0.04 0.03 0.055 0.09 0.05 0.035 0.08 0.025 0.11 0.04 0.08 0.06 0.04 0.045 0.07 0.095 0.054 /
SCHEDULE
""")
end

"""
    write_nested_facility_deck(io, scenario)

Write a complete metric deck for an 18-well facility. Use `:allocation` for
changing group limits and routing, `:lift` for tubing pressure and lift changes,
`:sales` for fuel and net sales constraints, or `:reinjection` for cross-group
gas reinjection and water voidage replacement. Alternatively pass the
schedule text to follow the well controls.
The tables use representative well depths, flow ranges and multiphase pressure
losses so the decks can also run without an external reference checkout.
"""
function write_nested_facility_deck(io, scenario)
    write_facility_reservoir(io)
    println(io, "GRUPTREE")
    for (child, parent) in NESTED_GROUP_PARENTS
        println(io, "$child $parent /")
    end
    println(io, "/\nGEFAC")
    for (group, factor) in NESTED_EFFICIENCIES
        println(io, "$group $factor YES /")
    end
    println(io, "/")
    write_nested_vfp(io)
    write_nested_wells(io)
    println(io, "WCONPROD")
    for i in 1:12
        mode = i == 1 && scenario == :lift ? "THP" : "GRUP"
        thp = i == 1 ? 57 : 26 + 3*mod(i, 5)
        println(io, "P$i OPEN $mode 4400 3* 1* 125 $thp $(isodd(i) ? 1 : 2) $(55 + 20*mod(i, 4)) /")
    end
    println(io, """
/
WCONINJE
W1 WATER OPEN GRUP 4600 1* 400 146 1 /
W2 WATER OPEN GRUP 4200 1* 395 137 1 /
W3 WATER OPEN GRUP 4700 1* 400 153 1 /
G1 GAS OPEN GRUP 950000 1* 425 318 2 /
G2 GAS OPEN GRUP 900000 1* 430 338 2 /
G3 GAS OPEN GRUP 850000 1* 420 328 2 /
/
""")
    if scenario isa AbstractString
        println(io, scenario)
    elseif scenario == :allocation
        println(io, """
GCONPROD
FIELD ORAT 8400 /
NORTH ORAT 3700 /
NPAD1 ORAT 920 /
SMAN2 ORAT 1400 /
/
WGRUPCON
P3 YES 1* OIL 2 /
/
GCONINJE
RETURN WATER RATE 4400 /
RETURN GAS RATE 710000 /
/
TSTEP
0.4 /
GRUPTREE
NPAD2 SMAN1 /
/
WELSPECS
P6 SPAD3 6 1 2390 OIL /
/
GEFAC
NPAD2 0.78 YES /
/
GCONPROD
FIELD ORAT 7600 /
NPAD1 ORAT 1050 /
SMAN2 ORAT 1700 /
/
TSTEP
0.4 /
GCONPROD
FIELD ORAT 4400 /
NORTH FLD 5* YES 1 OIL /
SOUTH FLD 5* YES 3 OIL /
NPAD1 FLD /
SMAN2 FLD /
/
TSTEP
0.4 /
""")
    elseif scenario == :lift
        println(io, """
GCONPROD
FIELD ORAT 9000 /
NPAD1 ORAT 2000 /
/
WGRUPCON
P1 NO /
/
GCONINJE
RETURN WATER RATE 4200 /
RETURN GAS RATE 690000 /
/
TSTEP
0.4 /
WVFPDP
P1 18 1.05 /
/
WELTARG
P1 THP 68 /
/
TSTEP
0.4 /
WVFPDP
P1 220 1 /
/
TSTEP
0.4 /
WVFPDP
P1 -4 0.92 /
/
WELTARG
P1 THP 47 /
/
TSTEP
0.4 /
""")
    elseif scenario == :sales
        println(io, """
GCONPROD
FIELD ORAT 7800 /
/
GCONINJE
FIELD GAS REIN 2* 1.0 /
RETURN WATER RATE 4400 /
/
GCONSUMP
FIELD 50000 20000 /
/
GCONSALE
FIELD 150000 200000 50000 RATE /
/
TSTEP
0.4 /
GCONSUMP
FIELD -0.10 /
/
TSTEP
0.4 /
GCONINJE
FIELD GAS REIN 40000 1* 1.0 /
/
TSTEP
0.4 /
""")
    elseif scenario == :reinjection
        println(io, """
GCONPROD
FIELD ORAT 7800 /
NORTH ORAT 3400 /
NPAD1 ORAT 850 /
/
GCONINJE
RETURN GAS REIN 2* 0.72 4* NORTH /
RETURN WATER VREP 3* 0.52 4* FIELD /
/
TSTEP
0.4 /
GCONINJE
RETURN GAS REIN 2* 0.80 4* SOUTH /
RETURN WATER VREP 3* 0.55 4* FIELD /
/
TSTEP
0.4 /
GCONINJE
RETURN WATER RESV 1* 450 /
/
TSTEP
0.4 /
GCONINJE
RETURN WATER VREP 3* 0.60 4* FIELD /
/
TSTEP
0.4 /
""")
    else
        throw(ArgumentError("Unknown nested facility scenario $scenario."))
    end
    println(io, "END")
    return nothing
end

function nested_facility_case(scenario; facility_streams = :reachable)
    return mktempdir() do dir
        path = joinpath(dir, "NESTED.DATA")
        open(path, "w") do io
            write_nested_facility_deck(io, scenario)
        end
        data = GeoEnergyIO.parse_data_file(path; silent = true)
        JutulDarcy.setup_case_from_data_file(data; advanced_facility = true, facility_streams)
    end
end
