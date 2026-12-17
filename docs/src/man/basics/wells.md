# Wells and controls

## Well setup routines

Wells can be set up using the convenience functions [`setup_well`](@ref) and [`setup_vertical_well`](@ref). These routines act on the output from [`reservoir_domain`](@ref) and can set up both types of wells. We recommend that you use these functions instead of manually calling the well constructors.

```@docs
JutulDarcy.WellGroup
```

## Types of wells

### Simple wells

```@docs
JutulDarcy.SimpleWell
```

#### Equations

### Multisegment wells

```@docs
WellDomain
MultiSegmentWell
JutulDarcy.SegmentWellBoreFrictionHB
JutulDarcy.SegmentValve
JutulDarcy.PotentialDropBalanceWell
MixedWellSegmentFlow
```

## Well controls and limits

### Types of well controls

```@docs
InjectorControl
ProducerControl
DisabledControl
```

```@docs
JutulDarcy.replace_target
JutulDarcy.default_limits
```

### Types of well targets

```@docs
BottomHolePressureTarget
SinglePhaseRateTarget
SurfaceLiquidRateTarget
SurfaceOilRateTarget
SurfaceGasRateTarget
SurfaceWaterRateTarget
TotalRateTarget
HistoricalReservoirVoidageTarget
ReservoirVoidageTarget
DisabledTarget
JutulDarcy.TotalReservoirRateTarget
TotalMassRateTarget
```

### Group rate targets

Pass `well_groups = Dict(:Group => [:W1, :W2])` to `setup_reservoir_model`
and apply the same group target to each member. Rates are positive for injection
and negative for production. Each group must contain only injectors or only
producers. Wells at individual limits contribute their current phase rates;
the remaining target is shared by wells still under group control.
Group targets are retained in the well limits under `group_rate`, `group_lrat`,
`group_orat`, `group_grat` or `group_wrat`, so wells can switch back to group
control when their allocated group rate becomes limiting.
Group rates, cumulative volumes and ratios are included in
`result.summary["VALUES"]["GROUP"]`. Use `plot_summary(result;
plots = ["Injection:GWIR", "Production:GWPR"])` to plot named groups.

`group_use_potentials = Dict(:Group => false)` gives equal weights instead of
the default potential weighting. This is stored in `WellGroup.use_potentials`.
See the example [Geothermal example with group controls](@ref).

```@docs
GroupTotalRateTarget
GroupSurfaceLiquidRateTarget
GroupSurfaceOilRateTarget
GroupSurfaceGasRateTarget
GroupSurfaceWaterRateTarget
```

### Advanced facility

Enable the advanced facility when setting up a deck with nested group
constraints, gas reinjection, voidage replacement or VFP tables. Run the
same schedule against a fixed reservoir to isolate the well and facility
equations, or couple it to reservoir flow.

```julia
case = setup_case_from_data_file("FIELD.DATA"; advanced_facility = true)
states = simulate_facility(case)
facility = last(states)[:Facility]
groups = case.model[:Facility].domain.group_symbols
g = findfirst(==(:FIELD_PRODUCTION), groups)
component_rates = facility[:GroupSurfaceComponentRates][:, g]  # kg/s
reservoir_rate = facility[:GroupReservoirRates][1, g]          # m³/s
result = simulate_reservoir(case)
```

Each physical group has a production stream. The default
`facility_streams = :reachable` adds the water, oil and gas injection
streams that can be used by wells, group limits or sales. Setup considers
the whole schedule, including possible `ACTIONX` changes of well role,
membership and parent. Stream indices stay fixed during simulation.
Look up streams by name in `group_symbols`. Use `facility_streams = :all`
to retain all four streams per group, for example to compare results with
an earlier run. An omitted stream has zero flow.

Surface phase rates follow the fluid system phase ordering. Production
is negative and injection is positive. Well rates
describe flowing conditions. A group counts direct well rates weighted
by `WEFAC` and child rates weighted by each child's `GEFAC`. The full
product of efficiencies along the path to `FIELD` determines the effective
rate exchanged with the reservoir.

#### Constructing a schedule in Julia

Give each production or injection stream a name at model setup. Names
do not have to follow the DATA reader's suffix convention. The example
assumes two producers `:P1`, `:P2` and one water injector `:I` in a
water/oil model.

```julia
model = setup_reservoir_model(domain, system; wells, advanced_facility = true,
    facility_group_symbols = [:Field, :Pad, :Return])
table = (datum_depth = 15.0, rate_type = :LIQ, flow = [0.0, 0.1],
    thp = [20e5, 90e5], values = 1e5 .* [70 140; 170 240])
v = WellVFP(table; thp_limit = 25e5)
schedule = FacilitySchedule(model;
    members = (Pad = [:P1, :P2], Return = [:I]),
    parents = (Pad = :Field,), injection_groups = [:Return],
    limits = (Field = (lrat = 0.003,),
        Return = (vrep = (source = :Field, fraction = 0.75),)),
    efficiencies = (Pad = 0.8,), well_guides = (P1 = 2.0, P2 = 1.0),
    vfp = (P1 = v, P2 = v))
producer = ProducerControl(SurfaceLiquidRateTarget(-0.05))
injector = InjectorControl(TotalRateTarget(0.05), [1.0, 0.0];
    density = 1000.0, phases = ((1, 1.0),))
forces = setup_reservoir_forces(model; facility_schedule = schedule,
    control = (P1 = producer, P2 = producer, I = injector),
    limits = (P1 = (bhp = 100e5,), P2 = (bhp = 100e5,), I = (bhp = 350e5,)))
```

Use ordinary well controls for the individual limits and positive SI
magnitudes for the group limits. Each group has a single flow direction.
A surface rate with a `source` and `fraction` specifies reinjection.
Use `other_injection` to name injection streams to subtract from a
replacement target. Set `basis = (Field = :orat,)` to specify the guide
basis when several caps apply. A child that accepts a parent allocation
inherits its basis. `shutdown = (Pad = (wct = 0.95,),)` enables discrete
water-cut closures. `open_wells` contains explicit reopening events.

Build the schedules for all reports before simulator initialization so
the Jacobian includes every possible link. Only changes to a schedule
require new forces. A model with a hydraulic network alone can omit
`facility_group_symbols` and use `FacilitySchedule(model; vfp)`.

#### Unknowns and equations

For an isothermal system with `nc` components and `np` phases, the facility
adds `nc + np + 4` unknowns per well, `nc + np + 2` per group stream,
and `np + 1` per hydraulic node when a production network is present.
Each has a residual in the same Newton system. These counts exclude the
reservoir and the wellbore model. Holding the reservoir fixed retains
the wellbore and facility equations.

| Primary variable | Equation |
| --- | --- |
| `BottomHolePressure` | Match pressure at the well's top cell. |
| `TotalSurfaceMassRate` | Satisfy the tightest applicable individual or group control, subject to the well's flow direction. |
| `SurfaceComponentRates` | Split the mass rate by the produced or injected mixture. |
| `SurfacePhaseRates` | Convert component mass rates to surface volumes or apply the injector's specified phase fractions. |
| `WellReservoirVolumeRate` | Convert current rates at the first connection's reservoir conditions. |
| `TubingHeadPressure` | Match the VFP solution for the current BHP and rates, or BHP for wells without a table. |
| `GroupSurfaceComponentRates`, `GroupSurfacePhaseRates`, `GroupReservoirRates` | Balance direct wells and immediate children in each rate basis. |
| `GroupRateMultiplier` | Inherit the parent's allocation unless a local constraint curtails it. |
| `ManifoldSurfacePhaseRates` | Balance the current phase flows entering each line. |
| `ManifoldPressure` | Add the line pressure drop to the downstream pressure. |

For single-phase, immiscible and black-oil producers the surface relation
is `q_phase = q_component / reference_density`. This retains a finite
derivative when a well starts or stops. Compositional producers use
surface separation. Well and group balance residuals use kg/s for mass
and m³/day for volume. Stored rates remain in SI.

For a participating well, let `q` be its positive rate in the group's
allocation basis, `w` its guide and `m` the local multiplier. The bound
`(1 - m) * q ≤ m * w` remains regular at both endpoints. A multiplier of
one leaves the rate unrestricted and zero curtails the participating
wells completely. Local constraints and the inherited multiplier are
combined with a smoothed complementarity equation. If a group exceeds
its limit even at zero allocation, check the contributions of wells
outside group control with `validate_facility_constraints`.

#### Coupling and step updates

The well presolver evaluates `WellPotential` at the BHP limit at the start
of a timestep. This physical capacity is distinct from the allocation
weight. For example, a `GUIDERAT` formula can penalize high gas-oil ratios
and damp changes between guide updates. An active group allocates rates
in proportion to the guides of its participating wells. Individual well
limits and tighter subgroup limits can restrict those shares.

The VFP pressure constraint uses the forward table at the prescribed
THP, so the control equation remains well defined on a flat segment.
The THP equation inverts the piecewise linear curve and differentiates
the selected segment with respect to current rates and BHP. On a folded
curve, minimize violation of the pressure bound, prefer roots within the
table, then choose the one closest to the last accepted THP. On a plateau,
project the previous THP onto the feasible interval. At folds and ties the
selected derivative is one-sided. If no root exists, a unit-slope continuation
keeps the iteration finite. The audit compares the result with the
forward table. At zero flow a well with a table reports zero THP.

A second ambiguity occurs when the inflow and tubing curves intersect
at several flow rates. For a newly opened well the pre-solver estimates
a linear inflow curve from the BHP-limited solution and scans every flow
interval for the largest feasible rate. An open producer that settled at
zero flow continues from zero if the estimated static head prevents a
natural start. Use an explicit `OPEN` event or `open_wells` in a new
Julia schedule step to try the high-rate branch again.

If the flowing solution disappears during a coupled solve, the solver
checks the current pressure bound against all knots up to the estimated
BHP-limited capacity. When a falling tubing curve has no feasible
intersection it tries a zero-flow iterate. These estimates only initialize
Newton iterations. The final solution must satisfy the coupled equations
with the live pressures and rates.

The interpolator and selected inverse segment support automatic
differentiation of rates, pressures, table values and lift settings.
Branch changes, discrete shutdowns and reopening decisions are
nondifferentiable. When several solutions exist, passing a constraint
audit alone does not establish accuracy. Check timestep and tolerance
sensitivity as well.

The `REIN` target and sales constraints follow current production and
injection in the Newton system. A total `RESV` cap includes the current
reservoir rates of the other injection streams. Potential-based guides
and the `VREP` make-up target are held fixed during linearization.
Discrete shutdowns and conditional schedule changes are evaluated at
accepted step boundaries.
For limits that depend on another stream, a failed fixed-reservoir
solve gets one retry from the saved well state. The retry holds the
residual scaling fixed during differentiation and retains the derivatives
of the rate balance. Both attempts use the same tolerances and the same
`well_iterations` budget per attempt.

`GCONSALE` uses surplus gas after local fuel, imports and sales for
reinjection. The `RATE` action limits net exports by curtailing production
when reinjection capacity runs out. The model does not open dedicated
gas producers to guarantee a minimum sale. For `VREP`, the make-up
volume is refreshed between iterations after subtracting injection by
the other streams. The audit reconstructs that target from the final
rates. It also checks whether a bound explains zero flow in an open well.

#### Subsea gathering network

Use `production_network` to connect producers to a common separator. In
this example the two templates share a riser. Each line has a static head
in bar and a quadratic loss based on the volumetric rate at its outlet.
The illustrative law assumes water, oil and gas in that order and ideal
gas expansion at fixed temperature.

```julia
function line(head, friction)
    return function (p, rates)
        water, oil, gas = rates
        q = water + oil + gas*1e5/p
        return 1e5*(head + friction*q*abs(q))
    end
end

nodes = [
    (name = :East, outlet = :Riser, wells = [:P1, :P2], pressure_drop = line(3, 300)),
    (name = :West, outlet = :Riser, wells = [:P3, :P4], pressure_drop = line(4, 350)),
    (name = :Riser, outlet = nothing, wells = Symbol[], pressure_drop = line(18, 65))
]
net = ProductionNetwork(25e5, nodes; minimum_choke_drop = Dict(:P1 => 5e5))
case = setup_case_from_data_file("FIELD.DATA"; advanced_facility = true,
    production_network = net)
states = simulate_facility(case)
p = last(states)[:Facility][:ManifoldPressure] # Pa in input node order
```

With a network, the coupled solver defaults to
`well_outer_iterations_limit = 2`. The second well solve updates all
manifolds after the first reservoir correction. The BHP-limited potential
solve still runs only once per timestep. Both the reservoir and the
network participate in the coupled Newton solve.

For a DATA file, the advanced facility reads a fixed `NETWORK` with
`BRANPROP` and `NODEPROP` in the initial schedule. Branches run from the
well side to one fixed-pressure terminal. A production VFP table gives
the branch inlet pressure at the outlet THP. Table number 9999 connects
nodes at equal pressure. For the same law in Julia, use
`VFPBranch(table, phases; lift)` as the pressure drop function. A supplied
`production_network` overrides the deck hydraulics. Scheduled changes to
the graph or its branch tables, automatic node chokes and routing lift
gas through nodes are unsupported.

To validate the Model 5 decks from a local opm-tests checkout, run

```sh
julia --project test/validate_opm_facility.jl /path/to/opm-tests --network --sensitivity
```

This checks the static and coupled solutions, then compares saved oil
rates on a two-day grid with the default nonlinear tolerance, `1e-5`
and `1e-6`. The step counts show any additional timestep cuts. Omit
`--sensitivity` for a single coupled run per deck.

Each node has one outlet. A line to `nothing` ends at the fixed separator
pressure. Different branches can merge, and well membership is independent
of the allocation groups. The topology is fixed for the simulation. Each
open connected well must be a producer with a VFP table.

At node `i`, the solver sums positive incoming phase rates from wells and
child lines to obtain `qᵢ`. It imposes `pᵢ = p_out + pressure_drop(p_out, qᵢ)`.
The callback receives Pa and a tuple of surface rates in m³/s in model
phase order. It must accept dual numbers and remain defined at zero flow.
A shut branch retains any specified static head. The model assumes steady
transport through each line with no line storage or phase conversion.

The minimum flowing THP is the larger of the well's prescribed bound and
the local manifold pressure plus the minimum choke drop. A rate control
can require additional choking. The Newton system differentiates the VFP
control with respect to manifold pressure and the line equations with
respect to current pressure and rates. Only the initial guess uses the
previous network pressure. The BHP potential solve isolates the wells
from the network. When a shut producer reopens, the solver estimates the
zero-flow pressure from the open connections, weighted by well index and
phase mobility. This estimate initializes the VFP solve. Wellbore storage
continues to evolve even when reservoir conditions are fixed.

The audit reconstructs all line rates from wells and
propagates pressure from the separator to check each node and flowing THP.

#### Conditional schedule changes with `ACTIONX`

Use `advanced_facility = true` with unmerged wells. The following example
reduces the oil target of each producer whose water cut exceeds 80% after
day 30. It runs at most three times, with at least ten days between runs
in a METRIC deck.

```text
UDQ
 DEFINE WU_CUT WOPR * 0.8 /
/
ACTIONX
 REDUCE 3 10 /
 TIME >= 30 AND /
 WWCT 'P*' > 0.8 /
/
WELTARG
 '?' ORAT WU_CUT /
/
ENDACTIO
```

Conditions use the last accepted solution at the start of the next
interval. Coupled simulations check at internal timestep boundaries.
A fixed-reservoir run has one interval per report. A failed trial cannot
consume a run or start a waiting period. Each action sees the same
pre-change rates, including when several fire together. Commands take
effect in deck order and persist until superseded. Explicit changes
scheduled at that boundary take precedence. An action with no following
interval has no effect or event in the output.

```julia
result = simulate_reservoir(case)
cfg = last(result.result.states)[:Facility][:WellGroupConfiguration]
for event in cfg.action_state.events
    @show event.name event.time/86400 event.wells
end
audit = validate_facility_constraints(case, result)
```

`event.wells` records the wells selected by the condition. A field or
group condition alone selects no individual wells. The resolved schedule
records are in `event.commands`. The audit checks the controls in effect
for each saved solution. Internal decisions cannot be reconstructed from
report rates alone.

Supported comparisons include calendar `DAY`, `MNTH`, `YEAR`, elapsed
`TIME`, field pressure `FPR`, well `WBHP` and `WTHP`, and well, group and
field rates and ratios. Use the `W`, `G` or `F` prefix with `OPR`, `WPR`,
`GPR`, `LPR`, `OIR`, `WIR`, `GIR`, `WCT`, `GOR`, `WOR`, `WGR` or `GLR`.
`FMWPR` and `GMWPR` count flowing producers. Thresholds use deck units.
Combine comparisons with parentheses, `AND` and `OR`. Well patterns support `*` and `?`. A standalone `?` in a command
selects the wells matched by the condition. Counters apply to the action
as a whole. A new definition of the same name starts a fresh counter.

Supported commands include `WCONPROD`, `WCONINJE`, `WCONHIST`, `WCONINJH`,
`WELOPEN`, `WELTARG`, `WEFAC`, `WGRUPCON`, `WPIMULT`, `WVFPDP`, `GCONPROD`,
`GCONINJE`, `GECON`, `GCONSUMP`, `GCONSALE`, `GEFAC`, `GRUPTREE` and
changes to existing wells via `WELSPECS`. The usual restrictions of each schedule keyword still apply. Simple `UDQ`
records can assign constants and define scalar or per-well values with
arithmetic, parentheses and `SORTA` or `SORTD` well rankings. A target
derived from a quantity is sampled when the action fires. Wildcards match the
entire well name. For example, `P?` matches `P1` and excludes both `P10`
and `AP1`. In numeric fields a UDQ is evaluated in deck units before unit
conversion. Names such as `GULF` remain literal in group and source fields. General UDQ
programs, grid changes, new wells, new completions and solver timestep
commands inside actions are unsupported.

The external test runner accepts `--actionx` for the facility decks.
To investigate a convergence failure, run the same cases with
`--extended`. This option removes the deck's minimum timestep in the
test run, allows 30 nonlinear iterations and allows 50 well iterations
on each of the first two outer iterations. The ordinary simulation
defaults are unchanged.

Add `--check-pvt` to retain and check shrinkage factors, viscosities
and phase densities for the reservoir and wells at every saved report.
This increases memory use. A control can be satisfied far beyond the
pressure range of the input tables. For `PVTO` and `PVTG`, extrapolation
on either axis uses the tangent of the reciprocal for decreasing
properties. This preserves positivity and the boundary slope. Increasing
properties retain linear extrapolation. The rule applies to all users of
these tables. Positive extrapolated values still require engineering
judgment about the range of the input data.

```sh
julia --project test/validate_opm_facility.jl /path/to/opm-tests --actionx
julia --project test/validate_opm_facility.jl /path/to/opm-tests --actionx --extended
```

#### Check a solved facility

Use the full simulation result so the checker can read the well and
facility variables at each report. The same function accepts the vector
of states from a fixed-reservoir solve.

```julia
audit = validate_facility_constraints(case, result)
fixed = validate_facility_constraints(case, states; io = nothing)
if !audit.valid
    @show first(audit.deviations)
end
```

For conditional schedules, the checker replays the recorded commands
against the original schedule, checks continuity of the event history and
verifies definition lifetimes, repetition counts and minimum delays. The
event log supplies the sampled command values. A report-only run cannot
independently re-evaluate trigger conditions at unsaved internal steps.

The check rebuilds phase, component and reservoir-volume totals from
individual wells using the membership and efficiencies at each report.
It checks pressure and rate bounds, VFP pressure balance, allocation,
reinjection, voidage replacement and net sales. The last step can look
healthy even when an earlier step violates a limit. For example, gas
injection alone can exceed a total reservoir-volume cap even when the
water make-up stream is fully curtailed.

For gas sales, the checker subtracts field fuel and reinjection from
production plus imports. It checks the sales target up to available supply
and always enforces the specified minimum in the audit. A shortfall is
reported even if no gas remains available for reinjection. This check
does not change the operating controls or open additional wells.

The default output identifies the report, day, well or group, measured
value, required bound, error and tolerance. Pressures print in bar and
volume rates in m³/day. Values in `audit.deviations` are in SI units.
For tighter checks, pass e.g. `rate_atol = 0.1/86400` and `rtol = 1e-4`.
A discrete limit can be exceeded on the report where the facility decides
to shut a well. The checker verifies the selection, records it in
`audit.actions`, and checks that the well stays closed until reopened.
For decisions between saved reports, the checker can verify the resulting
well status. It marks the selection `verified = false` because the rates
used at the decision time are unavailable.

The self-contained tests in `test/facility_networks.jl` exercise three
network configurations on the same 18-well VFP fixture. The recycling
trains exchange gas between production districts and make up local voidage
with water. The bypass compares a conditional reroute to a prescribed one,
including a group shutdown and reopening. The transfer test checks that
splitting an edge into several stages with the same overall efficiency
preserves well rates and pressures. These links represent group accounting
and allocation. They do not impose a pipeline pressure-drop equation.

The four-well case in `test/subsea_network.jl` follows the two-template
layout described by [Bieker et al.](https://torarnj.folk.ntnu.no/AIChE-paper.pdf).
It uses synthetic VFP tables and hydraulic coefficients. It tests changes
in backpressure across templates, throttling, reopening and branch isolation.
One variant imposes a shared oil cap on two producers on opposite templates.

The well controls CI job also runs `test/unisim_ih.jl` on the
[UNICAMP UNISIM-I-H OPM Flow release](https://www.unisim.cepetro.unicamp.br/benchmarks/en/unisim-i/unisim-i-h).
For local runs set `JUTULDARCY_UNISIM_IH` to `download` or the path to the
original ZIP. The test verifies its SHA-256 digest. Set
`JUTULDARCY_TEST_TAGS=unisim` to select just this test with `Pkg.test()`.
The source deck ends with shut wells. A four-day synthetic schedule tests
platform liquid limits and water voidage replacement. When production
outstrips injection capacity, the test requires a binding pressure or rate
limit at every injector. Both cases run with fixed and evolving reservoirs.

The external deck runner `test/validate_opm_facility.jl` runs this check
after every simulation. Add `--compare` to print differences from reference
summaries. Reference differences do not determine whether constraints pass.

#### Discrete group shutdowns

In the advanced facility, `GCONPROD` keeps the selected rate under implicit
control. A group on `FLD` inherits the nearest ancestor's selected rate.
For other surface limits, `RATE` constrains the current solve and `WELL`
checks the accepted group rate at the end of the interval. The individual
water, gas and liquid actions override the general action.

If a limit is exceeded, the facility selects the producing descendant with
the largest ratio of offending rate to preferred phase rate from `WELSPECS`.
For example, a gas limit on oil producers selects the highest gas/oil
ratio. A producer with no preferred output ranks first. Ties favor the
larger offending rate, then well name. Child groups act first. If a child
shuts a well, its ancestors wait for the next decision before reassessing
the redistributed flow.

The advanced facility also accepts numeric `GECON` economic limits. A group
below its minimum oil or gas rate closes all operating wells in the group
and its descendants. For maximum water cut, gas/oil ratio and water/gas
ratio, `WELL` selects the producer with the highest value of that same
ratio. `NONE` leaves the ratio limits inactive. Nonpositive values disable
individual limits. A new record replaces the group's previous criteria.
Connection workovers, plugging, run termination and open-well counts are
unsupported.

The just-completed report retains its flowing rates. The next interval
disables the surface control. The `WELSPECS` automatic shut-in option
`SHUT` also isolates the perforations, while `STOP` permits crossflow. A whole-well
`WELOPEN OPEN` or a new open well control can restore the well. Inspect
`state[:Facility][:WellGroupConfiguration].group_shutdowns` for decisions
still in effect, including their time, group, rate and limit in SI units.

By default, `group_shutdown_interval = :report` checks at each scheduled
report boundary so adaptive timestep cuts do not add operational decisions.
Set `group_shutdown_interval = :ministep` in `setup_case_from_data_file`
to check every accepted solver step. In that mode the time grid can
change both the shutdown time and how many wells close. Rejected trial
steps never select a well. The fixed-reservoir solver uses one solve per
report and therefore gives both options the same decision times.

```@docs
FacilitySchedule
WellVFP
VFPBranch
ProductionNetwork
simulate_facility
validate_facility_constraints
JutulDarcy.WellPotential
```

### Implementation of well controls

```@docs
JutulDarcy.well_target_value
JutulDarcy.well_control_equation
JutulDarcy.check_well_limit
JutulDarcy.SurfaceComponentRates
```

### Well outputs

```@docs
JutulDarcy.print_well_result_table
```

### Imposing limits on wells (multiple constraints)

Set the requested target in `control` and the operating constraints in `limits`
when calling [`setup_reservoir_forces`](@ref). For example, a rate-controlled
producer can switch to bottom-hole pressure control when achieving its target
would require a pressure below the `bhp` limit. See
[Switching a producer from rate to pressure control](@ref) for a two-step example.

## Well forces

### Perforations and WI adjustments

```@docs
PerforationMask
JutulDarcy.Perforations
compute_peaceman_index
```

### Other forces

Can use [`SourceTerm`](@ref) or [`FlowBoundaryCondition`](@ref)
