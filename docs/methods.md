<!--
@file methods.md
@brief Compare requested ground methods and retain their individual outcomes.
@author Watson
-->

# Ordered ground studies

`methods::evaluate` compares methods on the same projected Gaussian and
combined hard-body radius. Each request produces a result or an error in
input order. Use [sequence](sequence.md) for conditional selection.

Link `conjkit::probability` and include [methods.hpp](../probability/include/conjkit/methods.hpp).
Use an orthonormal plane, meters for the mean and radius, and square meters
for the covariance. Choose the epoch and projection and verify that a short
linear encounter model applies.

For two original states and RTN covariances, use
[encounter preparation](geometry.md#encounter-projection) before requesting
the disk method. The [example](../examples/collision_probability/encounter_pc.cpp) shows the
direct call. Unsupported external SDK methods return a typed error.

The example requests three native methods and one unavailable reference.
It checks the two deterministic disk estimates against an absolute
difference of 10⁻¹³ chosen for this synthetic case.

```cpp
#include <conjkit/methods.hpp>
#include <array>
#include <cmath>
#include <variant>

int main() {
    namespace m = conjkit::methods;
    namespace pc = conjkit::pc;
    constexpr pc::Plane plane{{3., -1.}, 4., .5, 1.};
    constexpr std::array requests{
        m::Request{m::Method::disk},
        m::Request{m::Method::Pc2D_Foster},
        m::Request{m::Method::foster_circle},
        m::Request{m::Method::sample_disk, m::SampleSettings{7, 8192, .95}}};
    std::array<m::Record, requests.size()> rows{};
    const auto run = m::evaluate(plane, {1.5}, requests, {4, 8192}, rows);
    if (!run || run->used != 4 || run->succeeded != 3) return 1;
    if (rows[1].outcome) return 2;
    const auto* reason = std::get_if<m::Error>(&rows[1].outcome.error());
    if (!reason || *reason != m::Error::unsupported) return 3;
    const auto* a = std::get_if<pc::Estimate>(&*rows[0].outcome);
    const auto* b = std::get_if<pc::FosterEstimate>(&*rows[2].outcome);
    const auto* sample = std::get_if<m::Sample>(&*rows[3].outcome);
    if (!a || !b || !sample || sample->counts.trials != 8192) return 4;
    return std::abs(a->probability - b->probability) > 1e-13;
}
```

The run writes four records, attempts three native methods and spends 8,192
trials. The two numerical disk estimates are about 0.09191080184717. Their
agreement does not establish an error bound.

## Registry and revisions

See the [generated method inventory](method_inventory.md) for the exact native
C++ input type, accepted YAML sources, options, provider, supported quantity,
comparison and work controls of each method. `conjkit methods --help` prints
the same contracts. `conjkit methods --json` provides the machine-readable
inventory. The `native` and `cli` flags distinguish C++ availability from
execution through a YAML case. Always inspect `sources` for the requested
YAML input and `request_type` for the C++ call. Match trace results by
`selector_revision` as well as the method revision.

Regenerate the inventory after a registry change with
`conjkit methods --markdown > docs/method_inventory.md`. The CLI regression
compares `docs/method_inventory.md` byte for byte with the command output.

`methods::registry()` in [methods.hpp](../probability/include/conjkit/methods.hpp)
lists the methods this build can execute, in published order. Each entry
holds the identity and the dispatch contract and nothing else. Persist the
exact case-sensitive name and revision together with settings, inputs, build
and results. The numeric `Method` ID is local to the build.
`find(name, revision)` distinguishes unknown names from revision mismatches.

Use `describe(method)->contract(source)` after resolving the ID. The
contract identifies source compatibility, quantity and row scope. For
`Source::campaign` the ephemeris method returns an expected entry count
for the full window. Projected methods produce one row per visit.
`Entry::is_disk()` selects point estimates of circular disk mass. Two
such estimates can still have different physical inputs or variance floors.

`supporting(source)` is a view over `registry()` of the methods that accept
one kind of study source.

The published description of each method is in
[catalog.hpp](../study/include/conjkit/catalog.hpp), a component of the
study service. `catalog::descriptions()` has one entry per registered
method in the same order, with the family, input kind, work storage,
comparison, request type, settings, support, assumptions and work controls.
`catalog::description(method)` looks one up. `catalog::references()` lists
the pinned identities without a native implementation and
`catalog::find_reference(name, revision)` resolves one.
`catalog::name(value)` gives the published name of a `Family`, `Input`,
`Workspace`, `Comparator`, `methods::OptionKind`, `methods::Output` or
`methods::Adapter`. `conjkit methods --json` prints these names. No field
of the catalog affects a calculation.

`valid_plane_request(request)` checks the option type and numerical limits
before execution. The native kernels use the same limits. Direct calls to
`evaluate` preserve the kernel's error and completed work, including trial
counts if confidence limits fail. The overall trial budget applies separately.

### Native contract `conjkit-study-v2`

Revision 2 distinguishes a rounded centered disk, underflow and unsupported
saturation. It keeps selector diagnostics and unsupported scalars out of
negative decisions. Use [typed evidence](evidence.md#typed-probability-records)
for any transfer to an assessment. Persist both the registry revision and
`conjkit-sequence-v3` for a selected result. A request for a v1 key fails
revision lookup. Recompute a study before applying the new semantics.

The [validation inventory](coverage.md) lists the comparison domain and
remaining differences for each family. The [trace comparison](../validation/native_trace.md)
records independent forced and automatic results. Capped counts and
the conditional single-entry model remain separate from disk estimates.

The study revision is independent of the package version. The ten projected
methods below run sequentially with fixed local storage.

| Registered name | Request options | Evidence returned |
| --- | --- | --- |
| `conjkit.pc.disk` | Empty | [Disk mass](pc.md) and principal-coordinate diagnostics |
| `conjkit.pc.principal_circle` | Optional `pc::PrincipalOptions` with a disk mode | [Checked principal disk rule](pc.md) and fallback diagnostics |
| `conjkit.pc.elrod` | Optional `pc::ElrodOptions` | [Paired disk quadrature](elrod.md) and reverse Cholesky factor |
| `conjkit.pc.principal_equal_area_square` | Empty | Equal-area square in principal axes |
| `conjkit.pc.principal_square` | Empty | [Circumscribed square mass](pc.md) in the covariance eigenbasis |
| `conjkit.pc.foster.circle` | Optional `FosterSettings` | [Disk mass](foster.md) in miss-aligned coordinates |
| `conjkit.pc.foster.square` | Optional `FosterSettings` | Miss-aligned circumscribed square mass |
| `conjkit.pc.foster.equal_area_square` | Optional `FosterSettings` | Miss-aligned equal-area square mass |
| `conjkit.sampling.disk` | Required `SampleSettings` | [Counts, hit fraction and two one-sided limits](sampling.md) |
| `conjkit.scaling.global_bound` | Empty | [Upper bound over all positive common covariance scales](scaling.md) and its source |

The principal square and Foster square can differ in orientation. At zero
miss both Foster squares require `FosterSettings{pc::ZeroMiss::plane_axes}`
to use the supplied axes. Empty Foster settings allow nine refinements and
reject an undefined square orientation.

Foster, Elrod and `principal_circle` default to their [CARA covariance
policies](pc.md#fixed-order-and-covariance-policy). Read
`record.covariance_audit()` on success to check whether the selected method
changed the distribution. It returns a null pointer for other methods.

Compare point estimates for matching distributions and regions. Check
fixed-stream counts exactly under the same execution environment and use
separate numerical tests for the confidence limits. Each Clopper–Pearson
limit has its own one-sided confidence under independent Bernoulli sampling
with one common hit probability. Reusing a seed repeats the trial stream.
Check a scaling bound as an inequality. It gives no maximizing multiplier
or nominal probability. There is no global tolerance or decision threshold.

### Specialized ground interfaces

Link `conjkit::study` to use the installed native adapters. The registry
entry's `adapter` field identifies the invocation for each key.

- `Adapter::plane` uses the ordered comparison shown above. A prepared
  `study::Plane` can retain the same results with explicit ordinals.
- `Adapter::ephemeris` uses [study.hpp](../study/include/conjkit/study.hpp) with
  a supplied campaign. Each result retains its entire time interval, any
  missing cells and the native entry-count report.
- `Adapter::specialized` uses [adapters.hpp](../study/include/conjkit/adapters.hpp).
  Pass the method's exact key, typed input, options and any trial allowance.
  The outer result reports lookup and dispatch errors. Its variant contains
  the original numerical result, including failures and partial diagnostics.
- `Adapter::reference` resolves to a pinned external identity. It cannot run
  a native calculation.

For example, this integration estimates the expected inward entries over ten
seconds. The ballistic provider propagates the joint Gaussian from its initial
epoch, including both velocity covariance and position-velocity dependence.

```cpp
#include <conjkit/adapters.hpp>
#include <cmath>

int main() {
    using namespace conjkit;
    constexpr Covariance3 unit{{{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}}};
    const rates::Arc arc{{{{0.,0.,0.},{1.,0.,0.}},unit}};
    const adapters::Integration request{"ballistic",arc,{-5.,5.},1.,{.max_step_s=.25}};
    const auto row=adapters::evaluate({"conjkit.rates.integrate",methods::native_revision,request});
    if (!row) return 1;
    const auto* history=std::get_if<std::expected<rates::History,rates::Error>>(&*row);
    if (!history || !*history) return 2;
    const auto& evidence=(**history).evidence;
    return !std::isfinite(evidence.nc) || evidence.nc<0. || evidence.pc.has_value();
}
```

Only the compiled provider names `ballistic` for integration and credibility
peak search and `disk` for the simple sequence are accepted. The disk
provider supplies the plane stage only. Use `conjkit.multistep.run` for a
complete encounter-based automatic selection. A standalone comparison
returns all requested results without choosing one. The default trial allowance is zero.
For indexed shards, the work allowance covers the requested range while the
ensemble retains the full fixed population. For imports it covers every
trial in the pinned product. Input byte strings, grids and views remain
borrowed until the call returns.

The table describes the additional physical inputs for the direct APIs and
their corresponding adapters. The projected dispatcher returns
`Error::wrong_input` for these keys.

| Name after the `conjkit.` prefix | Required context and outputs |
| --- | --- |
| `uncertainty.correlate`, `uncertainty.frisbee`, `uncertainty.maximum` | [Density drivers or plane marginals, correction and scale trials](uncertainty.md) |
| `rates.instantaneous`, `rates.hall_2d`, `rates.integrate` | [Relative state and covariance, flux, expected entries and peaks](rates.md) |
| `ephemeris_pc.evaluate` | [Two time series, overlap segments and rate histories](ephemeris_pc.md) |
| `sequence.applicability`, `sequence.run` | [Time and accuracy indicators, stage selection and adoption](sequence.md) |
| `credibility.disk`, `credibility.sphere`, `credibility.maximum` | [Gaussian distance diagnostics and sampled maxima](credibility.md) |
| `orbital_sampling.sample` | [Joint orbital errors, deterministic trials and partition checks](orbital_sampling.md) |
| `uncertainty.dcp`, `uncertainty.dilution` | [Full state correlation and separate scaling profiles](uncertainty.md) |
| `hall.assess`, `hall.two_dimensional`, `hall.three_dimensional` | [Orbital applicability, count reduction and numerical integration](hall.md) |
| `sdmc.run`, `simulation.run` | [Simple dynamics](sdmc.md) and [numerical trajectories](simulation.md) |
| `credibility.peak` | [Off-grid time search](credibility.md) |
| `diagnostics.circle` | [Circular Pc, ellipse geometry, RTN deviations and condition numbers](pc.md#conjunction-diagnostics) |
| `multistep.run` | [Orbital selection and underlying evidence](multistep.md) |
| `bfmc.read` | [External fixed-size trial document and verified counts](bfmc.md) |

### Pinned reference identities

`catalog::references()` lists these names at the full [CARA revision](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd)
`4d1d54e69f8c425084c6b9dba0ff76ed9201badd`, which is `catalog::cara_revision`.
None is a `methods::Method`, so `methods::find` reports an unknown method
and the projected interface cannot be asked for one. A study requests a
reference through `study::Method::reference` and records one
`reference_only` row. The specialized interface returns
`adapters::Error::reference_only`. No reference code or data is needed.

| Family | Registered reference names |
| --- | --- |
| Encounter plane | `Pc2D_Foster`, `PcElrod`, `PcCircle`, `PcCircleWithConjData` |
| Correlation and applicability | `Pc_CovXCorr`, `UsageViolationPc2D` |
| Time dependent | `Pc2D_Hall`, `Pc3D_Hall` |
| Composite | `PcMultiStep`, `PcMultiStepWithSDMC`, `PcMultiStepWithPlots` |
| Sampling | `Pc_SDMC`, `Pc_MC_Kep2body_parallel`, `MC_Pc_limits` |
| Scaling and maxima | `FrisbeeMaxPc`, `PcDilution`, `DilutionMaxPc` |
| Credibility | `Uc2D_Credibility`, `Uc3D_Credibility` |
| Ephemeris | `EphPc`, `EphemerisPc` |

## Budgets and failures

Pass one request for a single method or an ordered span to compare several.
Choose `Budget{max_requests, max_trials}` explicitly. An empty plan, too many
requests or insufficient output storage returns a `PlanError` before writing
any rows. The request budget covers repeated, invalid and unsupported entries.
Each admitted plan writes one record per request in the original order.
The tail of a larger output buffer stays untouched.

- `used` counts all records. `attempted` counts calls to native methods.
  `succeeded` counts complete results. Check each `outcome` even when the
  plan returned a summary.
- Unknown identifiers, unavailable methods and incompatible settings produce
  typed row errors. A native failure carries its original error domain.
  Later requests still run. Successful quadratures include their evaluation
  counts and convergence diagnostics. Failed kernels expose their error codes.
- A sample uses one shard of 1 through 1,000,000 trials. If the full request
  exceeds the remaining trial budget, `Error::trial_budget` denies the row
  and leaves the allowance available for later requests. Sample size is fixed.
- Sampling draws the points before computing the limits. `trials` includes
  all completed draws. If a confidence calculation fails, `LimitFailure`
  retains the counts and cause. Use a normal binary64 confidence strictly
  between zero and one.

These budgets limit calls and draws. Elapsed time depends on the method,
inputs and platform. [Tests](../tests/methods.cpp) check the budgets and
failure diagnostics. They do not establish reference agreement or qualify
methods for flight or operational decisions.
