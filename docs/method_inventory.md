<!--
@file method_inventory.md
@brief Native method contracts and reference-only identities.
@author Watson
Regenerate with conjkit methods --markdown > docs/method_inventory.md
-->

# Method inventory

Method names and revisions are case-sensitive. A dash in the YAML sources column means the method requires a C++ client. Types are relative to `conjkit`. Run `conjkit methods --json` for the full registry.

## Native calls

| Method | Revision | C++ request | YAML sources | Quantity | Comparison |
| --- | --- | --- | --- | --- | --- |
| `conjkit.pc.disk` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | disk | numerical |
| `conjkit.pc.principal_circle` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | disk | numerical |
| `conjkit.pc.elrod` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | disk | numerical |
| `conjkit.pc.principal_equal_area_square` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | equal_area | numerical |
| `conjkit.pc.principal_square` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | square | numerical |
| `conjkit.pc.foster.circle` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | disk | numerical |
| `conjkit.pc.foster.square` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | square | numerical |
| `conjkit.pc.foster.equal_area_square` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | equal_area | numerical |
| `conjkit.sampling.disk` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | sample | counts_and_limits |
| `conjkit.scaling.global_bound` | `conjkit-study-v2` | `methods::Request` | `encounter_plane`, `supplied_ephemerides` | upper_bound | inequality |
| `conjkit.uncertainty.correlate` | `conjkit-study-v2` | `adapters::Correlation` | — | correction | numerical |
| `conjkit.uncertainty.frisbee` | `conjkit-study-v2` | `adapters::Marginals` | — | replacement | numerical |
| `conjkit.uncertainty.maximum` | `conjkit-study-v2` | `adapters::Maximum` | — | peak | numerical |
| `conjkit.rates.instantaneous` | `conjkit-study-v2` | `adapters::Instantaneous` | — | rate | numerical |
| `conjkit.rates.hall_2d` | `conjkit-study-v2` | `adapters::Reduction` | — | count | numerical |
| `conjkit.rates.integrate` | `conjkit-study-v2` | `adapters::Integration` | — | history | numerical |
| `conjkit.ephemeris_pc.evaluate` | `conjkit-study-v2` | `study::Campaign` | `supplied_ephemerides` | history | numerical |
| `conjkit.sequence.run` | `conjkit-study-v2` | `adapters::Sequence` | — | trace | decisions |
| `conjkit.sequence.applicability` | `conjkit-study-v2` | `adapters::Applicability` | — | usage | numerical |
| `conjkit.credibility.disk` | `conjkit-study-v2` | `adapters::DiskScore` | — | credibility | numerical |
| `conjkit.credibility.sphere` | `conjkit-study-v2` | `adapters::SphereScore` | — | credibility | numerical |
| `conjkit.credibility.maximum` | `conjkit-study-v2` | `adapters::Scores` | — | credibility | numerical |
| `conjkit.orbital_sampling.sample` | `conjkit-study-v2` | `adapters::Trials` | — | trials | counts_and_limits |
| `conjkit.bfmc.read` | `conjkit-study-v2` | `adapters::External` | — | trials | counts_and_limits |
| `conjkit.hall.assess` | `conjkit-study-v2` | `hall::Encounter` | — | usage | numerical |
| `conjkit.hall.two_dimensional` | `conjkit-study-v2` | `adapters::Hall` | — | count | numerical |
| `conjkit.hall.three_dimensional` | `conjkit-study-v2` | `adapters::Hall` | — | history | numerical |
| `conjkit.sdmc.run` | `conjkit-study-v2` | `sdmc::Study` | — | sample | counts_and_limits |
| `conjkit.simulation.run` | `conjkit-study-v2` | `simulation::Study` | — | sample | counts_and_limits |
| `conjkit.multistep.run` | `conjkit-study-v2` | `adapters::Selection` | — | trace | decisions |
| `conjkit.uncertainty.dcp` | `conjkit-study-v2` | `adapters::Density` | — | correction | numerical |
| `conjkit.uncertainty.dilution` | `conjkit-study-v2` | `adapters::Dilution` | — | peak | numerical |
| `conjkit.credibility.peak` | `conjkit-study-v2` | `adapters::Peak` | — | credibility | numerical |
| `conjkit.diagnostics.circle` | `conjkit-study-v2` | `adapters::Circle` | — | geometry | numerical |

## Inputs and work limits

For supplied ephemerides, plane methods evaluate each eligible local minimum. The entry count covers the requested window. Each selection trace records the selector revision.

| Method | Domain | Assumptions | Settings | Provider | Work controls | Selector |
| --- | --- | --- | --- | --- | --- | --- |
| `conjkit.pc.disk` | local_plane | projected Gaussian covariance | none | none | fixed | — |
| `conjkit.pc.principal_circle` | local_plane | projected Gaussian covariance | optional positive mode, variance floor, adaptive fallback | none | quadrature order | — |
| `conjkit.pc.elrod` | local_plane | projected Gaussian covariance | optional order, maximum order, variance floor | none | quadrature order | — |
| `conjkit.pc.principal_equal_area_square` | local_plane | projected Gaussian covariance | none | none | fixed | — |
| `conjkit.pc.principal_square` | local_plane | projected Gaussian covariance | none | none | fixed | — |
| `conjkit.pc.foster.circle` | local_plane | projected Gaussian covariance | optional zero-miss policy, tolerances and refinement limit | none | refinements | — |
| `conjkit.pc.foster.square` | local_plane | projected Gaussian covariance | optional zero-miss policy, tolerances and refinement limit | none | refinements | — |
| `conjkit.pc.foster.equal_area_square` | local_plane | projected Gaussian covariance | optional zero-miss policy, tolerances and refinement limit | none | refinements | — |
| `conjkit.sampling.disk` | local_plane | projected Gaussian covariance | required seed, trials and confidence | none | trials | — |
| `conjkit.scaling.global_bound` | local_plane | projected Gaussian covariance | none | none | fixed | — |
| `conjkit.uncertainty.correlate` | common_epoch | density response and valid joint residual | limits, drivers and correlation | none | fixed | — |
| `conjkit.uncertainty.frisbee` | local_plane | independent marginal covariance blocks | separate projected blocks and radius | none | fixed | — |
| `conjkit.uncertainty.maximum` | local_plane | independent marginal covariance blocks | uncertainty::Search | none | scale evaluations | — |
| `conjkit.rates.instantaneous` | instant | joint Gaussian state | rates::Surface | none | angular order | — |
| `conjkit.rates.hall_2d` | all_time | ballistic Gaussian errors | rates::Surface and rates::Probability | none | angular order | — |
| `conjkit.rates.integrate` | finite_window | differentiable Gaussian flow | window and rates::Options | ballistic | samples, nodes, refinements | — |
| `conjkit.ephemeris_pc.evaluate` | finite_window | independent tracks with covariance support | interval, covariance transport and rates integration controls | none | intervals, samples, nodes | — |
| `conjkit.sequence.run` | per_stage | common event and explicit stage applicability | sequence::Plan and stage inputs | disk | fixed | conjkit-sequence-v3 |
| `conjkit.sequence.applicability` | encounter_window | supplied period and correction model | window, period, log factor and covariance warning | none | fixed | — |
| `conjkit.credibility.disk` | local_plane | projected Gaussian covariance | maximum bisections | none | iterations | — |
| `conjkit.credibility.sphere` | instant | joint Gaussian state | credibility::Options | none | cells | — |
| `conjkit.credibility.maximum` | time_grid | joint Gaussian states | time samples and credibility::Options | none | time samples, cells | — |
| `conjkit.orbital_sampling.sample` | trial_window | joint factor and fixed indexed trials | study, first trial index and count | none | trials, intervals | — |
| `conjkit.bfmc.read` | trial_window | authenticated fixed independent trials | trial bytes and pinned bfmc::Request | none | bytes, trials | — |
| `conjkit.hall.assess` | common_epoch | common epoch and validated dependence | joint state, radius and gravity | none | fixed | — |
| `conjkit.hall.two_dimensional` | all_time | common epoch and validated dependence | hall::Options | none | orbit iterations, refinements | — |
| `conjkit.hall.three_dimensional` | encounter_window | common epoch and validated dependence | hall::Options | none | orbit iterations, refinements | — |
| `conjkit.sdmc.run` | trial_window | joint factor and fixed indexed trials | sampling plan, seed and dynamics | none | trials, intervals | — |
| `conjkit.simulation.run` | trial_window | joint factor and fixed indexed trials | sampling and propagation controls | none | trials, intervals | — |
| `conjkit.multistep.run` | per_stage | common epoch and validated dependence | multistep::Options including stage and sampling policy | none | samples, refinements, trials | conjkit-sequence-v3 |
| `conjkit.uncertainty.dcp` | common_epoch | density response and valid joint residual | full state drivers, limits and correlation | none | fixed | — |
| `conjkit.uncertainty.dilution` | local_plane | independent marginal covariance blocks | uncertainty::DilutionOptions | none | scale evaluations | — |
| `conjkit.credibility.peak` | sampled_window | ballistic Gaussian errors | offsets and credibility::PeakOptions | ballistic | time samples, cells | — |
| `conjkit.diagnostics.circle` | local_plane | common epoch and validated dependence | dependence, encounter limits and pc::PrincipalOptions | none | quadrature order | — |

## Reference identities

These names identify external implementations. The study API records their revisions but cannot execute or score them.

| Name | Revision | Family |
| --- | --- | --- |
| `Pc2D_Foster` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | plane |
| `PcElrod` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | plane |
| `PcCircle` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | plane |
| `PcCircleWithConjData` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | plane |
| `Pc_CovXCorr` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | correlation |
| `UsageViolationPc2D` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | correlation |
| `Pc2D_Hall` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | time_dependent |
| `Pc3D_Hall` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | time_dependent |
| `PcMultiStep` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | composite |
| `PcMultiStepWithSDMC` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | composite |
| `PcMultiStepWithPlots` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | composite |
| `Pc_SDMC` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | sampling |
| `Pc_MC_Kep2body_parallel` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | sampling |
| `MC_Pc_limits` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | sampling |
| `FrisbeeMaxPc` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | scaling |
| `PcDilution` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | scaling |
| `DilutionMaxPc` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | scaling |
| `Uc2D_Credibility` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | credibility |
| `Uc3D_Credibility` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | credibility |
| `EphPc` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | ephemeris |
| `EphemerisPc` | `4d1d54e69f8c425084c6b9dba0ff76ed9201badd` | ephemeris |
