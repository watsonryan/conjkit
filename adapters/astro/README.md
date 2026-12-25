<!--
@file README.md
@brief Build and validate the optional Astroforces and Astrointegrator adapter.
@author Watson
-->
# Sample trajectories from orbit determination states

Use this optional C++ adapter when you have Cartesian states, vehicle
parameters and a force model. `conjkit::astro::make_source` returns a
callback that integrates both objects for each draw requested by
`trajectory_mc::run`. Supply every acceleration term, including gravity,
in the force stack. The adapter applies no maneuvers or state resets.

The CLI and installed Conjkit libraries build independently of this
adapter. For existing trajectories, use [paired realizations or joint
error factors](../../docs/advanced_pc.md#contact-over-a-time-window)
with any maneuver effects already present in the paths.

## Build

From the Conjkit source directory, set these paths to an installed
Conjkit package and local copies of the two upstream projects.

```sh
cmake -S adapters/astro -B build/astro -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/conjkit-install \
  -DASTROFORCES_ROOT=/path/to/astroforces \
  -DASTROINTEGRATOR_ROOT=/path/to/astrointegrator
cmake --build build/astro --parallel 2
ctest --test-dir build/astro -V
```

This builds the Astroforces perturbation stack from source and compiles the
antenna recoil model and spacecraft geometry into the test. Astrointegrator
supplies RKF78 headers from its source or installation prefix. The build
downloads nothing. The adapter supports the Astroforces 0.1 and 0.2 layouts.

For other force models, link their implementations into your application or set
`ASTROFORCES_LIBRARY` to a full `astroforces_forces_core` library built from the
same headers. A mismatched archive can link successfully and return invalid
force data. With this option, `ASTROFORCES_ROOT` can also be an installation prefix
containing `include/astroforces`. For Astroforces 0.2, keep the matching
`astroforces_sc_props` library beside the force archive or supply its path
with `ASTROFORCES_SC_LIBRARY`. Supply `ASTROFORCES_JPL_LIBRARY` as the path
to the matching `jpl_eph` library to enable the degree-two gravity test.

### Reproduce the gravity test

To compile the spherical harmonic and tide implementations from source,
add `-DASTROFORCES_DEPS_DIR=/path/to/astroforces/build/macos-debug/_deps`
to the first configure command. This directory must contain `eigen-src`,
`jpl_eph_ext-src` and `jpl_eph_ext-build` with a built JPL library. Omit
`ASTROFORCES_LIBRARY` for this build. CMake includes the separate ICGEM
reader when present. The test uses a fully normalized synthetic field
with only the monopole and J₂ active and synthetic Earth orientation data.

### Link an application

To use the adapter in a CMake application, add this directory with
`add_subdirectory` and link `conjkit::astro`. Existing targets `conjkit::study`,
`astroforces_forces_core` and `ode::ode` take precedence over paths.

## Supply the model

[recoil.cpp](recoil.cpp) is a complete two-object example. Both samplers receive
the same draw. Use its normal coordinates for a joint state factor, shared
environmental errors and individual vehicle parameters as appropriate. Sample
each object's SI state at its own TAI epoch. Supply a positive mass, a nonempty
force stack and an attitude function for every realization. The attitude matrix
maps inertial axes into body axes by row. Its row dot products and determinant
must agree with a proper rotation within `1e-10`.

Declare the same GCRF or EME2000 axes for both objects. Every force model must
interpret Astroforces' ECI flag in those axes. The adapter performs no frame
conversion. Its UTC callback receives a TAI reference instant and signed elapsed
SI seconds at each Runge–Kutta stage. Return UTC Unix seconds or `std::nullopt`
when conversion is unavailable. The fixed offset in the example only applies to
its short test interval.

Provide strictly increasing output epochs, an allowed maximum spacing, a solver
step limit and tolerances. Each object propagates forward and backward from its
sampled epoch as needed. Supply documented uniform errors for the cubic Hermite
paths, including numerical integration and interpolation error. The bounds are
in meters for position and meters per normalized interval for the derivative.
Set `bounds_provenance` to the digest of the supporting evidence. The solver's
local tolerances alone do not establish those bounds.

```cpp
#include <conjkit/astro.hpp>

// dynamics is a populated conjkit::astro::Plan. The ensemble fixes the seed,
// mode count, trial count, combined radius and sampling assumptions.
auto result = conjkit::trajectory_mc::run(ensemble, conjkit::astro::make_source(dynamics));
if (result && !result->reason && result->fraction) {
    const double contact_fraction = *result->fraction;
}
```

Failed force evaluations, incomplete integrations and invalid paths return
`source_failure`. An incomplete ensemble has no contact fraction. Only assert
`iid` for independent, identically distributed unweighted draws.

## Check convergence

Repeat the same draws with tighter `rtol` and `atol`, a smaller `max_step_s` and
additional output epochs. Reduce `max_spacing` to enforce the new grid. Compare states at
common epochs. Call `trajectory_mc::refine(ensemble, original, tightened)`
with the two sources to check each trial. It returns the fraction difference
and the number of changed decisions. With IID draws it also bounds the
probability of disagreement for this pair of numerical settings. Equal hit
counts can conceal opposite changes in individual trials.

The recoil test checks analytic position, velocity and 64 individual contact
decisions. It reduces both tolerances by a factor of 100 and halves the solver
step cap and output spacing. [orbit.cpp](orbit.cpp) checks equatorial circles
in a synthetic J2 field against the closed-form circular speed. These cases
exercise the adapter. Real orbit predictions require separate validation of the
force inputs, state distribution and error bounds.
