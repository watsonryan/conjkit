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
in the force model. The adapter applies no maneuvers or state resets.

The adapter is off by default. For existing trajectories, use [paired realizations or joint
error factors](../../docs/advanced_pc.md#contact-over-a-time-window)
with any maneuver effects already present in the paths.

## Build

To install the C++23 adapter with Conjkit, supply the Astroforces 0.3
and Astrointegrator installation prefixes.

```sh
cmake -S . -B build/ground -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  -DCONJKIT_BUILD_ASTRO=ON \
  -DCMAKE_PREFIX_PATH="/path/to/astroforces-install;/path/to/astrointegrator-install"
cmake --build build/ground --parallel 2
cmake --install build/ground --prefix /path/to/conjkit-install
```

Consumers need the Conjkit and Astroforces prefixes. Only the adapter's
implementation uses Astrointegrator headers.

```cmake
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS astro)
target_link_libraries(my_application PRIVATE conjkit::astro)
```

For a standalone test against an existing Conjkit installation, use
the Astrointegrator source tree or its installation prefix.

```sh
cmake -S adapters/astro -B build/astro -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="/path/to/conjkit-install;/path/to/astroforces-install" \
  -DASTROINTEGRATOR_ROOT=/path/to/astrointegrator
cmake --build build/astro --parallel 2
ctest --test-dir build/astro -V
```

The adapter links `astroforces::model`. The antenna recoil test runs
with the base package. CMake also enables the synthetic degree-two
gravity test when `astroforces::gravity` is available. Provide Eigen 5
and the matching JPL ephemeris dependency for this test.

In a parent build, define `astroforces::model` and `ode::ode` before
calling `add_subdirectory(conjkit)` with `CONJKIT_BUILD_ASTRO=ON`.
Set `CONJKIT_ASTRO_TESTS=ON` to build the integration tests.

## Supply the model

[recoil.cpp](recoil.cpp) is a complete two-object example. Populate an
`astroforces::Config` with named forces and check `astroforces::Model::load`
before sharing the immutable model across draws. Set `Realization::forces` to
a `std::shared_ptr<const astroforces::Model>`. Each integration stage supplies
the sampled spacecraft to the model.

Both samplers receive the same draw. Use its normal coordinates for a joint
state factor, shared environmental errors and individual vehicle parameters
as appropriate. Sample each object's SI state at its own TAI epoch. Supply a
positive mass, a nonempty force model and an attitude function for every
realization. The attitude matrix maps inertial axes into body axes by row.
Its row dot products and determinant must agree with a proper rotation within `1e-10`.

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
