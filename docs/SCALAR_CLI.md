# Native scalar diffusion CLI

This source-only runner evaluates a bounded, periodic rectangular scalar grid in BQN. It is a numerical heat/diffusion reference, not a coupled fluid solver. The command-line interface fixes spatial spacings at one grid unit; the coefficient is a dimensionless explicit update parameter. The Rust CLI is independent from this runner.

## Run

Install CBQN, or set the BQN environment variable to its executable. The continuous integration runtime is pinned to CBQN commit `b4db324a99d6590d91b9b09bc36847f3254c1543`; the source capsule does not include a runtime binary.

```sh
BQN=/path/to/BQN ./bin/vane-scalar 2 3 8 0.125 0 0 1 0 -1 0
```

Arguments: rows and columns (integers 1–32), step count (integer 0–64), coefficient (0–0.25), followed by exactly rows × columns finite decimal values in row-major order (absolute value at most 1,000,000). Use an ASCII minus sign for negative inputs. Invalid input exits nonzero before the result record.

Output is a version line `VANE-SCALAR-1`, three lines with rows, columns and steps, followed by the row-major scalar values, one per line. BQN displays negative output using its overbar notation.

The update is computed by the BQN module in `bqn/physics/scalar_diffusion.bqn`. The included independent process oracle checks conservation, bounds and agreement against literal coordinate updates. No Python code performs the product computation.

## Detached verification

```sh
python3 scripts/package_scalar_source.py /tmp/vane-scalar.tar
mkdir -p /tmp/vane-scalar
tar -xf /tmp/vane-scalar.tar -C /tmp/vane-scalar
cd /tmp/vane-scalar
sha256sum -c MANIFEST.sha256
python3 scripts/verify_scalar_cli.py /path/to/BQN --wrapper bin/vane-scalar
```

The archive contains only this scalar module and its direct source dependencies, runner, verification programs and this guide. It does not include coupled fluid models, a CBQN distribution or a versioned GitHub release.

## Native diagnostics API

`RunPeriodicWithDiagnostics` in the scalar module returns the final field and a diagnostic row for every state including step zero. Each row contains the total, sum of squares, minimum and maximum. The trace is bounded to 32 cells per axis, 64 steps and finite values with absolute magnitude at most 1,000,000. The standard suite compares six periodic Fourier modes against their analytic discrete eigenvalues and checks each trace's mass, energy and bounds. The scalar input/output CLI is unchanged.

### Extreme scalar arithmetic

For periodic scalar diffusion, the dimensionless weights are w_y = alpha / dy^2 and w_x = alpha / dx^2. Stability requires 2(w_y + w_x) <= 1. Computing the weights before their sum avoids an overflowing reciprocal when a very small spacing is paired with a proportionally small coefficient. A zero coefficient returns the original field without forming a Laplacian. On extreme represented scales, normalize the field by max(1, max absolute value), combine the five nonnegative-weight terms, clamp roundoff to the input range, then rescale. This is the same convex update in exact arithmetic; the ordinary-scale stencil remains unchanged. The extra range clamp is a floating-point guard, not an exact floating-point conservation proof. The native controls include opposite finite 10^308 cells, an extreme constant array, zero coefficient and small nonzero spacing. The bounded CLI diagnostic contract remains separate; no coupled-flow or physical-performance claim is implied.
