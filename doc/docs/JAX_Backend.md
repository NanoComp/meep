# JAX time stepping

Use `meep.jax_backend` to run a fresh Cartesian simulation for a fixed duration
or until a decay condition is met. Meep initializes the geometry on the CPU.
JAX compiles field updates, source injection, Fourier accumulation and
flux integration.
Ordinary `sim.run()` is unchanged.

Rebuild the serial Python interface from this branch. Its extension copies
Meep's staggered material coefficients, PML profiles and sampled currents
into arrays owned by the plan. No external solver is required. Install JAX
in the same environment, for example `pip install 'jax==0.6.2'` for CPU or
`pip install 'jax[cuda12]==0.6.2'` for NVIDIA on Linux. JAX is optional
and is imported only when you import this module.

```python
import jax
import jax.numpy as jnp
import meep as mp
from meep import jax_backend

sim = mp.Simulation(
    resolution=12,
    cell_size=mp.Vector3(5, 4),
    boundary_layers=[mp.PML(0.5)],
    geometry=[mp.Cylinder(radius=0.61, material=mp.Medium(index=2.1))],
    sources=[mp.Source(mp.GaussianSource(0.85, fwidth=0.65, cutoff=2),
                       component=mp.Ez, center=mp.Vector3(-1.3, 0.1))],
)
plane = mp.FluxRegion(center=mp.Vector3(1.2), size=mp.Vector3(0, 2))
sim.add_flux(0.85, 0.2, 3, plane)
plan = jax_backend.prepare(sim, steps=301)
result = jax.block_until_ready(plan.run())
print(result.electric.device, result.flux[0])
```

To select an NVIDIA GPU, pass `device=jax.devices("gpu")[0]` to `prepare`.
On an Apple M3, single-precision simulations and gradients were tested with
`jax==0.12.1` and the experimental `jax-graft==0.0.5` plugin. Set `JAX_PLATFORMS=mtl` and
`JAX_ENABLE_X64=0` before starting Python and pass `device=jax.devices("mtl")[0]`.

The first call includes compilation. Each call starts from zero fields. The native
simulation stays at step zero and can still run as a reference. Read JAX
measurements from `result.flux` and `result.dft`. Functions such as
`mp.get_fluxes` read the native simulation's monitors. If JAX
rejects a material after initialization, the native grid and monitors
remain available for `sim.run()`. Call
`sim.reset_meep()` after preparation to release the native grid if you only
need the plan. Time subsequent calls with `jax.block_until_ready` as above.

The default precision is float32 for real fields and complex64 for complex
fields and spectra. For float64 and complex128, use double-precision Meep,
set `JAX_ENABLE_X64=1` before starting Python, and pass `dtype=jnp.float64` to
`prepare`. The inverse permittivity stays real in both cases.

* `electric` and `magnetic` are staggered fields with shape
  `(3, nx, ny, nz)` and `nz=1` in 2D. H trails E by half a time step.
* `flux` holds a vector per monitor, summing weighted regions.
* `dft` holds centered fields by monitor, component, frequency and position.
* `spectra` holds complex tangential fields by flux plane. For scattering,
  subtract incident fields before calling `plan.flux_from_spectra`. Use
  identical monitor layouts, frequencies, decimation and timing.

For a flux-only sweep, compile the output selection with the solve so JAX
can omit unused field outputs. Reuse the same function for each design.

```python
flux = jax.jit(lambda inv: plan.run(inv).flux)
print(flux(plan.inverse_epsilon)[0])
```

## Sweep and differentiate a material parameter

```python
def objective(scale):
    inv = plan.inverse_epsilon.at[:, 26:34, 20:28].multiply(scale)
    return plan.run(inv).flux[0][1]

value, slope = jax.value_and_grad(objective)(1.0)
scales = jnp.array([0.99, 1.0, 1.01], dtype=plan.inverse_epsilon.dtype)
sweep = jax.lax.map(objective, scales)
print(value, slope, sweep)
```

Real symmetric anisotropic permittivity is supported. Meep supplies the full
inverse tensor, including off-diagonal entries. Sweeps and gradients apply
only to the diagonal inverse permittivity at Yee sites.
Reverse mode saves intermediate states and recomputes blocks of steps, so
it needs more memory than a forward solve.
Prepare a new plan if geometry smoothing, off-diagonal terms, source
profiles or boundaries change. The sweep reuses the plan and returns one
flux value per scale. `jax.lax.map` runs one design at a time. To trade
memory for parallelism, pass `batch_size=2` or use `jax.vmap(objective)(scales)`
to evaluate all designs together.

## Periodic structures and symmetry

For a periodic waveguide, model one period and set `k_point` in cycles per
unit length. The field acquires a phase of `2π k_x L_x` across a period
of length `L_x`. For example, this unit cell has one air hole in a dielectric
strip. The odd mirror in y is consistent with an Hz source on its axis.

```python
cell = mp.Simulation(
    cell_size=mp.Vector3(1, 12), resolution=20,
    geometry=[mp.Block(size=mp.Vector3(mp.inf, 1.2, mp.inf),
                       material=mp.Medium(epsilon=13)), mp.Cylinder(0.36)],
    boundary_layers=[mp.PML(1, direction=mp.Y)],
    k_point=mp.Vector3(0.31),
    symmetries=[mp.Mirror(mp.Y, phase=-1)],
    sources=[mp.Source(mp.GaussianSource(0.25, fwidth=1.5),
                       mp.Hz, mp.Vector3(0.1234))],
)
cell.add_dft_fields([mp.Hz], [0.25], center=mp.Vector3(), size=mp.Vector3(0.6, 4))
period = jax_backend.prepare(cell, steps=401)
print(period.shape, period.run().dft[0][0, 0])
```

As in native Meep, use `force_complex_fields=True` to retain complex
fields even at zero wavevector. Prepare a new plan for each `k_point`.
A fixed transverse wavevector corresponds to different angles at different
frequencies. Broadband fixed-angle sources (BFAST) require native Meep.

Each [mirror](Exploiting_Symmetry.md) must preserve the geometry, excitation
and boundary conditions. Meep selects the reduced grid. With symmetry,
`plan.shape` includes the boundary samples needed by the staggered fields,
one extra plane per mirrored axis relative to `sim.fields.gv`.
Use `plan.inverse_epsilon` as the starting point for sweeps and preserve
the symmetry in every variation. For example, the reduced grid can contain
samples half a cell to either side of a mirror. Use the same design variable
for both so that JAX sums their contributions to the gradient.

Monitors use the original cell coordinates,
including regions outside the simulated portion. As in native Meep, mirror
symmetry can combine equivalent flux regions. Each entry in `result.spectra`
then corresponds to a retained plane. Mode monitors keep the full plane.

For sensitive results, check a full-cell run at the same resolution. Grid
rounding and subpixel averaging near material corners can break a geometric
symmetry on the discrete grid.

## Dispersive materials

Use Meep's electric Lorentz and Drude susceptibilities, including multiple
resonances and real symmetric strength tensors. For example, define a
medium with one damped resonance for the next run.

```python
core = mp.Medium(
    epsilon=2.0,
    E_susceptibilities=[
        mp.LorentzianSusceptibility(frequency=1.4, gamma=0.05, sigma=0.6)
    ],
)
```

`prepare` issues Meep's usual warnings when a source or monitor extends
beyond the material's frequency range. For example, at 1.55 μm use
`meep.materials.Si3N4_NIR` for stoichiometric silicon nitride.
The `Si3N4` fit ends at 0.83 μm. A high resonance frequency may require
a smaller `Courant` for stability. For thin films, refine the grid until
the reflected and transmitted powers converge.

Each pole stores two polarization grids per active electric component.
In a sweep, `inverse_epsilon` changes only the instantaneous response
(`epsilon` above). Prepare a new plan to change pole frequencies, damping,
strengths or the region occupied by a dispersive material.

## When to stop

As in `sim.run`, `until=50` runs for 50 Meep time units and
`until_after_sources=50` runs for another 50 after the last source ends.
For an exact number of updates, use `steps`. To stop early, pass a decay
condition and an upper bound. Here the run stops when the norm of the Fourier
fields stabilizes or 100 time units after the pulse ends, whichever
comes first.

```python
sim.reset_meep()
sim.geometry[0].material = core
sim.add_flux(0.85, 0.2, 3, plane)
stop = mp.stop_when_dft_decayed(tol=1e-5)
plan = jax_backend.prepare(sim, until_after_sources=[stop, 100])
result = plan.run()
print(result.steps, result.converged)
```

DFT decay uses all monitors together. Check individual frequencies against
a longer run, especially for weak signals. To use Meep's default `tol=1e-11`,
enable `JAX_ENABLE_X64=1` and pass `dtype=jnp.float64`. Set `minimum_run_time`
if a signal may arrive late. Choose an interior point and a component that
receive a signal when checking field decay, for example
`mp.stop_when_fields_decayed(3, mp.Ez, mp.Vector3(1, 0), 1e-5)`.

JAX checks one decay condition on the device. Supply a time limit as above,
a `steps` cap from time zero, or a finite positive `maximum_run_time` on a DFT condition.
The latter uses absolute simulation time even with `until_after_sources`,
which prevents stopping before the last source ends. Reaching a limit before
decay gives `converged=False`. Fixed-length runs return `converged=None`.
Use native `sim.run()` for flux decay or multiple decay conditions.

Gradients treat the stopping step as fixed. Use fixed lengths when comparing
derivatives near a change in stop time. Check gradients against a longer
run too, since flux can stabilize before its derivative. The upper bound
sets the size of source tables and affects checkpoint memory.

## Supported simulations

Start from zero fields and keep materials fixed during each run. Use
Cartesian grids in 2D or 3D, linear media with unit permeability and
ordinary current sources. Real symmetric permittivity tensors and
loss through pole damping are supported.
Use native Meep for explicit conductivity, magnetic dispersion, stochastic
or gyrotropic susceptibilities. Each axis supports a pair
of PEC or Bloch-periodic boundaries. PML layers are supported.
DFT field and mode monitors require
`yee_grid=False`. Leave `persist=False` for DFT fields. Mode monitors
return flux only. JAX cannot resume a checkpoint or a simulation that
has already stepped. Use native Meep for rotations,
mode decomposition, near-to-far transforms or arbitrary Python callbacks.

The serial `make -C python check-adjoint` job compares fields, flux and
gradients against Meep. To run only the backend tests after building,
use `PYTHONPATH=python python python/tests/test_jax_backend.py` from the
repository root.
