"""Optional regression suite against native PyMeep, including reverse mode."""

import itertools
import tempfile
import unittest
from functools import partial
from importlib.util import find_spec

import numpy as np

import meep as mp

if find_spec("jax"):
    import jax
    import jax.numpy as jnp

    from meep import jax_backend as backend
else:
    backend = None


def cavity(component=mp.Ez, *, periodic=False):
    sim = mp.Simulation(
        cell_size=mp.Vector3(5, 4),
        resolution=12,
        geometry=[mp.Cylinder(radius=0.61, material=mp.Medium(index=2.1))],
        boundary_layers=[mp.PML(0.5, direction=mp.X)] if periodic else [mp.PML(0.5)],
        k_point=mp.Vector3() if periodic else None,
        sources=[
            mp.Source(
                mp.GaussianSource(0.85, fwidth=0.65, cutoff=2),
                component=component,
                center=mp.Vector3(-1.3, 0.1),
                size=mp.Vector3(0, 0.7),
            )
        ],
    )
    planes = [
        sim.add_flux(
            0.85, 0.2, 3, mp.FluxRegion(center=pt, size=size), decimation_factor=dec
        )
        for pt, size, dec in [
            (mp.Vector3(1.2), mp.Vector3(0, 2), 1),
            (mp.Vector3(0, 1.1), mp.Vector3(2, 0), 4),
        ]
    ]
    return sim, planes


@unittest.skipUnless(backend, "Requires JAX")
class TestJax(unittest.TestCase):
    def compare(self, sim, monitors, steps):
        self.addCleanup(sim.reset_meep)
        plan = backend.prepare(sim, steps)
        result = plan.run()
        self.assertEqual(sim.meep_time(), 0)
        sim.run(until=lambda s: s.timestep() >= steps)
        for actual, monitor in zip(result.flux, monitors, strict=True):
            reference = np.array(mp.get_fluxes(monitor))
            self.assertGreater(np.linalg.norm(reference), 1e-9)
            np.testing.assert_allclose(actual, reference, rtol=3e-4, atol=2e-8)

        # Sample each staggered component away from the symmetry planes.
        grid = sim.fields.gv
        index = tuple(
            n // 2 + offset if n > 1 else 0 for n, offset in zip(plan.shape, (3, 2, 1))
        )
        site = sum(i * grid.stride(axis) for axis, i in enumerate(index) if i)
        x, y, z = index
        for field, components in (
            (result.electric, (mp.Ex, mp.Ey, mp.Ez)),
            (result.magnetic, (mp.Hx, mp.Hy, mp.Hz)),
        ):
            expected = [sim.fields.get_field(c, grid.iloc(c, site)) for c in components]
            np.testing.assert_allclose(
                field[:, x, y, z], expected, rtol=3e-4, atol=1e-6
            )

    def test_cylinder_electric(self):
        self.compare(*cavity(), 301)

    def test_cylinder_magnetic(self):
        self.compare(*cavity(mp.Hz), 301)

    def test_anisotropic_permittivity(self):
        sim, monitors = cavity(mp.Hz)
        sim.geometry = [
            mp.Block(
                center=mp.Vector3(0.04, 0.13),
                size=mp.Vector3(1.2, 1.8, mp.inf),
                material=mp.Medium(
                    epsilon_diag=mp.Vector3(4.1, 3.2, 2.7),
                    epsilon_offdiag=mp.Vector3(0.41, 0.12, 0.24),
                ),
            )
        ]
        self.compare(sim, monitors, 301)

    def test_material_frequency_warning(self):
        from meep.materials import Si

        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        sim.geometry[0].material = Si
        with self.assertWarnsRegex(RuntimeWarning, "DFT frequency"):
            backend.prepare(sim, 10)

    def test_dispersive_waveguide(self):
        # Both poles cross chunk boundaries and extend into the PML.
        sim, monitors = cavity(mp.Hz)
        sim.num_chunks = 4
        core = mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(
                    frequency=1.3,
                    gamma=0.08,
                    sigma_diag=mp.Vector3(0.8, 0.6, 0.4),
                    sigma_offdiag=mp.Vector3(0.05, 0.03, 0.02),
                ),
                mp.DrudeSusceptibility(frequency=0.3, gamma=0.08, sigma=0.75),
            ],
        )
        sim.geometry = [mp.Block(size=mp.Vector3(mp.inf, 0.5, mp.inf), material=core)]
        self.compare(sim, monitors, 301)

    def test_dispersive_slab(self):
        frequencies = [0.62, 0.7, 0.78]
        medium = mp.Medium(
            epsilon=1.7,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.25, gamma=0.09, sigma=1.1),
                mp.DrudeSusceptibility(frequency=0.35, gamma=0.08, sigma=0.8),
            ],
        )

        def field(res, material):
            sim = mp.Simulation(
                cell_size=mp.Vector3(6, 1),
                resolution=res,
                k_point=mp.Vector3(),
                boundary_layers=[mp.PML(0.75, direction=mp.X)],
                geometry=[
                    mp.Block(
                        size=mp.Vector3(0.5, mp.inf),
                        center=mp.Vector3(0.5 / res),
                        material=material,
                    )
                ],
                sources=[
                    mp.Source(
                        mp.GaussianSource(0.7, fwidth=0.45, cutoff=4),
                        mp.Ez,
                        center=mp.Vector3(-1.5),
                        size=mp.Vector3(0, 1),
                    )
                ],
            )
            sim.add_dft_fields(
                [mp.Ez],
                frequencies,
                center=mp.Vector3(1.5),
                size=mp.Vector3(),
                decimation_factor=1,
            )
            plan = backend.prepare(sim, 120 * res)
            sim.reset_meep()
            return np.asarray(plan.run().dft[0]).ravel()

        # Complex slab transmission relative to propagation through air.
        n = np.sqrt([medium.epsilon(f)[2, 2] for f in frequencies])
        phase = np.pi * np.array(frequencies)
        exact = np.exp(-1j * phase) / (
            np.cos(n * phase) - 0.5j * (n + 1 / n) * np.sin(n * phase)
        )
        errors = []
        for res in (24, 48):
            ratio = field(res, medium) / field(res, mp.air)
            errors.append(np.linalg.norm(ratio - exact) / np.linalg.norm(exact))
        self.assertLess(errors[1], errors[0] / 3)
        self.assertLess(errors[1], 0.005)

    def test_duration(self):
        # At t = 5/24 Meep's rounded clock is just below the requested time.
        for options in ({"until": 5 / 24}, {"until_after_sources": 0}):
            sim, _ = cavity()
            self.addCleanup(sim.reset_meep)
            plan = backend.prepare(sim, **options)
            sim.run(**options)
            self.assertEqual(plan.steps, sim.timestep())

    def test_decay(self):
        for stop in (
            mp.stop_when_fields_decayed(
                3, mp.Hy, mp.Vector3(0.77, 0.134), 1e-4, sampling_interval=2
            ),
            mp.stop_when_dft_decayed(tol=1e-3),
        ):
            sim, monitors = cavity()
            self.addCleanup(sim.reset_meep)
            sim.add_dft_fields(
                [mp.Ez, mp.Hy],
                0.85,
                0.2,
                3,
                center=mp.Vector3(0.8, 0.1),
                size=mp.Vector3(1, 1.5),
                decimation_factor=2,
            )
            plan = backend.prepare(sim, until_after_sources=[stop, 80])
            result = plan.run()
            sim.run(until_after_sources=[stop, 80])
            self.assertTrue(result.converged)
            self.assertLess(sim.timestep(), plan.steps)
            self.assertEqual(int(result.steps), sim.timestep())
            for actual, monitor in zip(result.flux, monitors, strict=True):
                np.testing.assert_allclose(
                    actual, mp.get_fluxes(monitor), rtol=3e-4, atol=2e-8
                )

    def test_weak_field_decay(self):
        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        sim.dft_objects.clear()
        # The field is representable in float32 even when its square underflows.
        sim.sources[0].amplitude = 1e-24
        stop = mp.stop_when_fields_decayed(3, mp.Hy, mp.Vector3(0.77, 0.134), 1e-4)
        result = backend.prepare(sim, 1200, until_after_sources=stop).run()
        sim.run(until_after_sources=[stop, lambda s: s.timestep() >= 1200])
        self.assertTrue(result.converged)
        self.assertEqual(int(result.steps), sim.timestep())

    def test_decay_limit(self):
        for maximum, expected in [(None, 400), (20, 481)]:
            sim, _ = cavity()
            self.addCleanup(sim.reset_meep)
            stop = mp.stop_when_dft_decayed(
                tol=1e-3, minimum_run_time=19, maximum_run_time=maximum
            )
            steps = 400 if maximum is None else None
            result = backend.prepare(sim, steps, until_after_sources=stop).run()
            self.assertFalse(result.converged)
            self.assertEqual(int(result.steps), expected)

    def test_duration_before_decay(self):
        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        stop = mp.stop_when_dft_decayed(tol=1e-3, minimum_run_time=19)
        result = backend.prepare(sim, until_after_sources=[5, stop]).run()
        sim.run(until_after_sources=[5, stop])
        self.assertFalse(result.converged)
        self.assertEqual(int(result.steps), sim.timestep())

    def test_decay_on_grid_plane(self):
        # At x=1.15 this monitor has just one sample along x. Its first
        # signal is small enough that squaring it in float32 gives zero.
        sim = mp.Simulation(
            cell_size=mp.Vector3(4, 3, 2),
            resolution=10,
            geometry=[
                mp.Block(
                    size=mp.Vector3(mp.inf, 0.45, 0.28), material=mp.Medium(index=2)
                )
            ],
            boundary_layers=[mp.PML(0.4)],
            sources=[
                mp.Source(
                    mp.GaussianSource(0.75, fwidth=0.65, cutoff=2),
                    mp.Ey,
                    mp.Vector3(-1.15),
                )
            ],
        )
        self.addCleanup(sim.reset_meep)
        plane = mp.FluxRegion(
            center=mp.Vector3(1.15), size=mp.Vector3(0, 0.55, 0.7), weight=-0.75
        )
        monitor = sim.add_flux(0.75, 0.25, 5, plane, decimation_factor=3)
        stop = mp.stop_when_dft_decayed(tol=1e-4)
        result = backend.prepare(sim, 700, until_after_sources=stop).run()
        sim.run(until_after_sources=[stop, lambda s: s.timestep() >= 700])
        self.assertTrue(result.converged)
        self.assertEqual(int(result.steps), sim.timestep())
        np.testing.assert_allclose(result.flux[0], mp.get_fluxes(monitor), rtol=3e-4)

    def test_mirror_flux_decay(self):
        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        sim.sources[0].center = mp.Vector3(-1.3)
        sim.symmetries = [mp.Mirror(mp.Y)]
        sim.dft_objects.clear()
        flux = sim.add_flux(
            0.85,
            0.2,
            3,
            *(
                mp.FluxRegion(center=mp.Vector3(1.2, y), size=mp.Vector3(0, 0.7))
                for y in (-0.6, 0.6)
            ),
        )
        stop = mp.stop_when_dft_decayed(tol=1e-3)
        result = backend.prepare(sim, until_after_sources=[stop, 80]).run()
        sim.run(until_after_sources=[stop, 80])
        self.assertTrue(result.converged)
        self.assertEqual(len(result.spectra), 1)
        self.assertEqual(int(result.steps), sim.timestep())
        np.testing.assert_allclose(result.flux[0], mp.get_fluxes(flux), rtol=3e-4)

    def test_grid_layout(self):
        for shift, chunks in [(0.125, 1), (0, 4)]:
            with self.subTest(shift=shift, chunks=chunks):
                sim, monitors = cavity(mp.Hz)
                sim.geometry_center = mp.Vector3(shift, -shift)
                sim.num_chunks = chunks
                self.compare(sim, monitors, 301)

        for ny in (2, 3):
            with self.subTest(ny=ny):
                sim = mp.Simulation(
                    cell_size=mp.Vector3(2, ny / 8),
                    resolution=8,
                    symmetries=[mp.Mirror(mp.Y)],
                )
                self.addCleanup(sim.reset_meep)
                plan = backend.prepare(sim, 1)
                self.assertEqual(plan.shape, (16, ny + 1, 1))

    def test_periodic_stretched_pml(self):
        sim, monitors = cavity(periodic=True)
        # Halfway through the PML, kappa - sigma = 1 but kappa + sigma = 1.25.
        sim.boundary_layers = [
            mp.PML(0.5, direction=mp.X, mean_stretch=1.25, R_asymptotic=np.exp(-16))
        ]
        self.compare(sim, monitors, 301)

    def test_slab_convergence(self):
        # Normal incidence on a lossless slab in vacuum. Place the interfaces
        # halfway between Ez samples to keep them aligned under refinement.
        frequency, width, n = 0.7, 0.5, 2.0

        def power(resolution, index):
            sim = mp.Simulation(
                cell_size=mp.Vector3(8, 1),
                resolution=resolution,
                k_point=mp.Vector3(),
                boundary_layers=[mp.PML(1, direction=mp.X)],
                geometry=[
                    mp.Block(
                        center=mp.Vector3(0.5 / resolution),
                        size=mp.Vector3(width, mp.inf),
                        material=mp.Medium(index=index),
                    )
                ],
                sources=[
                    mp.Source(
                        mp.GaussianSource(frequency, fwidth=0.5),
                        mp.Ez,
                        mp.Vector3(-2.5),
                        size=mp.Vector3(0, 1),
                    )
                ],
            )
            plane = mp.FluxRegion(center=mp.Vector3(2), size=mp.Vector3(0, 0.5))
            sim.add_flux(frequency, 0, 1, plane, decimation_factor=1)
            plan = backend.prepare(sim, 80 * resolution)
            sim.reset_meep()
            return float(plan.run().flux[0][0])

        phase = 2 * np.pi * n * frequency * width
        exact = 1 / (1 + ((n - 1 / n) * np.sin(phase) / 2) ** 2)
        errors = [abs(power(r, n) / power(r, 1) - exact) for r in (8, 16, 32)]
        for coarse, fine in itertools.pairwise(errors):
            self.assertLess(fine, coarse / 3)
        self.assertLess(errors[-1], 0.008)

    def test_strip_3d(self):
        self.check_strip_3d(mp.Medium(index=2), courant=0.5)

    def test_dispersive_strip_3d(self):
        from meep.materials import Si

        # Resolve the fastest of the three silicon resonances.
        self.check_strip_3d(Si, courant=0.2)

    def check_strip_3d(self, core, courant, symmetries=()):
        sim = mp.Simulation(
            symmetries=symmetries,
            cell_size=mp.Vector3(4, 3, 2.5),
            resolution=10,
            Courant=courant,
            geometry=[mp.Block(size=mp.Vector3(mp.inf, 0.7, 0.4), material=core)],
            boundary_layers=[mp.PML(0.5)],
            sources=[
                mp.Source(
                    mp.GaussianSource(0.65, fwidth=0.16, cutoff=2),
                    component=mp.Ey,
                    center=mp.Vector3(-1),
                )
            ],
        )
        flux = sim.add_flux(
            0.65, 0.08, 3, mp.FluxRegion(center=mp.Vector3(1), size=mp.Vector3(0, 1, 1))
        )
        self.compare(sim, [flux], round(28 * sim.resolution / courant))

    def test_material_sweep(self):
        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        plan = backend.prepare(sim, 201)

        def objective(scale):
            inv = plan.inverse_epsilon.at[:, 26:34, 20:28].multiply(scale)
            return plan.run(inv).flux[0][1]

        scales = jnp.array([0.99, 1.0, 1.01], dtype=plan.inverse_epsilon.dtype)
        values = jax.vmap(objective)(scales)
        expected = [objective(scale) for scale in scales]
        self.assertGreater(abs(float(expected[2] - expected[0])), 1e-7)
        np.testing.assert_allclose(values, expected, rtol=1e-5)
        np.testing.assert_allclose(jax.lax.map(objective, scales), expected, rtol=1e-5)

    def test_flux_box(self):
        sim, monitors = cavity()
        monitors.append(
            sim.add_flux(
                0.85,
                0.2,
                3,
                mp.FluxRegion(center=mp.Vector3(-1), size=mp.Vector3(0, 2), weight=-1),
                mp.FluxRegion(center=mp.Vector3(1), size=mp.Vector3(0, 2)),
            )
        )
        self.compare(sim, monitors, 275)

    def test_incident_subtraction(self):
        empty, planes = cavity()
        self.addCleanup(empty.reset_meep)
        empty.geometry = []
        incident = backend.prepare(empty, 243).run().spectra
        empty.run(until=lambda s: s.timestep() >= 243)

        sim, monitors = cavity()
        self.addCleanup(sim.reset_meep)
        plan = backend.prepare(sim, 243)
        total = plan.run().spectra
        scattered = plan.flux_from_spectra(
            tuple(x - y for x, y in zip(total, incident, strict=True))
        )
        for monitor, plane in zip(monitors, planes, strict=True):
            sim.load_minus_flux_data(monitor, empty.get_flux_data(plane))
        sim.run(until=lambda s: s.timestep() >= 243)
        for actual, monitor in zip(scattered, monitors, strict=True):
            np.testing.assert_allclose(
                actual, mp.get_fluxes(monitor), rtol=3e-4, atol=2e-8
            )

    def test_dft_fields(self):
        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        components = [mp.Ez, mp.Hy]
        regions = [
            sim.add_dft_fields(
                components, 0.85, 0.2, 3, center=mp.Vector3(0.76, 0.13), size=size
            )
            for size in [mp.Vector3(0, 1), mp.Vector3(1, 1), mp.Vector3()]
        ]
        plan = backend.prepare(sim, 301)
        result = plan.run()
        sim.run(until=lambda s: s.timestep() >= 301)
        for plane, actual in zip(regions, result.dft, strict=True):
            for i, component in enumerate(components):
                for freq in range(3):
                    reference = sim.get_dft_array(plane, component, freq)
                    np.testing.assert_allclose(
                        actual[i, freq], reference, rtol=4e-4, atol=1e-6
                    )

    def test_pec_without_pml(self):
        sim, monitors = cavity()
        sim.boundary_layers = []
        self.compare(sim, monitors, 225)

    def test_3d_coupler(self):
        core = mp.Medium(index=2.0)
        sim = mp.Simulation(
            cell_size=mp.Vector3(4, 3, 2),
            resolution=14,
            boundary_layers=[mp.PML(0.4)],
            geometry=[
                mp.Block(
                    size=mp.Vector3(mp.inf, 0.45, 0.28),
                    center=mp.Vector3(0, y),
                    material=core,
                )
                for y in (-0.32, 0.32)
            ]
            + [mp.Block(size=mp.Vector3(0.9, 0.35, 0.28), material=core)],
            sources=[
                mp.Source(
                    mp.GaussianSource(0.75, fwidth=0.65, cutoff=2),
                    component=mp.Ey,
                    center=mp.Vector3(-1.15, -0.32),
                )
            ],
        )
        monitors = [
            sim.add_flux(
                0.75,
                0.25,
                5,
                mp.FluxRegion(
                    center=mp.Vector3(1.15, y), size=mp.Vector3(0, 0.55, 0.7)
                ),
            )
            for y in (-0.32, 0.32)
        ]
        self.compare(sim, monitors, 370)

    def test_gradient_against_native_meep(self):
        self.check_gradient([])

    def test_dispersive_gradient(self):
        self.check_gradient(
            [mp.LorentzianSusceptibility(frequency=1.4, gamma=0.05, sigma=0.6)]
        )

    def check_gradient(self, poles):
        # Place the block faces halfway between Ez samples so the native
        # geometry covers exactly the same 8 x 8 patch as the JAX update.
        def block(epsilon):
            sim, monitors = cavity()
            # Keep only the distant monitor so its first DFT norm is zero.
            sim.dft_objects.remove(monitors[1])
            dx = 1 / sim.resolution
            sim.geometry = [
                mp.Block(
                    center=mp.Vector3(-dx / 2, -dx / 2),
                    size=mp.Vector3(8 * dx, 8 * dx),
                    material=mp.Medium(epsilon=epsilon, E_susceptibilities=poles),
                )
            ]
            self.addCleanup(sim.reset_meep)
            return sim, monitors[0]

        def native(epsilon):
            sim, monitor = block(epsilon)
            sim.run(until=lambda s: s.timestep() >= steps)
            return mp.get_fluxes(monitor)[1]

        stop = mp.stop_when_dft_decayed(tol=1e-3) if poles else None
        plan = backend.prepare(
            block(2.0)[0], 1000 if poles else 251, until_after_sources=stop
        )

        def objective(epsilon):
            inv = plan.inverse_epsilon.at[2, 26:34, 20:28].set(1 / epsilon)
            result = plan.run(inv)
            return result.flux[0][1], result.steps

        epsilon, h = 2.1, 0.01
        (value, steps), gradient = jax.value_and_grad(objective, has_aux=True)(epsilon)
        steps = int(steps)
        if poles:
            self.assertLess(steps, plan.steps)
        np.testing.assert_allclose(value, native(epsilon), rtol=3e-4)
        slope = (native(epsilon + h) - native(epsilon - h)) / (2 * h)
        self.assertGreater(abs(slope), 1e-6)
        np.testing.assert_allclose(gradient, slope, rtol=0.002)

    def test_unsupported_physics_and_fallback(self):
        pole = mp.LorentzianSusceptibility(frequency=1.5, gamma=0.1, sigma=1)
        noise = mp.NoisyDrudeSusceptibility(
            frequency=0.3, gamma=0.1, sigma=1, noise_amp=1e-8
        )
        cases = [
            (mp.Medium(D_conductivity=0.3), "conductivity"),
            (mp.Medium(mu=1.5), "unit permeability"),
            (mp.Medium(chi3=0.1), "linear"),
            (mp.Medium(H_susceptibilities=[pole]), "unit permeability"),
            (mp.Medium(E_susceptibilities=[noise]), "deterministic"),
        ]
        for material, reason in cases:
            with self.subTest(reason=reason):
                sim, monitors = cavity()
                self.addCleanup(sim.reset_meep)
                sim.geometry[0].material = material
                with self.assertRaisesRegex(NotImplementedError, reason):
                    backend.prepare(sim, 301)
                self.assertEqual(sim.dft_objects, monitors)
                sim.run(until=lambda s: s.timestep() >= 301)
                for monitor in monitors:
                    self.assertGreater(np.linalg.norm(mp.get_fluxes(monitor)), 1e-9)

    def test_mode_monitor_grid(self):
        for yee_grid in (True, False):
            with self.subTest(yee_grid=yee_grid):
                sim, monitors = cavity()
                monitor = sim.add_mode_monitor(
                    0.85,
                    0.2,
                    3,
                    mp.ModeRegion(center=mp.Vector3(0.94), size=mp.Vector3(0, 1.5)),
                    yee_grid=yee_grid,
                    decimation_factor=1,
                )
                if yee_grid:
                    with self.assertRaisesRegex(NotImplementedError, "yee_grid"):
                        backend.prepare(sim, 301)
                    self.assertIsNone(sim.fields)
                else:
                    self.compare(sim, [*monitors, monitor], 301)

    def test_reject_unsupported_dft_before_init(self):
        for component, options, message in [
            (mp.Ez, {"yee_grid": True}, "yee_grid"),
            (mp.Ez, {"persist": True}, "persist"),
            (mp.Dz, {}, "electric and magnetic"),
        ]:
            with self.subTest(component=component, options=options):
                sim, _ = cavity()
                sim.add_dft_fields(
                    [component], 0.85, 0, 1, where=mp.Volume(), **options
                )
                with self.assertRaisesRegex(NotImplementedError, message):
                    backend.prepare(sim, 301)
                self.assertIsNone(sim.fields)

        sim, monitors = cavity()
        monitors[0].regions[0].weight = 1j
        with self.assertRaisesRegex(NotImplementedError, "real flux weights"):
            backend.prepare(sim, 301)
        self.assertIsNone(sim.fields)

    def test_reject_unsupported_initialization(self):
        target, _ = cavity()
        self.addCleanup(target.reset_meep)
        target.geometry = []
        target.init_sim()
        for reason, hook in [
            ("boundaries", lambda s: s.set_boundary(mp.High, mp.X, mp.Magnetic)),
            ("zero initial fields", lambda s: s.initialize_field(mp.Ez, lambda p: 1.0)),
            ("time-independent", lambda s: s.phase_in_material(target.structure, 1)),
        ]:
            with self.subTest(reason=reason):
                sim, _ = cavity()
                self.addCleanup(sim.reset_meep)
                sim.init_sim_hooks.append(partial(hook, sim))
                with self.assertRaisesRegex(NotImplementedError, reason):
                    backend.prepare(sim, 100)

    def test_reject_nonzero_initial_state(self):
        with tempfile.TemporaryDirectory() as directory:
            sim, _ = cavity()
            sim.run(until=lambda s: s.timestep() >= 100)
            sim.dump(directory, dump_structure=False)
            sim.reset_meep()
            restored, _ = cavity()
            self.addCleanup(restored.reset_meep)
            restored.load(directory, load_structure=False)
            with self.assertRaisesRegex(NotImplementedError, "checkpoint"):
                backend.prepare(restored, 201)
            restored.init_sim()
            self.assertEqual(restored.timestep(), 100)

        sim, _ = cavity()
        self.addCleanup(sim.reset_meep)
        sim.init_sim_hooks.append(lambda: sim.fields.step())
        with self.assertRaisesRegex(ValueError, "time zero"):
            backend.prepare(sim, 100)
        self.assertEqual(sim.timestep(), 1)

    def test_input_contract(self):
        sim, own = cavity()
        self.addCleanup(sim.reset_meep)
        with self.assertRaisesRegex(ValueError, "positive integer"):
            backend.prepare(sim, 0)
        for rule in (lambda s: True, mp.stop_when_flux_decayed(own[0])):
            with self.assertRaisesRegex(NotImplementedError, "stop_when"):
                backend.prepare(sim, 100, until_after_sources=rule)
        stop = mp.stop_when_dft_decayed(tol=1e-4)
        with self.assertRaisesRegex(NotImplementedError, "one decay"):
            backend.prepare(sim, 100, until=[stop, stop])
        with self.assertRaisesRegex(ValueError, "only one"):
            backend.prepare(sim, until=10, until_after_sources=10)
        with self.assertRaisesRegex(ValueError, "maximum_run_time"):
            backend.prepare(sim, until=stop)
        with self.assertRaisesRegex(ValueError, "precision"):
            backend.prepare(sim, 100, until=mp.stop_when_dft_decayed(tol=1e-18))
        with self.assertRaisesRegex(ValueError, "finite and positive"):
            backend.prepare(sim, 100, until=mp.stop_when_dft_decayed(tol=np.nan))
        for name in ("minimum_run_time", "maximum_run_time"):
            for value in (np.nan, -1):
                stop = mp.stop_when_dft_decayed(tol=1e-4, **{name: value})
                with self.assertRaisesRegex(ValueError, name):
                    backend.prepare(sim, 100, until=stop)
        sim.symmetries = [mp.Rotate2(mp.Z)]
        with self.assertRaisesRegex(NotImplementedError, "mirror"):
            backend.prepare(sim, 100)
        self.assertIsNone(sim.fields)
        sim.symmetries = []
        plan = backend.prepare(sim, 100)
        with self.assertRaisesRegex(ValueError, "fresh simulation"):
            backend.prepare(sim, 100)
        with self.assertRaises(ValueError):
            plan.run(plan.inverse_epsilon[0])
        with self.assertRaises(TypeError):
            plan.run(plan.inverse_epsilon.astype(jnp.complex64))
        with self.assertRaises(ValueError):
            plan.flux_from_spectra(())

    def test_double_precision(self):
        sim, monitors = cavity(mp.Hz)
        self.addCleanup(sim.reset_meep)
        if not jax.config.x64_enabled or mp.is_single_precision():
            with self.assertRaises(ValueError):
                backend.prepare(sim, 301, dtype=np.float64)
            return
        result = backend.prepare(sim, 301, dtype=np.float64).run()
        self.assertEqual(result.electric.dtype, np.float64)
        self.assertEqual(result.spectra[0].dtype, np.complex128)
        sim.run(until=lambda s: s.timestep() >= 301)
        np.testing.assert_allclose(
            result.flux[0], mp.get_fluxes(monitors[0]), rtol=1e-10, atol=1e-13
        )

    def test_complex_fields(self):
        sim, monitors = cavity(mp.Hz)
        sim.force_complex_fields = True
        sim.sources[0].amplitude = 1j
        self.compare(sim, monitors, 301)

    def test_bloch(self):
        for ky in (-0.17, 0.17):
            with self.subTest(ky=ky):
                sim, monitors = cavity(periodic=True)
                sim.k_point = mp.Vector3(y=ky)
                monitors.append(
                    sim.add_flux(
                        0.85,
                        0.2,
                        3,
                        mp.FluxRegion(center=mp.Vector3(1), size=mp.Vector3(0, 4)),
                    )
                )
                self.compare(sim, monitors, 301)

    def test_upstream_gaussian_beam(self):
        from test_gaussianbeam import TestGaussianBeamSource

        sim, monitor, _ = TestGaussianBeamSource().init_beam(
            -40, mp.GaussianBeam2DSource
        )
        self.addCleanup(sim.reset_meep)
        result = backend.prepare(sim, until_after_sources=50).run()
        sim.run(until_after_sources=50)
        self.assertEqual(int(result.steps), sim.timestep())
        reference = sim.get_dft_array(monitor, mp.Ez, 0)
        self.assertLess(
            np.linalg.norm(result.dft[0][0, 0] - reference),
            5e-5 * np.linalg.norm(reference),
        )

    def test_upstream_mirror_cavity(self):
        from test_holey_wvg_cavity import TestHoleyWvgCavity

        cavity = TestHoleyWvgCavity()
        cavity.setUp()
        monitor, stop = cavity.init_transmission()
        sim = cavity.sim
        self.addCleanup(sim.reset_meep)
        plan = backend.prepare(sim, steps=20000, until_after_sources=stop)
        result = plan.run()
        sim.run(until_after_sources=stop)
        self.assertTrue(result.converged)
        self.assertEqual(int(result.steps), sim.timestep())
        reference = np.array(mp.get_fluxes(monitor))
        self.assertLess(
            np.linalg.norm(result.flux[0] - reference), 3e-4 * np.linalg.norm(reference)
        )

    def test_upstream_bands(self):
        from test_holey_wvg_bands import TestHoleyWvgBands

        bands = TestHoleyWvgBands()
        bands.setUp()
        sim = bands.sim
        self.addCleanup(sim.reset_meep)
        sim.k_point = mp.Vector3(0.31)
        components = [mp.Hz, mp.Ex, mp.Ey]
        monitor = sim.add_dft_fields(
            components, [bands.fcen], center=mp.Vector3(), size=mp.Vector3(0.6, 4)
        )
        plan = backend.prepare(sim, steps=401)
        self.assertLess(plan.shape[1], 0.6 * sim.resolution * sim.cell_size.y)
        result = plan.run()
        sim.run(until=lambda s: s.timestep() >= plan.steps)
        for i, c in enumerate(components):
            reference = sim.get_dft_array(monitor, c, 0)
            self.assertGreater(np.linalg.norm(reference), 1e-6)
            np.testing.assert_allclose(
                result.dft[0][i, 0], reference, rtol=4e-4, atol=1e-6
            )

    def test_mirrors_3d(self):
        self.check_strip_3d(
            mp.Medium(index=2),
            courant=0.5,
            symmetries=[mp.Mirror(mp.Y, phase=-1), mp.Mirror(mp.Z)],
        )

    def test_upstream_bend(self):
        from test_bend_flux import TestBendFlux

        bend = TestBendFlux()
        bend.init()
        sim = bend.sim
        self.addCleanup(sim.reset_meep)
        plan = backend.prepare(sim, 6003)
        sim.run(until=lambda s: s.timestep() >= plan.steps)
        for monitor, actual in zip(sim.dft_objects, plan.run().flux, strict=True):
            reference = np.array(mp.get_fluxes(monitor))
            self.assertLess(
                np.linalg.norm(actual - reference), 2e-5 * np.linalg.norm(reference)
            )

    def test_upstream_ring(self):
        from test_dft_fields import TestDFTFields

        ring = TestDFTFields()
        sim = ring.init()
        self.addCleanup(sim.reset_meep)
        plane = mp.Volume(
            center=mp.Vector3(0.35 * ring.sxy), size=mp.Vector3(y=0.8 * ring.sxy)
        )
        monitor = sim.add_dft_fields([mp.Ez, mp.Hy], ring.fcen, 0, 1, where=plane)
        plan = backend.prepare(sim, 4000)
        sim.run(until=lambda s: s.timestep() >= plan.steps)
        actual = plan.run().dft[0]
        for i, c in enumerate((mp.Ez, mp.Hy)):
            np.testing.assert_allclose(
                actual[i, 0], sim.get_dft_array(monitor, c, 0), rtol=4e-4, atol=1e-6
            )


if __name__ == "__main__":
    if backend is not None:
        jax.config.update("jax_enable_x64", True)
    unittest.main()
