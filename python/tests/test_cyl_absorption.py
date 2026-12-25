import unittest

import numpy as np
from utils import ApproxComparisonTestCase

import meep as mp


class TestCylAbsorption(ApproxComparisonTestCase):
    """Conductivities and absorbing layers in cylindrical coordinates."""

    def _plane_wave(self, m, medium, boundary_layers):
        """A circularly polarized plane wave propagating in z.

        For m = ±1, Er = f(z,t) and Eφ = i m f(z,t), independent of r, is an
        exact solution (also of the discretized equations) far from the outer
        radius for any conductivities, as long as they depend only on z.
        """
        sim = mp.Simulation(
            resolution=10,
            cell_size=mp.Vector3(4, 0, 6),
            dimensions=mp.CYLINDRICAL,
            m=m,
            boundary_layers=boundary_layers,
            default_material=medium,
            force_complex_fields=True,
        )
        sim.init_sim()
        sim.fields.require_component(mp.Er)

        def pulse(p):
            return np.exp(-((p.z / 0.4) ** 2) + 2j * np.pi * 1.4 * p.z)

        sim.initialize_field(mp.Er, pulse)
        sim.initialize_field(mp.Ep, lambda p: 1j * m * pulse(p))
        sim.run(until=3)
        return sim

    def test_plane_wave_on_axis(self):
        lossy = mp.Medium(epsilon=2, D_conductivity=3, B_conductivity=2)
        cases = [
            ("lossless", mp.Medium(epsilon=2), []),
            ("D", mp.Medium(epsilon=2, D_conductivity=3), []),
            ("B", mp.Medium(epsilon=2, B_conductivity=3), []),
            ("both, z PML", lossy, [mp.PML(1, direction=mp.Z)]),
            ("both, r PML", lossy, [mp.PML(1, direction=mp.R)]),
            ("both, PML", lossy, [mp.PML(1)]),
            ("absorber", mp.Medium(epsilon=2), [mp.Absorber(1, direction=mp.Z)]),
        ]
        tol = 1e-3 if mp.is_single_precision() else 1e-5
        for m in (-1, 1):
            for label, medium, layers in cases:
                sim = self._plane_wave(m, medium, layers)
                for c in (mp.Ep, mp.Hr):
                    with self.subTest(m=m, case=label, component=mp.component_name(c)):
                        on_axis, off_axis = (
                            np.array(
                                [
                                    sim.get_field_point(c, mp.Vector3(r, 0, z))
                                    for z in np.arange(-2.8, 2.81, 0.1)
                                ]
                            )
                            for r in (0, 0.4)
                        )
                        self.assertGreater(np.max(np.abs(off_axis)), 0)
                        self.assertClose(off_axis, on_axis, epsilon=tol)

    def test_equal_conductivities_m0(self):
        """With the same D and B conductivity σ, fields only gain a factor exp(-σt).

        For m = 0, the fields on the axis also affect the fields elsewhere.
        """
        resolution = 20
        run_time = 1.0
        radii = np.arange(0, 0.6, 1 / resolution)

        def fields(sigma):
            sim = mp.Simulation(
                resolution=resolution,
                cell_size=mp.Vector3(1, 0, 0.5),
                dimensions=mp.CYLINDRICAL,
                m=0,
                k_point=mp.Vector3(),
                default_material=mp.Medium(D_conductivity=sigma, B_conductivity=sigma),
            )
            sim.init_sim()
            sim.fields.require_component(mp.Ez)
            sim.initialize_field(mp.Ez, lambda p: np.exp(-((p.x / 0.3) ** 2)))
            sim.run(until=run_time)
            return np.array(
                [sim.get_field_point(mp.Ez, mp.Vector3(r)).real for r in radii]
            )

        expected = fields(0) * np.exp(-run_time)
        # the difference is the error of the time discretization
        self.assertLess(
            np.max(np.abs(fields(1) - expected)), 5e-3 * np.max(np.abs(expected))
        )

    def test_absorber_flux(self):
        """The power radiated by a dipole must not depend on the boundary layers."""

        def radiated_power(boundary_layers, m, component):
            sim = mp.Simulation(
                resolution=20,
                cell_size=mp.Vector3(5, 0, 5),
                dimensions=mp.CYLINDRICAL,
                m=m,
                boundary_layers=boundary_layers,
                sources=[
                    mp.Source(
                        mp.GaussianSource(1, fwidth=0.1),
                        component=component,
                        center=mp.Vector3(0.075),
                    )
                ],
            )
            flux = sim.add_flux(
                1,
                0,
                1,
                mp.FluxRegion(center=mp.Vector3(2, 0, 1.5), size=mp.Vector3(4)),
                mp.FluxRegion(center=mp.Vector3(4), size=mp.Vector3(z=3)),
                mp.FluxRegion(
                    center=mp.Vector3(2, 0, -1.5), size=mp.Vector3(4), weight=-1
                ),
            )
            sim.run(until_after_sources=50)
            return mp.get_fluxes(flux)[0]

        for m, component in ((0, mp.Ez), (-1, mp.Er)):
            with self.subTest(m=m):
                self.assertClose(
                    radiated_power([mp.PML(1)], m, component),
                    radiated_power([mp.Absorber(1)], m, component),
                    epsilon=0.01,
                )


if __name__ == "__main__":
    unittest.main()
