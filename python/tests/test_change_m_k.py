import math
import unittest

import numpy as np

import meep as mp


class TestChangeMAndK(unittest.TestCase):
    """Changing m or k must give the same fields as if they had been set initially."""

    @staticmethod
    def _fields(sim, components, points):
        return np.array(
            [
                [complex(sim.get_field_point(c, p)) for p in points]
                for c in components
                if sim.fields.have_component(c)
            ]
        )

    def assert_same_fields(self, expected, actual):
        self.assertEqual(expected.shape, actual.shape)
        scale = np.max(np.abs(expected))
        self.assertGreater(scale, 0)
        tol = 1e-4 if mp.is_single_precision() else 1e-10
        np.testing.assert_allclose(actual, expected, rtol=0, atol=tol * scale)

    cyl_components = (mp.Er, mp.Ep, mp.Ez, mp.Hr, mp.Hp, mp.Hz)
    # some of the points are less than a pixel from r = 0, where the interpolation
    # needs the fields at -r
    cyl_points = [
        mp.Vector3(r, 0, z) for r in (0, 0.01, 0.03, 0.5, 1.1) for z in (-0.7, 0.4)
    ]

    def _cyl_sim(self, m, k_point=mp.Vector3(), **kwargs):
        return mp.Simulation(
            cell_size=mp.Vector3(2, 0, 2),
            dimensions=mp.CYLINDRICAL,
            m=m,
            resolution=12,
            k_point=k_point,
            boundary_layers=[mp.PML(0.5, direction=mp.R)],
            geometry=[
                mp.Block(
                    center=mp.Vector3(0.6),
                    size=mp.Vector3(1.2, mp.inf, 0.8),
                    material=mp.Medium(epsilon=2.3),
                )
            ],
            sources=[
                mp.Source(
                    mp.GaussianSource(1, fwidth=0.6),
                    component=mp.Er,
                    center=mp.Vector3(0.8, 0, 0.31),
                )
            ],
            **kwargs,
        )

    def _dft_near_axis(self, sim):
        dft = sim.add_dft_fields(
            [mp.Er, mp.Hp],
            1,
            0,
            1,
            center=mp.Vector3(0.5),
            size=mp.Vector3(1, 0, 1),
        )
        sim.run(until=6)
        return [sim.get_dft_array(dft, c, 0) for c in (mp.Er, mp.Hp)]

    def test_change_m(self):
        k = mp.Vector3(z=0.2)
        for m_old, m_new, k_point, force_complex in (
            (2, 1, k, False),
            (1, 2, k, False),
            (1, -1, k, False),
            (1, 0, k, False),
            (1, 0, mp.Vector3(), False),
            (1, 0, mp.Vector3(), True),
            (0, 1, mp.Vector3(), False),
            (0, 0, mp.Vector3(), False),
        ):
            with self.subTest(m_old=m_old, m_new=m_new, k=k_point, cplx=force_complex):
                kwargs = dict(k_point=k_point, force_complex_fields=force_complex)
                ref = self._cyl_sim(m_new, **kwargs)
                ref_dft = self._dft_near_axis(ref)

                sim = self._cyl_sim(m_old, **kwargs)
                sim.run(until=1)
                sim.change_m(m_new)
                sim.restart_fields()
                dft = self._dft_near_axis(sim)

                self.assertEqual(bool(ref.fields.is_real), bool(sim.fields.is_real))
                self.assert_same_fields(
                    self._fields(ref, self.cyl_components, self.cyl_points),
                    self._fields(sim, self.cyl_components, self.cyl_points),
                )
                for a, b in zip(ref_dft, dft):
                    self.assert_same_fields(a, b)

    def _k_sim(self, material, force_complex):
        # The current is real, so the imaginary part of the complex fields is zero.
        def current(t):
            return math.sin(6 * t) * math.exp(-((t - 2) ** 2))

        return mp.Simulation(
            cell_size=mp.Vector3(2, 3),
            resolution=12,
            k_point=mp.Vector3(),
            force_complex_fields=force_complex,
            boundary_layers=[mp.PML(0.5, direction=mp.Y)],
            geometry=[
                mp.Block(
                    center=mp.Vector3(0.2, 0.1),
                    size=mp.Vector3(0.9, 2.1),
                    material=material,
                )
            ],
            sources=[
                mp.Source(
                    mp.CustomSource(current, is_integrated=integrated),
                    component=c,
                    center=mp.Vector3(0.1, y),
                )
                for c, y, integrated in ((mp.Ez, -0.3, True), (mp.Hz, 0.4, False))
            ],
            num_chunks=max(3, mp.count_processors()),
        )

    def _materials(self):
        lorentzian = mp.LorentzianSusceptibility(frequency=1.1, gamma=0.02, sigma=0.8)
        gyrotropic = mp.GyrotropicLorentzianSusceptibility(
            frequency=1.1, gamma=0.02, sigma=0.3, bias=mp.Vector3(0.1, 0.2, 0.3)
        )
        yield "lorentzian", mp.Medium(
            epsilon=2, E_susceptibilities=[lorentzian], D_conductivity=0.1
        )
        yield "magnetic", mp.Medium(
            epsilon=2, mu=1.5, H_susceptibilities=[lorentzian], B_conductivity=0.1
        )
        yield "gyrotropic", mp.Medium(epsilon=2, E_susceptibilities=[gyrotropic])
        yield "multilevel", mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.MultilevelAtom(
                    sigma=1,
                    transitions=[
                        mp.Transition(
                            1,
                            2,
                            pumping_rate=0.05,
                            frequency=1.1,
                            gamma=0.1,
                            sigma_diag=mp.Vector3(1, 1, 1),
                        ),
                        mp.Transition(2, 1, transition_rate=0.01),
                    ],
                    initial_populations=[2],
                )
            ],
        )
        yield "nonlinear", mp.Medium(epsilon=2, chi3=0.1)

    k_components = (mp.Ex, mp.Ey, mp.Ez, mp.Hx, mp.Hy, mp.Hz)
    k_points = [mp.Vector3(x, y) for x in (-0.8, 0.15, 0.6) for y in (-0.9, 0.2, 1.3)]

    def test_change_k_point_keeps_fields(self):
        # start with real or with complex fields and change k during the simulation
        for name, material in self._materials():
            with self.subTest(material=name):
                results = []
                for force_complex in (False, True):
                    sim = self._k_sim(material, force_complex)
                    flux = sim.add_flux(
                        1,
                        0,
                        1,
                        mp.FluxRegion(center=mp.Vector3(y=0.8), size=mp.Vector3(2)),
                    )
                    sim.run(until=4)
                    self.assertEqual(bool(sim.fields.is_real), not force_complex)
                    sim.change_k_point(mp.Vector3(0.3))
                    self.assertFalse(sim.fields.is_real)
                    self.assertAlmostEqual(sim.meep_time(), 4, places=1)
                    sim.run(until=4)
                    fields = self._fields(sim, self.k_components, self.k_points)
                    self.assertGreater(np.max(np.abs(fields.imag)), 0)
                    results.append((fields, np.array(mp.get_fluxes(flux))))
                for complex_result, real_result in zip(results[1], results[0]):
                    self.assert_same_fields(complex_result, real_result)

    def test_real_and_complex_fields(self):
        # switching to complex fields and back does not change the real fields
        for name, material in self._materials():
            with self.subTest(material=name):
                results = []
                for switch in (False, True):
                    sim = self._k_sim(material, False)
                    for use_real in (False, True):
                        sim.run(until=3)
                        if switch:
                            sim.fields.use_real_fields(use_real)
                            self.assertEqual(bool(sim.fields.is_real), use_real)
                    sim.run(until=2)
                    results.append(self._fields(sim, self.k_components, self.k_points))
                self.assert_same_fields(*results)


if __name__ == "__main__":
    unittest.main()
