import os
import unittest

import numpy as np

import meep as mp

# Test that is_integrated=True source correctly generates planewaves
# for sources extending into the PML, as in this tutorial:
#      https://meep.readthedocs.io/en/latest/Perfectly_Matched_Layer/#planewave-sources-extending-into-pml
# Regression test for issue #2043.


class TestIntegratedSource(unittest.TestCase):
    def test_integrated_source(self):
        sources = [
            mp.Source(
                mp.ContinuousSource(1, is_integrated=True),
                center=mp.Vector3(-2),
                size=mp.Vector3(y=6),
                component=mp.Ez,
            )
        ]
        sim = mp.Simulation(
            resolution=20,
            cell_size=(6, 6),
            boundary_layers=[mp.PML(thickness=1)],
            sources=sources,
            k_point=mp.Vector3(),
        )
        sim.run(until=30)

        # field in mid-plane should be nearly constant,
        # so compute its normalized std. dev. and check << 1
        ez = sim.get_array(mp.Ez, center=mp.Vector3(2), size=mp.Vector3(y=6))
        std = np.std(ez) / np.sqrt(np.mean(ez**2))
        print("std = ", std)
        self.assertAlmostEqual(std, 0.0, places=4 if mp.is_single_precision() else 8)

    @unittest.skipIf(
        os.environ.get("MEEP_BACKEND") in ("cuda", "hip"),
        "the GPU backends subtract the sources only at owned points",
    )
    def test_independent_of_chunks(self):
        """
        In media where a component of E depends on other components of D (anisotropic or
        nonlinear), the fields next to a chunk boundary need the sources in the other chunk.
        """
        anisotropic = mp.Medium(
            epsilon_diag=mp.Vector3(2, 3, 2.5), epsilon_offdiag=mp.Vector3(0.6, 0, 0)
        )
        nonlinear = mp.Medium(epsilon=2, chi3=0.5)
        magnetic = mp.Medium(
            mu_diag=mp.Vector3(2, 3, 2.5), mu_offdiag=mp.Vector3(0.6, 0, 0)
        )
        points = [mp.Vector3(x, y) for x in (-0.9, 0.02, 0.4) for y in (-0.8, 0.1, 0.5)]

        def get_fields(material, num_chunks, component=mp.Ex, **kwargs):
            sim = mp.Simulation(
                cell_size=mp.Vector3(3, 3),
                resolution=10,
                num_chunks=num_chunks,
                geometry=[mp.Cylinder(radius=0.83, material=material)],
                sources=[
                    mp.Source(
                        mp.GaussianSource(1, fwidth=1, is_integrated=True),
                        component=component,
                        center=mp.Vector3(),
                        amplitude=5,
                        size=mp.Vector3(0, 3),
                    )
                ],
                **kwargs,
            )
            sim.run(until=4)
            components = (
                (mp.Hx, mp.Hy, mp.Ez)
                if mp.is_magnetic(component)
                else (mp.Ex, mp.Ey, mp.Hz)
            )
            fields = [[sim.get_field_point(c, p) for p in points] for c in components]
            # slices also use D and B at the not-owned points
            c = {mp.Ex: mp.Dx, mp.Ey: mp.Dy, mp.Hx: mp.Bx}[component]
            return fields, sim.get_array(c)

        n = mp.count_processors()
        mirror = {"component": mp.Ey, "symmetries": [mp.Mirror(mp.X)]}
        for name, material, kwargs in (
            ("anisotropic", anisotropic, {}),
            ("nonlinear", nonlinear, {}),
            ("Bloch", anisotropic, {"k_point": mp.Vector3(0.23, 0.11)}),
            ("PML", nonlinear, {"boundary_layers": [mp.PML(0.5)]}),
            ("mirror", nonlinear, mirror),
            ("magnetic", magnetic, {"component": mp.Hx}),
        ):
            with self.subTest(name):
                # with symmetry, compare with the same simulation without it
                no_symmetry = {k: v for k, v in kwargs.items() if k != "symmetries"}
                expected = get_fields(material, n, **no_symmetry)
                rtol = 1e-5 if mp.is_single_precision() else 1e-12
                for num_chunks in (n + 3, n + 6):
                    actual = get_fields(material, num_chunks, **kwargs)
                    for a, e in zip(actual, expected):
                        atol = rtol * np.max(np.abs(e))
                        np.testing.assert_allclose(a, e, rtol=0, atol=atol)


if __name__ == "__main__":
    unittest.main()
