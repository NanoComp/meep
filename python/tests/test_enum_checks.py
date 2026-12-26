import unittest

import meep as mp


class TestEnumChecks(unittest.TestCase):
    """Out-of-range integers must not be cast to C++ enums (issue #3276)."""

    @classmethod
    def setUpClass(cls):
        cls.sim = mp.Simulation(cell_size=mp.Vector3(2, 2), resolution=10)
        cls.sim.init_sim()
        cls.fields = cls.sim.fields

    def test_set_boundary(self):
        # valid arguments, including the first and last enumerators (the last
        # boundary condition, None, is not accessible by name from Python)
        self.fields.set_boundary(mp.High, mp.X, mp.Periodic)
        self.fields.set_boundary(mp.Low, mp.P, mp.Magnetic + 1)
        self.fields.set_boundary(mp.Low, mp.P, mp.Periodic)

        for bad in (-1, 2, 2**31, 2**100):
            with self.assertRaisesRegex(ValueError, "boundary_side"):
                self.fields.set_boundary(bad, mp.X, mp.Metallic)
        for bad in (-1, mp.NO_DIRECTION + 1):
            with self.assertRaisesRegex(ValueError, "direction"):
                self.fields.set_boundary(mp.High, bad, mp.Metallic)
        for bad in (-1, 4):
            with self.assertRaisesRegex(ValueError, "boundary_condition"):
                self.fields.set_boundary(mp.High, mp.X, bad)

    def test_not_an_integer(self):
        for bad in (0.5, "High", None):
            with self.assertRaises(TypeError):
                self.fields.set_boundary(bad, mp.X, mp.Metallic)

    def test_component(self):
        for c in (mp.Ex, mp.NO_COMPONENT):
            mp.is_electric(c)
        for bad in (-1, mp.NO_COMPONENT + 1):
            with self.assertRaisesRegex(ValueError, "component"):
                mp.is_electric(bad)

    def test_derived_component(self):
        for c in (mp.Sx, mp.H_EnergyDensity):
            mp.is_poynting(c)
        for bad in (mp.Sx - 1, mp.H_EnergyDensity + 1):
            with self.assertRaisesRegex(ValueError, "derived_component"):
                mp.is_poynting(bad)

    def test_dimension(self):
        for dim in (mp.D1, mp.Dcyl):
            mp.number_of_directions(dim)
        for bad in (-1, mp.Dcyl + 1):
            with self.assertRaisesRegex(ValueError, "ndim"):
                mp.number_of_directions(bad)

    def test_access_mode(self):
        for bad in (-1, mp.h5file.WRITE + 1):
            with self.assertRaisesRegex(ValueError, "access_mode"):
                mp.h5file("unused.h5", bad)

    def test_component_lists(self):
        vol = mp.Volume(center=mp.Vector3(), size=mp.Vector3(1, 1))
        bad = mp.NO_COMPONENT + 1

        def func(r, *args):
            return 1.0

        with self.assertRaisesRegex(ValueError, "component"):
            self.fields.integrate([[mp.Ez, bad], func], vol.swigobj)
        with self.assertRaisesRegex(ValueError, "component"):
            self.fields.integrate2(
                self.fields, [[mp.Ez], [mp.Ez, bad], func], vol.swigobj
            )
        with self.assertRaisesRegex(ValueError, "component"):
            self.fields.add_dft_fields([mp.Ez, bad], vol.swigobj, 1.0, 1.0, 1)


if __name__ == "__main__":
    unittest.main()
