import os
import unittest

import h5py
import numpy as np
from utils import ApproxComparisonTestCase

import meep as mp


class TestDFTFields(ApproxComparisonTestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp_dir = mp.make_output_directory()

    @classmethod
    def tearDownClass(cls):
        mp.delete_directory(cls.temp_dir)

    def init(self):
        resolution = 10
        n = 3.4
        w = 1.0
        r = 1.0
        pad = 4
        self.dpml = 2
        self.sxy = 2.0 * (r + w + pad + self.dpml)
        cell = mp.Vector3(self.sxy, self.sxy)
        pml_layers = [mp.PML(self.dpml)]

        geometry = [
            mp.Cylinder(r + w, material=mp.Medium(epsilon=n**2)),
            mp.Cylinder(r, material=mp.vacuum),
        ]

        self.fcen = 0.118
        self.df = 0.1

        src = mp.GaussianSource(self.fcen, fwidth=self.df)
        sources = [mp.Source(src=src, component=mp.Ez, center=mp.Vector3(r + 0.1))]

        return mp.Simulation(
            cell_size=cell,
            resolution=resolution,
            geometry=geometry,
            sources=sources,
            boundary_layers=pml_layers,
        )

    def test_use_centered_grid(self):
        sim = self.init()
        sim.init_sim()
        dft_fields = sim.add_dft_fields([mp.Ez], self.fcen, 0, 1, yee_grid=True)
        sim.run(until=100)

    def test_rotated_dft_array(self):
        # Separate off-center monitors expose the exchange of Hx and Hy
        # under Rotate4, both in the array dimensions and in the values.
        components = [mp.Ez, mp.Hx, mp.Hy]

        def fields(order, phase, symmetries=None):
            point = mp.Vector3(0.42, 0.29)
            sim = mp.Simulation(
                cell_size=mp.Vector3(4, 4, 3),
                resolution=8,
                boundary_layers=[mp.PML(0.5)],
                symmetries=symmetries,
                force_complex_fields=bool(phase.imag),
                sources=[
                    mp.Source(
                        mp.GaussianSource(0.77, fwidth=0.6, cutoff=2),
                        mp.Ez,
                        point.rotate(mp.Vector3(z=1), 2 * np.pi * j / order),
                        amplitude=phase**j,
                    )
                    for j in range(1 if symmetries else order)
                ],
            )
            self.addCleanup(sim.reset_meep)
            region = mp.Volume(center=mp.Vector3(-0.75), size=mp.Vector3(1, 2, 1))
            monitors = {
                c: sim.add_dft_fields([c], [0.77], where=region) for c in components
            }
            sim.run(until=8)
            return {c: sim.get_dft_array(monitors[c], c, 0) for c in components}

        tol = 1e-5 if mp.is_single_precision() else 1e-10
        for order, symmetries in [
            (2, [mp.Rotate2(mp.Z, phase=-1)]),
            (4, [mp.Rotate4(mp.Z, phase=1j), mp.Mirror(mp.Z, phase=-1)]),
        ]:
            phase = symmetries[0].phase
            full = fields(order, phase)
            reduced = fields(order, phase, symmetries)
            for c in components:
                with self.subTest(order=order, component=c):
                    self.assertEqual(reduced[c].shape, full[c].shape)
                    self.assertClose(reduced[c], full[c], epsilon=tol)

    def test_get_dft_array(self):
        sim = self.init()
        sim.init_sim()
        dft_fields = sim.add_dft_fields([mp.Ez], self.fcen, 0, 1)
        fr = mp.FluxRegion(
            mp.Vector3(), size=mp.Vector3(self.sxy, self.sxy), direction=mp.X
        )
        dft_flux = sim.add_flux(self.fcen, 0, 1, fr)

        # volumes with zero thickness in x and y directions to test collapsing
        # of empty dimensions in DFT array and HDF5 output routines
        thin_x_volume = mp.Volume(
            center=mp.Vector3(0.35 * self.sxy), size=mp.Vector3(y=0.8 * self.sxy)
        )
        thin_x_flux = sim.add_dft_fields([mp.Ez], self.fcen, 0, 1, where=thin_x_volume)
        thin_y_volume = mp.Volume(
            center=mp.Vector3(y=0.25 * self.sxy), size=mp.Vector3(x=self.sxy)
        )
        thin_y_flux = sim.add_flux(self.fcen, 0, 1, mp.FluxRegion(volume=thin_y_volume))

        sim.run(until_after_sources=100)

        # test proper collapsing of degenerate dimensions in HDF5 files and arrays
        thin_x_array = sim.get_dft_array(thin_x_flux, mp.Ez, 0)
        thin_y_array = sim.get_dft_array(thin_y_flux, mp.Ez, 0)
        np.testing.assert_equal(thin_x_array.ndim, 1)
        np.testing.assert_equal(thin_y_array.ndim, 1)

        sim.output_dft(thin_x_flux, os.path.join(self.temp_dir, "thin-x-flux"))
        sim.output_dft(thin_y_flux, os.path.join(self.temp_dir, "thin-y-flux"))

        with h5py.File(os.path.join(self.temp_dir, "thin-x-flux.h5"), "r") as thin_x:
            thin_x_h5 = mp.complexarray(thin_x["ez_0.r"][()], thin_x["ez_0.i"][()])

        with h5py.File(os.path.join(self.temp_dir, "thin-y-flux.h5"), "r") as thin_y:
            thin_y_h5 = mp.complexarray(thin_y["ez_0.r"][()], thin_y["ez_0.i"][()])

        tol = 1e-6
        self.assertClose(thin_x_array, thin_x_h5, epsilon=tol)
        self.assertClose(thin_y_array, thin_y_h5, epsilon=tol)

        # compare array data to HDF5 file content for fields and flux
        fields_arr = sim.get_dft_array(dft_fields, mp.Ez, 0)
        flux_arr = sim.get_dft_array(dft_flux, mp.Ez, 0)

        sim.output_dft(dft_fields, os.path.join(self.temp_dir, "dft-fields"))
        sim.output_dft(dft_flux, os.path.join(self.temp_dir, "dft-flux"))

        with (
            h5py.File(os.path.join(self.temp_dir, "dft-fields.h5"), "r") as fields,
            h5py.File(os.path.join(self.temp_dir, "dft-flux.h5"), "r") as flux,
        ):
            exp_fields = mp.complexarray(fields["ez_0.r"][()], fields["ez_0.i"][()])
            exp_flux = mp.complexarray(flux["ez_0.r"][()], flux["ez_0.i"][()])

        tol = 1e-6
        self.assertClose(exp_fields, fields_arr, epsilon=tol)
        self.assertClose(exp_flux, flux_arr, epsilon=tol)

    def test_decimated_dft_fields_are_almost_equal_to_undecimated_fields(self):
        sim = self.init()
        sim.init_sim()
        undecimated_field = sim.add_dft_fields(
            [mp.Ez], self.fcen, 0, 1, decimation_factor=1
        )
        decimated_field = sim.add_dft_fields(
            [mp.Ez], self.fcen, 0, 1, decimation_factor=4
        )

        sim.run(until_after_sources=100)

        expected_dft = sim.get_dft_array(undecimated_field, mp.Ez, 0)
        actual_dft = sim.get_dft_array(decimated_field, mp.Ez, 0)
        self.assertClose(expected_dft, actual_dft, epsilon=1e-3)

    def test_get_array_slice_dimensions_yee_grid(self):
        """The component argument must predict the shape of Yee-grid DFT data."""
        sim = self.init()
        sim.init_sim()
        # TM components only: the source is Ez, so TE fields are never allocated.
        comps = [mp.Ez, mp.Hx, mp.Hy]
        # These two lines are placed so that some components' Yee sublattices
        # hold one fewer point than the centered grid; a generic placement
        # would make every shape coincide and the test would prove nothing.
        regions = {
            "normal y": (mp.Vector3(0, 0.37), mp.Vector3(2, 0)),
            "normal x": (mp.Vector3(-1.1, 0), mp.Vector3(0, 2)),
            "box": (mp.Vector3(0.23, -0.11), mp.Vector3(3, 2)),
        }
        monitors = {}
        for name, (center, size) in regions.items():
            monitors[name] = (
                sim.add_dft_fields(comps, self.fcen, 0, 1, center=center, size=size),
                sim.add_dft_fields(
                    comps, self.fcen, 0, 1, center=center, size=size, yee_grid=True
                ),
                # near2far monitors always store their fields on the Yee grid
                (
                    sim.add_near2far(
                        self.fcen, 0, 1, mp.Near2FarRegion(center=center, size=size)
                    )
                    if name != "box"
                    else None
                ),
            )
        sim.run(until=5)

        for name, (center, size) in regions.items():
            centered, yee, n2f = monitors[name]
            default = sim.get_array_slice_dimensions(center=center, size=size)
            per_comp = {}
            for c in comps:
                with self.subTest(region=name, component=c):
                    dims = sim.get_array_slice_dimensions(c, center=center, size=size)
                    per_comp[c] = dims.dim_sizes
                    self.assertEqual(
                        dims.dim_sizes, np.shape(sim.get_dft_array(yee, c, 0))
                    )
                    self.assertEqual(
                        default.dim_sizes, np.shape(sim.get_dft_array(centered, c, 0))
                    )
                    if n2f is not None:
                        n2f_shape = np.shape(sim.get_dft_array(n2f, c, 0))
                        if n2f_shape:  # () means the component is not stored
                            self.assertEqual(dims.dim_sizes, n2f_shape)
            if name != "box":
                self.assertTrue(
                    any(d != default.dim_sizes for d in per_comp.values()),
                    f"region {name!r} no longer distinguishes the Yee grid",
                )

    def test_get_dft_array_bad_num_freqs(self):
        # An out-of-range index used to reach meep::abort inside the chunk loop,
        # which under MPI only fires on the ranks owning a matching chunk.
        sim = self.init()
        sim.init_sim()
        dft_fields = sim.add_dft_fields([mp.Ez], self.fcen, 0, 3)
        sim.run(until_after_sources=10)

        sim.get_dft_array(dft_fields, mp.Ez, 2)  # in range, no raise
        for bad in (-1, 3, None, 1.5):
            with self.assertRaises(ValueError):
                sim.get_dft_array(dft_fields, mp.Ez, bad)

    def test_get_dft_array_bad_args(self):
        sim = self.init()
        sim.init_sim()
        dft_fields = sim.add_dft_fields([mp.Ez], self.fcen, 0, 3)
        sim.run(until_after_sources=10)

        with self.assertRaises(ValueError):
            sim.get_dft_array(dft_fields, component=-3, num_freq=0)
        with self.assertRaises(ValueError):
            sim.get_dft_array(dft_obj=None, component=mp.Ez, num_freq=0)

    def test_get_dft_array_before_run(self):
        # DftObj.swigobj is created lazily; get_dft_array used to report
        # "Invalid type of dft object: None" rather than initializing it.
        sim = self.init()
        sim.init_sim()
        dft_fields = sim.add_dft_fields([mp.Ez], self.fcen, 0, 1)
        arr = sim.get_dft_array(dft_fields, mp.Ez, 0)
        self.assertEqual(np.count_nonzero(arr), 0)

    def test_get_dft_array_energy(self):
        # add_energy monitors used to fall through to "Invalid type of dft
        # object" because no C++ get_dft_array overload existed for them.
        sim = self.init()
        sim.init_sim()
        # add_energy needs a region with a well-defined normal direction
        where = mp.Volume(center=mp.Vector3(), size=mp.Vector3(0.5 * self.sxy, 0))
        dft_energy = sim.add_energy(self.fcen, 0, 1, mp.EnergyRegion(volume=where))
        dft_fields = sim.add_dft_fields([mp.Ez], self.fcen, 0, 1, where=where)
        sim.run(until_after_sources=50)

        energy_ez = sim.get_dft_array(dft_energy, mp.Ez, 0)
        fields_ez = sim.get_dft_array(dft_fields, mp.Ez, 0)
        self.assertEqual(energy_ez.shape, fields_ez.shape)
        self.assertGreater(np.count_nonzero(energy_ez), 0)


if __name__ == "__main__":
    unittest.main()
