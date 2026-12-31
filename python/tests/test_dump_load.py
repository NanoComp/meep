import os
import unittest

import h5py
import numpy as np
from utils import ApproxComparisonTestCase

import meep as mp


def _gv_signature(gv):
    """Everything about a grid_volume that a dump/load round trip must preserve."""
    dirs = (mp.X, mp.Y, mp.Z, mp.R, mp.P)
    return (
        int(gv.dim),
        gv.a,
        tuple(gv.num_direction(d) for d in dirs),
        tuple(gv.origin_in_direction(d) for d in dirs),
        int(gv.ntot()),
    )


def _structure_setup(dim):
    """Simulation parameters for the dump/load structure tests in 2d or 3d.

    Returns (common_kwargs, structure_kwargs, component, sample_point):
    common_kwargs are passed to both the reference and the restored
    simulation; structure_kwargs (geometry etc.) only to the reference
    simulation, since the restored one gets its structure from the dump.
    """
    if dim == 2:
        from meep.materials import Al

        one_by_one = mp.Vector3(1, 1, mp.inf)
        common = dict(
            resolution=50,
            cell_size=mp.Vector3(5, 5),
            boundary_layers=[mp.PML(0.5)],
            symmetries=[mp.Mirror(mp.Y)],
            sources=[
                mp.Source(
                    src=mp.GaussianSource(1, fwidth=0.2),
                    center=mp.Vector3(),
                    component=mp.Ez,
                )
            ],
        )
        structure = dict(
            geometry=[
                mp.Block(material=Al, center=mp.Vector3(), size=one_by_one),
                mp.Block(
                    material=mp.Medium(epsilon=13),
                    center=mp.Vector3(1),
                    size=one_by_one,
                ),
            ]
        )
        return common, structure, mp.Ez, mp.Vector3(0.12, -0.29)

    from meep.materials import aSi

    one_by_one_by_one = mp.Vector3(1, 1, 1)
    common = dict(
        resolution=15,
        cell_size=mp.Vector3(2.3, 2.1, 2.7),
        k_point=mp.Vector3(0.4, -1.3, 0.7),
        boundary_layers=[mp.Absorber(0.2)],
        sources=[
            mp.Source(
                src=mp.GaussianSource(2.5, fwidth=0.1),
                center=mp.Vector3(),
                component=mp.Hy,
            )
        ],
    )
    structure = dict(
        geometry=[
            mp.Block(
                material=mp.Medium(index=2.3),
                center=mp.Vector3(),
                size=one_by_one_by_one,
            ),
            mp.Block(material=aSi, center=mp.Vector3(1), size=one_by_one_by_one),
        ],
        default_material=mp.Medium(index=1.4),
    )
    return common, structure, mp.Hy, mp.Vector3(0.73, -0.33, 0.61)


def _default_chunk_layout(dim):
    if dim == 3 and mp.count_processors() == 2:
        return mp.BinaryPartition(data=[(mp.Z, 0), 0, 1])
    return None


class TestLoadDump(ApproxComparisonTestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp_dir = mp.make_output_directory()
        print(f"Saving temp files to dir: {cls.temp_dir}")
        # (dim, single_parallel_file) -> reference run of the structure tests
        cls._structure_refs = {}

    @classmethod
    def tearDownClass(cls):
        cls._structure_refs.clear()
        mp.delete_directory(cls.temp_dir)

    def _structure_reference(self, dim, single_parallel_file):
        """Runs the reference simulation and dumps its structure and chunk layout.

        The reference run does not depend on how the structure is later
        restored, so it is computed once per (dim, single_parallel_file) and
        shared by the plain, chunk-layout-file and chunk-layout-sim variants.

        Returns (sim1, ref_field_points, dump_dirname, chunk_layout_fname).
        """
        key = (dim, single_parallel_file)
        if key in self._structure_refs:
            return self._structure_refs[key]

        common, structure, component, sample_point = _structure_setup(dim)
        sim1 = mp.Simulation(
            chunk_layout=_default_chunk_layout(dim), **common, **structure
        )

        ref_field_points = []

        def get_ref_field_point(sim):
            p = sim.get_field_point(component, sample_point)
            ref_field_points.append(p.real)

        sim1.run(mp.at_every(5, get_ref_field_point), until=50)

        suffix = "single" if single_parallel_file else "sharded"
        dump_dirname = os.path.join(
            self.temp_dir, f"test_load_dump_structure_{dim}d_{suffix}"
        )
        sim1.dump(
            dump_dirname,
            dump_structure=True,
            dump_fields=False,
            single_parallel_file=single_parallel_file,
        )
        chunk_layout_fname = os.path.join(dump_dirname, "chunk_layout.h5")
        sim1.dump_chunk_layout(chunk_layout_fname)

        ref = (sim1, ref_field_points, dump_dirname, chunk_layout_fname)
        self._structure_refs[key] = ref
        return ref

    # Tests various combinations of dumping/loading structure and chunk layout.
    def _load_dump_structure(
        self, dim, chunk_file=False, chunk_sim=False, single_parallel_file=True
    ):
        (
            sim1,
            ref_field_points,
            dump_dirname,
            chunk_layout_fname,
        ) = self._structure_reference(dim, single_parallel_file)
        common, _, component, sample_point = _structure_setup(dim)

        chunk_layout = None
        if chunk_file:
            chunk_layout = chunk_layout_fname
        if chunk_sim:
            chunk_layout = sim1
        if chunk_layout is None:
            chunk_layout = _default_chunk_layout(dim)

        sim = mp.Simulation(chunk_layout=chunk_layout, **common)
        sim.load(
            dump_dirname,
            load_structure=True,
            load_fields=False,
            single_parallel_file=single_parallel_file,
        )
        field_points = []

        def get_field_point(sim):
            p = sim.get_field_point(component, sample_point)
            field_points.append(p.real)

        sim.run(mp.at_every(5, get_field_point), until=50)

        self.assertEqual(len(field_points), len(ref_field_points))
        for ref_pt, pt in zip(ref_field_points, field_points):
            self.assertAlmostEqual(ref_pt, pt)

    def test_load_dump_structure_2d(self):
        self._load_dump_structure(2)

    @unittest.skipIf(
        not mp.with_mpi() or mp.count_processors() < 2,
        "MPI specific test (requires mpirun with more than 1 process)",
    )
    def test_load_dump_structure_sharded_2d(self):
        self._load_dump_structure(2, single_parallel_file=False)

    def test_load_dump_chunk_layout_file_2d(self):
        self._load_dump_structure(2, chunk_file=True)

    def test_load_dump_chunk_layout_sim_2d(self):
        self._load_dump_structure(2, chunk_sim=True)

    # The dispersive material is in one corner, so with more than one process
    # some of them have no chunk that contains it.
    def test_load_dump_structure_sharded_dispersive_corner(self):
        common = dict(
            resolution=20,
            cell_size=mp.Vector3(4, 4),
            boundary_layers=[mp.PML(0.5)],
            sources=[
                mp.Source(
                    mp.GaussianSource(1, fwidth=0.5),
                    component=mp.Ez,
                    center=mp.Vector3(-0.5, -0.5),
                )
            ],
        )
        material = mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.1, gamma=1e-2, sigma=0.5)
            ],
        )
        block = mp.Block(
            center=mp.Vector3(-1.1, -1.1), size=mp.Vector3(0.6, 0.6), material=material
        )
        dump_dirname = os.path.join(self.temp_dir, "test_sharded_dispersive_corner")

        def run(sim):
            sim.run(until=20)
            return sim.get_array(component=mp.Ez, center=block.center, size=block.size)

        sim1 = mp.Simulation(geometry=[block], **common)
        sim1.init_sim()
        sim1.dump(dump_dirname, dump_fields=False, single_parallel_file=False)
        expected = run(sim1)
        self.assertGreater(np.max(np.abs(expected)), 0)

        sim2 = mp.Simulation(**common)
        sim2.load(dump_dirname, load_fields=False, single_parallel_file=False)
        self.assertClose(expected, run(sim2), epsilon=1e-6)

    def test_load_dump_structure_3d(self):
        self._load_dump_structure(3)

    @unittest.skipIf(
        not mp.with_mpi() or mp.count_processors() < 2,
        "MPI specific test (requires mpirun with more than 1 process)",
    )
    def test_load_dump_structure_sharded_3d(self):
        self._load_dump_structure(3, single_parallel_file=False)

    def test_load_dump_chunk_layout_file_3d(self):
        self._load_dump_structure(3, chunk_file=True)

    def test_load_dump_chunk_layout_sim_3d(self):
        self._load_dump_structure(3, chunk_sim=True)

    # Tests dumping/loading of fields and structure in 2d.
    def _load_dump_fields_2d(self, single_parallel_file=True):
        resolution = 50
        cell = mp.Vector3(5, 5)
        sources = mp.Source(
            src=mp.GaussianSource(1, fwidth=0.4), center=mp.Vector3(), component=mp.Ez
        )
        one_by_one = mp.Vector3(1, 1, mp.inf)
        geometry = [
            mp.Block(
                material=mp.Medium(index=3.2), center=mp.Vector3(), size=one_by_one
            ),
            mp.Block(
                material=mp.Medium(epsilon=13), center=mp.Vector3(1), size=one_by_one
            ),
        ]
        pml_layers = [mp.PML(0.5)]
        symmetries = [mp.Mirror(mp.Y)]

        sim1 = mp.Simulation(
            resolution=resolution,
            cell_size=cell,
            boundary_layers=pml_layers,
            geometry=geometry,
            symmetries=symmetries,
            sources=[sources],
        )

        mon_dft = sim1.add_dft_fields(
            [mp.Ez],
            1.1,
            0.1,
            3,
            center=mp.Vector3(1.2, 0.4),
            size=mp.Vector3(1.5, 0.3),
            yee_grid=True,
        )

        sample_point = mp.Vector3(0.12, -0.29)

        dump_dirname = os.path.join(self.temp_dir, "test_load_dump_fields")
        os.makedirs(dump_dirname, exist_ok=True)

        ref_field_points = {}

        def get_ref_field_point(sim):
            p = sim.get_field_point(mp.Ez, sample_point)
            ref_field_points[sim.meep_time()] = p.real

        # First run until t=15 and save structure/fields
        sim1.run(mp.at_every(1, get_ref_field_point), until=15)
        sim1.dump(
            dump_dirname,
            dump_structure=True,
            dump_fields=True,
            single_parallel_file=single_parallel_file,
        )

        # Then continue running another 5 until t=20
        sim1.run(mp.at_every(1, get_ref_field_point), until=5)
        sim1_mon_dft = sim1.get_dft_array(mon_dft, mp.Ez, 2)

        # Now create a new simulation and try restoring state.
        sim = mp.Simulation(
            resolution=resolution,
            cell_size=cell,
            boundary_layers=pml_layers,
            sources=[sources],
            symmetries=symmetries,
            chunk_layout=sim1,
        )
        # Just restore structure first.
        sim.load(
            dump_dirname,
            load_structure=True,
            load_fields=False,
            single_parallel_file=single_parallel_file,
        )
        field_points = {}

        mon_dft = sim.add_dft_fields(
            [mp.Ez],
            1.1,
            0.1,
            3,
            center=mp.Vector3(1.2, 0.4),
            size=mp.Vector3(1.5, 0.3),
            yee_grid=True,
        )

        def get_field_point(sim):
            p = sim.get_field_point(mp.Ez, sample_point)
            field_points[sim.meep_time()] = p.real

        # Now load the fields (at t=15) and then continue to t=20
        sim.load(
            dump_dirname,
            load_structure=False,
            load_fields=True,
            single_parallel_file=single_parallel_file,
        )
        sim.run(mp.at_every(1, get_field_point), until=5)

        for t, v in field_points.items():
            self.assertAlmostEqual(ref_field_points[t], v)

        sim_mon_dft = sim.get_dft_array(mon_dft, mp.Ez, 2)
        self.assertClose(sim1_mon_dft, sim_mon_dft)

    def test_load_dump_fields_2d(self):
        self._load_dump_fields_2d()

    @unittest.skipIf(
        not mp.with_mpi() or mp.count_processors() < 2,
        "MPI specific test (requires mpirun with more than 1 process)",
    )
    def test_load_dump_fields_sharded_2d(self):
        self._load_dump_fields_2d(single_parallel_file=False)

    # Tests dumping/loading of fields and structure in 3d.
    def _load_dump_fields_3d(self, single_parallel_file=True):
        resolution = 15
        cell = mp.Vector3(2.6, 2.2, 2.3)
        sources = mp.Source(
            src=mp.GaussianSource(1, fwidth=0.4), center=mp.Vector3(), component=mp.Hx
        )
        one_by_one_by_one = mp.Vector3(1, 1, 1)
        geometry = [
            mp.Block(
                material=mp.Medium(index=2.4),
                center=mp.Vector3(),
                size=one_by_one_by_one,
            ),
            mp.Block(
                material=mp.Medium(epsilon=7.9),
                center=mp.Vector3(1),
                size=one_by_one_by_one,
            ),
        ]
        pml_layers = [mp.PML(0.5)]
        symmetries = [mp.Mirror(mp.Y, phase=-1), mp.Mirror(mp.Z, phase=-1)]

        sim1 = mp.Simulation(
            resolution=resolution,
            cell_size=cell,
            boundary_layers=pml_layers,
            geometry=geometry,
            symmetries=symmetries,
            sources=[sources],
        )

        mon_dft = sim1.add_dft_fields(
            [mp.Hx],
            0.9,
            0.05,
            4,
            center=mp.Vector3(0.5, 0.4, 0.2),
            size=mp.Vector3(1.5, 0.3, 0.2),
            yee_grid=True,
        )

        sample_point = mp.Vector3(0.37, -0.42, 0.55)

        dump_dirname = os.path.join(self.temp_dir, "test_load_dump_fields")
        os.makedirs(dump_dirname, exist_ok=True)

        ref_field_points = {}

        def get_ref_field_point(sim):
            p = sim.get_field_point(mp.Hx, sample_point)
            ref_field_points[sim.meep_time()] = p.real

        # First run until t=15 and save structure/fields
        sim1.run(mp.at_every(1, get_ref_field_point), until=15)
        sim1.dump(
            dump_dirname,
            dump_structure=True,
            dump_fields=True,
            single_parallel_file=single_parallel_file,
        )

        # Then continue running another 5 until t=20
        sim1.run(mp.at_every(1, get_ref_field_point), until=5)
        sim1_mon_dft = sim1.get_dft_array(mon_dft, mp.Hx, 3)

        # Now create a new simulation and try restoring state.
        sim = mp.Simulation(
            resolution=resolution,
            cell_size=cell,
            boundary_layers=pml_layers,
            sources=[sources],
            symmetries=symmetries,
            chunk_layout=sim1,
        )
        # Just restore structure first.
        sim.load(
            dump_dirname,
            load_structure=True,
            load_fields=False,
            single_parallel_file=single_parallel_file,
        )
        field_points = {}

        mon_dft = sim.add_dft_fields(
            [mp.Hx],
            0.9,
            0.05,
            4,
            center=mp.Vector3(0.5, 0.4, 0.2),
            size=mp.Vector3(1.5, 0.3, 0.2),
            yee_grid=True,
        )

        def get_field_point(sim):
            p = sim.get_field_point(mp.Hx, sample_point)
            field_points[sim.meep_time()] = p.real

        # Now load the fields (at t=15) and then continue to t=20
        sim.load(
            dump_dirname,
            load_structure=False,
            load_fields=True,
            single_parallel_file=single_parallel_file,
        )
        sim.run(mp.at_every(1, get_field_point), until=5)

        for t, v in field_points.items():
            self.assertAlmostEqual(ref_field_points[t], v)

        sim_mon_dft = sim.get_dft_array(mon_dft, mp.Hx, 3)
        self.assertClose(sim1_mon_dft, sim_mon_dft)

    def test_load_dump_fields_3d(self):
        self._load_dump_fields_3d()

    @unittest.skipIf(
        not mp.with_mpi() or mp.count_processors() < 2,
        "MPI specific test (requires mpirun with more than 1 process)",
    )
    def test_load_dump_fields_sharded_3d(self):
        self._load_dump_fields_3d(single_parallel_file=False)

    # This assertRaisesRegex check does not play well with MPI due to the
    # underlying call to meep::abort
    @unittest.skipIf(mp.with_mpi(), "MPI specific test")
    def test_dump_fails_for_non_null_polarization_state(self):
        resolution = 50
        cell = mp.Vector3(5, 5)
        sources = mp.Source(
            src=mp.GaussianSource(1, fwidth=0.4), center=mp.Vector3(), component=mp.Ez
        )
        one_by_one = mp.Vector3(1, 1, mp.inf)
        from meep.materials import Al

        geometry = [
            mp.Block(material=Al, center=mp.Vector3(), size=one_by_one),
            mp.Block(
                material=mp.Medium(epsilon=13), center=mp.Vector3(1), size=one_by_one
            ),
        ]

        sim = mp.Simulation(
            resolution=resolution,
            cell_size=cell,
            boundary_layers=[],
            geometry=geometry,
            symmetries=[],
            sources=[sources],
        )

        dump_dirname = os.path.join(self.temp_dir, "test_load_dump_fields")
        os.makedirs(dump_dirname, exist_ok=True)

        sim.run(until=1)
        # NOTE: We do not yet support checkpoint/restore when there is a
        # non-null polarization_state
        with self.assertRaisesRegex(
            RuntimeError, "meep: non-null polarization_state in fields::dump"
        ):
            sim.dump(dump_dirname, dump_structure=True, dump_fields=True)

    def _init_gv_sim(self, resolution, cell_size, **kwargs):
        # A non-trivial geometry, so the dumped chi1inv arrays are not all empty.
        geometry = [
            mp.Block(
                material=mp.Medium(index=2.0),
                center=mp.Vector3(),
                size=mp.Vector3(1, 1, 1),
            )
        ]
        sim = mp.Simulation(
            resolution=resolution,
            cell_size=cell_size,
            geometry=geometry,
            **kwargs,
        )
        sim.init_sim()
        return sim

    def _gv_dump_dir(self, name):
        dirname = os.path.join(self.temp_dir, name)
        os.makedirs(dirname, exist_ok=True)
        return dirname

    # The cell is rounded to the nearest whole pixel when the grid_volume is
    # created (volone/voltwo/vol3d/volcyl in src/vec.cpp), so check that a
    # dump/load round trip lands on exactly the same grid at resolutions where
    # the cell is *not* an integer number of pixels.
    def test_dump_load_grid_volume_matches(self):
        cases = [
            ("1d", mp.Vector3(z=5), {"dimensions": 1}),
            ("2d", mp.Vector3(5, 5), {}),
            ("3d", mp.Vector3(2.3, 2.1, 2.7), {}),
            ("cylindrical", mp.Vector3(2.3, 0, 3.1), {"dimensions": mp.CYLINDRICAL}),
        ]
        dump_dirname = self._gv_dump_dir("test_dump_load_grid_volume")

        for label, cell, kwargs in cases:
            for resolution in [10, 13, 17.5, 21.3, 33]:
                with self.subTest(cell=label, resolution=resolution):
                    fname = os.path.join(dump_dirname, f"{label}-{resolution}.h5")
                    sim1 = self._init_gv_sim(resolution, cell, **kwargs)
                    sim1.dump_structure(fname)

                    sim2 = self._init_gv_sim(resolution, cell, **kwargs)
                    before_load = _gv_signature(sim2.structure.gv)
                    sim2.load_structure(fname)

                    self.assertEqual(_gv_signature(sim1.structure.gv), before_load)
                    self.assertEqual(before_load, _gv_signature(sim2.structure.gv))

    # meep::abort only raises (rather than calling MPI_Abort) on a single
    # process, so assertRaisesRegex cannot be used with more than one.
    @unittest.skipIf(mp.count_processors() > 1, "single-process test")
    def test_load_structure_resolution_mismatch(self):
        dump_dirname = self._gv_dump_dir("test_load_structure_mismatch")
        fname = os.path.join(dump_dirname, "resolution.h5")

        self._init_gv_sim(20, mp.Vector3(5, 5)).dump_structure(fname)

        sim = self._init_gv_sim(30, mp.Vector3(5, 5))
        with self.assertRaisesRegex(RuntimeError, "grid_volume mismatch"):
            sim.load_structure(fname)

    # A transposed cell has the same total number of pixels, so the array-size
    # checks in structure::load do not catch it; only the grid_volume recorded
    # in the dump file does.
    @unittest.skipIf(mp.count_processors() > 1, "single-process test")
    def test_load_structure_cell_size_mismatch(self):
        dump_dirname = self._gv_dump_dir("test_load_structure_mismatch")
        fname = os.path.join(dump_dirname, "cell_size.h5")

        self._init_gv_sim(50, mp.Vector3(5, 4)).dump_structure(fname)

        sim = self._init_gv_sim(50, mp.Vector3(4, 5))
        with self.assertRaisesRegex(RuntimeError, "grid_volume mismatch"):
            sim.load_structure(fname)

    # Dump files written before structure::dump recorded the grid_volume have no
    # gv_metadata dataset and must still load.
    def test_load_structure_without_gv_mismatch(self):
        dump_dirname = self._gv_dump_dir("test_load_structure_legacy")
        fname = os.path.join(dump_dirname, "legacy.h5")

        sim1 = self._init_gv_sim(20, mp.Vector3(5, 5))
        sim1.dump_structure(fname)
        if mp.am_master():
            with h5py.File(fname, "a") as f:
                del f["gv_metadata"]
        mp.all_wait()

        sim2 = self._init_gv_sim(20, mp.Vector3(5, 5))
        sim2.load_structure(fname)
        self.assertEqual(
            _gv_signature(sim1.structure.gv), _gv_signature(sim2.structure.gv)
        )

    # The data of every monitor must be restored: a flux monitor consists of
    # separate E and H monitors, and there can be several monitors in a chunk.
    def test_load_dump_fields_multiple_monitors(self):
        def make_sim():
            sim = mp.Simulation(
                resolution=12,
                cell_size=mp.Vector3(4, 4),
                boundary_layers=[mp.PML(0.7)],
                sources=[
                    mp.Source(
                        mp.GaussianSource(1, fwidth=0.5),
                        component=mp.Ez,
                        center=mp.Vector3(),
                    )
                ],
            )
            flux = [
                sim.add_flux(
                    1,
                    0.2,
                    nfreq,
                    mp.FluxRegion(center=mp.Vector3(x), size=mp.Vector3(0, 2)),
                )
                for x, nfreq in ((-0.7, 3), (0.9, 5))
            ]
            dft = sim.add_dft_fields(
                [mp.Ez, mp.Hy], 1, 0, 1, center=mp.Vector3(), size=mp.Vector3(1, 1)
            )
            return sim, flux, dft

        def results(sim, flux, dft):
            return [np.array(mp.get_fluxes(f)) for f in flux] + [
                sim.get_dft_array(dft, c, 0) for c in (mp.Ez, mp.Hy)
            ]

        fname = os.path.join(self._gv_dump_dir("test_load_dump_monitors"), "f.h5")
        sim1, flux1, dft1 = make_sim()
        sim1.run(until=8)
        sim1.dump_fields(fname)
        at_dump = results(sim1, flux1, dft1)
        sim1.run(until=10)
        at_end = results(sim1, flux1, dft1)

        sim2, flux2, dft2 = make_sim()
        sim2.init_sim()
        sim2.load_fields(fname)
        for expected, actual in zip(at_dump, results(sim2, flux2, dft2)):
            self.assertGreater(np.max(np.abs(expected)), 0)
            np.testing.assert_array_equal(actual, expected)
        sim2.run(until=10)
        for expected, actual in zip(at_end, results(sim2, flux2, dft2)):
            np.testing.assert_array_equal(actual, expected)

    # Single precision is exact only for integers up to 2^24, so storing the
    # number of grid points in it broke loading of larger grids (issue #3282).
    # Check the types rather than dump a grid of that size.
    def test_dump_double_precision(self):
        dump_dirname = self._gv_dump_dir("test_dump_double_precision")
        structure_fname = os.path.join(dump_dirname, "structure.h5")
        layout_fname = os.path.join(dump_dirname, "layout.h5")
        fields_fname = os.path.join(dump_dirname, "fields.h5")

        def init_sim(geometry):
            sim = mp.Simulation(
                resolution=10,
                cell_size=mp.Vector3(2, 2),
                geometry=geometry,
                sources=[
                    mp.Source(
                        mp.GaussianSource(1, fwidth=0.2),
                        component=mp.Ez,
                        center=mp.Vector3(),
                    )
                ],
            )
            sim.init_sim()
            return sim

        dispersive = mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.1, gamma=0.1, sigma=0.1)
            ],
        )
        sim = init_sim([mp.Block(size=mp.Vector3(1, 1, 1), material=dispersive)])
        sim.dump_structure(structure_fname)
        sim.dump_chunk_layout(layout_fname)

        # fields::dump does not support dispersive materials
        num_steps = 2**24 + 1
        sim = init_sim([])
        sim.fields.step()
        sim.fields.t = num_steps
        sim.fields.dump(fields_fname, True)

        for fname in (structure_fname, layout_fname, fields_fname):
            with h5py.File(fname, "r") as f:
                for name, dataset in f.items():
                    is_integer = name.startswith("num_") or name in (
                        "t",
                        "gv_nums",
                        "gv_owners",
                        "sigma_cd",
                    )
                    if is_integer or not mp.is_single_precision():
                        expected = np.float64
                    else:
                        expected = np.float32
                    with self.subTest(file=os.path.basename(fname), dataset=name):
                        self.assertGreaterEqual(
                            dataset.dtype.itemsize, np.dtype(expected).itemsize
                        )

        sim = init_sim([])
        sim.fields.load(fields_fname, True)
        self.assertEqual(sim.fields.t, num_steps)

    # Loading fields must give the same results no matter what the simulation
    # did before: it can be newly initialized, or already have been running,
    # in which case H and B are stored separately in the PML and the chunks
    # hold pointers to each other's fields.
    def _running_sim(self, dim, sources=None, **kwargs):
        cylindrical = dim == mp.CYLINDRICAL
        component = mp.Er if cylindrical else mp.Ez
        cell_size = {
            2: mp.Vector3(4, 4),
            3: mp.Vector3(2.4, 2.4, 2.4),
            mp.CYLINDRICAL: mp.Vector3(3, 0, 4),
        }[dim]
        if sources is None:
            sources = [
                mp.Source(
                    mp.GaussianSource(1, fwidth=0.5),
                    component=component,
                    center=mp.Vector3(0.9) if cylindrical else mp.Vector3(),
                )
            ]
        return mp.Simulation(
            resolution=12,
            cell_size=cell_size,
            dimensions=dim,
            m=1 if cylindrical else 0,
            boundary_layers=[mp.PML(0.6)],
            geometry=[
                mp.Block(
                    center=mp.Vector3(0.4),
                    size=mp.Vector3(1, 1, 1),
                    material=mp.Medium(epsilon=3, mu=2),
                )
            ],
            sources=sources,
            **kwargs,
        )

    def _field_arrays(self, sim):
        if sim.is_cylindrical:
            components = [mp.Er, mp.Ep, mp.Ez, mp.Hr, mp.Hp, mp.Hz, mp.Br]
        elif sim.cell_size.z:
            components = [mp.Ex, mp.Ey, mp.Ez, mp.Hx, mp.Hy, mp.Bx]
        else:
            components = [mp.Ez, mp.Hx, mp.Hy, mp.Bx]
        return [
            sim.get_array(
                component=c, center=mp.Vector3(), size=sim.cell_size, cmplx=True
            )
            for c in components
        ]

    def _assert_same_fields(self, expected, sim):
        for ref, actual in zip(expected, self._field_arrays(sim)):
            self.assertGreater(np.max(np.abs(ref)), 0)
            self.assertClose(ref, actual, epsilon=1e-6)

    def _fields_file(self, name):
        dump_dirname = self._gv_dump_dir("test_load_fields_running")
        return os.path.join(dump_dirname, f"{name}.h5")

    def test_load_fields_into_running_simulation(self):
        for dim in (2, 3, mp.CYLINDRICAL):
            fname = self._fields_file(f"fields-{dim}")
            sim1 = self._running_sim(dim)
            sim1.run(until=5)
            sim1.dump_fields(fname)
            at_dump = self._field_arrays(sim1)
            sim1.run(until=3)
            end_time = sim1.meep_time()
            at_end = self._field_arrays(sim1)

            for label, run_time in (("new", 0), ("earlier", 1), ("later", 7)):
                with self.subTest(dim=dim, load_into=label):
                    sim2 = self._running_sim(dim)
                    sim2.init_sim()
                    if run_time:
                        sim2.run(until=run_time)
                    sim2.load_fields(fname)
                    self._assert_same_fields(at_dump, sim2)
                    sim2.run(until=3)
                    self.assertAlmostEqual(sim2.meep_time(), end_time)
                    self._assert_same_fields(at_end, sim2)

            with self.subTest(dim=dim, load_into="itself"):
                sim1.load_fields(fname)
                self._assert_same_fields(at_dump, sim1)
                sim1.run(until=3)
                self._assert_same_fields(at_end, sim1)

    # Going back to a dump made before the first time step, when the auxiliary
    # fields had not been allocated yet.
    def test_load_initial_fields_into_running_simulation(self):
        fname = self._fields_file("initial")
        sim = self._running_sim(2)
        sim.init_sim()
        sim.dump_fields(fname)
        sim.run(until=5)
        expected = self._field_arrays(sim)
        sim.load_fields(fname)
        self.assertEqual(sim.meep_time(), 0)
        sim.run(until=5)
        self._assert_same_fields(expected, sim)

    # Fields that are missing from the dump are zero, whether they are the
    # imaginary parts or the components needed by another source.
    def test_load_fields_missing_components(self):
        fname = self._fields_file("missing")
        sim1 = self._running_sim(2)
        sim1.run(until=5)
        sim1.dump_fields(fname)
        at_dump = self._field_arrays(sim1)
        sim1.run(until=3)
        at_end = self._field_arrays(sim1)

        sim2 = self._running_sim(2, force_complex_fields=True)
        sim2.run(until=1)
        sim2.load_fields(fname)
        self._assert_same_fields(at_dump, sim2)  # also checks the imaginary parts

        hz_source = mp.Source(
            mp.GaussianSource(1, fwidth=0.5), component=mp.Hz, center=mp.Vector3(0.5)
        )
        sim3 = self._running_sim(2, sources=sim1.sources + [hz_source])
        sim3.run(until=1)
        sim3.load_fields(fname)
        hz = sim3.get_array(component=mp.Hz, center=mp.Vector3(), size=sim3.cell_size)
        self.assertEqual(np.max(np.abs(hz)), 0)
        sim3.run(until=3)
        # the Hz source does not couple to the Ez polarization
        self._assert_same_fields(at_end, sim3)
        hz = sim3.get_array(component=mp.Hz, center=mp.Vector3(), size=sim3.cell_size)
        self.assertGreater(np.max(np.abs(hz)), 0)

    # Data in a single file is ordered by process, so it was loaded into the
    # wrong chunks if the chunk layout file did not also restore the owners of
    # the chunks (issue #2628).
    def _chunk_layout_sim(self, chunk_layout=None):
        sim = mp.Simulation(
            resolution=10,
            cell_size=mp.Vector3(5, 4),
            boundary_layers=[mp.PML(0.7)],
            sources=[
                mp.Source(
                    mp.GaussianSource(1, fwidth=0.5),
                    component=mp.Ez,
                    center=mp.Vector3(-0.4, 0.3),
                )
            ],
            chunk_layout=chunk_layout,
        )
        # asymmetric, so that exchanging the data of two chunks matters
        side = mp.FluxRegion(center=mp.Vector3(1.2, 0.2), size=mp.Vector3(0, 2))
        top = mp.FluxRegion(center=mp.Vector3(0.1, 1), size=mp.Vector3(2.8, 0))
        flux = sim.add_flux(1, 0.2, 3, side, top)
        near2far = sim.add_near2far(
            1,
            0.2,
            3,
            *(mp.Near2FarRegion(center=r.center, size=r.size) for r in (side, top)),
        )
        force = sim.add_force(
            1,
            0.2,
            3,
            mp.ForceRegion(center=side.center, size=side.size, direction=mp.X),
        )
        sim.init_sim()
        return sim, flux, near2far, force

    def _monitor_results(self, sim, flux, near2far, force):
        return [
            np.array(mp.get_fluxes(flux)),
            np.array(sim.get_farfield(near2far, mp.Vector3(30, 20))),
            np.array(mp.get_forces(force)),
        ]

    def test_load_monitors_chunk_layout_file(self):
        dump_dirname = self._gv_dump_dir("test_load_monitors_chunk_layout_file")
        layout_fname = os.path.join(dump_dirname, "layout.h5")

        sim1, *monitors1 = self._chunk_layout_sim()
        sim1.use_output_directory(dump_dirname)
        sim1.run(until=12)
        sim1.dump_chunk_layout(layout_fname)
        sim1.save_flux("flux", monitors1[0])
        sim1.save_near2far("near2far", monitors1[1])
        sim1.save_force("force", monitors1[2])
        expected = self._monitor_results(sim1, *monitors1)

        sim2, *monitors2 = self._chunk_layout_sim(layout_fname)
        self.assertEqual(
            list(sim1.structure.get_chunk_owners()),
            list(sim2.structure.get_chunk_owners()),
        )
        sim2.use_output_directory(dump_dirname)
        sim2.load_flux("flux", monitors2[0])
        sim2.load_near2far("near2far", monitors2[1])
        sim2.load_force("force", monitors2[2])
        for ref, actual in zip(expected, self._monitor_results(sim2, *monitors2)):
            self.assertGreater(np.max(np.abs(ref)), 0)
            self.assertClose(ref, actual, epsilon=1e-5)

    # Files from older versions of Meep do not contain the owners, and those
    # from a run with another number of processes cannot be used as they are.
    def test_chunk_layout_file_without_owners(self):
        dump_dirname = self._gv_dump_dir("test_chunk_layout_without_owners")
        layout_fname = os.path.join(dump_dirname, "layout.h5")
        sim1 = self._chunk_layout_sim()[0]

        def remove_owners(f):
            del f["gv_owners"], f["num_processes"]

        def change_num_processes(f):
            f["num_processes"][0] += 1
            f["gv_owners"][:] = mp.count_processors()

        for change in (remove_owners, change_num_processes):
            with self.subTest(change=change.__name__):
                sim1.dump_chunk_layout(layout_fname)
                if mp.am_master():
                    with h5py.File(layout_fname, "r+") as f:
                        change(f)
                mp.all_wait()
                sim2 = self._chunk_layout_sim(layout_fname)[0]
                owners = list(sim2.structure.get_chunk_owners())
                self.assertEqual(len(owners), len(sim1.structure.get_chunk_owners()))
                self.assertEqual(
                    owners,
                    [
                        i * mp.count_processors() // len(owners)
                        for i in range(len(owners))
                    ],
                )


if __name__ == "__main__":
    unittest.main()
