"""Tests for the CUDA backend: GPU timesteps must match the CPU.

Skipped unless the "cuda" backend is registered (configure --with-cuda) and a GPU is visible;
in a HIP build (configure --with-hip) the backend is "hip".
Every supported configuration is run on the CPU and with backend="cuda" and compared: in double
precision, fields after the run to 1e-10 of their maximum and fluxes and DFT fields to 1e-9 (the
GPU kernels round like the host code, so the results are normally identical, and
MEEP_CUDA_BITWISE=1 requires that), and in single precision all results to 1e-5.  Configurations
that the backend does not run yet must fall back to host steps, and abort with
allow_cpu_fallback=False.

MEEP_CUDA_TEST_BACKEND=cuda-single (or hip-single) runs the tests with that backend
(single-precision fields on the GPU), with the tolerances of a single-precision build.

Under MPI (mpirun -np P, all processes on one GPU or one GPU each) the same tests run with the
chunks spread over the processes, and test_process_layouts checks that a fixed chunk layout
gives bitwise identical fields and DFT arrays with its chunks on 1, 2 or 3 processes.
"""

import gc
import os
import unittest

import numpy as np
import meep as mp


def _available(backend):
    try:
        sim = mp.Simulation(cell_size=mp.Vector3(1, 1), resolution=4, backend=backend)
        sim.init_sim()
        # (in a single-precision build, "cuda-single" is "cuda")
        return sim.fields.backend_name() in (backend, backend.replace("-single", ""))
    except Exception:  # not registered (ValueError), or no usable GPU
        return False


# the backend tested: "cuda" or "cuda-single", or in a HIP build "hip" or "hip-single"
BACKEND = os.environ.get("MEEP_CUDA_TEST_BACKEND")
if not BACKEND:
    BACKEND = "hip" if _available("hip") else "cuda"
CUDA = _available(BACKEND)
SINGLE_PROCESS = mp.count_processors() == 1
# single-precision fields: a single-precision build, or the cuda-single backend
SINGLE_PRECISION = mp.is_single_precision() or BACKEND.endswith("-single")
# MEEP_CUDA_BITWISE=1: require results identical to the CPU (double precision, kernels built
# without FMA contraction, which is the default)
BITWISE = os.environ.get("MEEP_CUDA_BITWISE") == "1" and not SINGLE_PRECISION
# single precision: the GPU kernels evaluate some terms in single precision that the CPU
# evaluates in double, so results differ in rounding (by up to about 4e-7 of their maximum in
# these tests)
TOL_SINGLE = 1e-5


def _tolerance(key, backend=BACKEND):
    """Largest relative difference from the CPU accepted for result `key` of `backend`."""
    single = mp.is_single_precision() or backend.endswith("-single")
    if single:
        return TOL_SINGLE
    if os.environ.get("MEEP_CUDA_BITWISE") == "1":
        return 0.0
    return 1e-9 if key in ("flux", "dft Ez", "dft Hy") else 1e-10


def _sources(dim, kind, integrated, amplitude=1.0):
    gauss = dict(frequency=1.0, fwidth=0.5, is_integrated=integrated)
    if kind == "point":
        return [
            mp.Source(
                mp.GaussianSource(**gauss),
                mp.Ez,
                mp.Vector3(-0.8, 0.3),
                amplitude=amplitude,
            ),
            mp.Source(
                mp.GaussianSource(1.2, fwidth=0.6),
                mp.Hz,
                mp.Vector3(0.5, -0.6),
                amplitude=amplitude,
            ),
        ]
    size = mp.Vector3(0, 1.6, 0 if dim == 2 else 1)
    if kind == "volume":
        return [
            mp.Source(
                mp.GaussianSource(**gauss),
                mp.Ey,
                mp.Vector3(-1.2),
                size=size,
                amp_func=lambda p: 1 + 0.5 * p.y,
            )
        ]
    # a TE and a TM source, for the mirror-symmetric cases (sources even in y)
    return [
        mp.Source(mp.GaussianSource(**gauss), mp.Ez, mp.Vector3(-1.2), size=size),
        mp.Source(
            mp.GaussianSource(1.1, fwidth=0.5), mp.Hz, mp.Vector3(0.7), size=size
        ),
    ]


def _gyrotropic(model, bias=mp.Vector3(0.2, 0.3, 0.6)):
    if model == "lorentzian":
        return mp.GyrotropicLorentzianSusceptibility(
            frequency=1.1, gamma=0.08, sigma=0.5, bias=bias
        )
    if model == "drude":
        return mp.GyrotropicDrudeSusceptibility(
            frequency=1.0, gamma=0.1, sigma=0.4, bias=bias
        )
    return mp.GyrotropicSaturatedSusceptibility(
        frequency=1.0, gamma=0.1, sigma=0.4, alpha=0.2, bias=bias
    )


def _multilevel_atom(levels=3):
    """Two optical transitions, pumping and decay between `levels` levels."""
    sigma = mp.Vector3(0.5, 0.5, 0.5)
    return mp.MultilevelAtom(
        sigma=1,
        transitions=[
            mp.Transition(
                1, 2, pumping_rate=0.05, frequency=1.0, gamma=0.1, sigma_diag=sigma
            ),
            mp.Transition(1, 3, frequency=0.8, gamma=0.05, sigma_diag=0.6 * sigma),
            mp.Transition(2, 1, transition_rate=0.02),
            mp.Transition(levels, 1, transition_rate=0.01),
        ],
        initial_populations=[0.3, 0.1, 0.05] + [0.0] * (levels - 3),
    )


def _simulation(
    backend,
    dim=2,
    real=True,
    pml=True,
    material="dielectric",
    sources="point",
    integrated=False,
    k_point=False,
    symmetry=None,
    chunks=1,
    amplitude=1.0,
    **kwargs,
):
    cell = mp.Vector3(5, 4) if dim == 2 else mp.Vector3(3, 2.6, 2.2)
    media = {
        "dielectric": mp.Medium(epsilon=4),
        "conductor": mp.Medium(epsilon=3, D_conductivity=0.6, B_conductivity=0.2),
        "anisotropic": mp.Medium(
            epsilon_diag=mp.Vector3(2, 3, 4), epsilon_offdiag=mp.Vector3(0.4, 0.2, 0.3)
        ),
        "magnetic": mp.Medium(epsilon=2, mu=1.5),
        "lorentzian": mp.Medium(
            epsilon=2.2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.1, gamma=0.08, sigma=0.6),
                mp.LorentzianSusceptibility(frequency=0.5, gamma=0.03, sigma=0.3),
                mp.DrudeSusceptibility(frequency=0.9, gamma=0.1, sigma=0.4),
            ],
        ),
        "anisotropic lorentzian": mp.Medium(
            epsilon_diag=mp.Vector3(2, 2.5, 3),
            E_susceptibilities=[
                mp.LorentzianSusceptibility(
                    frequency=1.0,
                    gamma=0.05,
                    sigma_diag=mp.Vector3(0.5, 0.4, 0.3),
                    sigma_offdiag=mp.Vector3(0.1, 0.05, 0.08),
                ),
                mp.DrudeSusceptibility(
                    frequency=0.8, gamma=0.1, sigma_diag=mp.Vector3(0.2, 0.3, 0.4)
                ),
            ],
        ),
        "kerr": mp.Medium(epsilon=2.5, chi3=0.05, chi2=0.02),
        "kerr anisotropic": mp.Medium(
            epsilon_diag=mp.Vector3(2, 3, 4),
            epsilon_offdiag=mp.Vector3(0.4, 0.2, 0.3),
            chi3=0.05,
        ),
        "kerr magnetic": mp.Medium(
            epsilon=2, mu=1.3, E_chi3=0.03, H_chi3=0.04, H_chi2=0.01
        ),
        "magnetic lorentzian": mp.Medium(
            epsilon=2,
            mu=1.2,
            H_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=0.9, gamma=0.05, sigma=0.3)
            ],
        ),
        "gyrotropic": mp.Medium(
            epsilon=2, E_susceptibilities=[_gyrotropic("lorentzian")]
        ),
        "gyrotropic drude": mp.Medium(
            epsilon=2, E_susceptibilities=[_gyrotropic("drude")]
        ),
        "gyrotropic saturated": mp.Medium(
            epsilon=2, E_susceptibilities=[_gyrotropic("saturated")]
        ),
        "gyrotropic lorentzian": mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=0.7, gamma=0.05, sigma=0.3),
                _gyrotropic("lorentzian"),
            ],
        ),
        "multilevel": mp.Medium(epsilon=2, E_susceptibilities=[_multilevel_atom()]),
        "metal": mp.metal,
    }
    size = mp.Vector3(1.5, 1, mp.inf if dim == 2 else 0.8)
    center = mp.Vector3(0.3) if symmetry else mp.Vector3(0.3, 0.2)
    return mp.Simulation(
        cell_size=cell,
        resolution=12,
        geometry=[mp.Block(size, center=center, material=media[material])],
        sources=_sources(dim, sources, integrated, amplitude),
        boundary_layers=[mp.PML(0.6)] if pml else [],
        k_point=k_point,
        force_complex_fields=not real,
        symmetries=[mp.Mirror(mp.Y)] if symmetry else [],
        split_chunks_evenly=True,
        num_chunks=chunks,
        backend=backend,
        **kwargs,
    )


def _run(backend, until=6, **kwargs):
    sim = _simulation(backend, **kwargs)
    dim = kwargs.get("dim", 2)
    flux = sim.add_flux(
        1.0,
        0.6,
        4,
        mp.FluxRegion(
            center=mp.Vector3(1.6), size=mp.Vector3(0, 2, 0 if dim == 2 else 1)
        ),
    )
    dft = sim.add_dft_fields(
        [mp.Ez, mp.Hy], 1.0, 0.4, 3, center=mp.Vector3(), size=mp.Vector3(1.5, 1.5, 0)
    )
    probes = []

    def probe(s):
        for c in (mp.Ez, mp.Hz):
            probes.append(s.get_field_point(c, mp.Vector3(0.9, 0.4)))

    sim.run(mp.at_every(1, probe), until=until)
    cmplx = not kwargs.get("real", True)
    res = {
        mp.component_name(c): sim.get_array(component=c, cmplx=cmplx)
        for c in (mp.Ex, mp.Ey, mp.Ez, mp.Hx, mp.Hy, mp.Hz)
    }
    res["flux"] = np.array(mp.get_fluxes(flux))
    res["dft Ez"] = sim.get_dft_array(dft, mp.Ez, 1)
    res["dft Hy"] = sim.get_dft_array(dft, mp.Hy, 2)
    res["probes"] = np.array(probes)
    return sim, res


def _relerr(ref, res, scale=0.0):
    """max |ref - res| relative to max |ref|, or to scale if larger"""
    ref, res = np.asarray(ref), np.asarray(res)
    scale = max(scale, np.max(np.abs(ref)) if ref.size else 0.0)
    diff = np.max(np.abs(ref - res)) if ref.size else 0.0
    return diff / scale if scale > 0 else diff


def _scales(ref, backend=BACKEND):
    """With single-precision fields, the error of a result that is zero up to rounding (a field
    component that the source does not excite, a DFT that vanishes by symmetry) is relative to
    the largest result of its kind (fields and probes, DFT fields, or fluxes), or to the largest
    field if all results of its kind are zero up to rounding.  (Otherwise the rounding noise of
    the double-precision reference is compared with the noise of single precision.)"""
    if not (mp.is_single_precision() or backend.endswith("-single")):
        return {key: 0.0 for key in ref}

    def kind(key):
        return "dft" if key.startswith("dft") else "flux" if key == "flux" else "fields"

    largest = {}
    for key in ref:
        a = np.asarray(ref[key])
        largest[kind(key)] = max(
            largest.get(kind(key), 0.0), np.max(np.abs(a)) if a.size else 0.0
        )
    fields = largest.get("fields", 0.0)
    for k in largest:
        if largest[k] < 1e-10 * fields:
            largest[k] = fields
    return {key: largest[kind(key)] for key in ref}


def _run_simulation(backend, until=5, flux=None, probe=(mp.Ex, mp.Vector3()), **kwargs):
    """Runs mp.Simulation(**kwargs) and returns its fields, flux spectrum and probe values."""
    sim = mp.Simulation(backend=backend, **kwargs)
    monitor = sim.add_flux(1.0, 0.6, 4, flux) if flux else None
    probes = []
    sim.run(
        mp.at_every(1, lambda s: probes.append(s.get_field_point(*probe))), until=until
    )
    res = {"probes": np.array(probes)}
    for c in (mp.Ex, mp.Ey, mp.Er, mp.Ep, mp.Ez, mp.Hx, mp.Hy, mp.Hr, mp.Hp, mp.Hz):
        if sim.fields.gv.has_field(c):
            res[mp.component_name(c)] = sim.get_array(component=c, cmplx=True)
    if monitor:
        res["flux"] = np.array(mp.get_fluxes(monitor))
    return sim, res


def _layout(procs):
    """A fixed partition of the cells of _simulation into 6 chunks (3 along x, then 2 along y),
    chunk k on process procs[k % len(procs)]."""
    p = [procs[k % len(procs)] for k in range(6)]
    return mp.BinaryPartition(
        data=[
            (mp.X, -0.8),
            [(mp.Y, 0.3), p[0], p[1]],
            [(mp.X, 0.9), [(mp.Y, -0.4), p[2], p[3]], [(mp.Y, 0.5), p[4], p[5]]],
        ]
    )


@unittest.skipUnless(CUDA, f"the {BACKEND} backend is not available")
class TestCudaBackend(unittest.TestCase):
    def setUp(self):
        keys = ("MEEP_BACKEND", "MEEP_ALLOW_CPU_FALLBACK", "MEEP_BACKEND_END_SYNC")
        self.saved = {k: os.environ.get(k) for k in keys}
        for k in keys:
            os.environ.pop(k, None)

    def tearDown(self):
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    def check_parity(self, **kwargs):
        _, ref = _run("cpu", **kwargs)
        sim, res = _run(BACKEND, **kwargs)
        stats = sim.fields.backend_stats
        self.assertGreater(stats.backend_steps, 0, kwargs)
        self.assertEqual(stats.fallback_steps, 0, kwargs)
        self.assertGreater(np.max(np.abs(ref["probes"])), 0)
        scales = _scales(ref)
        for key in ref:
            self.assertLessEqual(
                _relerr(ref[key], res[key], scales[key]),
                _tolerance(key),
                f"{key} {kwargs}",
            )

    def test_2d(self):
        for real in (True, False):
            self.check_parity(real=real)
            self.check_parity(real=real, pml=False)

    def test_3d(self):
        self.check_parity(dim=3)
        self.check_parity(dim=3, real=False, chunks=2)

    def test_materials(self):
        for material in ("conductor", "anisotropic", "magnetic"):
            self.check_parity(material=material)
            self.check_parity(material=material, dim=3)

    def test_nonlinear(self):
        """chi2 and chi3, with diagonal and off-diagonal chi1inv, and a nonlinear mu."""
        # a strong source, so that the nonlinear terms matter
        for material in ("kerr", "kerr anisotropic", "kerr magnetic"):
            self.check_parity(material=material, amplitude=40)
            self.check_parity(material=material, dim=3, real=False, amplitude=40)
        self.check_parity(material="kerr", pml=False, chunks=3, amplitude=40)

    def test_dispersive(self):
        """Lorentzian and Drude polarizations, several per material, anisotropic and magnetic."""
        for material in ("lorentzian", "anisotropic lorentzian", "magnetic lorentzian"):
            self.check_parity(material=material)
            self.check_parity(material=material, dim=3, real=False, chunks=3)
        self.check_parity(
            material="anisotropic lorentzian", k_point=mp.Vector3(0.2, 0.3), chunks=2
        )

    def test_gyrotropic(self):
        """Gyrotropic polarizations of the three models, beside a Lorentzian one, in 1d, 2d
        and 3d."""
        for material in ("gyrotropic", "gyrotropic drude", "gyrotropic saturated"):
            self.check_parity(material=material, dim=3, real=False)
        self.check_parity(material="gyrotropic lorentzian", dim=3, chunks=3)
        self.check_parity(material="gyrotropic", real=False)
        self.check_simulation_parity(  # as in test_faraday_rotation.py
            cell_size=mp.Vector3(0, 0, 8),
            dimensions=1,
            resolution=20,
            boundary_layers=[mp.PML(1)],
            default_material=mp.Medium(
                epsilon=2,
                E_susceptibilities=[_gyrotropic("lorentzian", mp.Vector3(0, 0, 0.8))],
            ),
            sources=[
                mp.Source(mp.GaussianSource(1, fwidth=0.5), mp.Ex, mp.Vector3(z=-2))
            ],
            force_complex_fields=True,
        )

    def test_multilevel(self):
        """Multilevel atoms (populations, two optical transitions), in 1d, 2d and 3d."""
        self.check_parity(material="multilevel", real=False)
        self.check_parity(material="multilevel", dim=3, chunks=3)
        self.check_simulation_parity(  # as in test_multilevel_atom.py
            cell_size=mp.Vector3(0, 0, 6),
            dimensions=1,
            resolution=30,
            boundary_layers=[mp.PML(1)],
            geometry=[
                mp.Block(
                    mp.Vector3(mp.inf, mp.inf, 2),
                    material=mp.Medium(
                        index=1.5, E_susceptibilities=[_multilevel_atom()]
                    ),
                )
            ],
            sources=[
                mp.Source(mp.GaussianSource(1, fwidth=0.5), mp.Ex, mp.Vector3(z=-0.5))
            ],
        )

    def test_sources(self):
        for integrated in (False, True):
            self.check_parity(sources="volume", integrated=integrated)
            self.check_parity(sources="point", integrated=integrated, real=False)
        self.check_parity(sources="volume", integrated=True, dim=3)

    def check_simulation_parity(self, **kwargs):
        _, ref = _run_simulation("cpu", **kwargs)
        sim, res = _run_simulation(BACKEND, **kwargs)
        stats = sim.fields.backend_stats
        self.assertGreater(stats.backend_steps, 0)
        self.assertEqual(stats.fallback_steps, 0)
        self.assertGreater(np.max(np.abs(ref["probes"])), 0)
        scales = _scales(ref)
        for key in ref:
            self.assertLessEqual(
                _relerr(ref[key], res[key], scales[key]), _tolerance(key), key
            )

    def test_1d(self):
        lossy = mp.Medium(epsilon=3, D_conductivity=0.2)
        lorentzian = mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.1, gamma=0.1, sigma=0.5)
            ],
        )
        for material in (lossy, lorentzian):
            for complex_fields in (False, True):
                self.check_simulation_parity(
                    cell_size=mp.Vector3(0, 0, 8),
                    dimensions=1,
                    resolution=20,
                    boundary_layers=[mp.PML(1)],
                    geometry=[
                        mp.Block(mp.Vector3(mp.inf, mp.inf, 2), material=material)
                    ],
                    sources=[
                        mp.Source(
                            mp.GaussianSource(1, fwidth=0.5), mp.Ex, mp.Vector3(z=-2)
                        )
                    ],
                    force_complex_fields=complex_fields,
                    flux=mp.FluxRegion(center=mp.Vector3(z=2)),
                    probe=(mp.Ex, mp.Vector3(z=1)),
                )
        self.check_simulation_parity(  # Bloch-periodic 1d cell
            cell_size=mp.Vector3(0, 0, 6),
            dimensions=1,
            resolution=20,
            k_point=mp.Vector3(z=0.3),
            geometry=[mp.Block(mp.Vector3(mp.inf, mp.inf, 2), material=lossy)],
            sources=[
                mp.Source(mp.GaussianSource(1, fwidth=0.5), mp.Ex, mp.Vector3(z=-2))
            ],
            probe=(mp.Ex, mp.Vector3(z=1)),
        )

    def test_special_kz(self):
        for kz_2d in ("complex", "real/imag"):
            for material in (
                mp.Medium(epsilon=4),
                mp.Medium(epsilon=3, D_conductivity=0.3),
            ):
                self.check_simulation_parity(
                    cell_size=mp.Vector3(4, 4),
                    resolution=12,
                    boundary_layers=[mp.PML(0.6)],
                    k_point=mp.Vector3(0.2, 0, 0.5),
                    kz_2d=kz_2d,
                    geometry=[mp.Block(mp.Vector3(1.5, 1, mp.inf), material=material)],
                    sources=[
                        mp.Source(
                            mp.GaussianSource(1, fwidth=0.5), mp.Ez, mp.Vector3(-1, 0.3)
                        ),
                        mp.Source(
                            mp.GaussianSource(1, fwidth=0.5), mp.Hz, mp.Vector3(0.5)
                        ),
                    ],
                    flux=mp.FluxRegion(center=mp.Vector3(1.2), size=mp.Vector3(0, 2)),
                    probe=(mp.Ez, mp.Vector3(0.7, 0.4)),
                )

    def test_bfast(self):
        """Fixed-angle broadband sources (bfast_scaled_k), in 1d and 2d."""
        k = 0.3
        for dims, cell, pml in (
            (1, mp.Vector3(0, 0, 8), [mp.PML(1)]),
            (2, mp.Vector3(2, 6), [mp.PML(1, direction=mp.Y)]),
        ):
            for material in (
                mp.Medium(index=1.5),
                mp.Medium(epsilon=2, D_conductivity=0.2),
            ):
                self.check_simulation_parity(
                    cell_size=cell,
                    dimensions=dims,
                    resolution=20,
                    boundary_layers=pml,
                    default_material=material,
                    k_point=mp.Vector3(),
                    bfast_scaled_k=(k, 0, 0),
                    Courant=(1 - k) / 3**0.5,
                    sources=[
                        mp.Source(
                            mp.GaussianSource(1, fwidth=0.5),
                            mp.Ex,
                            mp.Vector3(z=-2) if dims == 1 else mp.Vector3(y=-1.5),
                            size=mp.Vector3() if dims == 1 else mp.Vector3(2, 0),
                        )
                    ],
                    probe=(mp.Ex, mp.Vector3(z=1) if dims == 1 else mp.Vector3(0.3, 1)),
                )

    def test_cylindrical(self):
        """Cylindrical coordinates: m = 0, |m| = 1 and larger m, PML in r and z, chunks
        that do not start at r = 0, and materials with conductivity, polarizations and chi3.
        """
        lossy = mp.Medium(epsilon=3, D_conductivity=0.3, B_conductivity=0.1)
        lorentzian = mp.Medium(
            epsilon=2,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.1, gamma=0.1, sigma=0.5)
            ],
        )
        kerr = mp.Medium(epsilon=2.5, chi3=0.05)
        cases = [
            dict(m=0, component=mp.Ez, center=mp.Vector3()),
            dict(m=0, component=mp.Er, center=mp.Vector3(0.6, 0, 0.3)),
            dict(m=1, component=mp.Er, center=mp.Vector3(0.4)),
            dict(m=-1, component=mp.Ep, center=mp.Vector3(0.5, 0, -0.2)),
            dict(m=2, component=mp.Ez, center=mp.Vector3(0.7)),
            dict(m=3, component=mp.Hz, center=mp.Vector3(0.8), accurate=True),
        ]
        for case in cases:
            for material, chunks in ((lossy, 1), (lorentzian, 2), (kerr, 3)):
                self.check_simulation_parity(
                    cell_size=mp.Vector3(3, 0, 4),
                    dimensions=mp.CYLINDRICAL,
                    m=case["m"],
                    accurate_fields_near_cylorigin=case.get("accurate", False),
                    resolution=12,
                    boundary_layers=[mp.PML(0.6)],
                    geometry=[
                        mp.Block(
                            mp.Vector3(1, mp.inf, 1.2),
                            center=mp.Vector3(0.5, 0, 0.4),
                            material=material,
                        )
                    ],
                    sources=[
                        mp.Source(
                            mp.GaussianSource(1, fwidth=0.5),
                            case["component"],
                            case["center"],
                            amplitude=20 if material is kerr else 1,
                        )
                    ],
                    split_chunks_evenly=True,
                    num_chunks=chunks,
                    flux=mp.FluxRegion(
                        center=mp.Vector3(0.6, 0, 1), size=mp.Vector3(1.2)
                    ),
                    probe=(case["component"], mp.Vector3(0.3, 0, 0.6)),
                )

    def test_alternating_simulations(self):
        """Two simulations stepped alternately, without waiting for the GPU in between, match
        the CPU.  With several processes and NCCL, the simulations share the communicator of the
        process, whose calls must run in the order in which they were issued on every
        process.  In a double-precision build the second simulation has the other precision
        ("cuda" and "cuda-single" share the communicator)."""
        procs = list(range(mp.count_processors()))
        configs = [dict(real=False), dict(material="lorentzian", sources="volume")]
        gpu = BACKEND.replace("-single", "")
        single = BACKEND.endswith("-single") or mp.is_single_precision()
        other = gpu if single else gpu + "-single"
        backends = [BACKEND, other]

        def run(backends):
            sims = [
                _simulation(backend, chunk_layout=_layout(procs), **kwargs)
                for backend, kwargs in zip(backends, configs)
            ]
            for sim in sims:
                sim.init_sim()
            for _ in range(6):
                for sim in sims:
                    sim.fields.run_steps(16)
            return sims

        refs, sims = run(["cpu", "cpu"]), run(backends)
        for ref, sim, backend, kwargs in zip(refs, sims, backends, configs):
            self.assertEqual(sim.fields.backend_stats.fallback_steps, 0)
            self.assertGreater(sim.fields.backend_stats.backend_steps, 0)
            cmplx = not kwargs.get("real", True)
            keys = [mp.component_name(c) for c in (mp.Ex, mp.Ez, mp.Hy)]
            a = {
                k: ref.get_array(component=c, cmplx=cmplx)
                for k, c in zip(keys, (mp.Ex, mp.Ez, mp.Hy))
            }
            b = {
                k: sim.get_array(component=c, cmplx=cmplx)
                for k, c in zip(keys, (mp.Ex, mp.Ez, mp.Hy))
            }
            scales = _scales(a, backend)
            for key in keys:
                self.assertLessEqual(
                    _relerr(a[key], b[key], scales[key]),
                    _tolerance(key, backend),
                    f"{key} {backend} {kwargs}",
                )

    def test_deletion_at_different_times(self):
        """Processes may delete a simulation at different points, as Python's garbage
        collector decides: deleting it must not wait for the other processes (with NCCL, the
        communicator outlives the simulations)."""
        procs = list(range(mp.count_processors()))
        sim = _simulation(BACKEND, chunk_layout=_layout(procs))
        sim.run(until=1)
        sims = [sim]
        del sim
        if mp.my_rank() == 0:
            sims.clear()
            gc.collect()
        # (the other processes still have their simulation while this one is set up and runs)
        sim2 = _simulation(BACKEND, chunk_layout=_layout(procs), real=False)
        sim2.run(until=1)
        sims.clear()
        gc.collect()
        self.assertGreater(sim2.fields.backend_stats.backend_steps, 0)
        self.assertEqual(sim2.fields.backend_stats.fallback_steps, 0)

    def test_process_layouts(self):
        """Fields and DFT arrays of a fixed chunk layout are bitwise identical with its chunks
        on 1, 2 or 3 processes (as many as the run has), on the GPU and on the CPU, and the GPU
        results agree with the CPU's (_tolerance).  Processes that own no chunks take part in
        every step."""
        procs = [list(range(n)) for n in (1, 2, 3) if n <= mp.count_processors()]
        configs = [
            dict(real=False),
            dict(material="anisotropic"),
            dict(real=False, k_point=mp.Vector3(0.3, 0.2), pml=False),
            dict(real=False, material="anisotropic lorentzian"),  # W and P exchanges
            dict(dim=3, real=False, material="lorentzian"),
            dict(dim=3, k_point=mp.Vector3(0.1, 0.2, 0.3), pml=False, sources="volume"),
            dict(real=False, material="multilevel"),  # P of every transition exchanged
            dict(dim=3, material="gyrotropic lorentzian"),
            dict(
                material="metal", sources="volume"
            ),  # metal points at the process boundaries
            dict(dim=3, real=False, material="metal", integrated=True),
        ]
        for kwargs in configs:
            ref = {}  # [backend]: the results with all chunks on process 0
            for p in procs:
                for backend in ("cpu", BACKEND):
                    sim, res = _run(backend, chunk_layout=_layout(p), **kwargs)
                    if backend == BACKEND:
                        self.assertGreater(sim.fields.backend_stats.backend_steps, 0)
                        self.assertEqual(sim.fields.backend_stats.fallback_steps, 0)
                    if backend not in ref:
                        ref[backend] = res
                    for key in res:
                        if key in (
                            "flux",
                            "probes",
                        ):  # sums over processes, in their order
                            continue
                        np.testing.assert_array_equal(
                            ref[backend][key],
                            res[key],
                            err_msg=f"{key} {backend} {p} {kwargs}",
                        )
            scales = _scales(ref["cpu"])
            for key in ref["cpu"]:
                self.assertLessEqual(
                    _relerr(ref["cpu"][key], ref[BACKEND][key], scales[key]),
                    _tolerance(key),
                    f"{key} {kwargs}",
                )

    def test_bloch_periodic(self):
        self.check_parity(k_point=mp.Vector3(0.3, 0.2), pml=False)
        self.check_parity(k_point=mp.Vector3(0.3, 0.2), chunks=3)
        self.check_parity(k_point=mp.Vector3(0, 0.4, 0.1), dim=3, chunks=3, pml=False)

    def test_mirror_symmetry(self):
        self.check_parity(sources="even", symmetry=True)
        self.check_parity(sources="even", symmetry=True, dim=3, real=False)

    def test_chunks(self):
        for chunks in (2, 4, 7):
            self.check_parity(chunks=chunks)
        self.check_parity(chunks=5, material="anisotropic", dim=3)

    def test_host_access_between_runs(self):
        """Fields changed on the host between runs are uploaded; new monitors are picked up.
        With polarizations, the plan is rebuilt between runs (the polarization state moves
        through the host)."""
        for material, chunks in (("dielectric", 1), ("lorentzian", 2)):
            self.check_host_access_between_runs(material=material, chunks=chunks)

    def check_host_access_between_runs(self, **kwargs):
        def run(backend):
            sim = _simulation(backend, real=False, **kwargs)
            sim.run(until=3)
            ez = sim.get_array(component=mp.Ez, cmplx=True)
            sim.initialize_field(mp.Hz, lambda p: 0.1 * p.x)
            flux = sim.add_flux(
                1.0,
                0.5,
                3,
                mp.FluxRegion(center=mp.Vector3(-1.5), size=mp.Vector3(0, 2)),
            )
            sim.run(until=3)
            sim.change_sources(
                [
                    mp.Source(
                        mp.ContinuousSource(0.8),
                        component=mp.Ey,
                        center=mp.Vector3(1, 0.5),
                    )
                ]
            )
            sim.run(until=2)
            return sim, [
                ez,
                sim.get_array(component=mp.Hz, cmplx=True),
                mp.get_fluxes(flux),
            ]

        _, ref = run("cpu")
        sim, res = run(BACKEND)
        self.assertEqual(sim.fields.backend_stats.fallback_steps, 0)
        for key, a, b in zip(("Ez", "Hz", "flux"), ref, res):
            self.assertLessEqual(_relerr(a, b), _tolerance(key), f"{key} {kwargs}")

    def test_finite_check(self):
        os.environ["MEEP_FINITE_CHECK"] = "step"
        try:
            sim = _simulation(BACKEND, sources="volume")
            sim.run(until=2)
            self.assertTrue(np.all(np.isfinite(sim.get_array(component=mp.Ey))))
        finally:
            os.environ.pop("MEEP_FINITE_CHECK", None)

    # configurations that M1 runs on the host
    def unsupported_cases(self):
        src = [mp.Source(mp.GaussianSource(1, fwidth=0.5), mp.Ez, mp.Vector3())]
        noisy = mp.NoisyLorentzianSusceptibility(
            noise_amp=0.1, frequency=1.1, gamma=0.1, sigma=0.5
        )
        return {
            "noisy Lorentzian": dict(
                cell_size=mp.Vector3(3, 3),
                default_material=mp.Medium(epsilon=2, E_susceptibilities=[noisy]),
                sources=src,
            ),
            "multilevel atom with 17 levels": dict(
                cell_size=mp.Vector3(3, 3),
                default_material=mp.Medium(
                    epsilon=2, E_susceptibilities=[_multilevel_atom(levels=17)]
                ),
                sources=src,
            ),
        }

    def test_unsupported_fall_back(self):
        for name, kwargs in self.unsupported_cases().items():
            sims = {}
            for backend in ("cpu", BACKEND):
                mp.set_random_seed(7)  # noisy polarizations draw random numbers
                sims[backend] = mp.Simulation(resolution=8, backend=backend, **kwargs)
                sims[backend].run(until=1)
            stats = sims[BACKEND].fields.backend_stats
            self.assertEqual(stats.backend_steps, 0, name)
            self.assertGreater(stats.fallback_steps, 0, name)
            for c in (mp.Ez, mp.Ex, mp.Er):
                try:
                    a = sims["cpu"].get_array(component=c, cmplx=True)
                except Exception:
                    continue
                np.testing.assert_array_equal(
                    a, sims[BACKEND].get_array(component=c, cmplx=True)
                )

    @unittest.skipUnless(SINGLE_PROCESS, "the abort ends the MPI job")
    def test_unsupported_no_cpu_fallback(self):
        for name, kwargs in self.unsupported_cases().items():
            sim = mp.Simulation(
                resolution=8, backend=BACKEND, allow_cpu_fallback=False, **kwargs
            )
            with self.assertRaises(RuntimeError, msg=name):
                sim.run(until=1)
        # the environment variable gives the default
        name, kwargs = next(iter(self.unsupported_cases().items()))
        os.environ["MEEP_ALLOW_CPU_FALLBACK"] = "0"
        sim = mp.Simulation(resolution=8, backend=BACKEND, **kwargs)
        with self.assertRaises(RuntimeError, msg=name):
            sim.run(until=1)


if __name__ == "__main__":
    unittest.main()
