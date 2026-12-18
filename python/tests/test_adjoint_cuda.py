"""Adjoint optimizations with the CUDA backend.

Skipped unless the "cuda" backend is registered (configure --with-cuda) and a GPU is visible;
in a HIP build (configure --with-hip) the backend is "hip".
* The objective and its gradient computed with the forward and adjoint runs on the GPU match
  those of the CPU (with MEEP_CUDA_BITWISE=1 bit for bit, which double precision and kernels
  built without fused multiply-adds give), for objectives of DFT fields and of the LDOS.
  Under MPI the CPU and GPU runs use the same processes.  Eigenmode objectives (and sources)
  are compared to 1e-6 only: the eigensolver's results vary from run to run, also on the CPU
  (by about 1e-9 here).
* Device memory returns to its level after the first iteration over a 50-iteration adjoint
  loop (one process): each iteration replaces the fields of the simulation, whose device
  arrays must be freed.
"""

import gc
import os
import subprocess
import unittest

import numpy as np
from autograd import numpy as npa

import meep as mp

try:
    import meep.adjoint as mpa
except ImportError:
    import adjoint as mpa


def _available(backend):
    try:
        sim = mp.Simulation(cell_size=mp.Vector3(1, 1), resolution=4, backend=backend)
        sim.init_sim()
        return sim.fields.backend_name() == backend
    except Exception:  # not registered (ValueError), or no usable GPU
        return False


BACKEND = "hip" if _available("hip") else "cuda"
CUDA = _available(BACKEND)
SINGLE_PRECISION = mp.is_single_precision()
BITWISE = os.environ.get("MEEP_CUDA_BITWISE") == "1" and not SINGLE_PRECISION

SILICON = mp.Medium(epsilon=12)
FCEN = 1 / 1.55
DF = 0.5 * FCEN  # a short pulse: short runs
SXY, DPML = 4.0, 1.0
DESIGN_SIZE = mp.Vector3(1, 1)
NX = NY = 21


def _problem(backend, objective, **kwargs):
    """An OptimizationProblem for a waveguide crossing a square design region."""
    matgrid = mp.MaterialGrid(
        mp.Vector3(NX, NY), mp.air, SILICON, weights=np.ones((NX, NY))
    )
    region = mpa.DesignRegion(matgrid, volume=mp.Volume(size=DESIGN_SIZE))
    geometry = [
        mp.Block(center=mp.Vector3(), size=mp.Vector3(mp.inf, 0.5), material=SILICON),
        mp.Block(center=region.center, size=region.size, material=matgrid),
    ]
    if objective == "eigenmode":
        sources = [
            mp.EigenModeSource(
                src=mp.GaussianSource(FCEN, fwidth=DF),
                center=mp.Vector3(-0.5 * SXY + DPML + 0.2),
                size=mp.Vector3(0, SXY - 2 * DPML),
                eig_parity=mp.EVEN_Y + mp.ODD_Z,
            )
        ]
    else:
        sources = [
            mp.Source(
                mp.GaussianSource(FCEN, fwidth=DF),
                mp.Ez,
                center=mp.Vector3(-0.5 * SXY + DPML + 0.2),
                size=mp.Vector3(0, 0.6),
            )
        ]
    sim = mp.Simulation(
        resolution=20,
        cell_size=mp.Vector3(SXY, SXY),
        boundary_layers=[mp.PML(DPML)],
        sources=sources,
        geometry=geometry,
        backend=backend,
    )
    if objective == "ldos":
        monitors = [mpa.LDOS(sim)]

        def J(ldos):
            return npa.sum(ldos)

    elif objective == "eigenmode":
        monitors = [
            mpa.EigenmodeCoefficient(
                sim,
                mp.Volume(
                    center=mp.Vector3(0.5 * SXY - DPML - 0.2),
                    size=mp.Vector3(0, SXY - 2 * DPML),
                ),
                1,
                eig_parity=mp.EVEN_Y + mp.ODD_Z,
            )
        ]

        def J(tran):
            return npa.sum(npa.abs(tran) ** 2)

    else:
        monitors = [
            mpa.FourierFields(
                sim,
                mp.Volume(center=mp.Vector3(0.9), size=mp.Vector3(0.2, 0.6)),
                mp.Ez,
            )
        ]

        def J(fields):
            return npa.sum(npa.abs(fields) ** 2)

    # shorter runs than the default; the comparisons do not depend on convergence
    options = dict(decay_by=1e-5)
    options.update(kwargs)
    return mpa.OptimizationProblem(
        simulation=sim,
        objective_functions=J,
        objective_arguments=monitors,
        design_regions=[region],
        frequencies=[FCEN - 0.1 * DF, FCEN, FCEN + 0.1 * DF],
        **options,
    )


def _design(seed=7):
    return 0.5 + 0.4 * np.random.RandomState(seed).rand(NX * NY)


def _process_gpu_memory_mib():
    """This process's device memory, as nvidia-smi reports it (MiB), or None."""
    try:
        out = subprocess.run(
            [
                "nvidia-smi",
                "--query-compute-apps=pid,used_memory",
                "--format=csv,noheader,nounits",
            ],
            capture_output=True,
            text=True,
            check=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    used = [
        int(line.split(",")[1])
        for line in out.splitlines()
        if line.split(",")[0].strip() == str(os.getpid())
    ]
    return sum(used) if used else None


@unittest.skipUnless(CUDA, f"the {BACKEND} backend is not available")
class TestAdjointCuda(unittest.TestCase):
    def setUp(self):
        self.saved = os.environ.pop("MEEP_BACKEND", None)

    def tearDown(self):
        if self.saved is not None:
            os.environ["MEEP_BACKEND"] = self.saved

    def test_gradient_matches_cpu(self):
        x = _design()
        for objective in ("fourier", "ldos", "eigenmode"):
            f_cpu, g_cpu = _problem("cpu", objective)([x])
            opt = _problem(BACKEND, objective)
            f_gpu, g_gpu = opt([x])
            stats = opt.sim.fields.backend_stats
            self.assertGreater(stats.backend_steps, 0, objective)
            self.assertEqual(stats.fallback_steps, 0, objective)
            self.assertGreater(np.max(np.abs(g_cpu)), 0, objective)
            if BITWISE and objective != "eigenmode":
                np.testing.assert_array_equal(f_cpu, f_gpu, err_msg=objective)
                np.testing.assert_array_equal(g_cpu, g_gpu, err_msg=objective)
            else:
                tol = 1e-4 if SINGLE_PRECISION else 1e-9
                if objective == "eigenmode":
                    tol = max(tol, 1e-6)
                scale = np.max(np.abs(g_cpu))
                self.assertLessEqual(
                    abs(f_gpu - f_cpu), tol * abs(f_cpu), f"objective {objective}"
                )
                self.assertLessEqual(
                    np.max(np.abs(g_gpu - g_cpu)), tol * scale, f"gradient {objective}"
                )

    @unittest.skipUnless(
        mp.count_processors() == 1, "device memory is checked in one process"
    )
    def test_device_memory_over_iterations(self):
        opt = _problem(BACKEND, "fourier", decay_by=1e-3)
        x = _design()
        memory = []
        for it in range(50):
            f, g = opt([x])
            # a gradient-ascent step (g has one column per frequency)
            x = np.clip(x + 1e-3 * np.sign(g.reshape(NX * NY, -1).sum(axis=1)), 0, 1)
            gc.collect()
            m = _process_gpu_memory_mib()
            if m is None:
                self.skipTest("nvidia-smi does not report this process's device memory")
            memory.append(m)
        # every iteration ends with the fields of its adjoint run on the device, as the first
        print(f"device memory per iteration (MiB): {memory}")
        self.assertLessEqual(max(memory[1:]), memory[0] + 2, memory)


if __name__ == "__main__":
    unittest.main()
