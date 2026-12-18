"""Tests for the optional accelerator-backend interface, using the reference "mock" backends.

The mock backends take their timesteps with the CPU code but keep the fields away from the
host between calls (the host arrays hold NaN), so every result must be bitwise identical to
running without a backend, and any host read that skips fields::host_read would show up as NaN.
"""

import os
import unittest

import numpy as np
import meep as mp


def _simulation(backend, **kwargs):
    lorentzian = mp.Medium(
        epsilon=2.5,
        E_susceptibilities=[
            mp.LorentzianSusceptibility(frequency=1.1, gamma=0.1, sigma=0.5)
        ],
    )
    return mp.Simulation(
        cell_size=mp.Vector3(6, 4),
        resolution=20,
        geometry=[
            mp.Block(
                center=mp.Vector3(), size=mp.Vector3(mp.inf, 1), material=lorentzian
            )
        ],
        sources=[
            mp.Source(
                mp.GaussianSource(0.15, fwidth=0.1),
                component=mp.Ez,
                center=mp.Vector3(-2),
                size=mp.Vector3(0, 1),
            )
        ],
        boundary_layers=[mp.PML(1.0)],
        backend=backend,
        **kwargs,
    )


def _run(backend, **kwargs):
    sim = _simulation(backend, **kwargs)
    flux = sim.add_flux(
        0.15, 0.1, 5, mp.FluxRegion(center=mp.Vector3(2), size=mp.Vector3(0, 2))
    )
    dft = sim.add_dft_fields(
        [mp.Ez], 0.15, 0, 1, where=mp.Volume(size=mp.Vector3(2, 2))
    )
    samples = []
    sim.run(
        lambda s: samples.append(s.get_field_point(mp.Ez, mp.Vector3(1.1, 0.3))),
        until=30,
    )
    return sim, dict(
        ez=sim.get_array(component=mp.Ez),
        flux=np.array(mp.get_fluxes(flux)),
        dft=sim.get_dft_array(dft, mp.Ez, 0),
        samples=np.array(samples),
    )


class TestBackend(unittest.TestCase):
    def setUp(self):
        self.saved = {
            k: os.environ.get(k) for k in ("MEEP_BACKEND", "MEEP_BACKEND_END_SYNC")
        }
        # read every result without the end-of-run sync
        os.environ["MEEP_BACKEND_END_SYNC"] = "0"
        os.environ.pop("MEEP_BACKEND", None)

    def tearDown(self):
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    def test_mock_backends_match_cpu_bitwise(self):
        for kwargs in ({}, {"force_complex_fields": True}):
            _, ref = _run("cpu", **kwargs)
            self.assertGreater(np.max(np.abs(ref["samples"])), 0)
            for backend in ("mock", "mock-probes"):
                sim, res = _run(backend, **kwargs)
                self.assertEqual(sim.fields.backend_name(), backend)
                self.assertGreater(sim.fields.backend_stats.backend_steps, 0)
                self.assertEqual(sim.fields.backend_stats.fallback_steps, 0)
                for key in ref:
                    np.testing.assert_array_equal(ref[key], res[key], err_msg=key)

    def test_environment_selects_backend(self):
        os.environ["MEEP_BACKEND"] = "mock"
        sim = _simulation(None)
        sim.run(until=1)
        self.assertEqual(sim.fields.backend_name(), "mock")

    def test_unknown_backend(self):
        sim = _simulation("no-such-backend")
        with self.assertRaises(ValueError):
            sim.init_sim()

    def test_restart_and_change_sources(self):
        def run(backend):
            sim = _simulation(backend)
            sim.run(until=5)
            sim.restart_fields()
            sim.change_sources(
                [
                    mp.Source(
                        mp.ContinuousSource(0.2),
                        component=mp.Hz,
                        center=mp.Vector3(1, 0.5),
                    )
                ]
            )
            sim.run(until=5)
            return sim.get_array(component=mp.Hz)

        np.testing.assert_array_equal(run("cpu"), run("mock"))


if __name__ == "__main__":
    unittest.main()
