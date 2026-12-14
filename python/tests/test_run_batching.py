"""Batched stepping in Simulation.run (MEEP_STEP_BATCHING): runs whose stopping conditions and
step functions have known schedules take the steps between their events in batches, and must
behave exactly like the step-by-step loop: the same final step, the same printed output, the same
Harminv data and modes, the same step-function calls and bitwise identical fields.  Runs with
other step functions must keep the step-by-step loop.  The tests pass with any backend
(MEEP_BACKEND) and under MPI.
"""

import contextlib
import io
import os
import unittest

import meep as mp
import numpy as np


def _simulation():
    return mp.Simulation(
        cell_size=mp.Vector3(6, 4),
        resolution=12,
        boundary_layers=[mp.PML(0.8)],
        geometry=[
            mp.Block(
                mp.Vector3(2, 1, mp.inf),
                material=mp.Medium(
                    epsilon=2,
                    E_susceptibilities=[
                        mp.LorentzianSusceptibility(
                            frequency=1.1, gamma=0.05, sigma=0.5
                        )
                    ],
                ),
            )
        ],
        sources=[
            mp.Source(mp.GaussianSource(1, fwidth=0.6), mp.Ez, mp.Vector3(-1, 0.2))
        ],
    )


PT = mp.Vector3(0.7, 0.3)


class TestRunBatching(unittest.TestCase):
    def setUp(self):
        self.saved = os.environ.get("MEEP_STEP_BATCHING")

    def tearDown(self):
        if self.saved is None:
            os.environ.pop("MEEP_STEP_BATCHING", None)
        else:
            os.environ["MEEP_STEP_BATCHING"] = self.saved

    def run_both(self, scenario, expect_batched=True):
        """Runs scenario(sim, record) step by step and batched; returns the batched result."""
        results = []
        for batching in ("0", "1"):
            os.environ["MEEP_STEP_BATCHING"] = batching
            sim = _simulation()
            calls = []
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                extra = scenario(sim, lambda s: calls.append(s.fields.t))
            lines = [
                line
                for line in out.getvalue().splitlines()
                # (progress and timing messages depend on the wall clock)
                if not line.startswith(("Meep progress", "on time step"))
                and "time for " not in line
            ]
            results.append(
                dict(
                    t=sim.fields.t,
                    lines=lines,
                    calls=calls,
                    extra=extra,
                    ez=sim.get_array(component=mp.Ez),
                    hy=sim.get_array(component=mp.Hy),
                    batched=sim._steps_batched,
                )
            )
        step, batch = results
        self.assertEqual(step["batched"], 0)
        if expect_batched:
            self.assertGreater(batch["batched"], 0)
        else:
            self.assertEqual(batch["batched"], 0)
        self.assertEqual(step["t"], batch["t"])
        self.assertEqual(step["lines"], batch["lines"])
        self.assertEqual(step["calls"], batch["calls"])
        self.assertEqual(step["extra"], batch["extra"])
        np.testing.assert_array_equal(step["ez"], batch["ez"])
        np.testing.assert_array_equal(step["hy"], batch["hy"])
        return batch

    def test_until_time(self):
        self.run_both(lambda sim, rec: sim.run(until=20))
        self.run_both(lambda sim, rec: sim.run(until_after_sources=7.3))

    def test_fields_decayed(self):
        for sampling_interval in (1, 3):

            def scenario(sim, rec):
                sim.run(
                    until_after_sources=mp.stop_when_fields_decayed(
                        5, mp.Ez, PT, 1e-3, sampling_interval=sampling_interval
                    )
                )

            res = self.run_both(scenario)
            if mp.am_master():  # the decay printouts are identical, and there are some
                self.assertTrue(
                    any(line.startswith("field decay") for line in res["lines"])
                )
        self.run_both(
            lambda sim, rec: sim.run(
                until=mp.stop_when_fields_decayed(4, mp.Hz, PT, 1e-2)
            )
        )

    def test_harminv(self):
        def scenario(sim, rec):
            h = mp.Harminv(mp.Ez, PT, 1, 1)
            sim.run(mp.after_sources(h), until_after_sources=80)
            return h.data, [tuple(m) for m in h.modes], h.data_dt

        res = self.run_both(scenario)
        self.assertGreater(len(res["extra"][0]), 0)
        self.assertGreater(len(res["extra"][1]), 0)

    def test_combinators(self):
        def scenario(sim, rec):
            h = mp.Harminv(mp.Ez, PT, 1, 1)
            sim.run(
                mp.at_beginning(rec),
                mp.at_every(1.3, rec),
                mp.after_sources(h, mp.at_every(2.1, rec)),
                mp.at_end(rec),
                until_after_sources=[
                    mp.stop_when_fields_decayed(5, mp.Ez, PT, 1e-4),
                    40,
                ],
            )
            return h.data, [tuple(m) for m in h.modes]

        self.run_both(scenario)

    def test_continued_runs(self):
        """The closures of conditions and step functions keep their state across runs."""

        def scenario(sim, rec):
            decayed = mp.stop_when_fields_decayed(3, mp.Ez, PT, 1e-3)
            every = mp.at_every(0.7, rec)
            sim.run(every, until=4.37)
            sim.run(every, until=decayed)
            sim.run(every, until=2)

        self.run_both(scenario)

    def test_step_by_step(self):
        """Step functions with unknown schedules keep the step-by-step loop."""
        self.run_both(lambda sim, rec: sim.run(rec, until=3), expect_batched=False)
        self.run_both(
            lambda sim, rec: sim.run(mp.after_sources(rec), until_after_sources=2),
            expect_batched=False,
        )
        self.run_both(
            lambda sim, rec: sim.run(until=lambda s: s.meep_time() > 3),
            expect_batched=False,
        )


if __name__ == "__main__":
    unittest.main()
