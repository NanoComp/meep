"""MEEP_PRECISION chooses the precision of the fields when meep is imported (_precision.py).

Each case imports meep in a new process, which runs a small simulation and reports its
precision and a field value.  With Meep configured with --with-precision=both, MEEP_PRECISION=single
must give single precision, and double or no MEEP_PRECISION double precision, with the same
results to single-precision rounding.  Meep built in one precision must accept MEEP_PRECISION
naming that precision and refuse the other.
"""

import importlib.util
import json
import os
import subprocess
import sys
import unittest

import meep as mp

CHILD = """
import json
import meep as mp
mp.verbosity(0)
sim = mp.Simulation(cell_size=mp.Vector3(4, 4), resolution=10, boundary_layers=[mp.PML(1)],
                    sources=[mp.Source(mp.GaussianSource(1, fwidth=0.5), mp.Ez, mp.Vector3())])
sim.run(until=5)
ez = sim.get_field_point(mp.Ez, mp.Vector3(0.5, 0.3))
print(json.dumps({"single": mp.is_single_precision(), "ez": [ez.real, ez.imag]}))
"""

BOTH = importlib.util.find_spec("meep._meep_single") is not None


def _import(precision):
    """The result of CHILD with MEEP_PRECISION=precision (None: unset), or the error message."""
    env = dict(os.environ)
    env.pop("MEEP_PRECISION", None)
    if precision is not None:
        env["MEEP_PRECISION"] = precision
    r = subprocess.run(
        [sys.executable, "-c", CHILD], env=env, capture_output=True, text=True
    )
    if r.returncode:
        return r.stderr.strip().splitlines()[-1]
    # (Meep prints more lines, such as the elapsed time at exit)
    return json.loads(next(l for l in r.stdout.splitlines() if l.startswith("{")))


# a new process cannot be started inside an MPI job
@unittest.skipIf(mp.count_processors() > 1, "runs in a single process")
class TestPrecision(unittest.TestCase):
    def test_invalid(self):
        self.assertIn("use double or single", _import("half"))

    @unittest.skipUnless(BOTH, "Meep is built in one precision")
    def test_both_precisions(self):
        single, double, default = _import("single"), _import("double"), _import(None)
        self.assertTrue(single["single"], single)
        self.assertFalse(double["single"], double)
        self.assertEqual(default, double)
        ez_single, ez_double = complex(*single["ez"]), complex(*double["ez"])
        self.assertGreater(abs(ez_double), 0)
        self.assertLess(abs(ez_single - ez_double), 1e-4 * abs(ez_double))

    @unittest.skipIf(BOTH, "Meep is built in both precisions")
    def test_one_precision(self):
        built = "single" if mp.is_single_precision() else "double"
        other = "double" if built == "single" else "single"
        self.assertEqual(_import(built)["single"], built == "single")
        self.assertIn(f"built in {built} precision only", _import(other))


if __name__ == "__main__":
    unittest.main()
