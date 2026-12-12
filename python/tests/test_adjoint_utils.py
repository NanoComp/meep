"""test_adjoint_utils.py

Check various components of the adjoint solver codebase, like
filters, which may not need explicit gradient computation
(i.e. forward and adjoint runs).

"""

import meep as mp

try:
    import meep.adjoint as mpa
except:
    import adjoint as mpa

import unittest
from enum import Enum

import numpy as np
import parameterized
from autograd import numpy as npa
from autograd import tensor_jacobian_product
from utils import ApproxComparisonTestCase

_TOL = 1e-6 if mp.is_single_precision() else 1e-14

## ensure reproducible results
rng = np.random.RandomState(9861548)


class TestAdjointUtils(ApproxComparisonTestCase):
    @parameterized.parameterized.expand(
        [
            ("1.0_1.0_20_conic", 1.0, 1.0, 20, 0.24, mpa.conic_filter),
            ("1.0_1.0_23_conic", 1.0, 1.0, 23, 0.24, mpa.conic_filter),
            ("0.887_1.56_conic", 0.887, 1.56, 20, 0.24, mpa.conic_filter),
            ("0.887_1.56_conic", 0.887, 1.56, 31, 0.24, mpa.conic_filter),
            ("0.887_1.56_gaussian", 0.887, 1.56, 20, 0.24, mpa.gaussian_filter),
            ("0.887_1.56_cylindrical", 0.887, 1.56, 20, 0.24, mpa.cylindrical_filter),
        ]
    )
    def test_filter_offset(self, test_name, Lx, Ly, resolution, radius, filter_func):
        """ensure that the filters are indeed zero-phase"""
        print("Testing ", test_name)
        Nx, Ny = int(round(resolution * Lx)) + 1, int(round(resolution * Ly)) + 1
        x = np.random.rand(Nx, Ny)
        x = x + np.fliplr(x)
        x = x + np.flipud(x)
        y = filter_func(x, radius, Lx, Ly, resolution)
        self.assertClose(y, np.fliplr(y), epsilon=_TOL)
        self.assertClose(y, np.flipud(y), epsilon=_TOL)

    @parameterized.parameterized.expand([(1.0,), (8.0,), (64.0,)])
    def test_heaviside_erosion_dilation_duality(self, beta):
        """the Heaviside erosion maps 0 to 0 and is the dual of the dilation"""
        Lx, Ly, resolution, radius = 1.0, 1.0, 20, 0.1
        Nx, Ny = int(round(resolution * Lx)) + 1, int(round(resolution * Ly)) + 1
        x = rng.rand(Nx, Ny)
        eroded = mpa.heaviside_erosion(x, radius, beta, Lx, Ly, resolution)
        dilated = mpa.heaviside_dilation(1 - x, radius, beta, Lx, Ly, resolution)
        np.testing.assert_allclose(eroded, 1 - dilated, rtol=0, atol=1e-12)

        zeros = np.zeros((Nx, Ny))
        np.testing.assert_allclose(
            mpa.heaviside_erosion(zeros, radius, beta, Lx, Ly, resolution),
            zeros.flatten(),
            rtol=0,
            atol=1e-12,
        )

    @parameterized.parameterized.expand([(0.02,), (0.05,), (0.08,)])
    def test_threshold_wang_edge_shift(self, delta):
        """thresholding a Gaussian-filtered edge at get_threshold_wang(delta, sigma)
        moves the edge by delta"""
        Lx, Ly, resolution, sigma = 2.0, 0.5, 100, 0.1
        Nx, Ny = int(round(resolution * Lx)) + 1, int(round(resolution * Ly)) + 1
        xs = np.linspace(0, Lx, Nx)
        x = np.repeat((xs < 1.0).astype(float)[:, None], Ny, axis=1)
        filtered = mpa.gaussian_filter(x, sigma, Lx, Ly, resolution)
        profile = np.reshape(filtered, (Nx, Ny))[:, Ny // 2]
        eta = mpa.get_threshold_wang(delta, sigma)
        self.assertTrue(0 < eta < 0.5)
        edge = np.interp(eta, profile[::-1], xs[::-1])
        self.assertAlmostEqual(edge - 1.0, delta, delta=1 / resolution)


if __name__ == "__main__":
    unittest.main()
