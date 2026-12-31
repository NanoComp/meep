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

    def test_filter_numpy_resolution(self):
        """ensure that the design-grid resolution can be a NumPy scalar"""
        x = rng.rand(21, 21)
        y_ref = mpa.conic_filter(x, 0.24, 1.0, 1.0, 20)
        for dtype in (np.int32, np.int64, np.float32, np.float64):
            y = mpa.conic_filter(x, 0.24, 1.0, 1.0, dtype(20))
            self.assertClose(y, y_ref, epsilon=_TOL)

    @parameterized.parameterized.expand(
        [
            ("small_radius", 0.24, None),
            ("larger_than_half_width", 0.4, None),
            ("larger_than_width", 0.8, None),
            ("larger_than_half_width_periodic_y", 0.4, [1]),
            ("larger_than_width_periodic_y", 0.8, [1]),
        ]
    )
    def test_filter_wide_kernel(self, test_name, radius, periodic_axes):
        """ensure that the kernel is not truncated by a narrow design region"""
        print("Testing ", test_name)
        Lx, Ly, resolution = 0.5, 2.0, 20
        Nx, Ny = int(round(resolution * Lx)) + 1, int(round(resolution * Ly)) + 1
        x = rng.rand(Nx, Ny)

        # direct convolution of the padded weights with the conic kernel
        n = int(np.ceil(radius * resolution))
        x_pad = np.pad(x, ((n, n), (0, 0)), mode="edge")
        x_pad = np.pad(
            x_pad, ((0, 0), (n, n)), mode="wrap" if periodic_axes else "edge"
        )
        y_ref, weights = np.zeros((Nx, Ny)), 0
        for i in range(-n, n + 1):
            for j in range(-n, n + 1):
                w = max(0, 1 - np.hypot(i, j) / (radius * resolution))
                y_ref += w * x_pad[n + i : n + i + Nx, n + j : n + j + Ny]
                weights += w
        y_ref /= weights

        y = mpa.conic_filter(x, radius, Lx, Ly, resolution, periodic_axes)
        self.assertClose(y, y_ref, epsilon=1e-6 if mp.is_single_precision() else 1e-12)


if __name__ == "__main__":
    unittest.main()
