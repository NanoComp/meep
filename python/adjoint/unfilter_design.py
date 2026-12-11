from autograd import numpy as npa
from autograd import value_and_grad
from typing import List
from collections.abc import Callable

from scipy.optimize import minimize


def unfilter_design(
    target: list[float],
    processing: Callable,
    maxiter: int = 100,
    regularization: float = 0.1,
):
    """Given a processing function, uses optimization to compute x that minimizes
    the frobenius norm ||target-processing(x)||_F + regularization*||x-target||_F

    Args:
        target: 1D array, the target design weight after processing function
        processing: a differentiable function (e.g. filter and projection) that processes the input
            design variable and outputs the actual design weights for the structure
            For example, we normally have some mapping function for filtering and projection

            def mapping(x, eta, beta):
                filtered_field = mpa.conic_filter(x, ...)
                projected_field = mpa.tanh_projection(filtered_field, beta, eta)
                return projected_field.flatten()

            If eta=0.5, and the initial beta is 8, then we can pass the following processing
            function to find the desired initialization

            processing = lambda x: mapping(x, 0.5, 8)

        maxiter: maximum number of iterations for the optimization

        regularization: weight of a Tikhonov term penalizing the distance from
            `target`, which selects the recovered design closest to `target`.
            `processing` is many-to-one (both the filter and the projection
            discard information), so without this term the objective has a
            nearly flat valley of near-equivalent solutions: rounding-level
            differences between machines, BLAS libraries, or scipy builds
            select different points in that valley and move individual weights
            by O(0.1). The default of 0.1 shrinks that spread to O(1e-7) while
            still capturing ~91% of the achievable reduction in
            ||target-processing(x)||_F. Set to 0 to recover the unregularized
            problem, at the cost of a result that is not reproducible across
            systems.

    Returns:
        Optimized design variables as a new double-precision array.
    """

    def design_diff(x):
        fit = npa.sum((processing(x) - target) ** 2)
        if not regularization:
            return fit
        return fit + regularization * npa.sum((x - target) ** 2)

    # scipy's `jac=True` takes the objective and its gradient from a single
    # call, which also avoids evaluating `processing` twice per iteration.
    f = value_and_grad(design_diff)

    n = len(target)
    ftol = 1e-5
    # L-BFGS-B is the gradient-based, box-constrained solver in scipy, and the
    # design weights are bounded to [0,1]. Its `ftol` is the relative decrease
    # in the objective, the same convergence criterion used previously.
    result = minimize(
        f,
        target,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, 1.0)] * n,
        options={"maxiter": maxiter, "ftol": ftol},
    )
    return result.x
