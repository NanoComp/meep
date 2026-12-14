"""Optional JAX time stepping for Cartesian Meep simulations."""

from bisect import bisect_left, bisect_right
from collections.abc import Callable
from functools import partial
from math import isqrt
from numbers import Real
from typing import NamedTuple

import jax
import jax.numpy as jnp
import numpy as np
from jax import lax

import meep as mp


class Result(NamedTuple):
    """Final staggered fields (component, x, y, z), power and Fourier amplitudes."""

    electric: jax.Array
    magnetic: jax.Array
    flux: tuple
    spectra: tuple
    dft: tuple
    steps: jax.Array
    converged: jax.Array | None


class _Monitor(NamedTuple):
    shape: tuple
    accumulate: Callable
    read: Callable
    norm2: Callable


class _Pole(NamedTuple):
    axis: int
    sigma: np.ndarray
    couplings: dict
    drive: float
    retention: float
    drude: bool


def _rows(tensor):
    rows = [{}, {}, {}]
    for (component, direction), values in tensor.items():
        rows[mp.component_direction(component)][direction] = values
    return rows


def _component(c):
    if c not in (mp.Ex, mp.Ey, mp.Ez, mp.Hx, mp.Hy, mp.Hz):
        raise NotImplementedError("Only electric and magnetic components are supported")
    return mp.component_direction(c), mp.is_magnetic(c)


def _shift(x, axis, forward, metal, phase):
    if phase[axis] == 1 and not metal[axis]:
        return jnp.roll(x, -1 if forward else 1, axis)
    n = x.shape[axis]
    body = lax.slice_in_dim(x, int(forward), n - int(not forward), axis=axis)
    if phase[axis] != 1:
        edge = lax.slice_in_dim(
            x, 0 if forward else n - 1, 1 if forward else n, axis=axis
        )
        factor = phase[axis] if forward else phase[axis].conjugate()
        edge = edge * jnp.asarray(factor, x.dtype)
        return lax.concatenate((body, edge) if forward else (edge, body), axis)
    padding = [(0, 0)] * 3
    padding[axis] = (0, 1) if forward else (1, 0)
    return jnp.pad(body, padding)


def _mapping(f, i, magnetic, start, size):
    c = ((mp.Hx, mp.Hy, mp.Hz) if magnetic else (mp.Ex, mp.Ey, mp.Ez))[i]
    indices, phase = mp._yee_map(f, c, (*start, *size))
    return indices, phase if phase.imag.any() else phase.real


def _mapped(f, i, magnetic, start, size):
    indices, phase = _mapping(f, i, magnetic, start, size)

    def sample(fields):
        values = fields[i]
        return values.ravel()[indices] * jnp.asarray(phase, values.dtype)

    return sample


def _halo(f, shape, reduced, i, magnetic):
    # A mirror preserves the two transverse coordinates. Ask Meep for
    # one interior mapping per face, then copy the entire plane in JAX.
    faces = []
    for a, n in enumerate(shape):
        if reduced[a]:
            low = (a == i) == magnetic
            point = [m // 2 for m in shape]
            point[a] = 0 if low else n - 1
            index, phase = _mapping(f, i, magnetic, point, (1, 1, 1))
            source = int(np.unravel_index(index.item(), shape)[a])
            faces.append((a, low, source, phase.item()))

    def exchange(x):
        for a, low, source, phase in faces:
            body = lax.slice_in_dim(x, int(low), shape[a] - int(not low), axis=a)
            edge = lax.slice_in_dim(x, source, source + 1, axis=a)
            edge = phase * edge if phase else jnp.zeros_like(edge)
            x = lax.concatenate((edge, body) if low else (body, edge), a)
        return x

    return exchange


def _flux_regions(sim, monitor):
    if sim.symmetries and monitor.func == sim._add_flux:
        # Use the same reduced planes and weights as add_dft_flux. The DFT
        # decay test depends on the stored E and H samples individually.
        def reduce(volumes, *_):
            return sim.fields.S.symmetry_reduce(volumes)

        head = sim._add_fluxish_stuff(reduce, None, monitor.regions, 0)
        if head is None:
            raise ValueError("Flux regions cancel under reflection")
        try:
            plane = head
            while plane:
                yield plane.v, mp.component_direction(plane.c), plane.weight.real
                plane = plane.next
        finally:
            head.__swig_destroy__(head)
        return

    for region in monitor.regions:
        volume = sim._volume_from_kwargs(center=region.center, size=region.size)
        normal = region.direction
        if normal == mp.AUTOMATIC:
            normal = sim.fields.normal_direction(volume)
        yield volume, normal, complex(region.weight).real


def _monitor(sim, monitor, region, solver):
    """Register a centered monitor using Meep's own cubature and sampling stride."""
    grid_shape, steps, dtype = solver.shape, solver.steps, solver.dtype
    flux = isinstance(monitor, mp.DftFlux)
    if flux:
        volume, normal, region_weight = region
        if normal not in (mp.X, mp.Y, mp.Z):
            raise NotImplementedError("Expected a Cartesian flux plane")
        j, k = (normal + 1) % 3, (normal + 2) % 3
        components = ((j, False), (k, False), (j, True), (k, True))
        chunk = monitor.E
    else:
        volume = monitor.where
        components = tuple(map(_component, monitor.args[0]))
        chunk = monitor.chunks
    if chunk is None:
        raise ValueError("The monitor has no active fields")
    origin = sim.fields.gv.little_corner()
    bounds, reductions = [], []
    mapped = solver.halo
    weights = dtype(1)
    for axis, (lower, w) in enumerate(mp._yee_weights(sim.fields, volume)):
        lo = (lower - origin.in_direction(axis)) // 2
        hi = lo + len(w)
        # Zero-width monitors interpolate one or two staggered samples.
        if volume.in_direction(axis) == 0:
            reductions.append((axis, dtype(w[1]) if len(w) == 2 else None))
        if not solver.halo and (lo < 0 or hi >= grid_shape[axis]):
            if solver.metal[axis] or lo < -1 or hi > grid_shape[axis] + 1:
                raise NotImplementedError("Monitor regions must be inside the cell")
            mapped = True
        bounds.append((lo, hi))
        if flux:
            weights = weights * w.astype(dtype).reshape(
                tuple(-1 if a == axis else 1 for a in range(3))
            )
    if len(bounds) == 2:
        bounds.append((0, 1))
        reductions.append((2, None))
    shape = tuple(hi - lo for lo, hi in bounds)
    stride = chunk.get_decimation_factor()
    dt = sim.fields.dt
    scale = dt * stride / np.sqrt(2 * np.pi)
    freqs = np.asarray(monitor.freq)
    complex_dtype = np.result_type(dtype, np.complex64)
    count = steps // stride
    if not count:
        raise ValueError("Run for at least one Fourier sample")
    # E is sampled at the end of each stride. H trails it by half a time step.
    # Factor exp(i omega t) into coarse and fine tables. This bounds memory
    # for long broadband runs without drift from repeated phase multiplication.
    width = isqrt(count)
    omega = dt * 2 * np.pi * freqs
    coarse = np.arange(0, count, width)[:, None] * stride
    coarse_phase = np.exp(1j * coarse * omega).astype(complex_dtype, copy=False)
    offsets = np.array([0.5 if magnetic else 0 for _, magnetic in components])
    fine = np.arange(1, width + 1)[:, None] * stride - offsets
    fine_phase = (scale * np.exp(1j * fine[:, :, None] * omega)).astype(
        complex_dtype, copy=False
    )

    def sampler(i, magnetic):
        # Each unshifted Yee coordinate needs a half-cell average.
        axes = [a for a, n in enumerate(grid_shape) if n > 1 and (a == i) == magnetic]
        slices = tuple(slice(lo, hi + (a in axes)) for a, (lo, hi) in enumerate(bounds))
        if mapped:
            start = [s.start for s in slices]
            size = [s.stop - s.start for s in slices]
            read = _mapped(sim.fields, i, magnetic, start, size)
        else:

            def read(field):
                return field[i][slices]

        def sample(e, h):
            x = read(h if magnetic else e)
            for a in axes:
                x = 0.5 * (
                    lax.slice_in_dim(x, 0, x.shape[a] - 1, axis=a)
                    + lax.slice_in_dim(x, 1, x.shape[a], axis=a)
                )
            return x

        return sample

    samplers = [sampler(*c) for c in components]

    def accumulate(old, e, h, t):
        def update():
            samples = jnp.stack([sample(e, h) for sample in samplers])
            index = t // stride
            factor = (
                jnp.asarray(coarse_phase)[index // width]
                * jnp.asarray(fine_phase)[index % width]
            )
            return old + samples[:, None] * factor[:, :, None, None, None]

        return lax.cond((t + 1) % stride == 0, update, lambda: old)

    def power(s):
        ej, ek, hj, hk = s
        return jnp.sum(
            weights * jnp.real(ej * hk.conj() - ek * hj.conj()), axis=(1, 2, 3)
        )

    def norm2(s):
        def squares(x):
            return jnp.sum(
                x.real**2 + x.imag**2,
                dtype=jnp.float64 if jax.config.x64_enabled else dtype,
            )

        # Native flux chunks store the cubature and region weight on E only.
        if flux:
            return squares(s[:2] * weights * region_weight) + squares(s[2:])
        return squares(s)

    def read_fields(s):
        for axis, offset in reversed(reductions):
            low = lax.index_in_dim(s, 0, axis=axis + 2, keepdims=False)
            if offset is not None:
                high = lax.index_in_dim(s, 1, axis=axis + 2, keepdims=False)
                low = low + offset * (high - low)
            s = low
        return s

    return _Monitor(
        (len(components), len(freqs), *shape),
        accumulate,
        power if flux else read_fields,
        norm2,
    )


def _step_at(dt, time, *, strict=False):
    # Meep compares against fields::round_time(), even in double precision.
    search = bisect_right if strict else bisect_left
    return search(range(2**31), time, key=lambda i: float(np.float32(i * dt)))


def _field_decay(window, component, point, decay, stride, sim, solver):
    shape, dtype = solver.shape, solver.dtype
    axis, magnetic = _component(component)
    # Interpolate on this component's Yee lattice, as in get_field_point.
    origin = sim.fields.gv.iloc(component, 0)
    p = np.array(
        [
            x * sim.resolution - origin.in_direction(a) / 2 if shape[a] > 1 else 0
            for a, x in enumerate(mp.Vector3(*point))
        ]
    )
    corners = np.indices((2, 2, 2)).reshape(3, -1)
    weights = np.prod(np.where(corners, p[:, None] % 1, 1 - p[:, None] % 1), axis=0)
    keep = weights > 1e-13
    sites = np.floor(p).astype(int)[:, None] + corners[:, keep]
    if solver.halo:
        start = sites.min(axis=1)
        size = sites.max(axis=1) - start + 1
        read = _mapped(sim.fields, axis, magnetic, start, size)
        indices = np.ravel_multi_index(tuple(sites - start[:, None]), size)
    else:
        if np.any(sites < 0) or np.any(sites >= np.array(shape)[:, None]):
            raise ValueError("Field decay requires an interior sampling point")
        indices = np.ravel_multi_index(tuple(sites), shape)

        def read(fields):
            return fields[axis]

    weights = weights[keep].astype(dtype)
    # Meep compares squared fields. Compare amplitudes to avoid float32 underflow.
    threshold = dtype(np.sqrt(decay))

    # Each window starts at the rounded time of the previous check.
    dt = sim.fields.dt
    ends = np.zeros(solver.steps + 1, dtype=bool)
    end = _step_at(dt, window, strict=True)
    while end <= solver.steps:
        ends[end] = True
        end = _step_at(dt, float(np.float32(end * dt)) + window, strict=True)

    def check(state, step, history):
        current, peak = history
        field = read(state[2 if magnetic else 3])
        value = abs(jnp.dot(field.ravel()[indices], weights))
        current = jnp.where(step % stride == 0, jnp.maximum(current, value), current)
        due = jnp.asarray(ends)[step]
        peak = jnp.maximum(peak, current)
        return (
            (jnp.where(due, 0, current), peak),
            due & (current <= threshold * peak),
        )

    return check, (dtype(0), dtype(0))


def _dft_norm(monitors, spectra, single):
    # Protect weak first arrivals from underflow when emulating a double
    # precision Meep build with single precision fields.
    scale = 1
    if not single and spectra[0].dtype == jnp.complex64:
        scale = jnp.max(jnp.stack([jnp.max(jnp.abs(s)) for s in spectra]))
        scale = jnp.where(scale == 0, 1, scale)
        spectra = tuple(s / scale for s in spectra)
    return scale * jnp.sqrt(sum(m.norm2(s) for m, s in zip(monitors, spectra)))


def _dft_decay(tol, minimum, maximum, precision, sim, solver):
    f = sim.fields
    if not solver.monitors or not f.dft_maxfreq():
        raise ValueError("DFT decay requires a nonzero monitor frequency")
    interval = int(max(1 / f.dft_maxfreq() / f.dt, f.max_decimation()))
    first = min(_step_at(f.dt, minimum), solver.steps + 1)
    limit = min(_step_at(f.dt, maximum or np.inf, strict=True), solver.steps + 1)
    read = partial(_dft_norm, solver.monitors, single=mp.is_single_precision())

    def check(state, step, history):
        last, previous, peak = history
        due = step > last + interval
        current = lax.cond(due, read, lambda _: previous, state[-1])
        change = jnp.abs(current - previous)
        peak = jnp.maximum(peak, change)
        # Meep restarts the clock only after a nonzero reading.
        compare = due & (previous != 0)
        last = jnp.where(compare, step, last)
        hit = compare & (step >= first) & (step < limit) & (change <= tol * peak)
        return (last, current, peak), hit

    return check, (0, precision(0), precision(0))


def _scan_until(update, state, steps, source_end, condition):
    check, history = condition

    def advance(carry, t):
        state, history, _, _ = carry
        state, _ = update(state, t)
        step = t + 1
        # The stop decision is discrete. Differentiating its DFT norm at
        # zero before the pulse arrives can introduce NaNs in the adjoint.
        history, decayed = check(lax.stop_gradient(state), step, history)
        # Track the peak even while the sources are on.
        return (state, history, step, (step >= source_end) & decayed), None

    # A bounded scan skips field updates after decay and supports reverse mode.
    initial = (state, history, 0, False)
    state, _, count, converged = _scan(advance, initial, steps, done=lambda c: c[3])
    return state, count, converged


def _scan(update, state, steps, done=None):
    # Skip whole blocks once the condition is satisfied, including during replay.
    def guard(fn):
        if done is None:
            return fn
        return lambda c, t: lax.cond(done(c), lambda c, _: (c, None), fn, c, t)

    update = guard(update)
    # Bound reverse-mode storage by rematerializing short blocks. Prefer a
    # divisor near sqrt(steps) to avoid compiling the entire step a second
    # time for a short remainder. Keep a bounded tail for prime step counts.
    root = isqrt(steps)
    block = next((n for n in range(root, root // 2, -1) if steps % n == 0), root)
    end = steps - steps % block

    # Checkpoint groups of blocks as well. Reverse mode then needs the
    # individual block states only for the group it is differentiating.
    count = end // block
    group = next(n for n in range(isqrt(count), 0, -1) if count % n == 0)
    times = jnp.arange(end).reshape(count, block)
    run = guard(jax.checkpoint(partial(lax.scan, update)))
    if group > 1:
        times = times.reshape(-1, group, block)
        run = guard(jax.checkpoint(partial(lax.scan, run)))
    state, _ = lax.scan(run, state, times)
    if end < steps:
        state, _ = lax.scan(update, state, jnp.arange(end, steps))
    return state


class _Yee:
    """Static grid and operators captured by JAX. Holds no live Meep driver."""

    def __init__(self, sim, steps, dtype, data, condition, start):
        f = sim.fields
        grid = f.gv
        inverse, tensors, profiles, sources, poles, self.phase = data
        self.steps, self.dtype = steps, dtype
        self.shape = inverse.shape[1:]
        self.reduced = tuple(
            n > m for n, m in zip(self.shape, (grid.nx(), grid.ny(), max(1, grid.nz())))
        )
        self.halo = any(self.reduced)
        self.real = f.is_real
        self.beta = dtype(2 * np.pi * f.beta / sim.resolution)
        self.invariant = tuple(n == 1 for n in self.shape)
        self.courant = dtype(f.dt * sim.resolution)
        self.metal = tuple(
            not self.invariant[a] and f.get_boundary(mp.Low, a) == mp.Metallic
            for a in range(3)
        )
        self.couplings = _rows(tensors)
        complex_dtype = np.result_type(dtype, np.complex64)
        self.sources = []
        for component, indices, amps, wave in sources:
            axis, magnetic = _component(component)
            self.sources.append(
                (
                    magnetic,
                    axis,
                    indices,
                    amps.astype(complex_dtype, copy=False),
                    wave.astype(complex_dtype, copy=False),
                )
            )
        self.flux_planes, self.field_regions, self.groups = [], [], []
        for monitor in sim.dft_objects:
            if isinstance(monitor, mp.DftFlux):
                group = []
                for region in _flux_regions(sim, monitor):
                    group.append((region[2], len(self.flux_planes)))
                    self.flux_planes.append(_monitor(sim, monitor, region, self))
                self.groups.append(group)
            else:
                self.field_regions.append(_monitor(sim, monitor, None, self))
        self.monitors = self.flux_planes + self.field_regions
        self.source_end = start
        self.condition = condition(sim, self) if condition is not None else None
        # In 2D, Hz couples only to Ex/Ey and Ez only to Hx/Hy, unless
        # the material tensor couples the out-of-plane polarization.
        polarizations = {(i == 2) != magnetic for magnetic, i, *_ in self.sources}
        strengths = [(key, _rows(sigma)) for key, sigma in poles.items()]
        if (
            grid.dim == mp.D3
            or self.beta
            or any(
                (i == 2) != (j == 2)
                for rows in [self.couplings, *(r for _, r in strengths)]
                for i, row in enumerate(rows)
                for j in row
            )
        ):
            polarizations = {True, False}

        self.polarizations = polarizations
        self.exchange = {}
        if self.halo:
            for magnetic in (True, False):
                self.exchange[magnetic] = {
                    i: _halo(f, self.shape, self.reduced, i, magnetic)
                    for i in range(3)
                    if self.active(i, magnetic)
                }
        self.poles = []
        for (_, frequency, gamma, drude), rows in strengths:
            drive = (2 * np.pi * frequency * f.dt) ** 2
            damping = np.pi * gamma * f.dt
            for i, row in enumerate(rows):
                if i in row and self.active(i, False):
                    self.poles.append(
                        _Pole(
                            i,
                            row.pop(i),
                            row,
                            dtype(drive / (1 + damping)),
                            dtype((1 - damping) / (1 + damping)),
                            bool(drude),
                        )
                    )
        self.profiles = {}
        for axis, profile in profiles.items():
            shape = [1, 1, 1]
            shape[axis] = self.shape[axis]
            for half in (False, True):
                minus, plus = (
                    profile[:, int(half) :: 2]
                    .astype(dtype, copy=False)
                    .reshape(2, *shape)
                )
                self.profiles[axis, half] = (minus, plus, 1 / plus)

        # Reconstruct the previous diagonal response from D to save three grids.
        self.store_w = bool(self.profiles and (any(self.couplings) or self.poles))

    def active(self, i, magnetic):
        return ((i == 2) != magnetic) in self.polarizations

    def connect(self, fields, magnetic):
        if not self.halo:
            return fields
        out = list(fields)
        for i, exchange in self.exchange[magnetic].items():
            out[i] = exchange(fields[i])
        return tuple(out)

    def wall(self, x, i, magnetic):
        for a, n in enumerate(self.shape):
            if self.metal[a] and (a == i) == magnetic:
                shape = [1, 1, 1]
                shape[a] = n
                x = jnp.where(
                    jnp.arange(n).reshape(shape) != (n - 1 if self.reduced[a] else 0),
                    x,
                    0,
                )
        return x

    def advance(self, f, u, other, t, magnetic):
        def diff(i, a):
            x = other[i]
            if self.invariant[a]:
                if not self.beta:
                    return 0
                # 2D fields with exp(2 pi i kz z) dependence (step_db.cpp).
                return self.beta * x * (1 if self.real else (1j if magnetic else -1j))
            return _shift(x, a, magnetic, self.metal, self.phase) - x

        out, aux = [], list(u)
        for i in range(3):
            if not self.active(i, magnetic):
                out.append(f[i])
                continue
            j, k = (i + 1) % 3, (i + 2) % 3
            # Forward differences advance B from E. Backward differences
            # reverse the sign of the curl for the D update from H.
            curl = self.courant * (diff(k, j) - diff(j, k))
            jm, _, ji = self.profiles.get((j, magnetic), (1, 1, 1))
            x = (jm * f[i] - curl) * ji
            if (k, magnetic) in self.profiles:
                # Meep's split PML update (step_generic.cpp). Apply the j
                # profile to the auxiliary field, then its increment to k.
                km, kp, ki = self.profiles[k, magnetic]
                v = (jm * u[i] - curl) * ji
                x = jnp.where((km != 1) | (kp != 1), (km * f[i] + v - u[i]) * ki, x)
                aux[i] = self.wall(v, i, magnetic)
            for is_h, c, indices, amps, wave in self.sources:
                if (is_h, c) == (magnetic, i):
                    current = amps * jnp.asarray(wave)[t]
                    if self.real:
                        current = current.real
                    x = x.ravel().at[indices].add(-current).reshape(self.shape)
            out.append(self.wall(x, i, magnetic))
        return tuple(out), tuple(aux)

    def constitutive(self, raw, prev, field, magnetic):
        out = list(raw)
        for i in range(3):
            if (i, not magnetic) not in self.profiles or not self.active(i, magnetic):
                continue
            minus, plus, _ = self.profiles[i, not magnetic]
            out[i] = jnp.where(
                (minus != 1) | (plus != 1),
                field[i] + (plus * raw[i] - minus * prev[i]),
                raw[i],
            )
        return tuple(out)

    def flux_from_spectra(self, spectra):
        if len(spectra) != len(self.flux_planes) or any(
            s.shape != m.shape for s, m in zip(spectra, self.flux_planes)
        ):
            raise ValueError(
                "Expected one set of Fourier fields per flux plane with matching shapes"
            )
        powers = tuple(m.read(s) for m, s in zip(self.flux_planes, spectra))
        return tuple(
            sum(weight * powers[index] for weight, index in group)
            for group in self.groups
        )

    def electric_response(self, field, i, diagonal, row):
        value = diagonal * field[i]
        for j, coeff in row.items():
            # Both chi1inv and sigma use Meep's staggered tensor product.
            product = coeff * (
                field[j] + _shift(field[j], j, False, self.metal, self.phase)
            )
            value = value + 0.25 * self.wall(
                product + _shift(product, i, True, self.metal, self.phase), i, False
            )
        return value

    def update(self, inverse, state, t):
        # B and D are flux densities. ub and ud hold split PML fields.
        # w is the old dielectric response before the longitudinal PML update.
        b, d, h, e, ub, ud, w, polarization, spectra = state
        bn, ub = self.advance(b, ub, e, t, True)
        h = self.connect(self.constitutive(bn, b, h, True), True)
        if self.profiles and not self.store_w:
            w = tuple(inverse[i] * d[i] for i in range(3))
        d, ud = self.advance(d, ud, h, t, False)
        # Keep D for the curl update. Only the constitutive law uses D - sum(P).
        free = list(d)
        for pole, (p, _) in zip(self.poles, polarization):
            free[pole.axis] = free[pole.axis] - p
        if any(self.couplings):
            free = self.connect(free, False)
        wn = tuple(
            (
                self.electric_response(free, i, inverse[i], row)
                if self.active(i, False)
                else d[i]
            )
            for i, row in enumerate(self.couplings)
        )
        if any(p.couplings for p in self.poles):
            wn = self.connect(wn, False)
        e = self.connect(self.constitutive(wn, w, e, False), False)
        # Like update_pols.cpp, drive each pole with W before longitudinal PML.
        pn = []
        for pole, (p, delta) in zip(self.poles, polarization):
            drive = self.electric_response(wn, pole.axis, pole.sigma, pole.couplings)
            if pole.couplings:
                drive = jnp.where(pole.sigma != 0, drive, 0)
            # Carry P[n] - P[n-1] to avoid cancellation in the second difference
            # at small time steps. Drude poles have no restoring force.
            delta = pole.retention * delta + pole.drive * (
                drive if pole.drude else drive - p
            )
            pn.append((p + delta, delta))
        spectra = tuple(
            m.accumulate(s, e, h, t) for m, s in zip(self.monitors, spectra)
        )
        return (
            bn,
            d,
            h,
            e,
            ub,
            ud,
            wn if self.store_w else (),
            tuple(pn),
            spectra,
        ), None

    def solve(self, inverse):
        if inverse.shape != (3, *self.shape):
            raise ValueError(
                f"Expected inverse permittivity of shape {(3, *self.shape)}"
            )
        if jnp.iscomplexobj(inverse):
            raise TypeError("Expected a real inverse dielectric map")
        inverse = jnp.asarray(inverse, dtype=self.dtype)

        field_dtype = (
            self.dtype if self.real else np.result_type(self.dtype, np.complex64)
        )
        zero = (jnp.zeros(self.shape, field_dtype),) * 3
        aux = zero if self.profiles else ()
        initial = tuple(
            jnp.zeros(m.shape, np.result_type(self.dtype, np.complex64))
            for m in self.monitors
        )
        state = (
            zero,
            zero,
            zero,
            zero,
            aux,
            aux,
            zero if self.store_w else (),
            ((zero[0], zero[0]),) * len(self.poles),
            initial,
        )
        update = partial(self.update, inverse)
        if self.condition is None:
            state = _scan(update, state, self.steps)
            steps, converged = self.steps, None
        else:
            state, steps, converged = _scan_until(
                update, state, self.steps, self.source_end, self.condition
            )
        _, _, h, e, _, _, _, _, spectra = state
        dft = tuple(
            m.read(s)
            for m, s in zip(self.field_regions, spectra[len(self.flux_planes) :])
        )
        spectra = spectra[: len(self.flux_planes)]
        flux = self.flux_from_spectra(spectra)
        return Result(jnp.stack(e), jnp.stack(h), flux, spectra, dft, steps, converged)


class Plan:
    """A fixed grid, source schedule and monitor layout reusable across materials."""

    def __init__(self, sim, steps, device, dtype, condition, start):
        data = mp._get_yee_data(sim.fields, steps, dtype == np.float32)
        solver = _Yee(sim, steps, dtype, data, condition, start)
        self.steps = steps
        self.dt = sim.fields.dt
        self.shape = solver.shape
        self.inverse_epsilon = jax.device_put(data[0], device)
        self._solve = jax.jit(solver.solve)
        self.flux_from_spectra = jax.jit(solver.flux_from_spectra)

    def run(self, inverse_epsilon=None):
        """Start from zero fields. Pass a (3, nx, ny, nz) inverse dielectric map."""
        if inverse_epsilon is None:
            return self._solve(self.inverse_epsilon)
        return self._solve(jax.device_put(inverse_epsilon, self.inverse_epsilon.device))


def _check_positive(name, value):
    if not isinstance(value, Real) or not 0 < value < np.inf:
        raise ValueError(f"{name} must be finite and positive")


def _schedule(sim, steps, until, until_after_sources):
    if steps is not None and (type(steps) is not int or steps < 1):
        raise ValueError("steps must be a positive integer")
    if until is not None and until_after_sources is not None:
        raise ValueError("Specify only one of until and until_after_sources")
    after = until_after_sources is not None
    rules = until_after_sources if after else until
    if not isinstance(rules, list):
        rules = [] if rules is None else [rules]

    duration = maximum = np.inf
    condition = None
    for rule in rules:
        if isinstance(rule, Real):
            if not np.isfinite(rule) or rule < 0:
                raise ValueError("Expected a finite, nonnegative duration")
            duration = min(duration, float(rule))
        elif condition is not None:
            raise NotImplementedError("JAX supports only one decay condition")
        elif hasattr(rule, "_field_decay"):
            window, _, _, decay, _ = rule._field_decay
            _check_positive("Field decay window dt", window)
            _check_positive("decay_by", decay)
            condition = partial(_field_decay, *rule._field_decay)
        elif hasattr(rule, "_dft_decay"):
            tol, minimum, limit = rule._dft_decay
            if not isinstance(minimum, Real) or not 0 <= minimum < np.inf:
                raise ValueError("minimum_run_time must be finite and nonnegative")
            if limit is not None:
                _check_positive("maximum_run_time", limit)
                maximum = limit
            precision = np.float64 if jax.config.x64_enabled else np.float32
            _check_positive("tol", tol)
            if tol < np.finfo(precision).eps:
                hint = "Increase tol."
                if precision == np.float32:
                    hint = "Try tol=1e-5 or use JAX_ENABLE_X64=1 and dtype=np.float64."
                raise ValueError(
                    f"tol={tol:g} is below {precision.__name__} precision. {hint}"
                )
            condition = partial(_dft_decay, *rule._dft_decay, precision)
        else:
            raise NotImplementedError(
                "Expected a time, stop_when_fields_decayed or stop_when_dft_decayed"
            )
    if steps is None and not np.isfinite(min(duration, maximum)):
        raise ValueError("Provide steps, a duration or a finite maximum_run_time")

    sim.init_sim()
    dt = sim.fields.dt
    start = sim.fields.last_source_time() if after else 0
    source_end = _step_at(dt, start) if after else 0
    steps = steps or 2**31
    if np.isfinite(duration):
        steps = min(steps, _step_at(dt, start + duration))
    if np.isfinite(maximum):
        # Native maximum_run_time is absolute and uses a strict comparison.
        steps = min(steps, max(source_end, _step_at(dt, maximum, strict=True)))
    if not 0 < steps < 2**31:
        raise ValueError("Run must span 1 to 2**31-1 steps. Check the source end time.")
    return steps, condition, min(source_end, steps + 1)


def prepare(
    sim,
    steps=None,
    *,
    device=None,
    dtype=np.float32,
    until=None,
    until_after_sources=None,
):
    """Initialize a fresh Meep simulation and freeze its configuration for JAX."""
    if mp.count_processors() != 1:
        raise NotImplementedError("JAX time stepping requires a single process")
    if sim.fields is not None:
        raise ValueError("Pass a fresh simulation or call reset_meep() first")
    dtype = np.dtype(dtype).type
    if dtype not in (np.float32, np.float64):
        raise ValueError("Expected float32 or float64")
    if dtype == np.float64 and (not jax.config.x64_enabled or mp.is_single_precision()):
        raise ValueError(
            "Double precision requires JAX_ENABLE_X64=1 and double-precision Meep"
        )
    if sim.dimensions not in (2, 3) or any(sim.bfast_scaled_k):
        raise NotImplementedError("Expected Cartesian fields without BFAST")
    if any(not isinstance(s, mp.Mirror) for s in sim.symmetries):
        raise NotImplementedError("JAX supports mirror symmetries only")
    if sim.load_fields_file:
        raise NotImplementedError("JAX cannot resume a field checkpoint")
    for monitor in sim.dft_objects:
        if isinstance(monitor, mp.DftFields):
            fields, *_, centered, _, persist = monitor.args
            for component in fields:
                _component(component)
            if not centered or persist:
                raise NotImplementedError(
                    "JAX requires yee_grid=False and persist=False for DFT fields"
                )
            continue
        if not isinstance(monitor, mp.DftFlux):
            raise NotImplementedError("Expected flux or centered DFT field monitors")
        if any(complex(region.weight).imag for region in monitor.regions):
            raise NotImplementedError("JAX requires real flux weights")
        # add_mode_monitor also returns DftFlux, but can disable centering.
        if monitor.func == sim._add_mode_monitor and monitor.args[2]:
            raise NotImplementedError(
                "JAX requires centered mode monitors (yee_grid=False)"
            )
    steps, condition, start = _schedule(sim, steps, until, until_after_sources)
    if sim.timestep() != 0:
        raise ValueError("JAX requires a simulation at time zero")
    # Keep native monitors usable for sim.run() if plan construction fails.
    # reset_meep() would discard the caller's monitor registrations.
    sim._evaluate_dft_objects()
    sim._check_material_frequencies()
    return Plan(sim, steps, device, dtype, condition, start)
