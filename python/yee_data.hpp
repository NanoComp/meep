// Copy native Yee coefficients into owned NumPy arrays in Cartesian order.
// The caller holds the GIL. No references to native chunk storage escape.
#include <algorithm>
#include <memory>
#include <typeinfo>
#include "meep_internals.hpp"

// A susceptibility copy contains the pole parameters and ID but no sigma arrays.
// The ID distinguishes separate poles and is shared by their chunk-local copies.
struct yee_pole : meep::lorentzian_susceptibility {
  explicit yee_pole(const meep::lorentzian_susceptibility &s) : lorentzian_susceptibility(s) {}
  PyObject *key() const {
    return Py_BuildValue("(iddi)", get_id(), omega_0, gamma, int(no_omega_0_denominator));
  }
};

using yee_owner = std::unique_ptr<PyObject, decltype(&Py_DecRef)>;

// loop_in_chunks.cpp computes these weights before applying symmetries.
// Integrate the reconstructed monitor once in the original cell coordinates.
namespace meep {
void compute_boundary_weights(grid_volume, const volume &, ivec &, ivec &, bool, vec &, vec &,
                              vec &, vec &);
}

static PyObject *_yee_weights(meep::fields *f, const meep::volume &where) {
  using namespace meep;
  if (!f || where.dim != f->gv.dim || (where.dim != D2 && where.dim != D3))
    return PyErr_Format(PyExc_ValueError, "Expected a Cartesian monitor");
  const auto &g = f->gv;
  const auto shift = zero_ivec(g.dim);
  auto lo = fields::vec2diel_floor(where.get_min_corner(), g.a, shift);
  auto hi = fields::vec2diel_ceil(where.get_max_corner(), g.a, shift);
  vec s0(g.dim), s1(g.dim), e0(g.dim), e1(g.dim);
  compute_boundary_weights(g, where, lo, hi, false, s0, e0, s1, e1);
  yee_owner result(PyList_New(0), Py_DecRef);
  if (!result) return nullptr;
  LOOP_OVER_DIRECTIONS(g.dim, d) {
    const npy_intp n = 1 + (hi.in_direction(d) - lo.in_direction(d)) / 2;
    yee_owner w(PyArray_SimpleNew(1, &n, NPY_DOUBLE), Py_DecRef);
    if (!w) return nullptr;
    auto out = static_cast<double *>(PyArray_DATA((PyArrayObject *)w.get()));
    const double scale = where.in_direction(d) > 0 ? g.inva : 1;
    for (npy_intp j = 0; j < n; ++j)
      out[j] = scale * IVEC_LOOP_WEIGHT1x(s0, s1, e0, e1, j, n, d);
    yee_owner entry(Py_BuildValue("(iO)", lo.in_direction(d), w.get()), Py_DecRef);
    if (!entry || PyList_Append(result.get(), entry.get()) < 0) return nullptr;
  }
  return result.release();
}

// Only reduced axes need an extra boundary plane. On each remaining
// axis, store the periodic image of the high face at index zero.
struct yee_grid {
  const meep::grid_volume &g;
  const meep::ivec origin;
  npy_intp shape[3] = {1, 1, 1};
  bool halo[3] = {};

  explicit yee_grid(const meep::fields *f) : g(f->gv), origin(g.little_corner()) {
    using namespace meep;
    LOOP_OVER_DIRECTIONS(g.dim, d) {
      // Padding can leave a mirrored axis as wide as the original cell.
      for (int sn = 1; sn < f->S.multiplicity(); ++sn)
        halo[d] |= f->S.transform(d, sn).flipped;
      shape[d] = g.num_direction(d) + halo[d];
    }
  }

  npy_intp index(const meep::ivec &p) const {
    const auto r = p - origin;
    return ((r.x() / 2 % shape[0]) * shape[1] + r.y() / 2 % shape[1]) * shape[2] +
           (g.dim == meep::D3 ? r.z() / 2 % shape[2] : 0);
  }

  std::complex<double> high_phase(const meep::fields *f, const meep::ivec &p) const {
    using namespace meep;
    std::complex<double> phase = 1;
    LOOP_OVER_DIRECTIONS(g.dim, d) {
      if (!halo[d] && f->get_boundary(High, d) == Periodic &&
          p.in_direction(d) == g.big_corner().in_direction(d))
        phase *= f->eikna[d];
    }
    return phase;
  }
};

// Resolve a ghost face or monitor once using Meep's component and phase transforms.
static PyObject *_yee_map(meep::fields *f, meep::component c, PyObject *box) {
  using namespace meep;
  int x, y, z, nx, ny, nz;
  if (!PyArg_ParseTuple(box, "iiiiii", &x, &y, &z, &nx, &ny, &nz)) return nullptr;
  if (!f || (f->gv.dim != D2 && f->gv.dim != D3) || c < Ex || c > Hz ||
      component_direction(c) > Z || nx < 1 || ny < 1 || nz < 1)
    return PyErr_Format(PyExc_ValueError, "Expected a nonempty Cartesian field region");
  const npy_intp dims[] = {nx, ny, nz};
  yee_owner indices(PyArray_ZEROS(3, dims, NPY_INTP, 0), Py_DecRef),
      factors(PyArray_ZEROS(3, dims, NPY_CDOUBLE, 0), Py_DecRef);
  if (!indices || !factors) return nullptr;
  auto ix = static_cast<npy_intp *>(PyArray_DATA((PyArrayObject *)indices.get()));
  auto weight = static_cast<std::complex<double> *>(PyArray_DATA((PyArrayObject *)factors.get()));
  const auto &g = f->gv;
  const yee_grid grid(f);
  const auto start = grid.origin + g.iyee_shift(c);
  npy_intp j = 0;
  for (int a = 0; a < nx; ++a)
    for (int b = 0; b < ny; ++b)
      for (int d = 0; d < nz; ++d, ++j) {
        auto point = start + (g.dim == D2 ? ivec(x + a, y + b) : ivec(x + a, y + b, z + d)) * 2;
        auto target = c;
        std::complex<double> phase;
        if (!f->locate_component_point(&target, &point, &phase)) continue;
        ix[j] = grid.index(point);
        weight[j] = phase * grid.high_phase(f, point);
      }
  return Py_BuildValue("(NN)", indices.release(), factors.release());
}

template <typename T> static PyObject *copy_yee_data(meep::fields *f, int steps) {
  using namespace meep;
  using owner = yee_owner;
  if (!f || steps <= 0 || (f->gv.dim != D2 && f->gv.dim != D3) || count_processors() != 1)
    return PyErr_Format(PyExc_ValueError, "Expected a serial Cartesian grid");

  // Initialization hooks can change the grid after Python's input checks.
  if (f->is_phasing())
    return PyErr_Format(PyExc_NotImplementedError, "JAX requires time-independent materials");
  LOOP_OVER_DIRECTIONS(f->gv.dim, d) {
    if (f->user_volume.num_direction(d) < 2)
      return PyErr_Format(
          PyExc_ValueError,
          "JAX requires at least two grid cells per dimension. Use zero z size for 2D.");
    const auto low = f->get_boundary(Low, d);
    if (low != f->get_boundary(High, d) || (low != Metallic && low != Periodic))
      return PyErr_Format(PyExc_NotImplementedError,
                          "JAX requires matching PEC or periodic boundaries on each axis");
  }

  owner tensors(PyDict_New(), Py_DecRef), poles(PyDict_New(), Py_DecRef),
      profiles(PyDict_New(), Py_DecRef), sources(PyList_New(0), Py_DecRef);
  if (!tensors || !poles || !profiles || !sources) return nullptr;
  const yee_grid grid(f);
  const auto &shape = grid.shape;
  // Fill the final (3, nx, ny, nz) array directly, including vacuum chunks.
  const npy_intp dims[] = {3, shape[0], shape[1], shape[2]};
  const npy_intp cells = shape[0] * shape[1] * shape[2];
  const int dtype = sizeof(T) == sizeof(float) ? NPY_FLOAT : NPY_DOUBLE;
  owner inverse(PyArray_SimpleNew(4, dims, dtype), Py_DecRef);
  if (!inverse) return nullptr;
  T *diagonal = static_cast<T *>(PyArray_DATA((PyArrayObject *)inverse.get()));
  std::fill_n(diagonal, 3 * cells, T(1));

  for (int i = 0; i < f->num_chunks; ++i) {
    const fields_chunk &fc = *f->chunks[i];
    const structure_chunk &s = *fc.s;
    if (s.chiP[H_stuff] || s.has_nonlinearities())
      return PyErr_Format(PyExc_NotImplementedError,
                          "Expected linear media with unit permeability");
    FOR_COMPONENTS(c) {
      for (int part = 0; part < (f->is_real ? 1 : 2); ++part) {
        const auto *field = fc.f[c][part];
        if (field && std::any_of(field, field + fc.gv.ntot(), [](realnum x) { return x != 0; }))
          return PyErr_Format(PyExc_NotImplementedError, "JAX requires zero initial fields");
      }
    }
    auto copy_row = [&](PyObject *maps, component c, direction d, const realnum *values) {
      if (d > Z) {
        PyErr_SetString(PyExc_ValueError, "Expected Cartesian permittivity");
        return false;
      }
      T *out = diagonal + d * cells;
      if (maps != tensors.get() || component_direction(c) != d) {
        owner key(Py_BuildValue("(ii)", c, d), Py_DecRef);
        if (!key) return false;
        PyObject *array = PyDict_GetItem(maps, key.get());
        if (!array) {
          owner a(PyArray_ZEROS(3, shape, dtype, 0), Py_DecRef);
          if (!a || PyDict_SetItem(maps, key.get(), a.get()) < 0) return false;
          array = a.get();
        }
        out = static_cast<T *>(PyArray_DATA((PyArrayObject *)array));
      }
      LOOP_OVER_VOL_OWNED(fc.gv, c, j) {
        IVEC_LOOP_ILOC(fc.gv, p);
        const auto k = grid.index(p);
        if (k < 0 || k >= cells) {
          PyErr_SetString(PyExc_ValueError, "Chunk outside the Cartesian grid");
          return false;
        }
        out[k] = values[j];
      }
      // Staggered off-diagonal products also sample neighboring coefficients.
      if (f->S.multiplicity() > 1 && component_direction(c) != d) {
        LOOP_OVER_VOL_NOTOWNED(fc.gv, c, j) {
          IVEC_LOOP_ILOC(fc.gv, p);
          LOOP_OVER_DIRECTIONS(f->gv.dim, a) {
            if (grid.halo[a] && (p.in_direction(a) <= grid.origin.in_direction(a) ||
                                 p.in_direction(a) > f->gv.big_corner().in_direction(a))) {
              out[grid.index(p)] = values[j];
              break;
            }
          }
        }
      }
      return true;
    };
    FOR_COMPONENTS(c) FOR_DIRECTIONS(d) {
      if (s.conductivity[c][d] || (is_magnetic(c) && s.has_chi1inv(c, d)))
        return PyErr_Format(PyExc_NotImplementedError,
                            "Expected zero conductivity and unit permeability");
      if (is_electric(c) && s.has_chi1inv(c, d) && !copy_row(tensors.get(), c, d, s.chi1inv[c][d]))
        return nullptr;
    }
    for (auto *p = s.chiP[E_stuff]; p; p = p->next) {
      if (typeid(*p) != typeid(lorentzian_susceptibility))
        return PyErr_Format(PyExc_NotImplementedError,
                            "Only deterministic electric Lorentz and Drude poles are supported");
      owner key(yee_pole(static_cast<const lorentzian_susceptibility &>(*p)).key(), Py_DecRef);
      if (!key) return nullptr;
      PyObject *sigma = PyDict_GetItem(poles.get(), key.get());
      if (!sigma) {
        owner rows(PyDict_New(), Py_DecRef);
        if (!rows || PyDict_SetItem(poles.get(), key.get(), rows.get()) < 0) return nullptr;
        sigma = rows.get();
      }
      FOR_ELECTRIC_COMPONENTS(c) FOR_DIRECTIONS(d) {
        if (p->sigma[c][d] && !copy_row(sigma, c, d, p->sigma[c][d])) return nullptr;
      }
    }

    LOOP_OVER_DIRECTIONS(f->gv.dim, d) {
      if (s.sigsize[d] <= 1) continue;
      owner key(PyLong_FromLong(d), Py_DecRef);
      if (!key) return nullptr;
      const npy_intp n = 2 * shape[d], dims[] = {2, n};
      PyObject *array = PyDict_GetItem(profiles.get(), key.get());
      if (!array) {
        owner a(PyArray_SimpleNew(2, dims, NPY_DOUBLE), Py_DecRef);
        if (!a || PyDict_SetItem(profiles.get(), key.get(), a.get()) < 0) return nullptr;
        array = a.get();
        std::fill_n(static_cast<double *>(PyArray_DATA((PyArrayObject *)array)), 2 * n, 1.0);
      }
      double *out = static_cast<double *>(PyArray_DATA((PyArrayObject *)array));
      const int offset = (fc.gv.little_corner() - grid.origin).in_direction(d);
      if (offset < 0) return PyErr_Format(PyExc_ValueError, "PML outside the Cartesian grid");
      for (int j = 0; j < s.sigsize[d] && offset + j < n; ++j) {
        out[offset + j] = s.kap[d][j] - s.sig[d][j];
        out[n + offset + j] = s.kap[d][j] + s.sig[d][j];
      }
    }

    for (auto ft : {D_stuff, B_stuff}) {
      for (const auto &src : fc.get_sources(ft)) {
        if (src.t()->is_integrated || src.needs_boundary_fix)
          return PyErr_Format(PyExc_NotImplementedError, "Expected ordinary interior currents");
        const npy_intp n = src.num_points(), nt = steps;
        owner indices(PyArray_SimpleNew(1, &n, NPY_INTP), Py_DecRef),
            amplitudes(PyArray_SimpleNew(1, &n, NPY_CDOUBLE), Py_DecRef),
            wave(PyArray_SimpleNew(1, &nt, NPY_CDOUBLE), Py_DecRef);
        if (!indices || !amplitudes || !wave) return nullptr;
        auto ix = static_cast<npy_intp *>(PyArray_DATA((PyArrayObject *)indices.get()));
        auto amp =
            static_cast<std::complex<double> *>(PyArray_DATA((PyArrayObject *)amplitudes.get()));
        auto current =
            static_cast<std::complex<double> *>(PyArray_DATA((PyArrayObject *)wave.get()));
        for (npy_intp j = 0; j < n; ++j) {
          const auto p = fc.gv.iloc(src.c, src.index_at(j));
          ix[j] = grid.index(p);
          amp[j] = src.amplitude(j) * std::conj(grid.high_phase(f, p));
        }
        for (int j = 0; j < steps; ++j)
          current[j] = src.t()->current((j + (ft == D_stuff ? 0.5 : 0)) * f->dt, f->dt) * f->dt;
        owner entry(Py_BuildValue("(iOOO)", src.c, indices.get(), amplitudes.get(), wave.get()),
                    Py_DecRef);
        if (!entry || PyList_Append(sources.get(), entry.get()) < 0) return nullptr;
      }
    }
  }
  Py_complex phase[] = {{1, 0}, {1, 0}, {1, 0}};
  LOOP_OVER_DIRECTIONS(f->gv.dim, d) {
    if (!grid.halo[d] && !f->is_real && f->get_boundary(Low, d) == Periodic)
      phase[d] = {f->eikna[d].real(), f->eikna[d].imag()};
  }
  return Py_BuildValue("(OOOOO(DDD))", inverse.get(), tensors.get(), profiles.get(), sources.get(),
                       poles.get(), &phase[0], &phase[1], &phase[2]);
}

static PyObject *_get_yee_data(meep::fields *f, int steps, bool single) {
  return single ? copy_yee_data<float>(f, steps) : copy_yee_data<double>(f, steps);
}
