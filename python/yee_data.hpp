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

template <typename T> static PyObject *copy_yee_data(meep::fields *f, int steps) {
  using namespace meep;
  using owner = std::unique_ptr<PyObject, decltype(&Py_DecRef)>;
  if (!f || steps <= 0 || !f->is_real || (f->gv.dim != D2 && f->gv.dim != D3) ||
      count_processors() != 1 || f->S.multiplicity() != 1)
    return PyErr_Format(PyExc_ValueError,
                        "Expected a serial, real Cartesian grid without symmetry");

  if (f->gv.nx() < 2 || f->gv.ny() < 2 || (f->gv.dim == D3 && f->gv.nz() < 2))
    return PyErr_Format(
        PyExc_ValueError,
        "JAX requires at least two grid cells per dimension. Use zero z size for 2D.");

  // Initialization hooks can change the grid after Python's input checks.
  if (f->is_phasing())
    return PyErr_Format(PyExc_NotImplementedError, "JAX requires time-independent materials");
  LOOP_OVER_DIRECTIONS(f->gv.dim, d) {
    const auto low = f->get_boundary(Low, d);
    if (low != f->get_boundary(High, d) || (low != Metallic && low != Periodic))
      return PyErr_Format(PyExc_NotImplementedError,
                          "JAX requires matching PEC or periodic boundaries on each axis");
  }

  owner tensors(PyDict_New(), Py_DecRef), poles(PyDict_New(), Py_DecRef),
      profiles(PyDict_New(), Py_DecRef), sources(PyList_New(0), Py_DecRef);
  if (!tensors || !poles || !profiles || !sources) return nullptr;
  const ivec origin = f->gv.little_corner();
  const npy_intp shape[] = {f->gv.nx(), f->gv.ny(), std::max(1, f->gv.nz())};
  // Fill the final (3, nx, ny, nz) array directly, including vacuum chunks.
  const npy_intp dims[] = {3, shape[0], shape[1], shape[2]};
  const npy_intp cells = shape[0] * shape[1] * shape[2];
  const int dtype = sizeof(T) == sizeof(float) ? NPY_FLOAT : NPY_DOUBLE;
  owner inverse(PyArray_SimpleNew(4, dims, dtype), Py_DecRef);
  if (!inverse) return nullptr;
  T *diagonal = static_cast<T *>(PyArray_DATA((PyArrayObject *)inverse.get()));
  std::fill_n(diagonal, 3 * cells, T(1));

  // Unshifted components own the high face. Store its periodic image at zero.
  auto index = [&](const ivec &p) {
    const ivec r = p - origin;
    return ((r.x() / 2 % shape[0]) * shape[1] + r.y() / 2 % shape[1]) * shape[2] +
           (f->gv.dim == D3 ? r.z() / 2 % shape[2] : 0);
  };

  for (int i = 0; i < f->num_chunks; ++i) {
    const fields_chunk &fc = *f->chunks[i];
    const structure_chunk &s = *fc.s;
    if (s.chiP[H_stuff] || s.has_nonlinearities())
      return PyErr_Format(PyExc_NotImplementedError,
                          "Expected linear media with unit permeability");
    FOR_COMPONENTS(c) {
      const auto *field = fc.f[c][0];
      if (field && std::any_of(field, field + fc.gv.ntot(), [](realnum x) { return x != 0; }))
        return PyErr_Format(PyExc_NotImplementedError, "JAX requires zero initial fields");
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
        const auto k = index(p);
        if (k < 0 || k >= cells) {
          PyErr_SetString(PyExc_ValueError, "Chunk outside the Cartesian grid");
          return false;
        }
        out[k] = values[j];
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
      const int offset = (fc.gv.little_corner() - origin).in_direction(d);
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
          ix[j] = index(fc.gv.iloc(src.c, src.index_at(j)));
          amp[j] = src.amplitude(j);
        }
        for (int j = 0; j < steps; ++j)
          current[j] = src.t()->current((j + (ft == D_stuff ? 0.5 : 0)) * f->dt, f->dt) * f->dt;
        owner entry(Py_BuildValue("(iOOO)", src.c, indices.get(), amplitudes.get(), wave.get()),
                    Py_DecRef);
        if (!entry || PyList_Append(sources.get(), entry.get()) < 0) return nullptr;
      }
    }
  }
  return Py_BuildValue("(OOOOO)", inverse.get(), tensors.get(), profiles.get(), sources.get(),
                       poles.get());
}

static PyObject *_get_yee_data(meep::fields *f, int steps, bool single) {
  return single ? copy_yee_data<float>(f, steps) : copy_yee_data<double>(f, steps);
}
