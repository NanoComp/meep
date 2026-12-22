/* Copyright (C) 2005-2026 Massachusetts Institute of Technology
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2, or (at your option)
 *  any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software Foundation,
 *  Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
 */

%module(package="meep.mpb") mpb

// the compiled module of the precision that MEEP_PRECISION asks for (see ../_precision.py)
%pythonbegin %{
from .._precision import use_modules as _use_modules

_use_modules(__name__, "_mpb")
%}

%{
#define SWIG_FILE_WITH_INIT

/* this #define from Python's structmember.h, used by swig, conflicts with meep.hpp */
#undef READONLY

#include "pympb.hpp"
#include "meepgeom.hpp"

using namespace py_mpb;
%}

%include "numpy.i"

%{
using namespace meep;
using namespace meep_geom;

#include "config.h"
#include "typemap_utils.cpp"

static int pymatrix_to_matrix(PyObject *po, matrix3x3 *m) {
    vector3 c1, c2, c3;

    PyObject *py_c1 = PyObject_GetAttrString(po, "c1");
    PyObject *py_c2 = PyObject_GetAttrString(po, "c2");
    PyObject *py_c3 = PyObject_GetAttrString(po, "c3");

    if (!pyv3_to_v3(py_c1, &c1) ||
        !pyv3_to_v3(py_c2, &c2) ||
        !pyv3_to_v3(py_c3, &c3)) {

        return 0;
    }

    m->c0 = c1;
    m->c1 = c2;
    m->c2 = c3;

    Py_DECREF(py_c1);
    Py_DECREF(py_c2);
    Py_DECREF(py_c3);

    return 1;
}

static int get_attr_matrix(PyObject *py_obj, matrix3x3 *m, const char *name) {
    PyObject *py_attr = PyObject_GetAttrString(py_obj, name);

    if (!py_attr) {
        PyErr_Format(PyExc_ValueError, "Class attribute '%s' is None\n", name);
        return 0;
    }

    if (!pymatrix_to_matrix(py_attr, m)) {
        return 0;
    }

    Py_XDECREF(py_attr);
    return 1;
}

static int pylattice_to_lattice(PyObject *py_lat, lattice *l) {
    vector3 basis1, basis2, basis3, size, basis_size, b1, b2, b3;
    matrix3x3 basis, metric;

    if (!get_attr_v3(py_lat, &basis1, "basis1") ||
        !get_attr_v3(py_lat, &basis2, "basis2") ||
        !get_attr_v3(py_lat, &basis3, "basis3") ||
        !get_attr_v3(py_lat, &size, "size") ||
        !get_attr_v3(py_lat, &basis_size, "basis_size") ||
        !get_attr_v3(py_lat, &b1, "b1") ||
        !get_attr_v3(py_lat, &b2, "b2") ||
        !get_attr_v3(py_lat, &b3, "b3") ||
        !get_attr_matrix(py_lat, &basis, "basis") ||
        !get_attr_matrix(py_lat, &metric, "metric")) {

        return 0;
    }

    l->basis1 = basis1;
    l->basis2 = basis2;
    l->basis3 = basis3;
    l->size = size;
    l->basis_size = basis_size;
    l->b1 = b1;
    l->b2 = b2;
    l->b3 = b3;
    l->basis = basis;
    l->metric = metric;

    return 1;
}

static PyObject* cnumber_to_pycomplex(cnumber *c) {
    PyObject *result = PyComplex_FromDoubles(c->re, c->im);
    return result;
}

static PyObject* cv3_to_pyv3(cvector3 *cv) {
    PyObject *v3_class = py_vector3_object();

    vector3 r = cvector3_re(*cv);
    vector3 i = cvector3_im(*cv);

    Py_complex x, y, z;
    x.real = r.x;
    x.imag = i.x;
    y.real = r.y;
    y.imag = i.y;
    z.real = r.z;
    z.imag = i.z;

    PyObject *args = Py_BuildValue("(DDD)", &x, &y, &z);
    PyObject *py_v = PyObject_Call(v3_class, args, NULL);

    Py_DECREF(args);

    return py_v;
}

static PyObject* cmatrix3x3_to_pymatrix(cmatrix3x3 *m) {
    PyObject *c1 = cv3_to_pyv3(&m->c0);
    PyObject *c2 = cv3_to_pyv3(&m->c1);
    PyObject *c3 = cv3_to_pyv3(&m->c2);

    PyObject *geom_mod = get_geom_mod();
    PyObject *matrix_class = PyObject_GetAttrString(geom_mod, "Matrix");

    PyObject *args = Py_BuildValue("(OOO)", c1, c2, c3);
    PyObject *res = PyObject_Call(matrix_class, args, NULL);

    Py_DECREF(c1);
    Py_DECREF(c2);
    Py_DECREF(c3);
    Py_DECREF(matrix_class);
    Py_DECREF(args);

    return res;
}

static mpb_real field_integral_energy_callback(mpb_real energy, mpb_real epsilon, vector3 p, void *data) {
    PyObject *py_func = (PyObject*)data;
    PyObject *py_energy = PyFloat_FromDouble(energy);
    PyObject *py_epsilon = PyFloat_FromDouble(epsilon);
    PyObject *py_p = v3_to_pyv3(&p);

    PyObject *result = PyObject_CallFunctionObjArgs(py_func, py_energy, py_epsilon, py_p, NULL);

    Py_DECREF(py_energy);
    Py_DECREF(py_epsilon);
    Py_DECREF(py_p);

    if (!result) { abort_with_stack_trace(); }

    mpb_real res = PyFloat_AsDouble(result);
    Py_DECREF(result);

    return res;
}


 static cnumber field_integral_callback(cvector3 F, mpb_real epsilon, vector3 p, void *data) {
     PyObject *py_func = (PyObject*)data;
     PyObject *py_F = cv3_to_pyv3(&F);
     PyObject *py_epsilon = PyFloat_FromDouble(epsilon);
     PyObject *py_p = v3_to_pyv3(&p);

     PyObject *result = PyObject_CallFunctionObjArgs(py_func, py_F, py_epsilon, py_p, NULL);

     Py_DECREF(py_F);
     Py_DECREF(py_epsilon);
     Py_DECREF(py_p);

     if (!result) { abort_with_stack_trace(); }

     cnumber res;
     res.re = PyComplex_RealAsDouble(result);
     res.im = PyComplex_ImagAsDouble(result);
     Py_DECREF(result);

     return res;
 }
%}

%include "std_string.i"
%include "numpy.i"
%init %{
    import_array();
%}

%import "meep.i"

%numpy_typemaps(std::complex<mpb_real>, NPY_CDOUBLE, int);
%numpy_typemaps(mpb_real, NPY_DOUBLE, int);

%apply (std::complex<mpb_real>* INPLACE_ARRAY1, int DIM1) {
    (std::complex<mpb_real>* cdata, int size)
};

%apply (double* INPLACE_ARRAY1, int DIM1) {
    (double* data, int size)
};

%apply (mpb_real* INPLACE_ARRAY1, int DIM1) {
    (mpb_real* d_in_re, int size_in_re),
    (mpb_real* d_in_im, int size_in_im),
    (mpb_real* d_out_re, int size_out_re),
    (mpb_real* d_out_im, int size_out_im)
}

%apply int INPLACE_ARRAY1[ANY] {
    int n_in[3],
    int n_out[3]
}

%apply double INPLACE_ARRAY2[ANY][ANY] {
    double data[3][3]
};

%apply material_type {
    meep_geom::material_data*
};

%apply double { mpb_real };

%typemap(in) lattice {
    if (!pylattice_to_lattice($input, &$1)) {
        PyErr_PrintEx(0);
        SWIG_fail;
    }
}

%typemap(in) matrix3x3 {
   if (!pymatrix_to_matrix($input, &$1)) {
       PyErr_PrintEx(0);
       SWIG_fail;
   }
}

%typemap(in) mpb_real *kvector (mpb_real tmp[3]){
    if (PyList_Size($input) == 0) {
        $1 = NULL;
    }
    else {
        for (Py_ssize_t i = 0; i < 3; ++i) {
            PyObject *pyo = PyList_GetItem($input, i);
            tmp[i] = (mpb_real)PyFloat_AsDouble(pyo);
        }
        $1 = tmp;
    }
}

%typemap(in) double resolution[3] (double temp[3]) {

    for (Py_ssize_t i = 0; i < 3; ++i) {
        temp[i] = PyFloat_AsDouble(PyList_GetItem($input, i));
    }
    $1 = &temp[0];
}

%typemap(out) std::vector<mpb_real> {
    Py_ssize_t n = $1.size();

    $result = PyList_New(n);

    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject *freq = PyFloat_FromDouble($1.operator[](i));
        PyList_SetItem($result, i, freq);
    }
}

%typemap(out) std::vector<int> {
    Py_ssize_t n = $1.size();

    $result = PyList_New(n);

    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject *dim = PyLong_FromLong($1.operator[](i));
        PyList_SetItem($result, i, dim);
    }
}

%typemap(out) cnumber {
    $result = cnumber_to_pycomplex(&$1);

    if (!$result) {
        SWIG_fail;
    }
}

%typemap(out) vector3 {
    $result = v3_to_pyv3(&$1);

    if (!$result) {
        SWIG_fail;
    }
}

%typemap(out) cvector3 {
    $result = cv3_to_pyv3(&$1);

    if (!$result) {
        SWIG_fail;
    }
}

%typemap(out) cmatrix3x3 {
    $result = cmatrix3x3_to_pymatrix(&$1);

    if (!$result) {
        SWIG_fail;
    }
}

%typemap(in) (py_mpb::field_integral_func field_func,
              py_mpb::field_integral_energy_func energy_func,
              void *py_func) {
    $1 = field_integral_callback;
    $2 = field_integral_energy_callback;
    $3 = (void*)$input;
}

%typecheck(SWIG_TYPECHECK_POINTER, fragment="NumPy_Fragments") std::complex<double>* cdata {
    $1 = is_array($input) || $input == Py_None;
}

%typemap(in) std::complex<double>* cdata {
    if ($input != Py_None) {
        $1 = (std::complex<double> *)array_data($input);
    }
    else {
        $1 = NULL;
    }
}

%apply double { number };

%rename(verbosity) mpb_verbosity;
%include "pympb.hpp"

const int MPB_VERSION_MAJOR;
const int MPB_VERSION_MINOR;
const int MPB_VERSION_PATCH;

%pythoncode %{
    __version__ = (_mpb.cvar.MPB_VERSION_MAJOR, _mpb.cvar.MPB_VERSION_MINOR, _mpb.cvar.MPB_VERSION_PATCH)

    from meep.simulation import verbosity
    verbosity.add_verbosity_var(_mpb.cvar, 'mpb', 1)

    from .solver import (
        MPBArray,
        ModeSolver,
        output_hfield,
        output_hfield_x,
        output_hfield_y,
        output_hfield_z,
        output_bfield,
        output_bfield_x,
        output_bfield_y,
        output_bfield_z,
        output_dfield,
        output_dfield_x,
        output_dfield_y,
        output_dfield_z,
        output_efield,
        output_efield_x,
        output_efield_y,
        output_efield_z,
        output_charge_density,
        output_bpwr,
        output_dpwr,
        output_tot_pwr,
        output_dpwr_in_objects,
        output_poynting,
        output_poynting_x,
        output_poynting_y,
        output_poynting_z,
        output_at_kpoint,
        display_group_velocities,
        display_yparities,
        display_zparities,
        fix_hfield_phase,
        fix_bfield_phase,
        fix_dfield_phase,
        fix_efield_phase,
    )

    from .mpb_data import (
        MPBData,
    )

%}
