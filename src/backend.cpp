/* Copyright (C) 2005-2026 Massachusetts Institute of Technology
%
%  This program is free software; you can redistribute it and/or modify
%  it under the terms of the GNU General Public License as published by
%  the Free Software Foundation; either version 2, or (at your option)
%  any later version.
%
%  This program is distributed in the hope that it will be useful,
%  but WITHOUT ANY WARRANTY; without even the implied warranty of
%  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%  GNU General Public License for more details.
%
%  You should have received a copy of the GNU General Public License
%  along with this program; if not, write to the Free Software Foundation,
%  Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
*/

/* The core side of the optional accelerator backend interface (src/meep/backend.hpp):
   attaching a backend, coherence between the host and device copies, the stepping loop,
   and field probes. */

#include <map>
#include <string>
#include <string.h>
#include <stdlib.h>

#include "config.h"
#ifdef HAVE_DLFCN_H
#include <dlfcn.h>
#include <unistd.h>
#endif
#include "meep.hpp"
#include "meep_internals.hpp"
#include "meep/backend.hpp"

using namespace std;

namespace meep {

fields_backend *make_mock_backend(const fields &f);        // backend_mock.cpp
fields_backend *make_mock_probes_backend(const fields &f); // backend_mock.cpp

// the backends built into libmeep
static map<string, backend_factory> &backend_registry() {
  static map<string, backend_factory> registry{
      {"mock", make_mock_backend},
      {"mock-probes", make_mock_probes_backend},
  };
  return registry;
}

void register_backend(const char *name, backend_factory make) { backend_registry()[name] = make; }

/* The GPU backends are libraries of their own (configure --with-cuda and --with-hip, src/cuda and
   src/hip), so that libmeep does not depend on a GPU runtime.  The library of a backend is loaded
   the first time the backend is asked for, from the directories in the environment variable
   MEEP_BACKEND_PATH and then from where it is installed, and it registers its backends if this
   process has a GPU for them.  A library from another build of Meep is refused, since it uses
   the internals of libmeep. */
#ifndef MEEP_LIBRARY_SUFFIX // "_single" for libmeep_single (configure --with-precision=both)
#define MEEP_LIBRARY_SUFFIX ""
#endif
static const char *backend_library(const string &name) {
  if (name == "cuda") return "meep-cuda" MEEP_LIBRARY_SUFFIX ".so";
  if (name == "hip") return "meep-hip" MEEP_LIBRARY_SUFFIX ".so";
  return NULL;
}

// Load the library of backend `name`.  False if it has none or none is found, or, with the reason
// in `error`, if the library cannot be used.
static bool load_backend_library(const string &name, string &error) {
  const char *library = backend_library(name);
  if (!library) return false;
#ifdef HAVE_DLFCN_H
  const char *path = getenv("MEEP_BACKEND_PATH");
  const string dirs = string(path ? path : "") + ":" + MEEP_BACKEND_LIBDIR;
  for (size_t start = 0, end; start <= dirs.size(); start = end + 1) {
    end = dirs.find(':', start);
    if (end == string::npos) end = dirs.size();
    const string file = dirs.substr(start, end - start) + "/" + library;
    if (end == start || access(file.c_str(), F_OK)) continue;
    void *handle = dlopen(file.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!handle) {
      error = dlerror();
      if (name == "hip")
        error += " (the HIP backend needs the ROCm runtime it was built with on the library path, "
                 "e.g. /opt/rocm/lib)";
      return false;
    }
    typedef const char *(*init_function)(const char *);
    init_function init = (init_function)dlsym(handle, "meep_backend_library_init");
    const char *why = init ? init(MEEP_BACKEND_BUILD_ID) : "not a Meep backend library";
    if (why) {
      error = file + ": " + why;
      return false;
    }
    return true;
  }
#endif
  return false;
}

// the backends that can be used in this process: GPU backends only if they find a GPU
vector<string> registered_backends() {
  string error;
  for (const char *name : {"cuda", "hip"}) // whichever libraries load and find a GPU
    if (!backend_registry().count(name)) load_backend_library(name, error);
  vector<string> names;
  for (const auto &entry : backend_registry())
    names.push_back(entry.first);
  return names;
}

void fields::set_backend(fields_backend *b) {
  if (backend) {
    host_read(BACKEND_ALL);
    delete backend;
    backend = NULL;
  }
  host_stale = device_stale = 0;
  if (!b) return;
  backend = b;
  backend_busy = true;
  b->attach(*this);
  backend_busy = false;
  /* Nothing is allocated here: sources, initial fields or monitors added after attaching
     can still change which arrays exist (polarization state is sized by the field
     components present when it is first allocated), so the arrays are allocated, as on the
     CPU path, just before the first step, which then uploads both scopes.  The host copy
     stays current until that step. */
  backend_seen = epochs;
  device_stale = BACKEND_ALL;
  if (!allow_cpu_fallback) {
    const string why = b->unsupported(*this);
    if (!why.empty())
      meep::abort("the %s backend cannot run this simulation, and allow_cpu_fallback is false: %s",
                  b->name(), why.c_str());
  }
}

bool fields::use_backend(const char *name) {
  if (!name || !*name || !strcmp(name, "cpu")) {
    set_backend(NULL);
    return true;
  }
  auto it = backend_registry().find(name);
  if (it == backend_registry().end()) {
    string error;
    if (!load_backend_library(name, error)) {
      if (!error.empty()) meep::abort("cannot load the %s backend: %s", name, error.c_str());
      return false;
    }
    it = backend_registry().find(name);
    if (it == backend_registry().end()) return false;
  }
  set_backend(it->second(*this));
  return true;
}

const char *fields::backend_name() const { return backend ? backend->name() : "cpu"; }

void fields::host_read(int scope) const {
  if (!backend || backend_busy) return;
  const int stale = scope & host_stale;
  if (!stale) return;
  backend_busy = true;
  backend->download(const_cast<fields &>(*this), stale);
  backend_busy = false;
  host_stale &= ~stale;
  backend_stats.downloads++;
}

void fields::host_write(int scope) {
  if (!backend || backend_busy) return;
  host_stale &= ~scope;
  device_stale |= scope;
}

bool fields::read_points(int ic, component c, size_t n, const ptrdiff_t *idx,
                         complex<double> *out) const {
  if (!backend || backend_busy || !(host_stale & BACKEND_FIELDS)) return false;
  backend_busy = true;
  const bool gathered = backend->gather(*this, ic, c, n, idx, out);
  backend_busy = false;
  if (gathered) return true;
  host_read(BACKEND_FIELDS);
  return false;
}

/* Allocate everything the next timestep would allocate lazily, in the order the step would
   allocate it, and reconnect the chunks if that changed which arrays exist.  Collective. */
void fields::prepare_for_step() {
  for (int i = 0; i < num_chunks; i++)
    chunks[i]->s->update_condinv();
  prepare_step_db(B_stuff);
  prepare_update_eh(H_stuff);
  prepare_update_pols(H_stuff);
  prepare_step_db(D_stuff);
  prepare_update_eh(E_stuff);
  prepare_update_pols(E_stuff);
  connect_chunks();
}

/* Before backend steps: prepare_for_step(), and upload what the host changed.  After a
   structural change (an epoch, changed_materials, or a new backend), the host copy is made
   current first, so that arrays prepare_for_step() allocates start from current values, and
   the affected scopes are uploaded afterwards: a backend can rebuild everything that changed
   from the host arrays. */
void fields::prepare_backend_step() {
  const bool fields_changed = changed_materials || epochs.sources != backend_seen.sources ||
                              epochs.materials != backend_seen.materials ||
                              epochs.layout != backend_seen.layout ||
                              epochs.cyl_m != backend_seen.cyl_m;
  const bool dfts_changed = epochs.dfts != backend_seen.dfts;
  if (fields_changed) host_read(BACKEND_FIELDS);
  if (dfts_changed) host_read(BACKEND_DFT);
  prepare_for_step();
  if (fields_changed) device_stale |= BACKEND_FIELDS;
  if (dfts_changed) device_stale |= BACKEND_DFT;
  backend_seen = epochs;
  if (device_stale) {
    backend_busy = true;
    backend->upload(*this, device_stale);
    backend_busy = false;
    device_stale = 0;
    backend_stats.uploads++;
  }
}

void fields::run_steps(int n) {
  while (n > 0) {
    if (backend && !backend_suspended && !synchronized_magnetic_fields) {
      prepare_backend_step();
      backend_busy = true;
      am_now_working_on(Stepping);
      const int taken = backend->advance(*this, n);
      finished_working();
      backend_busy = false;
      if (taken > 0) {
        host_stale = BACKEND_ALL;
        backend_stats.backend_steps += taken;
        changed_materials = false; // any material changes were handled in connect_chunks()
        n -= taken;
        continue;
      }
    }
    if (backend && !backend_suspended && !allow_cpu_fallback) {
      const string why = backend->unsupported(*this);
      meep::abort("the %s backend cannot take this step, and allow_cpu_fallback is false%s%s",
                  backend->name(), why.empty() ? "" : ": ", why.c_str());
    }
    host_read(BACKEND_ALL);
    cpu_step();
    if (backend) {
      device_stale = BACKEND_ALL;
      backend_stats.fallback_steps++;
    }
    n--;
  }
}

complex<double> fields::probe_terms(component c, const vec &loc, vector<probe_term> &terms) const {
  if (is_derived(c) || c == Dielectric || c == Permeability || c == NO_COMPONENT)
    meep::abort("field probes need a field component, not %s", component_name(c));
  ivec ilocs[8];
  double w[8];
  gv.interpolate(c, loc, ilocs, w);
  for (int argh = 0; argh < 8 && w[argh]; argh++) {
    // the owner search of get_field(c, ivec): the first chunk that owns the point wins
    ivec iloc = ilocs[argh];
    complex<double> kphase = 1.0;
    locate_point_in_user_volume(&iloc, &kphase);
    bool found = false;
    for (int sn = 0; sn < S.multiplicity() && !found; sn++)
      for (int i = 0; i < num_chunks && !found; i++)
        if (chunks[i]->gv.owns(S.transform(iloc, sn))) {
          found = true;
          if (chunks[i]->is_mine()) {
            const component tc = S.transform(c, sn);
            const ptrdiff_t idx =
                chunks[i]->f[tc][0] ? chunks[i]->gv.index(tc, S.transform(iloc, sn)) : -1;
            terms.push_back(probe_term{i, tc, idx, w[argh], S.phase_shift(c, sn) * kphase});
          }
        }
  }
  if (gv.dim == D2 && loc.in_direction(Z) != 0) // special_kz handling
    return std::polar(1.0, 2 * pi * beta * loc.in_direction(Z));
  return 1.0;
}

// value of a probe from its terms, gathered from the backend; false if unsupported
bool fields::backend_probe_value(const vector<probe_term> &terms, complex<double> &value) const {
  value = 0.0;
  for (const probe_term &term : terms) {
    complex<double> v = 0.0;
    if (term.idx >= 0 && !read_points(term.chunk, term.c, 1, &term.idx, &v)) return false;
    value += term.w * (term.phase * v);
  }
  return true;
}

int fields::run_steps_with_probes(int n, int num_probes, const component *cs, const vec *pts,
                                  int stride, complex<double> *out) {
  if (stride < 1) stride = 1;
  const int t0 = t;
  int samples = 0;
  if (n > 0 && backend && !backend_suspended && !synchronized_magnetic_fields) {
    prepare_backend_step(); // before building the plan: it may allocate the probed arrays
    probe_plan plan(num_probes);
    vector<complex<double> > post_phase(num_probes);
    for (int p = 0; p < num_probes; p++)
      post_phase[p] = probe_terms(cs[p], pts[p], plan[p]);
    backend_busy = true;
    am_now_working_on(Stepping);
    const int taken = backend->advance_with_probes(*this, n, plan, stride, out);
    finished_working();
    backend_busy = false;
    if (taken > 0) {
      if (taken != n || t != t0 + n)
        meep::abort("backend %s took %d of %d probed steps", backend->name(), taken, n);
      host_stale = BACKEND_ALL;
      backend_stats.backend_steps += taken;
      changed_materials = false; // any material changes were handled in connect_chunks()
      for (int k = 1; k <= n; k++)
        if ((t0 + k) % stride == 0) samples++;
      for (int s = 0; s < samples; s++)
        for (int p = 0; p < num_probes; p++)
          if (post_phase[p] != 1.0) out[s * num_probes + p] *= post_phase[p];
    }
  }
  if (t == t0) { // not handled by the backend: step, and read the probes as get_field does
    for (int k = 0; k < n; k++) {
      step();
      if (t % stride == 0) {
        for (int p = 0; p < num_probes; p++)
          out[samples * num_probes + p] = get_field(cs[p], pts[p], false);
        samples++;
      }
    }
  }
  vector<complex<double> > local(out, out + samples * num_probes);
  sum_to_all(local.data(), out, samples * num_probes);
  return samples;
}

} // namespace meep
