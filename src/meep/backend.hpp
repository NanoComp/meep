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

#ifndef MEEP_BACKEND_H
#define MEEP_BACKEND_H

/* Interface for optional accelerator backends.

   A backend is attached to one fields object (fields::set_backend or fields::use_backend) and
   from then on may take its timesteps.  It keeps a device copy of the time-stepped arrays (the
   BACKEND_FIELDS scope: f, f_u, f_w, f_cond, f_bfast and polarization state) and of the DFT
   arrays (BACKEND_DFT).  The core owns the coherence bookkeeping:

   - before each batch of backend steps it calls fields::prepare_for_step(), so that every array
     the step needs exists on the host, and uploads every scope the host changed (both scopes
     before the first step after attaching, and after any structural change);
   - after backend steps the host copy of every scope is stale, and the core calls download()
     for a scope the first time host code reads it (fields::host_read);
   - host code that changes a scope marks it with fields::host_write, and the next step uploads it.

   Structural changes (new sources, DFT monitors, materials, array layout, cylindrical m) bump
   fields::epochs; the backend compares epochs when it is next called and rebuilds what changed.
   Epochs only change inside APIs that every process calls, so a backend never needs a
   collective operation to notice them.

   This header is not installed: a backend reads internal class layouts and must be built
   from the same sources as libmeep. */

#include <complex>
#include <string>
#include <vector>

#include "meep.hpp"

namespace meep {

typedef std::vector<std::vector<probe_term> > probe_plan; // [probe][term]: owned terms only

class fields_backend {
public:
  virtual ~fields_backend() {}

  virtual const char *name() const = 0;

  /* Collective.  Called once by fields::set_backend.  Arrays may still be allocated or
     resized before the first step (sources, initial fields and monitors are often added after
     attaching), so device state is best allocated lazily: the core calls prepare_for_step()
     and upload(BACKEND_ALL) before the first advance. */
  virtual void attach(fields &f) = 0;

  /* Take up to n complete timesteps (sources, boundaries, polarizations, DFTs and t += 1 each)
     and return how many were taken; 0 means "not handled", and the core then takes one host
     step instead.  The answer may only depend on state that is identical on every process, and
     must be re-decided when f.epochs changes rather than with a per-step collective. */
  virtual int advance(fields &f, int n) = 0;

  /* As advance(n), except that after each step that leaves (f.t % stride) == 0 it writes this
     process's partial value of every probe of `plan`, sum over terms of w * (phase * field),
     to out[sample * plan.size() + p], sample = 0, 1, ...  Returns the number of steps taken:
     all n, or 0 (without stepping) if unsupported. */
  virtual int advance_with_probes(fields &f, int n, const probe_plan &plan, int stride,
                                  std::complex<double> *out) {
    (void)f;
    (void)n;
    (void)plan;
    (void)stride;
    (void)out;
    return 0;
  }

  /* Per process, never collective: copy the given scopes device -> host or host -> device. */
  virtual void download(fields &f, int scope) = 0;
  virtual void upload(fields &f, int scope) = 0;

  /* Optional: read n owned points (indices idx) of component c of chunk `chunk` from the device
     copy, without a full download.  Return false if unsupported. */
  virtual bool gather(const fields &f, int chunk, component c, size_t n, const ptrdiff_t *idx,
                      std::complex<double> *out) {
    (void)f;
    (void)chunk;
    (void)c;
    (void)n;
    (void)idx;
    (void)out;
    return false;
  }

  /* A non-empty string names what this configuration cannot run on the backend; it is the
     error message when CPU fallback is disabled (fields::allow_cpu_fallback). */
  virtual std::string unsupported(const fields &f) const {
    (void)f;
    return std::string();
  }

protected:
  /* The private members of fields and fields_chunk that a backend may use, in one place. */
  static void cpu_step(fields &f) { f.cpu_step(); }
  static void calc_sources(fields &f, double time) { f.calc_sources(time); }
  static void connect_chunks(fields &f) { f.connect_chunks(); }
  static int synchronized_magnetic_fields(const fields &f) {
    return f.synchronized_magnetic_fields;
  }
  static void step_source(fields_chunk &fc, field_type ft, bool including_integrated) {
    fc.step_source(ft, including_integrated);
  }
  static bool doing_solve_cw(const fields_chunk &fc) { return fc.doing_solve_cw; }
  // a timer that adds to the time_sink s of f while it exists, as cpu_step times its phases
  static timing_scope with_timing_scope(fields &f, time_sink s) { return f.with_timing_scope(s); }
  // true from a change of materials (or of the field arrays) until the next step that
  // handles it: device copies of the structure arrays must be refreshed
  static bool changed_materials(const fields &f) { return f.changed_materials; }
  /* The step plan of step_db for component c (fields::figure_out_step_plan): the update of c
     takes differences of c_p along d_p (if have_p) and of c_m along d_m (if have_m). */
  struct curl_plan {
    bool have_p, have_m;
    component c_p, c_m;
    direction d_p, d_m;
  };
  /* The boundary exchange of fields::step_boundaries for field type ft, as connect_chunks
     plans it: the receive and send operations of this process's chunks in the order
     step_boundaries runs them, with their peer processes, tags and message sizes.  A message
     holds the values of each connection phase of its chunk pair in the order of
     all_connect_phases, comm_size(f, {ft, phase, pair}) realnums each. */
  static const comms_sequence &comms_schedule(const fields &f, field_type ft) {
    return f.comms_sequence_for_field[ft];
  }
  static size_t comm_size(const fields &f, const comms_key &key) { return f.get_comm_size(key); }
  static curl_plan step_plan(const fields_chunk &fc, component c) {
    curl_plan p;
    p.have_p = fc.have_plus_deriv[c];
    p.have_m = fc.have_minus_deriv[c];
    // figure_out_step_plan sets the other entries only where the have_ flags are set
    p.c_p = p.have_p ? fc.plus_component[c] : c;
    p.c_m = p.have_m ? fc.minus_component[c] : c;
    p.d_p = p.have_p ? fc.plus_deriv_direction[c] : NO_DIRECTION;
    p.d_m = p.have_m ? fc.minus_deriv_direction[c] : NO_DIRECTION;
    return p;
  }
};

typedef fields_backend *(*backend_factory)(const fields &f);

/* What a GPU backend library must have been built with to be loaded by libmeep (backend.cpp):
   the same Meep version and MPI (MEEP_BUILD_ID, config.h) and the same precision. */
#if MEEP_SINGLE
#define MEEP_BACKEND_BUILD_ID MEEP_BUILD_ID " single"
#else
#define MEEP_BACKEND_BUILD_ID MEEP_BUILD_ID " double"
#endif

/* Make a backend available to fields::use_backend under `name` (for example from a static
   initializer of the library that implements it).  Registering an existing name replaces it. */
void register_backend(const char *name, backend_factory make);
std::vector<std::string> registered_backends();

} // namespace meep

#endif // MEEP_BACKEND_H
