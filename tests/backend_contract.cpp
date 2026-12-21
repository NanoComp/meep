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

/* Contract tests for the optional backend interface (src/meep/backend.hpp), run with the
   reference "mock" backends, which keep their data away from the host between calls, and with
   the GPU backends of this build that find their GPU. Every result must be bitwise identical to
   running without a backend. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

#include <meep.hpp>
#include "meep/backend.hpp" // registered_backends
using namespace meep;
using std::complex;
using std::vector;

static double eps_slab(const vec &p) { return fabs(p.y()) < 0.5 ? 4.0 : 1.0; }

static grid_volume cell2d(double sx, double sy) {
  grid_volume gv = vol2d(sx, sy, 10);
  gv.center_origin();
  return gv;
}

static void check(bool ok, const char *what) {
  if (!ok) meep::abort("FAILED: %s\n", what);
  master_printf("passed: %s\n", what);
}

static bool same(complex<double> a, complex<double> b) { return memcmp(&a, &b, sizeof(a)) == 0; }

static bool same_epochs_everywhere(const backend_epochs &e) {
  const unsigned long v[5] = {e.sources, e.dfts, e.materials, e.layout, e.cyl_m};
  for (int i = 0; i < 5; i++)
    if (max_to_all(double(v[i])) != -max_to_all(-double(v[i]))) return false;
  return true;
}

struct run_result {
  vector<complex<double> > probes; // Ez at a point after every step
  vector<double> flux;
  complex<double> final_field;
};

/* A 2d slab waveguide with PML, a dispersive-free dielectric, a flux monitor and a point
   probe; `backend` is attached after `attach_at` steps and detached after `detach_at`. */
static run_result run(const char *backend, int attach_at, int detach_at, int nsteps) {
  grid_volume gv = cell2d(8.0, 6.0);
  structure s(gv, eps_slab, pml(1.0), identity(), 4);
  fields f(&s);
  f.add_point_source(Ez, 0.25, 0.5, 0.0, 4.0, vec(-2.0, 0.0));
  dft_flux flux = f.add_dft_flux_plane(volume(vec(2.0, -1.5), vec(2.0, 1.5)), 0.2, 0.3, 5);
  run_result r;
  for (int k = 0; k < nsteps; k++) {
    if (k == attach_at) check(f.use_backend(backend), "use_backend");
    if (k == detach_at) f.use_backend("cpu");
    f.step();
    r.probes.push_back(f.get_field(Ez, vec(1.1, 0.3)));
  }
  double *fl = flux.flux();
  r.flux.assign(fl, fl + 5);
  delete[] fl;
  r.final_field = f.get_field(Hx, vec(0.5, 0.2));
  return r;
}

static bool same_results(const run_result &a, const run_result &b) {
  if (a.probes.size() != b.probes.size()) return false;
  for (size_t i = 0; i < a.probes.size(); i++)
    if (!same(a.probes[i], b.probes[i])) return false;
  for (size_t i = 0; i < a.flux.size(); i++)
    if (memcmp(&a.flux[i], &b.flux[i], sizeof(double))) return false;
  return same(a.final_field, b.final_field);
}

// the backends under test: the mocks, and the GPU backends of this build that find their GPU (a
// build can have both "cuda" and "hip", and a machine one kind of GPU)
static vector<const char *> backends_under_test() {
  static vector<const char *> b;
  if (!b.empty()) return b;
  b = {"mock", "mock-probes"};
  const vector<std::string> names = registered_backends();
  for (const char *gpu : {"cuda", "hip"}) {
    if (std::find(names.begin(), names.end(), gpu) == names.end()) continue;
    try {
      structure s(cell2d(1.0, 1.0), eps_slab);
      fields f(&s);
      f.use_backend(gpu);
      f.step();
      b.push_back(gpu);
    }
    catch (const std::runtime_error &e) {
      master_printf("skipped: %s (%s)\n", gpu, e.what());
    }
  }
  return b;
}

int main(int argc, char **argv) {
  initialize mpi(argc, argv);
  verbosity = 0;

  const int nsteps = 120;
  const run_result ref = run("cpu", -1, -1, nsteps);
  check(abs(ref.probes.back()) > 0 && ref.flux[2] != 0, "the reference run has nonzero fields");
  for (const char *b : backends_under_test()) {
    char what[128];
    snprintf(what, sizeof(what), "%s backend matches the CPU bitwise", b);
    check(same_results(ref, run(b, 0, -1, nsteps)), what);
    snprintf(what, sizeof(what), "attach/detach %s mid-run matches the CPU bitwise", b);
    check(same_results(ref, run(b, 30, 80, nsteps)), what);
  }

  { // probes: run_steps_with_probes == per-step get_field loop, with and without a backend
    vector<const char *> with_cpu = backends_under_test();
    with_cpu.insert(with_cpu.begin(), "cpu");
    for (const char *b : with_cpu) {
      grid_volume gv = cell2d(6.0, 4.0);
      structure s(gv, eps_slab, pml(1.0), identity(), 4);
      fields f1(&s), f2(&s);
      f1.add_point_source(Ez, 0.25, 0.5, 0.0, 4.0, vec(-1.0, 0.0));
      f2.add_point_source(Ez, 0.25, 0.5, 0.0, 4.0, vec(-1.0, 0.0));
      f2.use_backend(b);
      const component cs[2] = {Ez, Hx};
      const vec pts[2] = {vec(0.7, 0.3), vec(-0.25, 0.45)};
      vector<complex<double> > loop, batched(2 * 50);
      for (int k = 0; k < 150; k++) {
        f1.step();
        if (f1.t % 3 == 0)
          for (int p = 0; p < 2; p++)
            loop.push_back(f1.get_field(cs[p], pts[p]));
      }
      int samples = f2.run_steps_with_probes(150, 2, cs, pts, 3, batched.data());
      bool ok = samples == 50 && loop.size() == 100 && abs(loop.back()) > 0;
      for (size_t i = 0; ok && i < loop.size(); i++)
        ok = same(loop[i], batched[i]);
      char what[128];
      snprintf(what, sizeof(what), "run_steps_with_probes (%s) matches get_field", b);
      check(ok, what);
    }
  }

  { // a copy starts on the CPU from the current values
    grid_volume gv = cell2d(6.0, 4.0);
    structure s(gv, eps_slab, pml(1.0), identity(), 4);
    fields f1(&s), f2(&s);
    f1.add_point_source(Ez, 0.25, 0.5, 0.0, 4.0, vec(-1.0, 0.0));
    f2.add_point_source(Ez, 0.25, 0.5, 0.0, 4.0, vec(-1.0, 0.0));
    f2.use_backend("mock");
    f1.run_steps(40);
    f2.run_steps(40);
    fields c1(f1), c2(f2); // copies carry no sources: step both the same way
    check(!strcmp(c2.backend_name(), "cpu") && !strcmp(f2.backend_name(), "mock"),
          "a copied fields object has no backend");
    c1.run_steps(10);
    c2.run_steps(10);
    check(abs(c1.get_field(Ez, vec(0.3, 0.1))) > 0 &&
              same(c1.get_field(Ez, vec(0.3, 0.1)), c2.get_field(Ez, vec(0.3, 0.1))),
          "a copy of backend fields continues exactly like a copy of CPU fields");
  }

  { // epochs are bumped identically on every process by the collective APIs
    grid_volume gv = cell2d(6.0, 4.0);
    structure s(gv, eps_slab, pml(1.0), identity(), 4);
    fields f(&s);
    f.use_backend("mock");
    f.add_point_source(Ez, 0.25, 0.5, 0.0, 4.0, vec(-1.0, 0.0));
    const backend_epochs e0 = f.epochs;
    dft_flux flux = f.add_dft_flux_plane(volume(vec(1.0, -1.0), vec(1.0, 1.0)), 0.2, 0.3, 3);
    f.run_steps(5);
    f.remove_sources();
    f.add_point_source(Hz, 0.25, 0.5, 0.0, 4.0, vec(1.0, 0.5));
    f.run_steps(5);
    f.clear_dft_monitors();
    f.run_steps(5);
    check(f.epochs.sources > e0.sources && f.epochs.dfts > e0.dfts && f.epochs.layout > e0.layout,
          "epochs change with sources, DFT monitors and layout");
    check(same_epochs_everywhere(f.epochs), "epochs are equal on every process");
    flux.remove(); // clear_dft_monitors detaches the chunks without freeing them
  }

  { // solve_cw runs on the host with a backend attached
    grid_volume gv = cell2d(4.0, 4.0);
    structure s(gv, eps_slab, pml(1.0), identity(), 4);
    fields f1(&s), f2(&s);
    continuous_src_time src(0.5);
    f1.add_point_source(Ez, src, vec(-0.5, 0.0));
    f2.add_point_source(Ez, src, vec(-0.5, 0.0));
    f2.use_backend("mock");
    const double tol = sizeof(realnum) == sizeof(float) ? 1e-5 : 1e-6;
    f1.solve_cw(tol);
    f2.solve_cw(tol);
    check(abs(f1.get_field(Ez, vec(0.5, 0.5))) > 0 &&
              same(f1.get_field(Ez, vec(0.5, 0.5)), f2.get_field(Ez, vec(0.5, 0.5))),
          "solve_cw with a backend attached matches the CPU");
    check(f2.backend_stats.backend_steps == 0, "solve_cw takes no backend steps");
  }

  master_printf("all backend contract tests passed\n");
  return 0;
}
