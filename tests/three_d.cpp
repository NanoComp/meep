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

#include <stdio.h>
#include <stdlib.h>
#include <signal.h>

#include <memory>
#include <vector>

#include <meep.hpp>
using namespace meep;
using std::complex;

double one(const vec &) { return 1.0; }
double targets(const vec &pt) {
  const double r = sqrt(pt.x() * pt.x() + pt.y() * pt.y());
  double dr = r;
  while (dr > 1)
    dr -= 1;
  if (dr > 0.7001) return 12.0;
  return 1.0;
}

#if MEEP_SINGLE
static const double tol = 1e-3, thresh = 1e-3;
#else
static const double tol = 1e-9, thresh = 1e-15;
#endif

int compare(double a, double b, const char *n) {
  if (fabs(a - b) > fabs(b) * tol && fabs(b) > thresh) {
    master_printf("%s differs by\t%g out of\t%g\n", n, a - b, b);
    master_printf("This gives a fractional error of %g\n", fabs(a - b) / fabs(b));
    return 0;
  }
  else { return 1; }
}

// The difference in each field component is relative to the largest component at p rather than
// to the component itself: the roundoff error (e.g., from vectorization that depends on the
// chunk boundaries) scales with the field at p, so a weak component (or one passing through
// zero) would otherwise have a large fractional error.
int compare_point(fields &f1, fields &f2, const vec &p) {
  complex<double> v1[10], v2[10];
  double scale = 0;
  for (int i = 0; i < 10; i++) {
    component c = (component)i;
    if (f1.gv.has_field(c)) {
      v1[i] = f1.get_field(c, p);
      v2[i] = f2.get_field(c, p);
      scale = std::max(scale, abs(v2[i]));
    }
  }
  if (scale <= thresh) return 1;
  for (int i = 0; i < 10; i++) {
    component c = (component)i;
    if (f1.gv.has_field(c)) {
      if (abs(v1[i] - v2[i]) > tol * scale) {
        master_printf("%s differs:  %g %g out of %g %g (largest component %g)\n", component_name(c),
                      real(v2[i] - v1[i]), imag(v2[i] - v1[i]), real(v2[i]), imag(v2[i]), scale);
        master_printf("This comes out to a fractional error of %g\n", abs(v1[i] - v2[i]) / scale);
        master_printf("Right now I'm looking at %g %g %g, time %g\n", p.x(), p.y(), p.z(),
                      f1.time());
        return 0;
      }
    }
  }
  return 1;
}

// The same simulation run unsplit (the reference) and split into each number of chunks in
// [min_split, max_split).  All of them are stepped in lockstep, so that the reference only has
// to be computed once for all the splittings it is compared against.
class split_sims {
public:
  // make_structure(n) returns a new structure split into n chunks (n = 0 for the default);
  // setup_fields adds the sources etcetera to each new fields object.
  template <typename MakeStructure, typename SetupFields>
  split_sims(int min_split, int max_split, MakeStructure make_structure, SetupFields setup_fields,
             const char *description) {
    add(0, make_structure, setup_fields);
    for (int splitting = min_split; splitting < max_split; splitting++) {
      master_printf(description, splitting);
      add(splitting, make_structure, setup_fields);
    }
  }
  fields &ref() { return *sims[0]; }
  size_t size() const { return sims.size(); } // the split simulations are 1..size()-1
  fields &operator[](size_t i) { return *sims[i]; }
  void step() {
    for (auto &f : sims)
      f->step();
  }
  int fail(size_t i) const {
    master_printf("... failed for the simulation split into %d chunks\n", splittings[i]);
    return 0;
  }

private:
  template <typename MakeStructure, typename SetupFields>
  void add(int splitting, MakeStructure make_structure, SetupFields setup_fields) {
    structures.emplace_back(make_structure(splitting));
    sims.emplace_back(new fields(structures.back().get()));
    setup_fields(*sims.back());
    splittings.push_back(splitting);
  }

  std::vector<std::unique_ptr<structure> > structures;
  std::vector<std::unique_ptr<fields> > sims;
  std::vector<int> splittings;
};

// Compare each split simulation to the reference at the points pts at every time step until
// ttot, and compare the energies from t = 8 on every 5 time units.
static int compare_while_stepping(split_sims &ss, const grid_volume &gv, const vec (&pts)[3],
                                  double ttot) {
  fields &f1 = ss.ref();
  double field_energy_check_time = 8.0;
  while (f1.time() < ttot) {
    ss.step();
    for (size_t i = 1; i < ss.size(); i++) {
      fields &f = ss[i];
      for (const vec &p : pts)
        if (!compare_point(f, f1, p)) return ss.fail(i);
      if (f1.time() >= field_energy_check_time) {
        if (!compare(f.field_energy(), f1.field_energy(), "   total energy")) return ss.fail(i);
        if (!compare(f.electric_energy_in_box(gv.surroundings()),
                     f1.electric_energy_in_box(gv.surroundings()), "electric energy"))
          return ss.fail(i);
        if (!compare(f.magnetic_energy_in_box(gv.surroundings()),
                     f1.magnetic_energy_in_box(gv.surroundings()), "magnetic energy"))
          return ss.fail(i);
      }
    }
    if (f1.time() >= field_energy_check_time) field_energy_check_time += 5.0;
  }
  return 1;
}

int test_metal(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = vol3d(1.5, 0.5, 1.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, no_pml(), identity(), splitting); },
      [](fields &f) { f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, vec(1.299, 0.299, 0.401), 1.0); },
      "Metal test using %d chunks...\n");
  const vec pts[3] = {vec(0.5, 0.5, 0.01), vec(0.46, 0.33, 0.33), vec(1.301, 0.301, 0.399)};
  return compare_while_stepping(ss, gv, pts, 17.0);
}

int test_periodic(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = vol3d(1.5, 0.5, 1.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, no_pml(), identity(), splitting); },
      [](fields &f) {
        f.use_bloch(vec(0.1, 0.7, 0.3));
        f.add_point_source(Ez, 0.7, 2.5, 0.0, 4.0, vec(0.3, 0.25, 0.5), 1.0);
      },
      "Periodic test using %d chunks...\n");
  const vec pts[3] = {vec(0.5, 0.01, 0.5), vec(0.46, 0.33, 0.2), vec(1.0, 0.25, 0.301)};
  return compare_while_stepping(ss, gv, pts, 17.0);
}

int test_pml(double eps(const vec &)) {
  double a = 10.0;

  grid_volume gv = vol3d(1.5, 1.0, 1.2, a);
  structure s(gv, eps, pml(0.401));

  master_printf("Testing pml quality...\n");
  fields f(&s);
  f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, vec(0.751, 0.5, 0.601), 1.0);
  const double deltaT = 10.0;
  const double ttot = 3.1 * deltaT;
  double field_energy_check_time = deltaT;

  while (f.time() < f.last_source_time())
    f.step();

  double last_energy = f.field_energy();
  while (f.time() < ttot) {
    f.step();
    if (f.time() >= field_energy_check_time) {
      const double new_energy = f.field_energy();
      master_printf("Got newE/oldE of %g\n", new_energy / last_energy);
      if (new_energy > last_energy * 4e-3) {
        master_printf("Energy decaying too slowly: from %g to %g (%g)\n", last_energy, new_energy,
                      new_energy / last_energy);
        return 0;
      }
      field_energy_check_time += deltaT;
    }
  }
  return 1;
}

int test_pml_splitting(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = vol3d(1.5, 1.0, 1.2, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, pml(0.3), identity(), splitting); },
      [](fields &f) { f.add_point_source(Ez, 0.8, 1.6, 0.0, 4.0, vec(1.099, 0.499, 0.501), 1.0); },
      "Testing pml while splitting into %d chunks\n");
  const double ttot = 31.0;
  const vec pts[4] = {vec(0.5, 0.01, 1.0), vec(0.46, 0.33, 0.33), vec(1.0, 1.0, 0.33),
                      vec(1.3, 0.3, 0.15)};

  fields &f1 = ss.ref();
  double next_energy_time = 10.0;
  while (f1.time() < ttot) {
    ss.step();
    for (size_t i = 1; i < ss.size(); i++) {
      for (const vec &p : pts)
        if (!compare_point(ss[i], f1, p)) return ss.fail(i);
      if (f1.time() > next_energy_time) {
        if (!compare(ss[i].field_energy(), f1.field_energy(), "   total energy")) return ss.fail(i);
      }
    }
    if (f1.time() > next_energy_time) next_energy_time += 10.0;
  }
  return 1;
}

// Test that a 3D simulation with a 1D cell (zero size in X and Y)
// and Bloch-periodic boundaries does not crash. This exercises the
// boundary connection logic where the connect_phase classification
// must be consistent between the counting pass and the connection
// setup pass, regardless of the realnum precision. (See issue #2916.)
int test_1d_cell_bloch() {
  double a = 52.0;
  double pml_um = 1.0;
  double air_um = 10.0;
  double size_z = pml_um + air_um + pml_um;

  grid_volume gv = vol3d(0, 0, size_z, a);
  gv.center_origin();
  structure s(gv, one, pml(pml_um));

  master_printf("Testing 1D cell with Bloch boundaries...\n");
  fields f(&s);
  f.use_bloch(vec(-0.2, -0.2, 0.0));
  f.add_point_source(Ex, 1.0, 0.1, 0.0, 4.0, vec(0, 0, 0));

  while (f.time() < 5.0)
    f.step();

  return 1;
}

// Test that the PML auxiliary fields are allocated at the same time
// as the fields from the source. (See #3188.)
int test_pml_auxiliary_field_allocation() {
  double a = 10.0;

  grid_volume gv = vol3d(1.5, 1.0, 1.2, a);
  gv.center_origin();
  structure s(gv, one, pml(0.2));

  master_printf("Testing PML auxiliary fields allocation...\n");
  fields f(&s);
  f.step();
  f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, vec(0.751, 0.5, 0.601));
  f.step();

  return 1;
}

int main(int argc, char **argv) {
  initialize mpi(argc, argv);
  verbosity = 0;
  master_printf("Testing 3D...\n");

  if (!test_pml(one)) meep::abort("error in test_pml vacuum\n");

  // these compare simulations split into [min_split, max_split) chunks to an unsplit one
  if (!test_periodic(targets, 2, 7)) meep::abort("error in test_periodic targets\n");

  if (!test_metal(one, 2, 8)) meep::abort("error in test_metal vacuum\n");

  if (!test_pml_splitting(one, 2, 4)) meep::abort("error in test_pml_splitting vacuum\n");

  if (!test_1d_cell_bloch()) meep::abort("error in test_1d_cell_bloch\n");

  if (!test_pml_auxiliary_field_allocation())
    meep::abort("error in test_pml_auxiliary_field_allocation\n");

  return 0;
}
