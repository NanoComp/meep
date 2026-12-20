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

int compare(double a, double b, const char *n, double eps = 4e-15) {
  if (sizeof(realnum) == sizeof(float)) eps = sqrt(eps) * 10;
  if (fabs(a - b) > fabs(b) * eps && fabs(b) > 1e-14) {
    master_printf("%s differs by\t%g out of\t%g\n", n, a - b, b);
    master_printf("This gives a fractional error of %g\n", fabs(a - b) / fabs(b));
    return 0;
  }
  else { return 1; }
}

int compare_point(fields &f1, fields &f2, const vec &p, double eps = 4e-8) {
  if (sizeof(realnum) == sizeof(float)) eps = sqrt(eps);
  for (int i = 0; i < 10; i++) {
    component c = (component)i;
    if (f1.gv.has_field(c)) {
      complex<double> v1 = f1.get_field(c, p), v2 = f2.get_field(c, p);
      if (abs(v1 - v2) > eps * abs(v2) && abs(v2) > eps * 100) {
        master_printf("%s differs:  %g %g out of %g %g\n", component_name(c), real(v2 - v1),
                      imag(v2 - v1), real(v2), imag(v2));
        master_printf("This comes out to a fractional error of %g\n", abs(v1 - v2) / abs(v2));
        master_printf("Right now I'm looking at %g %g, time %g\n", p.r(), p.z(), f1.time());
        all_wait();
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
  // make_structure(n) returns a new structure split into n chunks (n = 0 for the default)
  template <typename MakeStructure>
  split_sims(int min_split, int max_split, MakeStructure make_structure) {
    structures.emplace_back(make_structure(0));
    splittings.push_back(0);
    for (int splitting = min_split; splitting < max_split; splitting++) {
      structures.emplace_back(make_structure(splitting));
      splittings.push_back(splitting);
    }
  }
  // (re)create the fields of every simulation for exp(i m phi) dependence, calling setup_fields
  // on each, and check that the split simulations have the same volume as the reference
  template <typename SetupFields>
  int init_fields(int m, SetupFields setup_fields, const char *description, double a,
                  double count_volume_tol = 4e-15) {
    sims.clear();
    for (size_t i = 0; i < structures.size(); i++) {
      if (i) master_printf(description, m, splittings[i]);
      sims.emplace_back(new fields(structures[i].get(), m));
      setup_fields(*sims.back());
      if (i) {
        if (!compare(ref().count_volume(Ep), sims[i]->count_volume(Ep), "grid_volume",
                     count_volume_tol))
          return fail(i);
        master_printf("Chunks are %g by %g\n", sims[i]->chunks[0]->gv.nr() / a,
                      sims[i]->chunks[0]->gv.nz() / a);
      }
    }
    return 1;
  }
  fields &ref() { return *sims[0]; }
  size_t size() const { return sims.size(); } // the split simulations are 1..size()-1
  fields &operator[](size_t i) { return *sims[i]; }
  void step() {
    for (auto &f : sims)
      f->step();
  }
  int fail(size_t i) const {
    master_printf("...failed for the simulation split into %d chunks\n", splittings[i]);
    return 0;
  }

private:
  std::vector<std::unique_ptr<structure> > structures;
  std::vector<std::unique_ptr<fields> > sims;
  std::vector<int> splittings;
};

// Compare each split simulation to the reference at every time step until ttot.
static int compare_simple(split_sims &ss, const grid_volume &gv, double ttot) {
  fields &f1 = ss.ref();
  double field_energy_check_time = 29.0;
  while (f1.time() < ttot) {
    ss.step();
    for (size_t i = 1; i < ss.size(); i++) {
      fields &f = ss[i];
      if (!compare_point(f, f1, veccyl(0.5, 0.4))) return ss.fail(i);
      if (!compare_point(f, f1, veccyl(0.46, 0.36))) return ss.fail(i);
      if (!compare_point(f, f1, veccyl(1.0, 0.4))) return ss.fail(i);
      if (!compare_point(f, f1, veccyl(0.01, 0.02), sizeof(realnum) == sizeof(float) ? 2e-6 : 4e-8))
        return ss.fail(i);
      if (!compare_point(f, f1, veccyl(0.601, 0.701))) return ss.fail(i);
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

int test_simple_periodic(double eps(const vec &), int min_split, int max_split) {
  double a = 10.0;
  double ttot = 30.0;

  grid_volume gv = volcyl(1.5, 0.8, a);
  split_sims ss(min_split, max_split, [&](int splitting) {
    return new structure(gv, eps, no_pml(), identity(), splitting, 0.4);
  });
  for (int m = 0; m < 3; m++) {
    if (!ss.init_fields(
            m,
            [](fields &f) {
              f.use_bloch(0.0);
              f.add_point_source(Ep, 0.7, 2.5, 0.0, 4.0, veccyl(0.5, 0.4), 1.0);
              f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, veccyl(0.401, 0.301), 1.0);
            },
            "Trying with m = %d and a splitting into %d chunks...\n", a))
      return 0;
    if (!compare_simple(ss, gv, ttot)) return 0;
  }
  return 1;
}

int test_simple_metallic(double eps(const vec &), int min_split, int max_split) {
  double a = 10.0;
  double ttot = 30.0;

  grid_volume gv = volcyl(1.5, 0.8, a);
  split_sims ss(min_split, max_split, [&](int splitting) {
    return new structure(gv, eps, no_pml(), identity(), splitting, 0.4);
  });
  for (int m = 0; m < 3; m++) {
    if (!ss.init_fields(
            m,
            [](fields &f) {
              f.add_point_source(Ep, 0.7, 2.5, 0.0, 4.0, veccyl(0.5, 0.4), 1.0);
              f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, veccyl(0.401, 0.301), 1.0);
            },
            "Metallic with m = %d and a splitting into %d chunks...\n", a))
      return 0;
    if (!compare_simple(ss, gv, ttot)) return 0;
  }
  return 1;
}

static bool issmall(std::complex<double> x) { return abs(x) < 1e-16; }

int test_r_equals_zero(double eps(const vec &)) {
  double a = 10.0;
  double ttot = 3.0;
  grid_volume gv = volcyl(1.5, 0.8, a);
  structure s(gv, eps, no_pml(), identity(), 0, 0.4);
  for (int m = 0; m < 3; m++) {
    master_printf("Checking at r == 0 with m =%d...\n", m);
    fields f(&s, m);
    f.add_point_source(Ep, 0.7, 2.5, 0.0, 4.0, veccyl(0.5, 0.4), 1.0);
    f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, veccyl(0.401, 0.301), 1.0);
    while (f.time() < ttot)
      f.step();
    const vec p = veccyl(0.0, 0.5);
    if (!issmall(f.get_field(Ez, p)) && (m & 1)) {
      master_printf("Got non-zero Ez with m == %d\n", m);
      return 0;
    }
    if (!issmall(f.get_field(Hz, p)) && (m & 1)) {
      master_printf("Got non-zero Hz with m == %d\n", m);
      return 0;
    }
    if (!issmall(f.get_field(Er, p)) && !(m & 1)) {
      master_printf("Got non-zero Er with m == %d\n", m);
      return 0;
    }
    if (!issmall(f.get_field(Ep, p)) && !(m & 1)) {
      master_printf("Got non-zero Ep with m == %d\n", m);
      return 0;
    }
    if (!issmall(f.get_field(Hr, p)) && !(m & 1)) {
      master_printf("Got non-zero Hr with m == %d\n", m);
      return 0;
    }
    if (!issmall(f.get_field(Hp, p)) && !(m & 1)) {
      master_printf("Got non-zero Hp of %g %g with m == %d\n", real(f.get_field(Hp, p)),
                    imag(f.get_field(Hp, p)), m);
      return 0;
    }
  }
  return 1;
}

int test_pml(double eps(const vec &), int min_split, int max_split) {
  double a = 8;
  double ttot = 25.0;

  grid_volume gv = volcyl(3.5, 10.0, a);
  split_sims ss(min_split, max_split, [&](int splitting) {
    return new structure(gv, eps, pml(2.0), identity(), splitting, 0.4);
  });
  for (int m = 0; m < 3; m++) {
    if (!ss.init_fields(
            m,
            [](fields &f) {
              f.add_point_source(Ep, 0.7, 2.5, 0.0, 4.0, veccyl(0.3, 7.0), 1.0);
              f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, veccyl(0.3, 7.0), 1.0);
            },
            "PML with m = %d and a splitting into %d chunks...\n", a, 3e-14))
      return 0;
    fields &f1 = ss.ref();
    double field_energy_check_time = 10.0;
    while (f1.time() < ttot) {
      ss.step();
      for (size_t i = 1; i < ss.size(); i++) {
        fields &f = ss[i];
        if (!compare_point(f, f1, veccyl(0.5, 7.0))) return ss.fail(i);
        if (!compare_point(f, f1, veccyl(0.46, 0.36))) return ss.fail(i);
        if (!compare_point(f, f1, veccyl(1.0, 0.4))) return ss.fail(i);
        if (!compare_point(f, f1, veccyl(0.01, 0.02))) return ss.fail(i);
        if (!compare_point(f, f1, veccyl(0.601, 0.701))) return ss.fail(i);
        if (f1.time() >= field_energy_check_time) {
          if (!compare(f.field_energy(), f1.field_energy(), "pml total energy", 1e-13))
            return ss.fail(i);
          if (!compare(f.electric_energy_in_box(gv.surroundings()),
                       f1.electric_energy_in_box(gv.surroundings()), "electric energy", 1e-13))
            return ss.fail(i);
          if (!compare(f.magnetic_energy_in_box(gv.surroundings()),
                       f1.magnetic_energy_in_box(gv.surroundings()), "magnetic energy", 1e-13))
            return ss.fail(i);
        }
      }
      if (f1.time() >= field_energy_check_time) field_energy_check_time += 10.0;
    }
  }
  return 1;
}

complex<double> checkers(const vec &pt) {
  const double ther = pt.r() + 0.0001; // Just to avoid roundoff issues.
  const double thez = pt.r() + 0.0001; // Just to avoid roundoff issues.
  int z = (int)(thez * 5.0);
  int r = (int)(ther * 5.0);
  int zz = (int)(thez * 10.0);
  int rr = (int)(ther * 10.0);
  if ((r & 1) ^ (z & 1)) return cos(thez * ther);
  if ((rr & 1) ^ (zz & 1)) return 1.0;
  return 0.0;
}

int test_pattern(double eps(const vec &), int min_split, int max_split) {
  double a = 10.0;
  grid_volume gv = volcyl(1.5, 0.8, a);
  split_sims ss(min_split, max_split, [&](int splitting) {
    return new structure(gv, eps, no_pml(), identity(), splitting);
  });
  for (int m = 0; m < 1; m++) {
    if (!ss.init_fields(
            m,
            [](fields &f) {
              f.use_bloch(0.0);
              f.initialize_field(Hp, checkers);
            },
            "Trying test pattern with m = %d and %d chunks...\n", a))
      return 0;
    ss.step();
    fields &f1 = ss.ref();
    for (size_t i = 1; i < ss.size(); i++) {
      fields &f = ss[i];
      if (!compare_point(f, f1, veccyl(0.751, 0.401))) return ss.fail(i);
      if (!compare_point(f, f1, veccyl(0.01, 0.02))) return ss.fail(i);
      if (!compare_point(f, f1, veccyl(1.0, 0.7))) return ss.fail(i);
      if (!compare(f.field_energy(), f1.field_energy(), "   total energy")) return ss.fail(i);
      if (!compare(f.electric_energy_in_box(gv.surroundings()),
                   f1.electric_energy_in_box(gv.surroundings()), "electric energy"))
        return ss.fail(i);
      if (!compare(f.magnetic_energy_in_box(gv.surroundings()),
                   f1.magnetic_energy_in_box(gv.surroundings()), "magnetic energy"))
        return ss.fail(i);
    }
  }
  return 1;
}

int main(int argc, char **argv) {
  initialize mpi(argc, argv);
  verbosity = 0;
  master_printf("Testing cylindrical coords under different splittings...\n");

  if (!test_r_equals_zero(one)) meep::abort("error in test_r_equals_zero");

  // each test compares simulations split into (min_split, max_split) chunks to an unsplit one
  if (!test_pattern(one, 2, 6)) meep::abort("error in test_pattern\n");
  // if (!test_pattern(one, 8, 9)) meep::abort("error in crazy test_pattern\n");
  // if (!test_pattern(one, 120, 121)) meep::abort("error in crazy test_pattern\n");

  if (!test_simple_periodic(one, 2, 4)) meep::abort("error in test_simple_periodic\n");
  // if (!test_simple_periodic(one, 8, 9))
  //  meep::abort("error in crazy test_simple_periodic\n");
  // if (!test_simple_periodic(one, 120, 121))
  //  meep::abort("error in crazy test_simple_periodic\n");

  if (!test_simple_metallic(one, 2, 5)) meep::abort("error in test_simple_metallic\n");
  // if (!test_simple_metallic(one, 8, 9))
  //  meep::abort("error in crazy test_simple_metallic\n");
  // if (!test_simple_metallic(one, 120, 121))
  //  meep::abort("error in crazy test_simple_metallic\n");

  if (!test_pml(one, 2, 6)) meep::abort("error in test_pml\n");

  return 0;
}
