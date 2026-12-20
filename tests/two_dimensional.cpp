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
static const double tol = 1e-3, thresh = 1e-5;
#else
static const double tol = 1e-11, thresh = 1e-5;
#endif

int compare(double a, double b, const char *n) {
  if (fabs(a - b) > fabs(b) * tol && fabs(b) > thresh) {
    master_printf("%s differs by\t%g out of\t%g\n", n, a - b, b);
    master_printf("This gives a fractional error of %g\n", fabs(a - b) / fabs(b));
    return 0;
  }
  else { return 1; }
}

int compare_point(fields &f1, fields &f2, const vec &p) {
  for (int i = 0; i < 10; i++) {
    component c = (component)i;
    if (f1.gv.has_field(c)) {
      complex<double> v1 = f1.get_field(c, p), v2 = f2.get_field(c, p);
      if (abs(v1 - v2) > tol * abs(v2) && abs(v2) > thresh) {
        master_printf("%s differs:  %g %g out of %g %g\n", component_name(c), real(v2 - v1),
                      imag(v2 - v1), real(v2), imag(v2));
        master_printf("This comes out to a fractional error of %g\n", abs(v1 - v2) / abs(v2));
        master_printf("Right now I'm looking at %g %g, time %g\n", p.x(), p.y(), f1.time());
        return 0;
      }
    }
  }
  return 1;
}

// A simulation run both unsplit (the reference) and split into each number of chunks in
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
  int splitting(size_t i) const { return splittings[i]; }
  void step() {
    for (auto &f : sims)
      f->step();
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

static int fail(const split_sims &ss, size_t i) {
  master_printf("... failed for the simulation split into %d chunks\n", ss.splitting(i));
  return 0;
}

// Compare each split simulation to the reference at every time step until ttot.
static int compare_while_stepping(split_sims &ss, const grid_volume &gv, double ttot) {
  fields &f1 = ss.ref();
  double field_energy_check_time = 8.0;
  while (f1.time() < ttot) {
    ss.step();
    for (size_t i = 1; i < ss.size(); i++) {
      fields &f = ss[i];
      if (!compare_point(f, f1, vec(0.5, 0.01))) return fail(ss, i);
      if (!compare_point(f, f1, vec(0.46, 0.33))) return fail(ss, i);
      if (!compare_point(f, f1, vec(1.0, 1.0))) return fail(ss, i);
      if (f1.time() >= field_energy_check_time) {
        if (!compare(f.field_energy(), f1.field_energy(), "   total energy")) return fail(ss, i);
        if (!compare(f.electric_energy_in_box(gv.surroundings()),
                     f1.electric_energy_in_box(gv.surroundings()), "electric energy"))
          return fail(ss, i);
        if (!compare(f.magnetic_energy_in_box(gv.surroundings()),
                     f1.magnetic_energy_in_box(gv.surroundings()), "magnetic energy"))
          return fail(ss, i);
      }
    }
    if (f1.time() >= field_energy_check_time) field_energy_check_time += 5.0;
  }
  return 1;
}

// After the sources are off, check that the split simulations agree with the reference and that
// their energy decays below max_decay times its value when the sources turned off.
static int check_pml_decay(split_sims &ss, double max_decay) {
  const double deltaT = 100.0;
  const double ttot = 3.1 * deltaT;
  double field_energy_check_time = deltaT;
  fields &f1 = ss.ref();

  for (size_t i = 0; i < ss.size(); i++)
    while (ss[i].time() < ss[i].last_source_time())
      ss[i].step();

  std::vector<double> last_energy(ss.size());
  for (size_t i = 1; i < ss.size(); i++)
    last_energy[i] = ss[i].field_energy();
  while (f1.time() < ttot) {
    ss.step();
    if (f1.time() >= field_energy_check_time) {
      for (size_t i = 1; i < ss.size(); i++) {
        fields &f = ss[i];
        if (!compare_point(f, f1, vec(0.5, 0.01))) return fail(ss, i);
        if (!compare_point(f, f1, vec(0.46, 0.33))) return fail(ss, i);
        if (!compare_point(f, f1, vec(1.0, 1.0))) return fail(ss, i);
        const double new_energy = f.field_energy();
        if (!compare(new_energy, f1.field_energy(), "   total energy")) return fail(ss, i);
        if (new_energy > last_energy[i] * max_decay) {
          master_printf("Energy decaying too slowly: from %g to %g (%g)\n", last_energy[i],
                        new_energy, new_energy / last_energy[i]);
          return fail(ss, i);
        }
        else { master_printf("Got newE/oldE of %g\n", new_energy / last_energy[i]); }
      }
      field_energy_check_time += deltaT;
    }
  }
  return 1;
}

int test_metal(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = voltwo(3.0, 2.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) {
        structure *s = new structure(gv, eps, no_pml(), identity(), splitting);
        s->add_susceptibility(one, E_stuff, lorentzian_susceptibility(0.3, 0.1));
        return s;
      },
      [](fields &f) {
        f.add_point_source(Hz, 0.7, 2.5, 0.0, 4.0, vec(0.3, 0.5), 1.0);
        f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, vec(1.299, 0.401), 1.0);
      },
      "Metal+dispersion test using %d chunks...\n");
  return compare_while_stepping(ss, gv, 17.0);
}

int test_periodic(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = voltwo(3.0, 2.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, no_pml(), identity(), splitting); },
      [](fields &f) {
        f.use_bloch(vec(0.1, 0.7));
        f.add_point_source(Hz, 0.7, 2.5, 0.0, 4.0, vec(0.3, 0.5), 1.0);
        f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, vec(1.299, 0.401), 1.0);
      },
      "Periodic test using %d chunks...\n");
  return compare_while_stepping(ss, gv, 17.0);
}

int test_periodic_tm(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = voltwo(3.0, 2.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, no_pml(), identity(), splitting); },
      [](fields &f) {
        f.use_bloch(vec(0.1, 0.7));
        f.add_point_source(Ez, 0.8, 0.6, 0.0, 4.0, vec(1.299, 0.401), 1.0);
      },
      "Periodic 2D TM test using %d chunks...\n");
  return compare_while_stepping(ss, gv, 17.0);
}

int test_pml(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = voltwo(3.0, 3.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) {
        return new structure(gv, eps, pml(1.0, X) + pml(1.0, Y, High), identity(), splitting);
      },
      [](fields &f) {
        f.add_point_source(Hz, 0.7, 1.5, 0.0, 4.0, vec(1.5, 0.5), 1.0);
        f.add_point_source(Ez, 0.8, 1.6, 0.0, 4.0, vec(1.299, 0.401), 1.0);
      },
      "Testing pml while splitting into %d chunks\n");
  return check_pml_decay(ss, 1e-6);
}

int test_pml_tm(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = voltwo(3.0, 3.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, pml(1.0), identity(), splitting); },
      [](fields &f) { f.add_point_source(Ez, 0.8, 1.6, 0.0, 4.0, vec(1.299, 0.401), 1.0); },
      "Testing TM pml while splitting into %d chunks\n");
  return check_pml_decay(ss, 4e-6);
}

int test_pml_te(double eps(const vec &), int min_split, int max_split) {
  const grid_volume gv = voltwo(3.0, 3.0, 10.0);
  split_sims ss(
      min_split, max_split,
      [&](int splitting) { return new structure(gv, eps, pml(1.0), identity(), splitting); },
      [](fields &f) {
        f.add_point_source(Hz, 0.7, 1.5, 0.0, 4.0, vec(1.5, 1.5), 1.0);
        f.add_point_source(Hz, 0.7, 1.5, 0.0, 4.0, vec(1.37, 1.27), 1.0);
      },
      "Testing TE pml while splitting into %d chunks\n");
  return check_pml_decay(ss, 1.1e-6);
}

int main(int argc, char **argv) {
  initialize mpi(argc, argv);
  verbosity = 0;
  master_printf("Testing 2D...\n");

  // each test compares simulations split into [min_split, max_split) chunks to an unsplit one
  if (!test_pml(one, 2, 4)) meep::abort("error in test_pml vacuum\n");

  if (!test_pml_tm(one, 2, 4)) meep::abort("error in test_pml_tm vacuum\n");

  if (!test_pml_te(one, 2, 4)) meep::abort("error in test_pml_te vacuum\n");

  if (!test_metal(one, 2, 4)) meep::abort("error in test_metal vacuum\n");
  // if (!test_metal(one, 200)) meep::abort("error in test_metal vacuum\n");

  if (!test_metal(targets, 2, 5)) meep::abort("error in test_metal targets\n");
  // if (!test_metal(targets, 60)) meep::abort("error in test_metal targets\n");

  if (!test_periodic(targets, 2, 5)) meep::abort("error in test_periodic targets\n");
  // if (!test_periodic(one, 200))
  //  meep::abort("error in test_periodic targets\n");

  if (!test_periodic_tm(one, 2, 4)) meep::abort("error in test_periodic_tm vacuum\n");

  return 0;
}
