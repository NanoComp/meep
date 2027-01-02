/* Copyright (C) 2005-2026 Massachusetts Institute of Technology
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <meep.hpp>
#include "meep_internals.hpp"

using namespace meep;
using std::vector;

static double vacuum(const vec &) { return 1; }
static double slab(const vec &p) { return fabs(p.z()) < 0.5 ? 1 : 0; }

// damping so weak that the old P/P_prev update grows in single precision at these dt
static realnum small_gamma(realnum dt) { return ldexp(3.0, -26) / (pi * double(dt)); }

static void set_sigma(lorentzian_susceptibility &s, const grid_volume &gv, int offdiag) {
  s.ntot = gv.ntot();
  for (int k = 0; k <= offdiag; ++k) {
    const direction d = direction(X + k);
    s.sigma[Ex][d] = new realnum[gv.ntot()];
    s.trivial_sigma[Ex][d] = false;
    for (size_t i = 0; i < gv.ntot(); ++i)
      s.sigma[Ex][d][i] = (k ? 0.125 : 1) * slab(gv.loc(Ex, i));
  }
}

// update_P alone: drive a slab with a two-step bipolar pulse and compare the decay with the
// exact rate.  Uses only P, so it also compiles with the old update.
static void drude_pulse(realnum dt, int offdiag) {
  grid_volume gv = vol3d(1, 1, 2, 2);
  gv.center_origin();
  lorentzian_susceptibility s(1 / (2 * pi * dt), small_gamma(dt), true);
  set_sigma(s, gv, offdiag);
  vector<realnum> ex(gv.ntot(), 1.5), zero(gv.ntot(), 0);
  realnum *w[NUM_FIELD_COMPONENTS][2] = {};
  w[Ex][0] = ex.data();
  w[Ey][0] = w[Ez][0] = zero.data();
  void *data = s.new_internal_data(w, gv);
  s.init_internal_data(w, dt, gv, data);
  s.update_P(w, w, dt, gv, data);
  std::fill(ex.begin(), ex.end(), -1.5);
  s.update_P(w, w, dt, gv, data);
  const lorentzian_data *p = static_cast<const lorentzian_data *>(data);
  vector<realnum> initial(p->P[Ex][0], p->P[Ex][0] + gv.ntot());
  std::fill(ex.begin(), ex.end(), 0);
  const int steps = 4096;
  for (int n = 0; n < steps; ++n) {
    if (n == steps / 2) { // the copy must include both state arrays
      void *copy = s.copy_internal_data(data);
      s.delete_internal_data(data);
      data = copy;
    }
    s.update_P(w, w, dt, gv, data);
  }
  p = static_cast<const lorentzian_data *>(data);
  const double h = pi * double(s.get_gamma()) * double(dt);
  const double ratio = pow((1 - h) / (1 + h), steps);
  // allow for the accumulated rounding of P
  const double tol = sizeof(realnum) == sizeof(float) ? 1e-3 : 1e-10;
  int checked = 0;
  LOOP_OVER_VOL_OWNED(gv, Ex, i) {
    if (s.sigma[Ex][X][i] == 0) continue;
    const double value = p->P[Ex][0][i], expected = initial[i] * ratio;
    if (!(value > 0 && value < initial[i] && fabs(value - expected) < tol * initial[i]))
      meep::abort("Drude pulse: dt=%g offdiag=%d P=%g, expected %g (initial %g)\n",
                  double(dt), offdiag, value, expected, double(initial[i]));
    ++checked;
  }
  if (!checked) meep::abort("Drude pulse: empty slab\n");
  s.delete_internal_data(data);
}

// 1d Drude slab with PML: the peak field after the pulse must decay.  Several points, in case
// one of them is at a node.
static void drude_slab(double courant) {
  const double resolution = 8;
  grid_volume gv = vol1d(6, resolution);
  gv.center_origin();
  structure s(gv, vacuum, pml(1), identity(), 1, courant);
  s.add_susceptibility(slab, E_stuff,
                      lorentzian_susceptibility(0.5, small_gamma(courant / resolution), true));
  fields f(&s);
  f.use_real_fields();
  f.add_point_source(Ex, gaussian_src_time(0.8, 0.5), vec(-1.5));
  while (f.time() < f.last_source_time())
    f.step();
  double early = 0, late = 0;
  const int steps = 60000, window = 512;
  for (int n = 0; n < steps; ++n) {
    f.step();
    if (n < window || n >= steps - window) {
      for (int k = -2; k <= 2; ++k) {
        const double value = abs(f.get_field(Ex, vec(0.375 * k)));
        if (!std::isfinite(value)) meep::abort("Drude slab: non-finite field\n");
        if (n < window) early = std::max(early, value);
        else late = std::max(late, value);
      }
    }
  }
  if (!(early > 0 && late < 1e-3 * early))
    meep::abort("Drude slab: Courant=%g, early=%g late=%g\n", courant, early, late);
}

// Take one noisy step and two steps without noise, and compare P with the P/P_prev recurrence.
static void noisy_steps(bool drude) {
  const realnum dt = 0.125, omega = 0.7, gamma = 0.2;
  grid_volume gv = vol3d(1, 1, 2, 2);
  gv.center_origin();
  noisy_lorentzian_susceptibility s(1, omega, gamma, drude);
  set_sigma(s, gv, 0);
  vector<realnum> zero(gv.ntot(), 0);
  realnum *w[NUM_FIELD_COMPONENTS][2] = {};
  w[Ex][0] = zero.data();
  void *data = s.new_internal_data(w, gv);
  s.init_internal_data(w, dt, gv, data);
  set_random_seed(1234);
  s.update_P(w, w, dt, gv, data);
  const lorentzian_data *p = static_cast<const lorentzian_data *>(data);
  vector<double> current(p->P[Ex][0], p->P[Ex][0] + gv.ntot()), previous(gv.ntot(), 0);
  const double h = pi * double(gamma) * double(dt);
  const double wd = 2 * pi * double(omega) * double(dt);
  const double denom = drude ? 0 : wd * wd;
  double scale = 0;
  for (size_t i = 0; i < current.size(); ++i)
    scale = std::max(scale, fabs(current[i]));
  if (!(scale > 0)) meep::abort("Noisy Lorentzian: no noise injected\n");
  const double tol = 64 * std::numeric_limits<realnum>::epsilon() * scale;
  for (int n = 0; n < 2; ++n) {
    s.lorentzian_susceptibility::update_P(w, w, dt, gv, data);
    LOOP_OVER_VOL_OWNED(gv, Ex, i) {
      const double next = ((2 - denom) * current[i] - (1 - h) * previous[i]) / (1 + h);
      if (!(fabs(p->P[Ex][0][i] - next) <= tol))
        meep::abort("Noisy Lorentzian: drude=%d step=%d P=%g, expected %g\n",
                    drude, n + 1, double(p->P[Ex][0][i]), next);
      previous[i] = current[i];
      current[i] = next;
    }
  }
  s.delete_internal_data(data);
}

int main(int argc, char **argv) {
  initialize mpi(argc, argv);
  // the slabs are small: run on one process
  if (divide_parallel_processes(count_processors()) == 0) {
    verbosity = 0;
    for (int offdiag = 0; offdiag < 3; ++offdiag) {
      drude_pulse(0.125, offdiag);
      drude_pulse(0.0625, offdiag);
    }
    noisy_steps(false);
    noisy_steps(true);
    drude_slab(0.5);
    drude_slab(0.375);
  }
  end_divide_parallel();
  master_printf("Passed Lorentzian increment tests.\n");
  return 0;
}
