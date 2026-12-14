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
#include <math.h>
#include <complex>

#include "meep.hpp"
#include "meep_internals.hpp"
#include "config.h"

// Cylindrical coordinates:

using namespace std;

namespace meep {

#define J BesselJ
double J(int m, double kr) {
#ifdef HAVE_JN
  return jn(m, kr); // POSIX/BSD jn function
#else
  (void)m;
  (void)kr;
  meep::abort("not compiled with the jn function, required for Bessel functions");
  return 0;
#endif
}
static double Jprime(int m, double kr) {
  if (m)
    return 0.5 * (J(m - 1, kr) - J(m + 1, kr));
  else
    return -J(1, kr);
}
// the n-th (starting from n = 0) positive zero of J_m, for m >= 0
double Jroot(int m, int n) {
  if (m < 0 || n < 0) meep::abort("Jroot requires m >= 0 and n >= 0");
  // All zeros of J_m are > m, and consecutive zeros are separated by more
  // than 3, so stepping by 1 from x = m brackets each zero in turn.
  double xlow = m, xhigh = m;
  bool poslow = J(m, xlow) > 0, poshigh = poslow;
  for (int count = -1; count < n;) {
    xlow = xhigh;
    poslow = poshigh;
    xhigh += 1;
    poshigh = J(m, xhigh) > 0;
    if (poslow != poshigh) ++count;
  }
  // bisect until the bracket can no longer be subdivided
  for (double xtry = 0.5 * (xlow + xhigh); xtry > xlow && xtry < xhigh;
       xtry = 0.5 * (xlow + xhigh)) {
    if ((J(m, xtry) > 0) == poslow)
      xlow = xtry;
    else
      xhigh = xtry;
  }
  return xlow;
}
// the zero of J_m' between the (n-1)-th and n-th zeros of J_m (or between 0 and
// the 0-th zero, if n == 0)
double Jmax(int m, int n) {
  double rlow, rhigh = Jroot(m, n), rtry;
  if (n == 0)
    rlow = 0;
  else
    rlow = Jroot(m, n - 1);
  // compare against the sign of J_m' at rhigh, since J_m'(0) = 0 for m > 1
  double jphigh = Jprime(m, rhigh), jptry;
  do {
    rtry = rlow + (rhigh - rlow) * 0.5;
    jptry = Jprime(m, rtry);
    if (jphigh * jptry > 0)
      rhigh = rtry;
    else
      rlow = rtry;
  } while (rhigh - rlow > rhigh * 1e-15);
  return rtry;
}

static double ktrans, kax;
static int m_for_J;
// std::polar(rho, theta) is undefined for rho < 0, and J and J' change sign, so compute
// rho * exp(i theta) directly (the same arithmetic as libstdc++'s polar).
static complex<double> rho_exp_i(double rho, double theta) {
  return complex<double>(rho * cos(theta), rho * sin(theta));
}
static complex<double> JJ(const vec &pt) {
  return rho_exp_i(J(m_for_J, ktrans * pt.r()), kax * pt.r());
}
static complex<double> JP(const vec &pt) {
  return rho_exp_i(Jprime(m_for_J, ktrans * pt.r()), kax * pt.r());
}

// note: ktrans must use the radius of the whole cell (user_volume), not that of
// an individual chunk, since the cell may be split into chunks along r
void fields::initialize_with_nth_te(int np0) {
  require_component(Hz);
  const int im = int(m);
  const int n = (im == 0) ? np0 - 0 : np0 - 1;
  const double rmax = Jmax(im, n);
  ktrans = rmax * a / user_volume.nr();
  kax = real(k[Z]) * 2 * pi / a;
  m_for_J = im;
  initialize_field(Hz, JJ);
}

void fields::initialize_with_nth_tm(int np1) {
  require_component(Ez);
  require_component(Hp);
  const int im = int(m);
  const int n = np1 - 1;
  const double rroot = Jroot(im, n);
  ktrans = rroot * a / user_volume.nr();
  kax = real(k[Z]) * 2 * pi / a;
  m_for_J = im;
  initialize_field(Ez, JJ);
  initialize_field(Hp, JP);
}

void fields::initialize_with_n_te(int ntot) {
  for (int n = 0; n < ntot; n++)
    initialize_with_nth_te(n + 1);
}

void fields::initialize_with_n_tm(int ntot) {
  for (int n = 0; n < ntot; n++)
    initialize_with_nth_tm(n + 1);
}

void fields::initialize_field(component c, complex<double> func(const vec &)) {
  host_read(BACKEND_FIELDS);
  require_component(c);
  for (int i = 0; i < num_chunks; i++)
    chunks[i]->initialize_field(c, func);
  step_boundaries(type(c));
  if (is_D(c)) {
    update_eh(E_stuff);
    step_boundaries(E_stuff);
  }
  if (is_B(c)) {
    update_eh(H_stuff);
    step_boundaries(H_stuff);
  }
  host_write(BACKEND_FIELDS);
}

void fields_chunk::initialize_field(component c, complex<double> func(const vec &)) {
  if (f[c][0]) {
    // note: this loop is not thread-safe unless func is, which
    // isn't true if func e.g. calls back to Python
    LOOP_OVER_VOL(gv, c, i) {
      IVEC_LOOP_LOC(gv, here);
      complex<double> val = func(here);
      f[c][0][i] += real(val);
      if (!is_real) f[c][1][i] += imag(val);
    }
  }
}

} // namespace meep
