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

/* Sparse polarizations and f_minus_p in place.

   A Lorentzian polarization P is driven by sigma * W: at the points where sigma is zero and P
   and P_prev are zero, update_P leaves them zero, and subtract_P leaves D - P equal to D.  So
   the backend stores the P arrays of the polarizations of one chunk, component and cmp (a
   "set") only at the points where they can be nonzero: the owned points where some
   polarization's sigma is nonzero, the points where P or P_prev is nonzero when the plan is
   built, and the points that the boundary exchange reads or writes (fields::step_boundaries
   copies P between chunks).  The update of all the polarizations of a set is one pass over
   its owned points, which reads W once.  (The argument needs update_P to map P = P_prev = 0
   to +0 exactly, which holds when 1 / (1 + gamma dt / 2) > 0 and 2 - omega0^2 dt^2 >= 0, as
   for every stable polarization; others use dense arrays.)

   update_eh then needs f_minus_p = D - P_1 - P_2 ... (minus integrated sources) only at the
   points of the sets and of integrated sources: elsewhere it equals D.  Instead of dense
   f_minus_p arrays, the backend saves D at those points, overwrites it there with D - P and
   the sources (the same operations in the same order as the host, so the values are equal),
   runs the E = chi1inv * f_minus_p update of every component reading D, and restores D.  This
   applies to every chunk and field type whose polarizations are all sparse (or that has none,
   only integrated sources); others keep dense f_minus_p arrays.

   The host P arrays are the reference across plan changes: the plan downloads the device
   values into them before it rebuilds the sets, and uploads them into the new sets.

   MEEP_CUDA_SPARSE=0 disables both (dense polarizations and f_minus_p arrays everywhere). */

#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <set>
#include <typeinfo>

#include "config.h"
#include "cuda_backend.hpp"

using namespace std;

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

/***************************************************************************************/
/* kernels */

// one polarization update of lorentzian_susceptibility::update_P at owned point t of set S
__global__ void __launch_bounds__(BLOCK)
    sparse_pol_kernel(const sparse_set *__restrict__ items, const int *__restrict__ block_item) {
  const sparse_set &S = block_desc(items, block_item);
  const size_t t = ITEM_INDEX(S);
  if (t >= S.n_owned) return;
  const ptrdiff_t i = S.idx[t];
  const real wi = S.w[i];
  for (int k = 0; k < S.npol; k++) {
    const sparse_pol &q = S.pols[k];
    if (!q.s) continue;
    real *__restrict__ p = S.p + size_t(k) * S.n + t;
    real *__restrict__ pp = S.pp + size_t(k) * S.n + t;
    const real s = q.s[t];
    if (q.variant == POL_ISO) {
      const real pcur = *p;
      *p = q.gamma1inv * (pcur * q.two_minus_denom - q.gamma1 * *pp + q.omega0dtsqr * (s * wi));
      *pp = pcur;
    }
    else if (s != 0) { // as update_P
      const ptrdiff_t is = S.is;
      // OFFDIAG(s1, w1, is1, is), with s1 at i and i + is from the set
      const real *__restrict__ w1 = q.w1;
      const ptrdiff_t is1 = q.is1;
      real drive = s * wi + real(0.25) * ((w1[i] + w1[i - is1]) * q.s1a[t] +
                                          (w1[i + is] + w1[(i + is) - is1]) * q.s1b[t]);
      if (q.variant == POL_OFFDIAG2) {
        const real *__restrict__ w2 = q.w2;
        const ptrdiff_t is2 = q.is2;
        drive = drive + real(0.25) * ((w2[i] + w2[i - is2]) * q.s2a[t] +
                                      (w2[i + is] + w2[(i + is) - is2]) * q.s2b[t]);
      }
      const real pcur = *p;
      *p = q.gamma1inv * (pcur * q.two_minus_denom - q.gamma1 * *pp + q.omega0dtsqr * drive);
      *pp = pcur;
    }
  }
}

// f_minus_p in place: save D at the patch points, then D -= P of each polarization
__global__ void __launch_bounds__(BLOCK)
    patch_kernel(const patch_desc *__restrict__ items, const int *__restrict__ block_item) {
  const patch_desc &D = block_desc(items, block_item);
  const size_t t = ITEM_INDEX(D);
  if (t >= D.n) return;
  const ptrdiff_t i = D.idx[t];
  real v = D.d[i];
  D.save[t] = v;
  const int j = D.pos ? D.pos[t] : -1;
  if (j >= 0)
    for (int k = 0; k < D.npol; k++)
      v = v - D.p[size_t(k) * D.set_n + j];
  D.d[i] = v;
}

__global__ void __launch_bounds__(BLOCK)
    unpatch_kernel(const patch_desc *__restrict__ items, const int *__restrict__ block_item) {
  const patch_desc &D = block_desc(items, block_item);
  const size_t t = ITEM_INDEX(D);
  if (t < D.n) D.d[D.idx[t]] = D.save[t];
}

void launch_sparse_pol(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(sparse_pol_kernel, b, stream, sparse_set);
}
void launch_patch(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(patch_kernel, b, stream, patch_desc);
}
void launch_unpatch(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(unpatch_kernel, b, stream, patch_desc);
}

/***************************************************************************************/
/* which chunks are sparse */

static bool sparse_enabled() {
  static const int enabled = getenv("MEEP_CUDA_SPARSE") ? atoi(getenv("MEEP_CUDA_SPARSE")) : 1;
  return enabled != 0;
}

// the polarizations of a chunk and field type that have internal data
static vector<const polarization_state *> pols_with_data(const fields_chunk *fc, field_type ft) {
  vector<const polarization_state *> v;
  for (const polarization_state *p = fc->pol[ft]; p; p = p->next)
    if (p->data) v.push_back(p);
  return v;
}

bool cuda_backend::sparse_pols(const fields_chunk *fc, field_type ft) {
  if (!sparse_enabled() || doing_solve_cw(*fc)) return false;
  const vector<const polarization_state *> pols = pols_with_data(fc, ft);
  if (pols.empty()) return false;
  for (const polarization_state *p : pols) {
    if (typeid(*p->s) != typeid(lorentzian_susceptibility)) return false;
    const lorentzian_susceptibility *s = static_cast<const lorentzian_susceptibility *>(p->s);
    const real omega_0 = s->get_omega_0(), gamma = s->get_gamma(), dt = fc->dt;
    const real omega2pi = 2 * pi * omega_0, g2pi = gamma * 2 * pi;
    const real omega0dtsqr = omega2pi * omega2pi * dt * dt;
    const real gamma1inv = 1 / (1 + g2pi * dt / 2);
    const real omega0dtsqr_denom = s->get_no_omega_0_denominator() ? 0 : omega0dtsqr;
    if (!(gamma1inv > 0) || !(2 - omega0dtsqr_denom >= 0)) return false;
  }
  return true;
}

bool cuda_backend::patch_mode(const fields_chunk *fc, field_type ft) {
  if (!sparse_enabled() || doing_solve_cw(*fc)) return false;
  return pols_with_data(fc, ft).empty() || sparse_pols(fc, ft);
}

/***************************************************************************************/
/* the plan */

real *cuda_backend::dev_sparse(const realnum *p) const {
  auto it = sparse_arrays.upper_bound(p);
  if (it == sparse_arrays.begin()) return NULL;
  --it;
  const ptrdiff_t off = p - it->first;
  const pol_set &S = pol_sets[it->second.set];
  if (off < 0 || size_t(off) >= S.ntot) return NULL;
  const auto l = lower_bound(S.lookup.begin(), S.lookup.end(), make_pair(off, 0u));
  if (l == S.lookup.end() || l->first != off) return NULL;
  return it->second.d + l->second;
}

// whether the internal data of a set still belongs to the fields (pointers can be reused by a
// later allocation, but then an upload comes first, which skips the download)
static bool set_alive(const fields &f, const set<const void *> &alive,
                      const vector<const lorentzian_data *> &data) {
  (void)f;
  for (const lorentzian_data *d : data)
    if (!alive.count(d)) return false;
  return true;
}

static set<const void *> alive_data(const fields &f) {
  set<const void *> alive;
  for (int i = 0; i < f.num_chunks; i++)
    if (f.chunks[i]->is_mine()) FOR_FIELD_TYPES(ft) {
        for (const polarization_state *p = f.chunks[i]->pol[ft]; p; p = p->next)
          if (p->data) alive.insert(p->data);
      }
  return alive;
}

// device P values -> host P arrays (zero outside the sets)
void cuda_backend::download_pols(fields &f) {
  // (with an upload pending, the host arrays are newer)
  if (pol_sets.empty() || (pending_upload & BACKEND_FIELDS)) return;
  check(cudaStreamSynchronize(stream), "download");
  vector<real> p(pol_p.size()), pp(pol_pp.size());
  if (p.size()) {
    check(cudaMemcpy(p.data(), pol_p.data(), p.size() * sizeof(real), cudaMemcpyDeviceToHost),
          "download");
    check(cudaMemcpy(pp.data(), pol_pp.data(), pp.size() * sizeof(real), cudaMemcpyDeviceToHost),
          "download");
  }
  const set<const void *> alive = alive_data(f);
  for (const pol_set &S : pol_sets) {
    if (!set_alive(f, alive, S.data)) continue;
    const size_t n = S.idx.size();
    for (size_t k = 0; k < S.data.size(); k++) {
      realnum *hp = S.data[k]->P[S.c][S.cmp], *hpp = S.data[k]->P_prev[S.c][S.cmp];
      memset(hp, 0, S.ntot * sizeof(realnum));
      memset(hpp, 0, S.ntot * sizeof(realnum));
      const real *dp = p.data() + S.offset + k * n, *dpp = pp.data() + S.offset + k * n;
      for (size_t t = 0; t < n; t++) {
        hp[S.idx[t]] = dp[t];
        hpp[S.idx[t]] = dpp[t];
      }
    }
  }
}

void cuda_backend::build_pol_plan(fields &f) {
  if (!pols_from_host) download_pols(f);
  pols_from_host = false;
  pol_sets.clear();
  sparse_arrays.clear();
  for (int h = 0; h < 2; h++) {
    sparse_sets[h].host.clear();
    patches[h].host.clear();
  }

  // host images of the device storage: offsets until the device arrays exist
  vector<real> p_host, pp_host, sigma_host;
  vector<ptrdiff_t> idx_host;
  vector<int> pos_host;
  vector<sparse_pol> params_host;
  size_t save_total = 0;
  struct set_offsets {
    size_t idx, sigma0;
  };
  // (so[k] belongs to pol_sets[k])
  vector<set_offsets> so;
  vector<size_t> set_of[2]; // the pol_sets index of each sparse_sets[h] entry

  /* First the state of every point of every set: owned points where some polarization's sigma
     is nonzero, and points where P or P_prev is nonzero, are live; P stays exactly zero at the
     other owned points (ZERO_OWNED), and the other not-owned points get their values from the
     boundary exchange.  state_of: the state vector of each P array, with its length. */
  enum { ZERO_OWNED = 0, LIVE_OWNED = 1, LIVE_NOTOWNED = 2, ZERO_NOTOWNED = 3 };
  vector<vector<char>> states;
  map<const realnum *, pair<size_t, size_t>> state_of;
  for (int ic = 0; ic < f.num_chunks; ic++) {
    fields_chunk *fc = f.chunks[ic];
    if (!fc->is_mine()) continue;
    const grid_volume &gv = fc->gv;
    const size_t ntot = gv.ntot();
    for (int h = 0; h < 2; h++) {
      const field_type ft = h ? E_stuff : H_stuff;
      if (!sparse_pols(fc, ft)) continue;
      const vector<const polarization_state *> pols = pols_with_data(fc, ft);
      FOR_FT_COMPONENTS(ft, c) for (int cmp = 0; cmp < 2; cmp++) {
        vector<const polarization_state *> K;
        for (const polarization_state *p : pols)
          if (static_cast<const lorentzian_data *>(p->data)->P[c][cmp]) K.push_back(p);
        if (K.empty()) continue;
        vector<char> state(ntot, ZERO_NOTOWNED);
        const loop_geom g = make_loop_geom(gv, gv.little_owned_corner(c), gv.big_corner());
        for (int i1 = 0; i1 < g.n1; i1++)
          for (int i2 = 0; i2 < g.n2; i2++)
            for (int i3 = 0; i3 < g.n3; i3++)
              state[g.idx0 + i1 * g.s1 + i2 * g.s2 + i3 * g.s3] = ZERO_OWNED;
        const direction dc = component_direction(c);
        for (const polarization_state *p : K) {
          const realnum *s0 = p->s->sigma[c][dc];
          if (s0)
            for (size_t i = 0; i < ntot; i++)
              if (state[i] == ZERO_OWNED && s0[i] != 0) state[i] = LIVE_OWNED;
        }
        for (const polarization_state *p : K) {
          const lorentzian_data *d = static_cast<const lorentzian_data *>(p->data);
          if (d->ntot != ntot) meep::abort("cuda backend: polarization data of a wrong size");
          const realnum *a = d->P[c][cmp], *b = d->P_prev[c][cmp];
          for (size_t i = 0; i < ntot; i++)
            if (a[i] != 0 || b[i] != 0 || signbit(a[i]) || signbit(b[i]))
              state[i] = state[i] == ZERO_NOTOWNED || state[i] == LIVE_NOTOWNED ? LIVE_NOTOWNED
                                                                                : LIVE_OWNED;
          state_of[a] = make_pair(states.size(), ntot);
        }
        states.push_back(std::move(state));
      }
    }
  }

  for (int ic = 0; ic < f.num_chunks; ic++) {
    fields_chunk *fc = f.chunks[ic];
    if (!fc->is_mine()) continue;
    const grid_volume &gv = fc->gv;
    const size_t ntot = gv.ntot();
    for (int h = 0; h < 2; h++) {
      const field_type ft = h ? E_stuff : H_stuff, ft2 = h ? D_stuff : B_stuff;
      const field_type pft = h ? PE_stuff : PH_stuff;
      if (!patch_mode(fc, ft)) continue;
      const vector<const polarization_state *> pols =
          sparse_pols(fc, ft) ? pols_with_data(fc, ft) : vector<const polarization_state *>();
      const realnum *W[NUM_FIELD_COMPONENTS][2];
      FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
        W[c][cmp] = fc->f_w[c][cmp] ? fc->f_w[c][cmp] : fc->f[c][cmp];
      }
      const size_t first_set = pol_sets.size();

      // the sets: one per component and cmp with P arrays
      FOR_FT_COMPONENTS(ft, c) for (int cmp = 0; cmp < 2; cmp++) {
        vector<const polarization_state *> K;
        for (const polarization_state *p : pols)
          if (static_cast<const lorentzian_data *>(p->data)->P[c][cmp]) K.push_back(p);
        if (K.empty()) continue;
        pol_set S;
        S.c = c;
        S.cmp = cmp;
        S.h = h;
        S.ntot = ntot;
        for (const polarization_state *p : K) {
          const lorentzian_data *d = static_cast<const lorentzian_data *>(p->data);
          if (d->ntot != ntot) meep::abort("cuda backend: polarization data of a wrong size");
          S.data.push_back(d);
        }
        /* the points: those where P can be nonzero (live), and the others where
           the boundary exchange reads or writes P (P_prev is never exchanged).  Of the latter,
           an incoming point is live too unless it is a plain copy of a point that stays zero. */
        const direction dc = component_direction(c);
        const vector<char> &state = states[state_of.at(S.data[0]->P[c][cmp]).first];
        vector<char> in_set(ntot, 0), live(ntot, 0);
        for (size_t i = 0; i < ntot; i++)
          if (state[i] == LIVE_OWNED || state[i] == LIVE_NOTOWNED) in_set[i] = live[i] = 1;
        auto offset_of = [&](const realnum *q) -> ptrdiff_t {
          for (const lorentzian_data *d : S.data) {
            const ptrdiff_t off = q - d->P[c][cmp];
            if (off >= 0 && size_t(off) < ntot) return off;
          }
          return -1;
        };
        for (const auto &e : fc->connections_out)
          if (e.first.ft == pft)
            for (const realnum *q : e.second) {
              const ptrdiff_t off = offset_of(q);
              if (off >= 0) in_set[off] = 1;
            }
        for (const auto &e : fc->connections_in)
          if (e.first.ft == pft) {
            // the source points: the same key in the sender's connections_out
            const int sender = e.first.pair.first;
            const vector<realnum *> *src = NULL;
            if (sender >= 0 && sender < f.num_chunks && f.chunks[sender]->is_mine()) {
              const auto o = f.chunks[sender]->connections_out.find(e.first);
              if (o != f.chunks[sender]->connections_out.end() &&
                  o->second.size() == e.second.size())
                src = &o->second;
            }
            for (size_t m = 0; m < e.second.size(); m++) {
              const ptrdiff_t off = offset_of(e.second[m]);
              if (off < 0) continue;
              in_set[off] = 1;
              bool zero = src && e.first.phase == CONNECT_COPY;
              if (zero) { // is the source a point that stays zero?
                const realnum *q = (*src)[m];
                auto it = state_of.upper_bound(q);
                zero = it != state_of.begin();
                if (zero) {
                  --it;
                  const ptrdiff_t so = q - it->first;
                  zero = so >= 0 && size_t(so) < it->second.second &&
                         states[it->second.first][so] == ZERO_OWNED;
                }
              }
              if (!zero) live[off] = 1;
            }
          }
        for (size_t k = 0; k < fc->num_zeroes[pft]; k++) { // metal: set to zero by the exchange
          const ptrdiff_t off = offset_of(fc->zeroes[pft][k]);
          if (off >= 0) in_set[off] = 1;
        }
        // live owned points (updated), the other owned points, then the not-owned ones
        for (size_t i = 0; i < ntot; i++)
          if (state[i] == LIVE_OWNED) S.idx.push_back(ptrdiff_t(i));
        S.n_owned = unsigned(S.idx.size());
        for (size_t i = 0; i < ntot; i++)
          if (in_set[i] && state[i] == ZERO_OWNED) S.idx.push_back(ptrdiff_t(i));
        for (size_t i = 0; i < ntot; i++)
          if (in_set[i] && (state[i] == LIVE_NOTOWNED || state[i] == ZERO_NOTOWNED))
            S.idx.push_back(ptrdiff_t(i));
        for (ptrdiff_t i : S.idx)
          S.live.push_back(live[i]);
        const size_t n = S.idx.size();
        if (n > size_t(INT32_MAX)) meep::abort("cuda backend: polarization set too large");
        for (size_t t = 0; t < n; t++)
          S.lookup.push_back(make_pair(S.idx[t], unsigned(t)));
        sort(S.lookup.begin(), S.lookup.end());

        // storage: P and P_prev (npol x n) from the host arrays
        S.offset = p_host.size();
        for (const lorentzian_data *d : S.data) {
          const realnum *a = d->P[c][cmp], *b = d->P_prev[c][cmp];
          for (size_t t = 0; t < n; t++) {
            p_host.push_back(a[S.idx[t]]);
            pp_host.push_back(b[S.idx[t]]);
          }
        }
        set_offsets o = {idx_host.size(), sigma_host.size()};
        idx_host.insert(idx_host.end(), S.idx.begin(), S.idx.end());

        // the device set and its polarizations, with the coefficients of update_P
        sparse_set ds;
        memset(&ds, 0, sizeof(ds));
        ds.n = unsigned(n);
        ds.n_owned = S.n_owned;
        ds.npol = int(K.size());
        ds.w = W[c][cmp] ? dev(W[c][cmp]) : NULL;
        ds.is = gv.stride(dc) * (is_magnetic(c) ? -1 : +1);
        ds.pols = (const sparse_pol *)params_host.size(); // offsets, fixed below
        ds.p = (real *)S.offset;
        ds.idx = (const ptrdiff_t *)o.idx;
        auto gather_sigma = [&](const realnum *a, ptrdiff_t shift) {
          const size_t off = sigma_host.size();
          for (unsigned t = 0; t < S.n_owned; t++)
            sigma_host.push_back(a[S.idx[t] + shift]);
          return off;
        };
        for (const polarization_state *p : K) {
          const lorentzian_susceptibility *s = static_cast<const lorentzian_susceptibility *>(p->s);
          const real omega_0 = s->get_omega_0(), gamma = s->get_gamma(), dt = fc->dt;
          const real omega2pi = 2 * pi * omega_0, g2pi = gamma * 2 * pi;
          const real omega0dtsqr = omega2pi * omega2pi * dt * dt;
          const real gamma1inv = 1 / (1 + g2pi * dt / 2), gamma1 = (1 - g2pi * dt / 2);
          const real omega0dtsqr_denom = s->get_no_omega_0_denominator() ? 0 : omega0dtsqr;
          sparse_pol q;
          memset(&q, 0, sizeof(q));
          q.gamma1inv = gamma1inv;
          q.gamma1 = gamma1;
          q.omega0dtsqr = omega0dtsqr;
          q.two_minus_denom = 2 - omega0dtsqr_denom;
          const realnum *w = W[c][cmp], *s0 = s->sigma[c][dc];
          if (w && s0) { // as update_P (else P is not updated)
            direction d1 = cycle_direction(gv.dim, dc, 1);
            component c1 = direction_component(c, d1);
            ptrdiff_t is1 = gv.stride(d1) * (is_magnetic(c) ? -1 : +1);
            const realnum *w1 = W[c1][cmp];
            const realnum *s1 = w1 ? s->sigma[c][d1] : NULL;
            direction d2 = cycle_direction(gv.dim, dc, 2);
            component c2 = direction_component(c, d2);
            ptrdiff_t is2 = gv.stride(d2) * (is_magnetic(c) ? -1 : +1);
            const realnum *w2 = W[c2][cmp];
            const realnum *s2 = w2 ? s->sigma[c][d2] : NULL;
            if (s2 && !s1) {
              swap(d1, d2);
              swap(c1, c2);
              swap(is1, is2);
              swap(w1, w2);
              swap(s1, s2);
            }
            q.variant = s1 && s2 ? POL_OFFDIAG2 : s1 ? POL_OFFDIAG1 : POL_ISO;
            q.s = (const real *)(gather_sigma(s0, 0) + 1); // + 1: non-NULL offsets
            if (s1) {
              q.w1 = dev(w1), q.is1 = is1;
              q.s1a = (const real *)gather_sigma(s1, 0);
              q.s1b = (const real *)gather_sigma(s1, ds.is);
            }
            if (s1 && s2) {
              q.w2 = dev(w2), q.is2 = is2;
              q.s2a = (const real *)gather_sigma(s2, 0);
              q.s2b = (const real *)gather_sigma(s2, ds.is);
            }
            if (!ds.w || (s1 && !q.w1) || (s2 && !q.w2))
              internal_error("no device copy of W for a polarization");
          }
          params_host.push_back(q);
        }
        sparse_sets[h].host.push_back(ds);
        set_of[h].push_back(pol_sets.size());
        so.push_back(o);
        pol_sets.push_back(S);
      }

      // the patches: every D (B) component with f_minus_p
      FOR_FT_COMPONENTS(ft, ec) {
        const component dcmp = field_type_component(ft2, ec);
        for (int cmp = 0; cmp < 2; cmp++) {
          if (!fc->f[ec][0] || !fc->f_minus_p[dcmp][cmp]) continue;
          const pol_set *S = NULL;
          size_t iset = 0;
          for (size_t k = first_set; k < pol_sets.size(); k++)
            if (pol_sets[k].c == ec && pol_sets[k].cmp == cmp) S = &pol_sets[k], iset = k;
          vector<ptrdiff_t> pts; // the live points of the set (P is +0 at the others)
          if (S)
            for (size_t t = 0; t < S->idx.size(); t++)
              if (S->live[t]) pts.push_back(S->idx[t]);
          if (!doing_solve_cw(*fc))
            for (const src_vol &sv : fc->sources[ft2])
              if (sv.t()->is_integrated && fc->f[sv.c][0] && ft == type(sv.c) &&
                  field_type_component(ft2, sv.c) == dcmp)
                for (size_t j = 0; j < sv.num_points(); j++)
                  pts.push_back(sv.index_at(j));
          sort(pts.begin(), pts.end());
          pts.erase(unique(pts.begin(), pts.end()), pts.end());
          if (pts.empty()) continue;
          patch_desc pd;
          memset(&pd, 0, sizeof(pd));
          pd.d = dev(fc->f[dcmp][cmp]);
          if (!pd.d) internal_error("no device copy of D for f_minus_p");
          pd.n = unsigned(pts.size());
          pd.idx = (const ptrdiff_t *)idx_host.size();
          idx_host.insert(idx_host.end(), pts.begin(), pts.end());
          pd.save = (real *)save_total;
          save_total += pts.size();
          if (S) {
            pd.pos = (const int *)(pos_host.size() + 1);
            for (ptrdiff_t i : pts) {
              const auto l = lower_bound(S->lookup.begin(), S->lookup.end(), make_pair(i, 0u));
              pos_host.push_back(l != S->lookup.end() && l->first == i ? int(l->second) : -1);
            }
            pd.p = (const real *)S->offset;
            pd.set_n = unsigned(S->idx.size());
            pd.npol = int(S->data.size());
            (void)iset;
          }
          patches[h].host.push_back(pd);
        }
      }
    }
  }

  // device storage, then the pointers
  pol_p.assign(p_host);
  pol_pp.assign(pp_host);
  pol_sigma.assign(sigma_host);
  pol_idx.assign(idx_host);
  patch_pos.assign(pos_host);
  patch_save.resize(save_total);
  for (sparse_pol &q : params_host) {
    if (q.s) q.s = pol_sigma.data() + (size_t(q.s) - 1);
    if (q.s1a) q.s1a = pol_sigma.data() + size_t(q.s1a);
    if (q.s1b) q.s1b = pol_sigma.data() + size_t(q.s1b);
    if (q.s2a) q.s2a = pol_sigma.data() + size_t(q.s2a);
    if (q.s2b) q.s2b = pol_sigma.data() + size_t(q.s2b);
  }
  pol_params.assign(params_host);
  for (int h = 0; h < 2; h++)
    for (size_t j = 0; j < sparse_sets[h].host.size(); j++) {
      sparse_set &ds = sparse_sets[h].host[j];
      const size_t k = set_of[h][j];
      const pol_set &S = pol_sets[k];
      ds.pols = pol_params.data() + size_t(ds.pols);
      ds.p = pol_p.data() + S.offset;
      ds.pp = pol_pp.data() + S.offset;
      ds.idx = pol_idx.data() + so[k].idx;
    }
  for (int h = 0; h < 2; h++)
    for (patch_desc &pd : patches[h].host) {
      pd.idx = pol_idx.data() + size_t(pd.idx);
      pd.save = patch_save.data() + size_t(pd.save);
      if (pd.pos) {
        pd.pos = patch_pos.data() + (size_t(pd.pos) - 1);
        pd.p = pol_p.data() + size_t(pd.p);
      }
    }
  for (size_t s = 0; s < pol_sets.size(); s++) {
    const pol_set &S = pol_sets[s];
    for (size_t k = 0; k < S.data.size(); k++) {
      sparse_ref r = {pol_p.data() + S.offset + k * S.idx.size(), s};
      sparse_arrays[S.data[k]->P[S.c][S.cmp]] = r;
    }
  }
  for (int h = 0; h < 2; h++) {
    sparse_sets[h].build([](const sparse_set &s) { return size_t(s.n_owned); });
    patches[h].build([](const patch_desc &p) { return size_t(p.n); });
  }
  if (verbosity > 1) {
    size_t npts = 0;
    for (const pol_set &S : pol_sets)
      npts += S.idx.size();
    printf("cuda backend: %zu sparse polarization sets (%zu points), %zu f_minus_p points in "
           "place\n",
           pol_sets.size(), npts, save_total);
  }
}

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep
