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

/* The per-chunk field updates of the CUDA backend: the device descriptors of
   fields_chunk::step_db (step_db.cpp) and fields_chunk::update_eh (update_eh.cpp), built with
   the same arguments those functions pass to step_curl and step_update_EDHB.

   Kernels derived from earlier CUDA work. */

#include <algorithm>
#include <map>

#include <math.h>

#include <string.h>

#include "config.h"
#include "cuda_backend.hpp"

using namespace std;

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

static size_t rderiv_count(const rderiv_desc &d) { return size_t(d.nz) + 1; }
static size_t cyl_r0_count(const cyl_r0_desc &d) { return d.loop.count(); }
static size_t zero_count(const zero_desc &d) { return d.n; }
static size_t fmp_count(const fmp_desc &d) { return d.n; }

namespace {
struct piece { // a box of loop indices [lo, hi)
  int lo[3], hi[3];
};

/* Cuts the box [0, n) of loop indices into its part inside [a, b) (inner) and disjoint boxes
   covering the rest (edge). */
void split_box(const int n[3], const int a[3], const int b[3], vector<piece> &edge, piece &inner,
               bool &has_inner) {
  int lo[3] = {0, 0, 0}, hi[3] = {n[0], n[1], n[2]};
  has_inner = false;
  for (int k = 0; k < 3; k++)
    if (lo[k] >= hi[k]) return;
  for (int k = 0; k < 3; k++) {
    if (a[k] > lo[k]) {
      piece p = {{lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}};
      p.hi[k] = a[k];
      edge.push_back(p);
    }
    if (b[k] < hi[k]) {
      piece p = {{lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}};
      p.lo[k] = b[k];
      edge.push_back(p);
    }
    lo[k] = a[k];
    hi[k] = b[k];
    if (lo[k] >= hi[k]) return;
  }
  inner = piece{{lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}};
  has_inner = true;
}

void restrict_loop(loop_geom &g, const piece &p) {
  g.idx0 += p.lo[0] * g.s1 + p.lo[1] * g.s2 + p.lo[2] * g.s3;
  g.n1 = std::max(0, std::min(p.hi[0], g.n1) - p.lo[0]);
  g.n2 = std::max(0, std::min(p.hi[1], g.n2) - p.lo[1]);
  g.n3 = std::max(0, std::min(p.hi[2], g.n3) - p.lo[2]);
}
void restrict_k(kstride &k, const piece &p) {
  k.k0 += k.s1 * p.lo[0] + k.s2 * p.lo[1] + k.s3 * p.lo[2];
}
curl_desc restricted(curl_desc d, const piece &p) {
  restrict_loop(d.loop, p);
  restrict_k(d.k, p);
  restrict_k(d.ku, p);
  return d;
}
edhb_desc restricted(edhb_desc d, const piece &p) {
  restrict_loop(d.loop, p);
  restrict_k(d.kw, p);
  return d;
}
curl3_desc restricted(curl3_desc d, const piece &p) {
  for (int k = 0; k < d.n; k++) // (each component skips the points beyond its own loop)
    d.c[k] = restricted(d.c[k], p);
  d.loop.n1 = p.hi[0] - p.lo[0];
  d.loop.n2 = p.hi[1] - p.lo[1];
  d.loop.n3 = p.hi[2] - p.lo[2];
  return d;
}
const loop_geom &loop_of(const curl_desc &d) { return d.loop; }
const loop_geom &loop_of(const edhb_desc &d) { return d.loop; }
const real *array_of(const curl_desc &d) { return d.f; }
const real *array_of(const edhb_desc &d) { return d.f; }
const real *array_of(const curl3_desc &d) { return d.c[0].f; }
} // namespace

// the loop indices [a, b) of loop g of chunk ic inside its interior
void cuda_backend::interior_range(int ic, const loop_geom &g, int a[3], int b[3]) const {
  const chunk_region &r = regions[ic];
  const grid_volume &gv = *chunk_gvs[ic];
  const int n[3] = {g.n1, g.n2, g.n3};
  const ptrdiff_t s[3] = {g.s1, g.s2, g.s3};
  for (int k = 0; k < 3; k++) {
    a[k] = 0, b[k] = n[k];
    if (!r.split || s[k] == 0) continue;
    const direction d = gv.nested_loop_direction(k);
    if (d > Z || r.extent[d] < 2) continue;
    const int o = int((g.idx0 / s[k]) % r.extent[d]); // the loop's first coordinate along d
    a[k] = std::min(std::max(r.lo[d] - o, 0), n[k]);
    b[k] = std::min(std::max(r.hi[d] - o, a[k]), n[k]);
  }
}

/* The descriptors of a list of chunk ic split into their parts outside the interior (edge) and
   inside it (inner), if split. */
template <typename D>
void cuda_backend::split_descs(const vector<D> &descs, bool split, vector<D> &edge,
                               vector<D> &inner) const {
  for (const D &d : descs) {
    const int ic = split ? chunk_of(array_of(d)) : -1;
    if (ic < 0 || !regions[ic].split) {
      inner.push_back(d);
      continue;
    }
    int a[3], b[3];
    interior_range(ic, loop_of(d), a, b);
    const int n[3] = {loop_of(d).n1, loop_of(d).n2, loop_of(d).n3};
    vector<piece> pieces;
    piece in;
    bool has_inner;
    split_box(n, a, b, pieces, in, has_inner);
    for (const piece &p : pieces)
      edge.push_back(restricted(d, p));
    if (has_inner) inner.push_back(restricted(d, in));
  }
}

template <>
void cuda_backend::split_descs(const vector<curl3_desc> &descs, bool split,
                               vector<curl3_desc> &edge, vector<curl3_desc> &inner) const {
  for (const curl3_desc &d : descs) {
    const int ic = split ? chunk_of(array_of(d)) : -1;
    if (ic < 0 || !regions[ic].split) {
      inner.push_back(d);
      continue;
    }
    // the interior of the group: the indices inside the interior for every component
    int a[3] = {0, 0, 0}, b[3] = {d.loop.n1, d.loop.n2, d.loop.n3};
    for (int k = 0; k < d.n; k++) {
      int ak[3], bk[3];
      interior_range(ic, d.c[k].loop, ak, bk);
      for (int j = 0; j < 3; j++)
        a[j] = std::max(a[j], ak[j]), b[j] = std::min(b[j], bk[j]);
    }
    for (int j = 0; j < 3; j++)
      b[j] = std::max(b[j], a[j]);
    const int n[3] = {d.loop.n1, d.loop.n2, d.loop.n3};
    vector<piece> pieces;
    piece in;
    bool has_inner;
    split_box(n, a, b, pieces, in, has_inner);
    for (const piece &p : pieces)
      edge.push_back(restricted(d, p));
    if (has_inner) inner.push_back(restricted(d, in));
  }
}

void cuda_backend::build_chunk_plan(fields &f) {
  vector<curl_desc> curl_host[2], curl_rd_host[2], bfast_host[2], beta_host[2];
  vector<pair<ptrdiff_t, int>> curl_group[2]; // per curl_host entry: its tile and chunk/cmp
  vector<edhb_desc> edhb_r0_host[2];
  for (int h = 0; h < 2; h++) {
    rderivs[h].host.clear();
    cyl_r0s[h].host.clear();
    zero_rows[h].host.clear();
  }
  rderiv_scratch.clear();
  vector<edhb_desc> edhb_host[2];
  vector<pol_desc> pol_host[2];
  vector<gyro_desc> gyro_host[2];
  vector<mlevel_n_desc> mlevel_n_host[2];
  vector<mlevel_p_desc> mlevel_p_host[2];
  vector<real> mlevel_coef_host[2];
  vector<const real *> mlevel_ptr_host[2];
  vector<const real *> fmp_pol_host[2];
  for (int h = 0; h < 2; h++) {
    fmps[h].host.clear();
    w_prev_copies[h].clear();
  }

  for (int h = 0; h < 2; h++)
    eh_fix_host[h].clear();
  for (int ic = 0; ic < f.num_chunks && why_not.empty(); ic++) {
    fields_chunk *fc = f.chunks[ic];
    if (!fc->is_mine()) continue;
    size_t curl0[2], edhb0[2], bfast0[2], beta0[2]; // this chunk's first descriptors
    for (int h = 0; h < 2; h++)
      curl0[h] = curl_host[h].size(), edhb0[h] = edhb_host[h].size(),
      bfast0[h] = bfast_host[h].size(), beta0[h] = beta_host[h].size();
    const grid_volume &gv = fc->gv;
    const structure_chunk *s = fc->s;
    const int ncmp = fc->is_real ? 1 : 2;
    auto need = [&](const realnum *host, real *d, const char *what) {
      if (host && !d) internal_error((string("no device copy of ") + what).c_str());
      return d;
    };
    auto field = [&](const realnum *host) { return need(host, dev(host), "a field array"); };
    auto mat = [&](const realnum *host) {
      return (const real *)need(host, dev_structure(host), "a structure array");
    };

    // step_db(B_stuff), step_db(D_stuff)
    for (int h = 0; h < 2; h++) {
      const field_type ft = h ? D_stuff : B_stuff;
      for (const grid_volume &sub_gv : fc->gvs_tiled)
        for (int cmp = 0; cmp < ncmp; cmp++)
          FOR_FT_COMPONENTS(ft, cc) {
            if (!fc->f[cc][cmp]) continue;
            const curl_plan p = step_plan(*fc, cc);
            const direction d_c = component_direction(cc);
            const direction dsig0 = cycle_direction(gv.dim, d_c, 1);
            const direction dsig = s->sigsize[dsig0] > 1 ? dsig0 : NO_DIRECTION;
            const direction dsigu0 = cycle_direction(gv.dim, d_c, 2);
            const direction dsigu = s->sigsize[dsigu0] > 1 ? dsigu0 : NO_DIRECTION;
            ptrdiff_t stride_p = p.have_p ? gv.stride(p.d_p) : 0;
            ptrdiff_t stride_m = p.have_m ? gv.stride(p.d_m) : 0;
            const realnum *f_p = p.have_p ? fc->f[p.c_p][cmp] : NULL;
            const realnum *f_m = p.have_m ? fc->f[p.c_m][cmp] : NULL;
            if (ft == D_stuff) { // strides are opposite sign for H curl
              stride_p = -stride_p;
              stride_m = -stride_m;
            }
            curl_desc d;
            memset(&d, 0, sizeof(d));
            d.f = field(fc->f[cc][cmp]);
            d.g1 = field(f_p);
            d.g2 = field(f_m);
            if (gv.dim == Dcyl) switch (d_c) { // as step_db
                case R: d.g1 = NULL; break;    // the i*m/r term of Fz is added below
                case P: break;
                case Z: {
                  d.g2 = NULL; // the i*m/r term of Fr is added below
                  // d.g1: the integral of 1/r d(r Fp)/dr, computed once per step and cmp
                  const int key = int(rderiv_scratch.size());
                  if (!f_p) {
                    internal_error("no Fp for the cylindrical z curl");
                    break;
                  }
                  real *out = NULL;
                  for (const rderiv_desc &r : rderivs[h].host)
                    if (r.fp == d.g1) out = r.out;
                  if (!out) {
                    rderiv_scratch.push_back(device_vector<real>());
                    rderiv_scratch[key].resize(gv.ntot());
                    rderiv_desc r;
                    memset(&r, 0, sizeof(r));
                    r.out = out = rderiv_scratch[key].data();
                    r.fp = d.g1;
                    r.nr = gv.nr();
                    r.nz = gv.nz();
                    r.ir0 = gv.origin_r() * gv.a + 0.5 * gv.iyee_shift(p.c_p).in_direction(R);
                    if (size_t(r.nr + 1) * (r.nz + 1) != gv.ntot())
                      internal_error("unexpected cylindrical grid");
                    rderivs[h].host.push_back(r);
                  }
                  d.g1 = out;
                  break;
                }
                default: internal_error("a non-cylindrical component in Dcyl");
              }
            d.s1 = stride_p;
            d.s2 = stride_m;
            d.dtdx = fc->Courant;
            d.dt = fc->dt;
            if (!d.g1) { // as step_curl: swap g1 and g2, flipping the derivative sign
              swap(d.g1, d.g2);
              swap(d.s1, d.s2);
              d.dtdx = -d.dtdx;
            }
            if (!d.g1) continue;
            const ivec is = sub_gv.little_owned_corner0(cc), ie = sub_gv.big_corner();
            d.loop = make_loop_geom(gv, is, ie);
            d.k = make_kstride(gv, dsig, is);
            d.ku = make_kstride(gv, dsigu, is);
            if (dsig != NO_DIRECTION) {
              d.sig = mat(s->sig[dsig]);
              d.kap = mat(s->kap[dsig]);
              d.siginv = mat(s->siginv[dsig]);
            }
            if (dsigu != NO_DIRECTION) {
              d.sigu = mat(s->sig[dsigu]);
              d.kapu = mat(s->kap[dsigu]);
              d.siginvu = mat(s->siginv[dsigu]);
              d.fu = field(fc->f_u[cc][cmp]);
            }
            d.cnd = mat(s->conductivity[cc][d_c]);
            if (d.cnd) {
              d.cndinv = mat(s->condinv[cc][d_c]);
              if (dsig != NO_DIRECTION) d.fcnd = field(fc->f_cond[cc][cmp]);
            }
            d.variant = (dsig != NO_DIRECTION ? CURL_PML : 0) |
                        (dsigu != NO_DIRECTION ? CURL_FU : 0) | (d.cnd ? CURL_CND : 0) |
                        (d.g2 ? CURL_G2 : 0);
            bool reads_rderiv = false;
            for (const rderiv_desc &r : rderivs[h].host)
              reads_rderiv = reads_rderiv || d.g1 == r.out;
            if (!reads_rderiv) // the group of the curls fused with this one (curl3_desc)
              curl_group[h].push_back(make_pair(&sub_gv - fc->gvs_tiled.data(), ic * 2 + cmp));
            (reads_rderiv ? curl_rd_host[h] : curl_host[h]).push_back(d);

            if (fc->bfast_scaled_k.size() == 3 &&
                (fc->bfast_scaled_k[0] || fc->bfast_scaled_k[1] || fc->bfast_scaled_k[2])) {
              // step_bfast with the arguments of step_db, and its own swap of g1 and g2
              curl_desc b = d;
              b.g1 = field(f_p);
              b.g2 = field(f_m);
              b.s1 = stride_p;
              b.s2 = stride_m;
              b.dtdx = fc->Courant;
              b.k1 = p.have_m ? fc->bfast_scaled_k[component_index(p.c_m)] : 0;
              b.k2 = p.have_p ? fc->bfast_scaled_k[component_index(p.c_p)] : 0;
              if (ft == D_stuff) {
                b.k1 = -b.k1;
                b.k2 = -b.k2;
              }
              if (!b.g1) {
                swap(b.g1, b.g2);
                swap(b.s1, b.s2);
                swap(b.k1, b.k2);
              }
              b.F = field(fc->f_bfast[cc][cmp]);
              if (!b.F) internal_error("bfast without f_bfast");
              b.variant = (d.variant & ~CURL_G2) | (b.g2 ? CURL_G2 : 0);
              bfast_host[h].push_back(b);
            }
          }

      // cylindrical coordinates, m != 0: the i*m/r terms of the R and Z components (step_db)
      if (gv.dim == Dcyl && fc->m != 0)
        for (int cmp = 0; cmp < ncmp; cmp++)
          FOR_FT_COMPONENTS(ft, cc) {
            const direction d_c = component_direction(cc);
            if (!fc->f[cc][cmp] || (d_c != R && d_c != Z)) continue;
            const curl_plan p = step_plan(*fc, cc);
            const component c_g = d_c == R ? p.c_p : p.c_m;
            const realnum *g = fc->f[c_g][1 - cmp];
            if (!g) {
              internal_error("cylindrical coordinates with m != 0 and real fields");
              break;
            }
            const direction dsig = cycle_direction(gv.dim, d_c, 1);
            const realnum *siginv = s->sigsize[dsig] > 1 ? s->siginv[dsig] : 0;
            const direction dsigu = cycle_direction(gv.dim, d_c, 2);
            const realnum *siginvu = s->sigsize[dsigu] > 1 ? s->siginv[dsigu] : 0;
            const ivec is = gv.little_owned_corner0(cc);
            const double m = fc->m, Courant = fc->Courant;
            const real the_m =
                2 * m * (1 - 2 * cmp) * (1 - 2 * (ft == B_stuff)) * (1 - 2 * (d_c == R)) * Courant;
            curl_desc b;
            memset(&b, 0, sizeof(b));
            b.f = field(fc->f[cc][cmp]);
            b.g1 = field(g);
            b.dtdx = the_m;
            b.loop = make_loop_geom(gv, is, gv.big_corner());
            b.r_is2 = is.nested_loop_val(1);
            b.k = make_kstride(gv, dsig, is);
            b.ku = make_kstride(gv, dsigu, is);
            b.siginv = mat(siginv);
            b.siginvu = mat(siginvu);
            if (siginvu) b.fu = field(fc->f_u[cc][cmp]);
            b.cndinv = mat(s->condinv[cc][d_c]);
            if (b.cndinv && siginv) b.fcnd = field(fc->f_cond[cc][cmp]);
            b.variant = (siginv ? CURL_PML : 0) | (siginvu ? CURL_FU : 0) |
                        (b.cndinv ? CURL_CND : 0) | BETA_RDIV;
            beta_host[h].push_back(b);
          }

      // cylindrical coordinates: the boundary conditions at r = 0 (step_db)
      if (gv.dim == Dcyl && gv.origin_r() == 0.0) build_cyl_r0(fc, h, ncmp);

      // 2d with beta != 0: step_beta after the curls (step_db)
      if (gv.dim == D2 && fc->beta != 0)
        for (int cmp = 0; cmp < ncmp; cmp++)
          for (direction d_c = X; d_c <= Y; d_c = direction(d_c + 1)) {
            const component cc = direction_component(first_field_component(ft), d_c);
            const component c_g = direction_component(ft == D_stuff ? Hx : Ex, d_c == X ? Y : X);
            const realnum *g = fc->f[c_g][1 - cmp] ? fc->f[c_g][1 - cmp] : fc->f[c_g][cmp];
            if (!fc->f[cc][cmp] || !g) continue;
            const direction dsig0 = cycle_direction(gv.dim, d_c, 1);
            const direction dsig = s->sigsize[dsig0] > 1 ? dsig0 : NO_DIRECTION;
            const direction dsigu0 = cycle_direction(gv.dim, d_c, 2);
            const direction dsigu = s->sigsize[dsigu0] > 1 ? dsigu0 : NO_DIRECTION;
            const double beta = fc->beta, dt = fc->dt;
            const real betadt =
                2 * pi * beta * dt * (d_c == X ? +1 : -1) *
                (fc->f[c_g][1 - cmp] ? (ft == D_stuff ? -1 : +1) * (2 * cmp - 1) : 1);
            curl_desc b;
            memset(&b, 0, sizeof(b));
            b.f = field(fc->f[cc][cmp]);
            b.g1 = field(g);
            b.dtdx = betadt;
            const ivec is = gv.little_owned_corner0(cc);
            b.loop = make_loop_geom(gv, is, gv.big_corner());
            b.k = make_kstride(gv, dsig, is);
            b.ku = make_kstride(gv, dsigu, is);
            if (dsig != NO_DIRECTION) b.siginv = mat(s->siginv[dsig]);
            if (dsigu != NO_DIRECTION) {
              b.siginvu = mat(s->siginv[dsigu]);
              b.fu = field(fc->f_u[cc][cmp]);
            }
            b.cndinv = mat(s->condinv[cc][d_c]);
            if (b.cndinv && dsig != NO_DIRECTION) b.fcnd = field(fc->f_cond[cc][cmp]);
            b.variant = (dsig != NO_DIRECTION ? CURL_PML : 0) |
                        (dsigu != NO_DIRECTION ? CURL_FU : 0) | (b.cndinv ? CURL_CND : 0);
            beta_host[h].push_back(b);
          }
    }

    // update_eh(H_stuff), update_eh(E_stuff)
    for (int h = 0; h < 2; h++) {
      const field_type ft = h ? E_stuff : H_stuff, ft2 = h ? D_stuff : B_stuff;
      // the polarizations with internal data, in order (Lorentzian, gyrotropic or multilevel:
      // see unsupported())
      vector<const polarization_state *> pa;
      // with f_minus_p in place, the sparse polarizations and f_minus_p are in cuda_pols.cu
      const bool in_place = patch_mode(fc, ft);
      for (const polarization_state *p = in_place ? NULL : fc->pol[ft]; p; p = p->next) {
        if (!p->data) continue;
        // (every layout starts with sz_data and ntot)
        if (static_cast<const lorentzian_data *>(p->data)->ntot != gv.ntot())
          meep::abort("cuda backend: polarization data of a wrong size");
        pa.push_back(p);
      }

      // f_minus_p = D - P (or B - P), with each polarization subtracted in order; the
      // integrated sources are subtracted by the source plan
      FOR_FT_COMPONENTS(ft, ec) if (fc->f[ec][0] && !in_place) {
        const component dc = field_type_component(ft2, ec);
        for (int cmp = 0; cmp < ncmp; cmp++)
          if (fc->f_minus_p[dc][cmp]) {
            fmp_desc d;
            memset(&d, 0, sizeof(d));
            d.fmp = field(fc->f_minus_p[dc][cmp]);
            d.d = field(fc->f[dc][cmp]);
            d.n = gv.ntot();
            d.p = (const real *const *)fmp_pol_host[h].size(); // an offset until build
            for (const polarization_state *a : pa) {           // as each subtract_P
              vector<const realnum *> sub;
              if (is_lorentzian(*a->s)) {
                const lorentzian_data *ld = static_cast<const lorentzian_data *>(a->data);
                if (ld->P[ec][cmp]) sub.push_back(ld->P[ec][cmp]);
              }
              else if (is_gyrotropic(*a->s)) {
                const gyrotropy_data *gd = static_cast<const gyrotropy_data *>(a->data);
                if (gd->P[ec][cmp][0]) sub.push_back(gd->P[ec][cmp][component_direction(ec)]);
              }
              else if (is_multilevel(*a->s)) {
                const multilevel_data *md = static_cast<const multilevel_data *>(a->data);
                const int T = static_cast<const multilevel_susceptibility *>(a->s)->get_T();
                if (md->P[ec][cmp])
                  for (int t = 0; t < T; t++)
                    sub.push_back(md->P[ec][cmp][t]);
              }
              for (const realnum *q : sub) {
                fmp_pol_host[h].push_back(field(q));
                d.np++;
              }
            }
            fmps[h].host.push_back(d);
          }
      }

      // f_w_prev = W (or E/H) before the update, for polarizations that need it
      for (int cmp = 0; cmp < ncmp; cmp++)
        FOR_FT_COMPONENTS(ft, ec) {
          if (fc->f[ec][cmp] && fc->needs_W_prev(ec) && fc->f_w_prev[ec][cmp]) {
            d2d_copy c = {field(fc->f_w_prev[ec][cmp]),
                          field(fc->f_w[ec][cmp] ? fc->f_w[ec][cmp] : fc->f[ec][cmp]), gv.ntot()};
            w_prev_copies[h].push_back(c);
          }
        }

      // update_pols: lorentzian_susceptibility::update_P of each polarization
      const realnum *W[NUM_FIELD_COMPONENTS][2];
      FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
        W[c][cmp] = fc->f_w[c][cmp] ? fc->f_w[c][cmp] : fc->f[c][cmp];
      }
      for (const polarization_state *a : pa) {
        if (is_gyrotropic(*a->s)) {
          build_gyro(fc, a, W, gyro_host[h]);
          continue;
        }
        if (is_multilevel(*a->s)) {
          build_mlevel(fc, a, W, mlevel_n_host[h], mlevel_p_host[h], mlevel_coef_host[h],
                       mlevel_ptr_host[h]);
          continue;
        }
        const lorentzian_susceptibility *ls = static_cast<const lorentzian_susceptibility *>(a->s);
        const lorentzian_data *ld = static_cast<const lorentzian_data *>(a->data);
        const real omega_0 = ls->get_omega_0(), gamma = ls->get_gamma(), dt = fc->dt;
        // the coefficients exactly as update_P computes them
        const real omega2pi = 2 * pi * omega_0, g2pi = gamma * 2 * pi;
        const real omega0dtsqr = omega2pi * omega2pi * dt * dt;
        const real gamma1inv = 1 / (1 + g2pi * dt / 2), gamma1 = (1 - g2pi * dt / 2);
        const real omega0dtsqr_denom = ls->get_no_omega_0_denominator() ? 0 : omega0dtsqr;
        FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
          if (!ld->P[c][cmp]) continue;
          const realnum *w = W[c][cmp], *s0 = ls->sigma[c][component_direction(c)];
          if (!w || !s0) continue;
          const direction d = component_direction(c);
          const ptrdiff_t is = gv.stride(d) * (is_magnetic(c) ? -1 : +1);
          direction d1 = cycle_direction(gv.dim, d, 1);
          component c1 = direction_component(c, d1);
          ptrdiff_t is1 = gv.stride(d1) * (is_magnetic(c) ? -1 : +1);
          const realnum *w1 = W[c1][cmp];
          const realnum *s1 = w1 ? ls->sigma[c][d1] : NULL;
          direction d2 = cycle_direction(gv.dim, d, 2);
          component c2 = direction_component(c, d2);
          ptrdiff_t is2 = gv.stride(d2) * (is_magnetic(c) ? -1 : +1);
          const realnum *w2 = W[c2][cmp];
          const realnum *s2 = w2 ? ls->sigma[c][d2] : NULL;
          if (s2 && !s1) { // as update_P: make s1 the non-NULL one if possible
            swap(d1, d2);
            swap(c1, c2);
            swap(is1, is2);
            swap(w1, w2);
            swap(s1, s2);
          }
          pol_desc pd;
          memset(&pd, 0, sizeof(pd));
          pd.p = field(ld->P[c][cmp]);
          pd.pp = field(ld->P_prev[c][cmp]);
          pd.w = field(w);
          pd.s = mat(s0);
          pd.is = is;
          pd.variant = s1 && s2 ? POL_OFFDIAG2 : s1 ? POL_OFFDIAG1 : POL_ISO;
          if (s1) pd.w1 = field(w1), pd.s1 = mat(s1), pd.is1 = is1;
          if (s1 && s2) pd.w2 = field(w2), pd.s2 = mat(s2), pd.is2 = is2;
          pd.gamma1inv = gamma1inv;
          pd.gamma1 = gamma1;
          pd.omega0dtsqr = omega0dtsqr;
          pd.two_minus_denom = 2 - omega0dtsqr_denom;
          pd.loop = make_loop_geom(gv, gv.little_owned_corner(c), gv.big_corner());
          pol_host[h].push_back(pd);
        }
      }
      const realnum *dmp[NUM_FIELD_COMPONENTS][2];
      FOR_FT_COMPONENTS(ft2, dc) for (int cmp = 0; cmp < 2; cmp++) {
        dmp[dc][cmp] =
            fc->f_minus_p[dc][cmp] && !in_place ? fc->f_minus_p[dc][cmp] : fc->f[dc][cmp];
      }
      for (const grid_volume &sub_gv : fc->gvs_eh[ft])
        for (int cmp = 0; cmp < ncmp; cmp++)
          FOR_FT_COMPONENTS(ft, ec) {
            if (!fc->f[ec][cmp]) continue;
            const component dc = field_type_component(ft2, ec);
            if (fc->f[ec][cmp] == fc->f[dc][cmp]) continue; // E is D (H is B)
            const direction d_ec = component_direction(ec);
            const ptrdiff_t s_ec = gv.stride(d_ec) * (ft == H_stuff ? -1 : +1);
            const direction d_1 = cycle_direction(gv.dim, d_ec, 1);
            const component dc_1 = direction_component(dc, d_1);
            const ptrdiff_t s_1 = gv.stride(d_1) * (ft == H_stuff ? -1 : +1);
            const direction d_2 = cycle_direction(gv.dim, d_ec, 2);
            const component dc_2 = direction_component(dc, d_2);
            const ptrdiff_t s_2 = gv.stride(d_2) * (ft == H_stuff ? -1 : +1);
            const direction dsigw = s->sigsize[d_ec] > 1 ? d_ec : NO_DIRECTION;

            const realnum *g = dmp[dc][cmp], *g1 = dmp[dc_1][cmp], *g2 = dmp[dc_2][cmp];
            const realnum *u = s->chi1inv[ec][d_ec];
            const realnum *u1 = g1 ? s->chi1inv[ec][d_1] : NULL;
            const realnum *u2 = g2 ? s->chi1inv[ec][d_2] : NULL;
            ptrdiff_t s1 = s_1, s2 = s_2;
            if ((!g1 && g2) || (g1 && g2 && !u1 && u2)) { // as step_update_EDHB
              swap(g1, g2);
              swap(u1, u2);
              swap(s1, s2);
            }
            edhb_desc d;
            memset(&d, 0, sizeof(d));
            d.f = field(fc->f[ec][cmp]);
            d.g = field(g);
            d.u = mat(u);
            d.s = s_ec;
            int mode;
            if (u1 && u2) {
              mode = EDHB_OFFDIAG2;
              d.g1 = field(g1), d.u1 = mat(u1), d.s1 = s1;
              d.g2 = field(g2), d.u2 = mat(u2), d.s2 = s2;
            }
            else if (u1) {
              mode = EDHB_OFFDIAG1;
              d.g1 = field(g1), d.u1 = mat(u1), d.s1 = s1;
            }
            else if (u2)
              meep::abort("bug - didn't swap off-diagonal terms!?");
            else
              mode = u ? EDHB_DIAG : EDHB_COPY;
            if (mode != EDHB_COPY && !u) {
              internal_error("off-diagonal chi1inv without a diagonal term");
              break;
            }
            int nl = 0; // chi2/chi3: the terms of |D|^2, as step_update_EDHB chooses them
            if (s->chi3[ec]) {
              if (mode == EDHB_COPY || !s->chi2[ec]) {
                internal_error("chi3 without chi1inv or chi2");
                break;
              }
              d.chi2 = mat(s->chi2[ec]);
              d.chi3 = mat(s->chi3[ec]);
              if (mode == EDHB_OFFDIAG2)
                nl = 3;
              else if (mode == EDHB_OFFDIAG1)
                nl = 2;
              else { // diagonal chi1inv: the other D components that exist
                nl = 1 + (g1 ? 1 : 0) + (g1 && g2 ? 1 : 0);
                if (g1) d.g1 = field(g1), d.s1 = s1;
                if (g1 && g2) d.g2 = field(g2), d.s2 = s2;
              }
            }
            const ivec is = sub_gv.little_owned_corner0(ec), ie = sub_gv.big_corner();
            d.loop = make_loop_geom(gv, is, ie);
            if (dsigw != NO_DIRECTION) {
              d.fw = field(fc->f_w[ec][cmp]);
              d.sigw = mat(s->sig[dsigw]);
              d.kapw = mat(s->kap[dsigw]);
              d.kw = make_kstride(gv, dsigw, is);
              if (!fc->f_w[ec][cmp]) internal_error("PML without f_w");
            }
            d.variant = mode | (dsigw != NO_DIRECTION ? EDHB_PML : 0) | nl * EDHB_NL;
            edhb_host[h].push_back(d);

            if (gv.dim == Dcyl) { // the r = 0 line again, without off-diagonal terms
              const ivec is0 = sub_gv.little_owned_corner(ec);
              if (is0.r() == 0) {
                ivec ie0 = sub_gv.big_corner();
                ie0.set_direction(R, 0);
                edhb_desc r = d;
                r.g1 = r.g2 = r.u1 = r.u2 = NULL;
                r.s1 = r.s2 = 0;
                r.loop = make_loop_geom(gv, is0, ie0);
                if (dsigw != NO_DIRECTION) r.kw = make_kstride(gv, dsigw, is0);
                r.variant = (u ? EDHB_DIAG : EDHB_COPY) | (dsigw != NO_DIRECTION ? EDHB_PML : 0) |
                            (s->chi3[ec] ? EDHB_NL : 0);
                edhb_r0_host[h].push_back(r);
              }
            }
          }
    }
    fuse_eh(fc, curl_host, edhb_host, curl0, edhb0,
            bfast_host[0].size() > bfast0[0] || bfast_host[1].size() > bfast0[1] ||
                beta_host[0].size() > beta0[0] || beta_host[1].size() > beta0[1]);
  }
  for (int h = 0; h < 2; h++) {
    // fused curls: the components of a group if they all have the same variant (fusing
    // components of different variants, in PML, was slower than separate launches)
    vector<curl3_desc> fused;
    vector<curl_desc> single;
    for (size_t g0 = 0, g1; g0 < curl_host[h].size(); g0 = g1) {
      for (g1 = g0 + 1; g1 < curl_host[h].size() && curl_group[h][g1] == curl_group[h][g0]; g1++)
        ;
      map<int, vector<curl_desc>> by_variant;
      for (size_t k = g0; k < g1; k++)
        if (curl_host[h][k].loop.count())
          by_variant[curl_host[h][k].variant].push_back(curl_host[h][k]);
      for (auto &v : by_variant) {
        if (v.second.size() < 2 || by_variant.size() > 1) {
          single.insert(single.end(), v.second.begin(), v.second.end());
          continue;
        }
        curl3_desc f;
        memset(&f, 0, sizeof(f));
        f.variant = v.first;
        f.loop = v.second[0].loop;
        for (const curl_desc &d : v.second) {
          f.loop.n1 = std::max(f.loop.n1, d.loop.n1);
          f.loop.n2 = std::max(f.loop.n2, d.loop.n2);
          f.loop.n3 = std::max(f.loop.n3, d.loop.n3);
          f.c[f.n++] = d;
        }
        fused.push_back(f);
      }
    }
    // with overlapped exchanges, the parts of the updates outside the interiors of the chunks
    // run first (see cuda_backend.hpp)
    vector<curl3_desc> fused_edge, fused_inner;
    vector<curl_desc> single_edge, single_inner, bfast_edge, bfast_inner, beta_edge, beta_inner;
    split_descs(fused, overlap_curl[h], fused_edge, fused_inner);
    split_descs(single, overlap_curl[h], single_edge, single_inner);
    split_descs(bfast_host[h], overlap_curl[h], bfast_edge, bfast_inner);
    split_descs(beta_host[h], overlap_curl[h], beta_edge, beta_inner);
    edge_curls3[h].build(fused_edge);
    curls3[h].build(fused_inner);
    edge_curls[h].build(single_edge);
    curls[h].build(single_inner);
    edge_bfasts[h].build(bfast_edge);
    bfasts[h].build(bfast_inner);
    edge_betas[h].build(beta_edge);
    betas[h].build(beta_inner);
    vector<edhb_desc> edhb_edge, edhb_inner;
    split_descs(edhb_host[h], overlap_update[h], edhb_edge, edhb_inner);
    edge_edhbs[h].build(edhb_edge);
    edhbs[h].build(edhb_inner);
    vector<eh_fix> fix_edge, fix_inner;
    for (const eh_fix &e : eh_fix_host[h]) {
      const int ic = overlap_update[h] ? chunk_of(e.e) : -1;
      (ic >= 0 && !inside(ic, e.i) ? fix_edge : fix_inner).push_back(e);
    }
    edge_eh_fixes[h].assign(fix_edge);
    eh_fixes[h].assign(fix_inner);
    curls_rd[h].build(curl_rd_host[h]);
    edhb_r0s[h].build(edhb_r0_host[h]);
    pols[h].build(pol_host[h]);
    gyros[h].build(gyro_host[h]);
    // the multilevel coefficients and pointer tables: offsets until here
    mlevel_coefs[h].assign(mlevel_coef_host[h]);
    mlevel_ptrs[h].assign(mlevel_ptr_host[h]);
    for (mlevel_n_desc &d : mlevel_n_host[h]) {
      d.A = mlevel_coefs[h].data() + size_t(d.A);
      d.GammaInv = mlevel_coefs[h].data() + size_t(d.GammaInv);
      d.alpha = mlevel_coefs[h].data() + size_t(d.alpha);
      d.gperpdt = mlevel_coefs[h].data() + size_t(d.gperpdt);
      d.p = mlevel_ptrs[h].data() + size_t(d.p);
      d.pp = mlevel_ptrs[h].data() + size_t(d.pp);
    }
    mlevel_ns[h].build(mlevel_n_host[h]);
    mlevel_ps[h].build(mlevel_p_host[h]);
    fmp_pols[h].assign(fmp_pol_host[h]);
    for (fmp_desc &d : fmps[h].host)
      d.p = fmp_pols[h].data() + size_t(d.p);
    fmps[h].build(fmp_count);
    rderivs[h].build(rderiv_count, RDERIV_BLOCK);
    cyl_r0s[h].build(cyl_r0_count);
    zero_rows[h].build(zero_count);
  }
}

/* The loops of gyrotropic_susceptibility::update_P (susceptibility.cpp) for polarization p of
   chunk fc, with its coefficients computed as update_P computes them, and its checks. */
void cuda_backend::build_gyro(const fields_chunk *fc, const polarization_state *p,
                              const realnum *W[NUM_FIELD_COMPONENTS][2], vector<gyro_desc> &out) {
  const gyrotropic_susceptibility *gs = static_cast<const gyrotropic_susceptibility *>(p->s);
  const gyrotropy_data *d = static_cast<const gyrotropy_data *>(p->data);
  const grid_volume &gv = fc->gv;
  auto field = [&](const realnum *host) {
    real *dv = dev(host);
    if (host && !dv) internal_error("no device copy of a gyrotropic polarization array");
    return dv;
  };
  const real dt = fc->dt;
  const real omega2pidt = 2 * pi * gs->get_omega_0() * dt;
  const real g2pidt = 2 * pi * gs->get_gamma() * dt;
  real inv[3][3];
  gyro_desc base;
  memset(&base, 0, sizeof(base));
  switch (gs->get_model()) {
    case GYROTROPIC_LORENTZIAN:
    case GYROTROPIC_DRUDE: {
      const real omega0dtsqr = omega2pidt * omega2pidt;
      const real gamma1 = (1 - g2pidt / 2);
      const real diag = 2 - (gs->get_model() == GYROTROPIC_DRUDE ? 0 : omega0dtsqr);
      const real pt = pi * dt;
      const real gd = (1 + g2pidt / 2);
      const real gx = pt * gs->get_gyro_tensor(Y, Z);
      const real gy = pt * gs->get_gyro_tensor(Z, X);
      const real gz = pt * gs->get_gyro_tensor(X, Y);
      const real invdet = 1.0 / gd / (gd * gd + gx * gx + gy * gy + gz * gz);
      const real m[3][3] = {{invdet * (gd * gd + gx * gx), invdet * (gx * gy + gd * gz),
                             invdet * (gx * gz - gd * gy)},
                            {invdet * (gy * gx - gd * gz), invdet * (gd * gd + gy * gy),
                             invdet * (gy * gz + gd * gx)},
                            {invdet * (gz * gx + gd * gy), invdet * (gz * gy - gd * gx),
                             invdet * (gd * gd + gz * gz)}};
      memcpy(inv, m, sizeof(inv));
      base.variant = GYRO_LORENTZIAN;
      base.diag = diag, base.gamma1 = gamma1, base.omega0dtsqr = omega0dtsqr, base.pt = pt;
    } break;
    case GYROTROPIC_SATURATED: {
      const real dt2pi = 2 * pi * dt;
      const real alpha = gs->get_alpha();
      const real gd = 0.5;
      const real gx = -0.5 * alpha * gs->get_gyro_tensor(Y, Z);
      const real gy = -0.5 * alpha * gs->get_gyro_tensor(Z, X);
      const real gz = -0.5 * alpha * gs->get_gyro_tensor(X, Y);
      const real invdet = 1.0 / gd / (gd * gd + gx * gx + gy * gy + gz * gz);
      const real m[3][3] = {{invdet * (gd * gd + gx * gx), invdet * (gx * gy + gd * gz),
                             invdet * (gx * gz - gd * gy)},
                            {invdet * (gy * gx - gd * gz), invdet * (gd * gd + gy * gy),
                             invdet * (gy * gz + gd * gx)},
                            {invdet * (gz * gx + gd * gy), invdet * (gz * gy - gd * gx),
                             invdet * (gd * gd + gz * gz)}};
      memcpy(inv, m, sizeof(inv));
      base.variant = GYRO_SATURATED;
      base.omega2pidt = omega2pidt, base.alpha = alpha, base.dt2pi = dt2pi, base.g2pidt = g2pidt;
    } break;
  }

  FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
    if (!d->P[c][cmp][0]) continue;
    const direction d0 = component_direction(c);
    const realnum *w0 = W[c][cmp], *s = gs->sigma[c][d0];
    if (!w0 || !s || (d0 != X && d0 != Y && d0 != Z))
      meep::abort("gyrotropic media require 3D Cartesian fields\n");
    const direction d1 = cycle_direction(gv.dim, d0, 1);
    const direction d2 = cycle_direction(gv.dim, d0, 2);
    const realnum *w1 = W[direction_component(c, d1)][cmp];
    const realnum *w2 = W[direction_component(c, d2)][cmp];
    if (!d->P_prev[c][cmp][d1] || !d->P_prev[c][cmp][d2])
      meep::abort("gyrotropic media require 3D Cartesian fields\n");
    if (gs->sigma[c][d1] || gs->sigma[c][d2])
      meep::abort("gyrotropic media do not support anisotropic sigma\n");
    gyro_desc g = base;
    const direction dir[3] = {d0, d1, d2};
    g.p0 = field(d->P[c][cmp][d0]), g.pp0 = field(d->P_prev[c][cmp][d0]);
    g.p1 = field(d->P[c][cmp][d1]), g.pp1 = field(d->P_prev[c][cmp][d1]);
    g.p2 = field(d->P[c][cmp][d2]), g.pp2 = field(d->P_prev[c][cmp][d2]);
    g.w0 = field(w0), g.w1 = field(w1), g.w2 = field(w2);
    g.s = dev_structure(s);
    if (!g.s) internal_error("no device copy of a structure array");
    g.is = gv.stride(d0) * (is_magnetic(c) ? -1 : +1);
    g.is1 = gv.stride(d1) * (is_magnetic(c) ? -1 : +1);
    g.is2 = gv.stride(d2) * (is_magnetic(c) ? -1 : +1);
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++) {
        g.g[a][b] = gs->get_gyro_tensor(dir[a], dir[b]);
        g.inv[a][b] = inv[dir[a]][dir[b]];
      }
    g.loop = make_loop_geom(gv, gv.little_owned_corner(c), gv.big_corner());
    out.push_back(g);
  }
}

/* The loops of multilevel_susceptibility::update_P (multilevel-atom.cpp) for polarization p of
   chunk fc: the populations at the centered points, then each polarization of each
   transition, with its coefficients computed as update_P computes them, and its checks.  The
   coefficients go to coefs and the P and P_prev arrays to ptrs, with offsets into them in the
   mlevel_n_desc until the plan is built. */
void cuda_backend::build_mlevel(const fields_chunk *fc, const polarization_state *p,
                                const realnum *W[NUM_FIELD_COMPONENTS][2],
                                vector<mlevel_n_desc> &nout, vector<mlevel_p_desc> &pout,
                                vector<real> &coefs, vector<const real *> &ptrs) {
  const multilevel_susceptibility *ms = static_cast<const multilevel_susceptibility *>(p->s);
  const multilevel_data *d = static_cast<const multilevel_data *>(p->data);
  const grid_volume &gv = fc->gv;
  auto field = [&](const realnum *host) {
    real *dv = dev(host);
    if (host && !dv) internal_error("no device copy of a multilevel-atom array");
    return dv;
  };
  const int L = ms->get_L(), T = ms->get_T();
  const realnum *Gamma = ms->get_Gamma(), *alpha = ms->get_alpha(), *omega = ms->get_omega(),
                *gamma = ms->get_gamma(), *sigmat = ms->get_sigmat();
  const real dt = fc->dt;
  real dt2 = 0.5 * dt;

  // the populations
  mlevel_n_desc nd;
  memset(&nd, 0, sizeof(nd));
  nd.N = field(d->N);
  nd.L = L, nd.T = T;
  nd.A = (const real *)coefs.size(); // offsets until the plan is built
  for (int l1 = 0; l1 < L; ++l1)
    for (int l2 = 0; l2 < L; ++l2)
      coefs.push_back((l1 == l2) - Gamma[l1 * L + l2] * dt2);
  nd.GammaInv = (const real *)coefs.size();
  coefs.insert(coefs.end(), d->GammaInv, d->GammaInv + L * L);
  nd.alpha = (const real *)coefs.size();
  coefs.insert(coefs.end(), alpha, alpha + L * T);
  nd.gperpdt = (const real *)coefs.size();
  for (int t = 0; t < T; ++t) {
    real gperpdt = gamma[t] * pi * dt;
    coefs.push_back(gperpdt);
  }
  // field directions and offsets for E * dP dot product
  component cdot[3] = {Dielectric, Dielectric, Dielectric};
  int ndot = 0;
  FOR_COMPONENTS(c) {
    if (d->P[c][0]) {
      if (ndot == 3) meep::abort("bug in meep: too many polarization components");
      gv.yee2cent_offsets(c, nd.o1[ndot], nd.o2[ndot]);
      cdot[ndot++] = c;
    }
  }
  nd.ndot = ndot;
  vector<const real *> pp_table;
  nd.p = (const real *const *)ptrs.size();
  for (int idot = 0; idot < ndot; ++idot)
    for (int cmp = 0; cmp < 2; ++cmp) {
      const component c = cdot[idot];
      nd.w[idot][cmp] = field(W[c][cmp]);
      nd.wp[idot][cmp] = field(fc->f_w_prev[c][cmp]);
      if (W[c][cmp] && !fc->f_w_prev[c][cmp]) internal_error("no f_w_prev for a multilevel atom");
      for (int t = 0; t < T; ++t) {
        ptrs.push_back(d->P[c][cmp] ? field(d->P[c][cmp][t]) : NULL);
        pp_table.push_back(d->P[c][cmp] ? field(d->P_prev[c][cmp][t]) : NULL);
      }
    }
  nd.pp = (const real *const *)ptrs.size();
  ptrs.insert(ptrs.end(), pp_table.begin(), pp_table.end());
  nd.loop = make_loop_geom(gv, gv.little_owned_corner(Centered), gv.big_corner());
  nout.push_back(nd);

  // each P is updated as a damped harmonic oscillator
  for (int t = 0; t < T; ++t) {
    const real omega2pi = 2 * pi * omega[t], g2pi = gamma[t] * 2 * pi, gperp = gamma[t] * pi;
    const real omega0dtsqrCorrected = omega2pi * omega2pi * dt * dt + gperp * gperp * dt * dt;
    const real gamma1inv = 1 / (1 + g2pi * dt2), gamma1 = (1 - g2pi * dt2);
    const real dtsqr = dt * dt;
    // figure out which levels this transition couples
    int lp = -1, lm = -1;
    for (int l = 0; l < L; ++l) {
      if (alpha[l * T + t] > 0) lp = l;
      if (alpha[l * T + t] < 0) lm = l;
    }
    if (lp < 0 || lm < 0) meep::abort("invalid alpha array for transition %d", t);

    FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; ++cmp) {
      if (!d->P[c][cmp]) continue;
      const realnum *w = W[c][cmp], *s = ms->sigma[c][component_direction(c)];
      const real st = sigmat[5 * t + component_direction(c)];
      if (!w || !s) continue;
      // directions/strides for offdiagonal terms, similar to update_eh
      const direction dc = component_direction(c);
      const direction d1 = cycle_direction(gv.dim, dc, 1);
      const realnum *w1 = W[direction_component(c, d1)][cmp];
      const realnum *s1 = w1 ? ms->sigma[c][d1] : NULL;
      const direction d2 = cycle_direction(gv.dim, dc, 2);
      const realnum *w2 = W[direction_component(c, d2)][cmp];
      const realnum *s2 = w2 ? ms->sigma[c][d2] : NULL;
      if (s1 || s2) meep::abort("nondiagonal saturable gain is not yet supported");
      mlevel_p_desc pd;
      memset(&pd, 0, sizeof(pd));
      pd.p = field(d->P[c][cmp][t]), pd.pp = field(d->P_prev[c][cmp][t]);
      pd.w = field(w), pd.N = field(d->N);
      pd.s = dev_structure(s);
      if (!pd.s) internal_error("no device copy of a structure array");
      gv.cent2yee_offsets(c, pd.o1, pd.o2);
      pd.o1 *= L;
      pd.o2 *= L;
      pd.L = L, pd.lp = lp, pd.lm = lm;
      pd.gamma1inv = gamma1inv, pd.gamma1 = gamma1, pd.dtsqr = dtsqr, pd.st = st;
      pd.two_minus_omega0dtsqr = 2 - omega0dtsqrCorrected;
      pd.loop = make_loop_geom(gv, gv.little_owned_corner(c), gv.big_corner());
      pout.push_back(pd);
    }
  }
}

// MEEP_CUDA_FUSE_EH=0 disables fuse_eh
static bool fuse_eh_enabled() {
  static const int enabled = getenv("MEEP_CUDA_FUSE_EH") ? atoi(getenv("MEEP_CUDA_FUSE_EH")) : 1;
  return enabled != 0;
}

// whether flat index idx is a point of loop g
static bool in_loop(const loop_geom &g, ptrdiff_t idx) {
  ptrdiff_t r = idx - g.idx0;
  const ptrdiff_t s[3] = {g.s1, g.s2, g.s3};
  const int n[3] = {g.n1, g.n2, g.n3};
  ptrdiff_t ik[3] = {0, 0, 0};
  // the strides are positive and decreasing except for directions of extent 1
  for (int k = 0; k < 3; k++)
    if (n[k] > 1 && s[k] > 0) {
      ik[k] = r / s[k];
      r -= ik[k] * s[k];
    }
  if (r != 0) return false;
  for (int k = 0; k < 3; k++)
    if (ik[k] < 0 || ik[k] >= n[k]) return false;
  return true;
}

static bool same_loop(const loop_geom &a, const loop_geom &b) {
  return a.n1 == b.n1 && a.n2 == b.n2 && a.n3 == b.n3 && a.idx0 == b.idx0 && a.s1 == b.s1 &&
         a.s2 == b.s2 && a.s3 == b.s3;
}

/* E = chi1inv D (and H = mu^-1 B) in the curl of D (B) of the same loop, where E reads D only at
   its own point (diagonal chi1inv or none, no PML term, no chi2/chi3, no f_minus_p, no W_prev)
   and nothing but sources, metal and incoming boundary values changes D after the curl: those
   points are updated again after the boundary exchange (eh_fixes).  The E loop then reads D
   once instead of twice.  Not for cylindrical coordinates or chunks with bfast or beta terms
   (which change D after the curl). */
void cuda_backend::fuse_eh(fields_chunk *fc, vector<curl_desc> *curl_host,
                           vector<edhb_desc> *edhb_host, const size_t *curl0, const size_t *edhb0,
                           bool late_terms) {
  if (!fuse_eh_enabled() || fc->gv.dim == Dcyl || late_terms) return;
  const grid_volume &gv = fc->gv;
  for (int h = 0; h < 2; h++) {
    const field_type ft = h ? E_stuff : H_stuff, ft2 = h ? D_stuff : B_stuff;
    bool skip = false;
    FOR_FT_COMPONENTS(ft, ec) {
      if (fc->needs_W_prev(ec)) skip = true;
    }
    FOR_FT_COMPONENTS(ft2, dc) {
      if (fc->f_minus_p[dc][0] || fc->f_minus_p[dc][1]) skip = true;
    }
    if (skip) continue;
    for (size_t k = edhb0[h]; k < edhb_host[h].size();) {
      const edhb_desc e = edhb_host[h][k];
      curl_desc *c = NULL;
      if (e.variant == EDHB_DIAG || e.variant == EDHB_COPY)
        for (size_t j = curl0[h]; j < curl_host[h].size() && !c; j++)
          if (curl_host[h][j].f == e.g && !curl_host[h][j].e &&
              same_loop(curl_host[h][j].loop, e.loop))
            c = &curl_host[h][j];
      if (!c) {
        k++;
        continue;
      }
      c->e = e.f;
      c->eu = e.variant == EDHB_DIAG ? e.u : NULL;
      edhb_host[h].erase(edhb_host[h].begin() + k);
      // the points where D changes after the curl: currents, metal, incoming boundary values
      const realnum *d_host = NULL, *e_host = NULL;
      FOR_FT_COMPONENTS(ft2, dc) for (int cmp = 0; cmp < 2; cmp++) {
        if (fc->f[dc][cmp] && dev(fc->f[dc][cmp]) == e.g) d_host = fc->f[dc][cmp];
      }
      FOR_FT_COMPONENTS(ft, ec) for (int cmp = 0; cmp < 2; cmp++) {
        if (fc->f[ec][cmp] && dev(fc->f[ec][cmp]) == e.f) e_host = fc->f[ec][cmp];
      }
      if (!d_host || !e_host) internal_error("no host array for a fused E update");
      const size_t ntot = gv.ntot();
      vector<ptrdiff_t> e_zeroes; // metal points zeroed by step_boundaries(ft) right after
      for (size_t j = 0; j < fc->num_zeroes[ft]; j++) {
        const ptrdiff_t off = fc->zeroes[ft][j] - e_host;
        if (off >= 0 && size_t(off) < ntot) e_zeroes.push_back(off);
      }
      sort(e_zeroes.begin(), e_zeroes.end());
      vector<ptrdiff_t> pts;
      auto add = [&](const realnum *p) {
        const ptrdiff_t off = p - d_host;
        if (off >= 0 && size_t(off) < ntot) pts.push_back(off);
      };
      for (const src_vol &sv : fc->sources[ft2]) {
        const component c2 =
            direction_component(first_field_component(ft2), component_direction(sv.c));
        if (sv.t()->is_integrated || !fc->f[c2][0]) continue;
        for (int cmp = 0; cmp < 2; cmp++)
          if (fc->f[c2][cmp] == d_host)
            for (size_t j = 0; j < sv.num_points(); j++)
              pts.push_back(sv.index_at(j));
      }
      for (size_t j = 0; j < fc->num_zeroes[ft2]; j++)
        add(fc->zeroes[ft2][j]);
      for (const auto &in : fc->connections_in)
        if (in.first.ft == ft2)
          for (const realnum *p : in.second)
            add(p);
      sort(pts.begin(), pts.end());
      pts.erase(unique(pts.begin(), pts.end()), pts.end());
      for (ptrdiff_t i : pts)
        if (in_loop(e.loop, i) && !binary_search(e_zeroes.begin(), e_zeroes.end(), i))
          eh_fix_host[h].push_back(eh_fix{e.f, e.g, c->eu, i});
    }
  }
}

/* The boundary conditions at r = 0 of step_db for field type B (h = 0) or D (h = 1) of a
   cylindrical chunk whose r starts at 0: an update of the r = 0 line for m = 0 and |m| = 1, and
   rows of fields set to zero (the first row, or the first |m| rows for |m| > 1 with
   zero_fields_near_cylorigin). */
void cuda_backend::build_cyl_r0(fields_chunk *fc, int h, int ncmp) {
  const field_type ft = h ? D_stuff : B_stuff;
  const grid_volume &gv = fc->gv;
  const structure_chunk *s = fc->s;
  const int nz = gv.nz();
  const double m = fc->m;
  realnum *(*f)[2] = fc->f;
  auto zero = [&](const realnum *host, int r) { // ZERO_Z of row r
    if (host)
      zero_rows[h].host.push_back(
          zero_desc{dev(host) + ptrdiff_t(r) * (nz + 1), size_t(nz + 1), 0});
  };
  auto pml = [&](cyl_r0_desc &d, direction d_c, const ivec &is) {
    const direction dsig = cycle_direction(gv.dim, d_c, 1);
    if (s->sigsize[dsig] > 1) {
      d.siginv = dev_structure(s->siginv[dsig]);
      d.sig = dev_structure(s->sig[dsig]);
      d.kap = dev_structure(s->kap[dsig]);
    }
    const direction dsigu = cycle_direction(gv.dim, d_c, 2);
    if (s->sigsize[dsigu] > 1) {
      d.siginvu = dev_structure(s->siginv[dsigu]);
      d.sigu = dev_structure(s->sig[dsigu]);
      d.kapu = dev_structure(s->kap[dsigu]);
    }
    d.k = make_kstride(gv, dsig, is);
    d.ku = make_kstride(gv, dsigu, is);
  };
  for (int cmp = 0; cmp < ncmp; cmp++) {
    if (m == 0 && ft == D_stuff && f[Dz][cmp]) {
      // d(Dz)/dt = (1/r) * d(r*Hp)/dr
      cyl_r0_desc d;
      memset(&d, 0, sizeof(d));
      const ivec is = gv.little_owned_corner(Dz);
      ivec ie = gv.big_owned_corner(Dz);
      ie.set_direction(R, 0);
      d.loop = make_loop_geom(gv, is, ie);
      pml(d, Z, is);
      d.g = dev(f[Hp][cmp]);
      d.cnd = dev_structure(s->conductivity[Dz][Z]);
      d.cndinv = dev_structure(s->condinv[Dz][Z]);
      d.fcnd = dev(fc->f_cond[Dz][cmp]);
      const bool has_fu = d.siginvu && fc->f_u[Dz][cmp];
      d.fu = has_fu ? dev(f[Dz][cmp]) : NULL;
      d.the_f = has_fu ? dev(fc->f_u[Dz][cmp]) : dev(f[Dz][cmp]);
      d.courant = fc->Courant;
      d.dt2 = fc->dt * 0.5;
      if (!d.g || !d.the_f) internal_error("missing arrays at r = 0");
      cyl_r0s[h].host.push_back(d);
      zero(f[Dp][cmp], 0);
      zero(fc->f_cond[Dp][cmp], 0);
      zero(fc->f_u[Dp][cmp], 0);
    }
    else if (m == 0 && ft == B_stuff && f[Br][cmp]) {
      zero(f[Br][cmp], 0);
      zero(fc->f_cond[Br][cmp], 0);
      zero(fc->f_u[Br][cmp], 0);
    }
    else if (fabs(m) == 1) {
      // D_stuff: d(Dp)/dt = d(Hr)/dz - d(Hz)/dr; B_stuff: d(Br)/dt = d(Ep)/dz - i*m*Ez/r
      const component cc = ft == D_stuff ? Dp : Br;
      const direction d_c = component_direction(cc);
      if (!f[cc][cmp]) continue;
      cyl_r0_desc d;
      memset(&d, 0, sizeof(d));
      d.m_one = 1;
      const ivec is = gv.little_owned_corner(cc);
      ivec ie = gv.big_owned_corner(cc);
      ie.set_direction(R, 0);
      d.loop = make_loop_geom(gv, is, ie);
      pml(d, d_c, is);
      d.fp = dev(f[ft == D_stuff ? Hr : Ep][cmp]);
      if (ft == D_stuff)
        d.fm = dev(f[Hz][cmp]);
      else if (f[Ez][1 - cmp])
        d.fm = dev(f[Ez][1 - cmp]) + (nz + 1);
      d.cnd = dev_structure(s->conductivity[cc][d_c]);
      d.cndinv = dev_structure(s->condinv[cc][d_c]);
      d.fcnd = dev(fc->f_cond[cc][cmp]);
      const bool has_fu = d.siginvu && fc->f_u[cc][cmp];
      d.fu = has_fu ? dev(f[cc][cmp]) : NULL;
      d.the_f = has_fu ? dev(fc->f_u[cc][cmp]) : dev(f[cc][cmp]);
      d.sd = ft == D_stuff ? +1 : -1;
      d.f_m_mult = ft == D_stuff ? 2 : (1 - 2 * cmp) * m;
      d.courant = fc->Courant;
      d.dt2 = fc->dt * 0.5;
      if (!d.fp || !d.fm || !d.the_f) internal_error("missing arrays at r = 0");
      cyl_r0s[h].host.push_back(d);
      if (ft == D_stuff) {
        zero(f[Dz][cmp], 0);
        zero(fc->f_cond[Dz][cmp], 0);
        zero(fc->f_u[Dz][cmp], 0);
      }
    }
    else if (m != 0) { // |m| > 1
      double rmax = 1; // without zero_fields_near_cylorigin: r = 0 only
      if (fc->zero_fields_near_cylorigin) rmax = fabs(m) - int(gv.origin_r() * gv.a + 0.5);
      const component cs[3] = {ft == D_stuff ? Dr : Br, ft == D_stuff ? Dp : Bp,
                               ft == D_stuff ? Dz : Bz};
      for (int r = 0; r <= gv.nr() && r < rmax; r++)
        for (component c : cs) {
          zero(f[c][cmp], r);
          zero(fc->f_cond[c][cmp], r);
          zero(fc->f_u[c][cmp], r);
        }
    }
  }
}

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep
