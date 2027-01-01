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

#include <string.h>
#include <assert.h>

#include "meep.hpp"
#include "meep_internals.hpp"

using namespace std;

namespace meep {

void fields::update_eh(field_type ft, bool skip_w_components) {
  if (ft != E_stuff && ft != H_stuff) meep::abort("update_eh only works with E/H");

  if (changed_materials) prepare_eh_tiling(ft);

  /* Integrated sources (i.e. polarizations, not currents) are subtracted from D (B) before it is
     exchanged between chunks, since non-diagonal chi1inv and chi3 also need the result at
     not-owned points.  D itself does not include these sources, so it is restored below. */
  const field_type ft2 = ft == E_stuff ? D_stuff : B_stuff;
  const bool integrated = has_integrated_sources(ft2);
  std::vector<std::pair<realnum *, realnum> > saved; // original values, in order of subtraction
  if (integrated) {
    if (changed_materials) prepare_update_eh(ft); // (H == B may need to be separated)
    connect_chunks();
    for (int i = 0; i < num_chunks; i++)
      if (chunks[i]->is_mine()) chunks[i]->subtract_integrated_sources(ft2, saved);
    step_boundaries(ft2);
  }

  for (int i = 0; i < num_chunks; i++)
    if (chunks[i]->is_mine())
      if (chunks[i]->update_eh(ft, skip_w_components)) {
        chunk_connections_valid = false; // E/H allocated - reconnect chunks
        assert(changed_materials);
      }

  if (integrated) {
    for (auto it = saved.rbegin(); it != saved.rend(); ++it)
      *it->first = it->second;
    step_boundaries(ft2);
  }
}

// Whether any process has integrated sources for ft = D_stuff or B_stuff.  Collective.
bool fields::has_integrated_sources(field_type ft) {
  if (chunks[0]->doing_solve_cw) return false; // sources are not used in the iterations
  if (integrated_sources_epoch != epochs.sources) {
    bool found[2] = {false, false};
    for (int i = 0; i < num_chunks; i++)
      for (int b = 0; b < 2; b++)
        for (const src_vol &sv : chunks[i]->sources[b ? B_stuff : D_stuff])
          found[b] = found[b] || sv.t()->is_integrated;
    am_now_working_on(MpiAllTime);
    for (int b = 0; b < 2; b++)
      integrated_sources[b] = or_to_all(found[b]);
    finished_working();
    integrated_sources_epoch = epochs.sources;
  }
  return integrated_sources[ft == B_stuff];
}

void fields_chunk::subtract_integrated_sources(field_type ft,
                                               std::vector<std::pair<realnum *, realnum> > &saved) {
  for (const src_vol &sv : sources[ft])
    if (sv.t()->is_integrated && f[sv.c][0]) {
      const component c = field_type_component(ft, sv.c);
      for (size_t j = 0; j < sv.num_points(); ++j) {
        const complex<double> A = sv.dipole(j);
        DOCMP {
          realnum *fc = f[c][cmp] + sv.index_at(j);
          saved.push_back({fc, *fc});
          *fc -= (cmp) ? imag(A) : real(A);
        }
      }
    }
}

void fields::prepare_update_eh(field_type ft) {
  prepare_eh_tiling(ft);
  for (int i = 0; i < num_chunks; i++)
    if (chunks[i]->is_mine())
      if (chunks[i]->prepare_update_eh(ft)) {
        chunk_connections_valid = false;
        assert(changed_materials);
      }
}

// split the chunks' volume into subdomains for tiled execution of update_eh loop
void fields::prepare_eh_tiling(field_type ft) {
  for (int i = 0; i < num_chunks; i++)
    if (chunks[i]->is_mine()) {
      bool is_aniso = false;
      FOR_FT_COMPONENTS(ft, cc) {
        const direction d_c = component_direction(cc);
        const direction d_1 = cycle_direction(chunks[i]->gv.dim, d_c, 1);
        const direction d_2 = cycle_direction(chunks[i]->gv.dim, d_c, 2);
        if (chunks[i]->s->chi1inv[cc][d_1] && chunks[i]->s->chi1inv[cc][d_2]) {
          is_aniso = true;
          break;
        }
      }
      if (!chunks[i]->gvs_eh[ft].empty()) chunks[i]->gvs_eh[ft].clear();
      if (loop_tile_base_eh > 0 && is_aniso) {
        split_into_tiles(chunks[i]->gv, &chunks[i]->gvs_eh[ft], loop_tile_base_eh);
        check_tiles(chunks[i]->gv, chunks[i]->gvs_eh[ft]);
      }
      else { chunks[i]->gvs_eh[ft].push_back(chunks[i]->gv); }
    }
}

bool fields_chunk::needs_W_prev(component c) const {
  for (susceptibility *chiP = s->chiP[type(c)]; chiP; chiP = chiP->next)
    if (chiP->needs_W_prev()) return true;
  return false;
}

/* Allocate (or free) the arrays that update_eh(ft) needs: f_minus_p where polarizations or
   integrated sources need D - P, E (H) separate from D (B) where they differ, and the PML
   auxiliary f_w and f_w_prev.  Returns true if arrays were allocated that are communicated
   between chunks, in which case the chunks must be reconnected. */
bool fields_chunk::prepare_update_eh(field_type ft) {
  field_type ft2 = ft == E_stuff ? D_stuff : B_stuff; // for sources etc.
  bool allocated_eh = false;

  bool have_int_sources = false;
  if (!doing_solve_cw) {
    for (const src_vol &sv : sources[ft2]) {
      if (sv.t()->is_integrated) {
        have_int_sources = true;
        break;
      }
    }
  }

  FOR_FT_COMPONENTS(ft, ec) {
    component dc = field_type_component(ft2, ec);
    DOCMP {
      bool need_fmp = false;
      if (f[ec][cmp]) {
        need_fmp = have_int_sources;
        for (polarization_state *p = pol[ft]; p && !need_fmp; p = p->next)
          need_fmp = need_fmp || p->s->needs_P(ec, cmp, f);
      }
      if (need_fmp) {
        if (!f_minus_p[dc][cmp]) f_minus_p[dc][cmp] = new realnum[gv.ntot()];
      }
      else if (f_minus_p[dc][cmp]) { // remove unneeded f_minus_p
        delete[] f_minus_p[dc][cmp];
        f_minus_p[dc][cmp] = 0;
      }
    }
  }
  bool have_f_minus_p = false;
  FOR_FT_COMPONENTS(ft2, dc) {
    if (f_minus_p[dc][0]) {
      have_f_minus_p = true;
      break;
    }
  }

  DOCMP FOR_FT_COMPONENTS(ft, ec) {
    if (f[ec][cmp]) {
      component dc = field_type_component(ft2, ec);
      const direction d_ec = component_direction(ec);
      const direction dsigw = s->sigsize[d_ec] > 1 ? d_ec : NO_DIRECTION;

      // lazily allocate any E/H fields that are needed (H==B initially)
      if (f[ec][cmp] == f[dc][cmp] &&
          (s->chi1inv[ec][d_ec] || have_f_minus_p || dsigw != NO_DIRECTION)) {
        f[ec][cmp] = new realnum[gv.ntot()];
        memcpy(f[ec][cmp], f[dc][cmp], gv.ntot() * sizeof(realnum));
        allocated_eh = true;
      }

      // lazily allocate W auxiliary field
      if (!f_w[ec][cmp] && dsigw != NO_DIRECTION) {
        f_w[ec][cmp] = new realnum[gv.ntot()];
        memcpy(f_w[ec][cmp], f[ec][cmp], gv.ntot() * sizeof(realnum));
        if (needs_W_notowned(ec)) allocated_eh = true; // communication needed
      }

      if (needs_W_prev(ec) && !f_w_prev[ec][cmp]) f_w_prev[ec][cmp] = new realnum[gv.ntot()];
    }
  }
  return allocated_eh;
}

bool fields_chunk::update_eh(field_type ft, bool skip_w_components) {
  field_type ft2 = ft == E_stuff ? D_stuff : B_stuff; // for sources etc.
  const bool allocated_eh = prepare_update_eh(ft);

  bool have_f_minus_p = false;
  FOR_FT_COMPONENTS(ft2, dc) {
    if (f_minus_p[dc][0]) {
      have_f_minus_p = true;
      break;
    }
  }

  const size_t ntot = s->gv.ntot();

  if (have_f_minus_p && doing_solve_cw)
    meep::abort("dispersive materials are not yet implemented for solve_cw");

  //////////////////////////////////////////////////////////////////////////
  // First, initialize f_minus_p to D - P, if necessary
  // (integrated sources are already subtracted from D in fields::update_eh)

  FOR_FT_COMPONENTS(ft, ec) if (f[ec][0]) {
    component dc = field_type_component(ft2, ec);
    DOCMP if (f_minus_p[dc][cmp]) {
      realnum *fmp = f_minus_p[dc][cmp];
      memcpy(fmp, f[dc][cmp], sizeof(realnum) * ntot);
    }
  }

  for (polarization_state *p = pol[ft]; p; p = p->next)
    if (p->data) p->s->subtract_P(ft, f_minus_p, p->data);

  //////////////////////////////////////////////////////////////////////////
  // Finally, compute E = chi1inv * D

  realnum *dmp[NUM_FIELD_COMPONENTS][2];
  FOR_FT_COMPONENTS(ft2, dc) DOCMP2 {
    dmp[dc][cmp] = f_minus_p[dc][cmp] ? f_minus_p[dc][cmp] : f[dc][cmp];
  }

  for (size_t i = 0; i < gvs_eh[ft].size(); ++i) {
    DOCMP FOR_FT_COMPONENTS(ft, ec) {
      if (f[ec][cmp]) {
        if (type(ec) != ft) meep::abort("bug in FOR_FT_COMPONENTS");
        component dc = field_type_component(ft2, ec);
        const direction d_ec = component_direction(ec);
        const ptrdiff_t s_ec = gv.stride(d_ec) * (ft == H_stuff ? -1 : +1);
        const direction d_1 = cycle_direction(gv.dim, d_ec, 1);
        const component dc_1 = direction_component(dc, d_1);
        const ptrdiff_t s_1 = gv.stride(d_1) * (ft == H_stuff ? -1 : +1);
        const direction d_2 = cycle_direction(gv.dim, d_ec, 2);
        const component dc_2 = direction_component(dc, d_2);
        const ptrdiff_t s_2 = gv.stride(d_2) * (ft == H_stuff ? -1 : +1);

        direction dsigw0 = d_ec;
        direction dsigw = s->sigsize[dsigw0] > 1 ? dsigw0 : NO_DIRECTION;

        // for solve_cw, when W exists we get W and E from special variables
        if (f_w[ec][cmp] && skip_w_components) continue;

        // save W field from this timestep in f_w_prev if needed by pols
        if (i == 0 && needs_W_prev(ec))
          memcpy(f_w_prev[ec][cmp], f_w[ec][cmp] ? f_w[ec][cmp] : f[ec][cmp],
                 sizeof(realnum) * gv.ntot());

        if (f[ec][cmp] != f[dc][cmp]) {
          STEP_UPDATE_EDHB(f[ec][cmp], ec, gv, gvs_eh[ft][i].little_owned_corner0(ec),
                           gvs_eh[ft][i].big_corner(), dmp[dc][cmp], dmp[dc_1][cmp], dmp[dc_2][cmp],
                           s->chi1inv[ec][d_ec], dmp[dc_1][cmp] ? s->chi1inv[ec][d_1] : NULL,
                           dmp[dc_2][cmp] ? s->chi1inv[ec][d_2] : NULL, s_ec, s_1, s_2, s->chi2[ec],
                           s->chi3[ec], f_w[ec][cmp], dsigw, s->sig[dsigw], s->kap[dsigw]);

          if (gv.dim == Dcyl) {
            ivec is = gvs_eh[ft][i].little_owned_corner(ec);
            if (is.r() == 0) {
              ivec ie = gvs_eh[ft][i].big_corner();
              ie.set_direction(R, 0);
              /* pass NULL for off-diagonal terms since they must be
                 zero at r=0 for an axisymmetric structure: */
              STEP_UPDATE_EDHB(f[ec][cmp], ec, gv, is, ie, dmp[dc][cmp], NULL, NULL,
                               s->chi1inv[ec][d_ec], NULL, NULL, s_ec, s_1, s_2, s->chi2[ec],
                               s->chi3[ec], f_w[ec][cmp], dsigw, s->sig[dsigw], s->kap[dsigw]);
            }
          }
        }
      }
    }
  }

  return allocated_eh;
}

} // namespace meep
