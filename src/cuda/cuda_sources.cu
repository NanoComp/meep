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

/* Sources on the device: the points of every src_vol, in the two places a step uses them:
   fields_chunk::step_source (currents, step.cpp) and the subtraction of integrated sources
   from f_minus_p in fields_chunk::update_eh (update_eh.cpp).  The src_time values are
   computed on the host by fields::calc_sources and copied with the per-step block. */

#include <algorithm>
#include <map>

#include "config.h"
#include "cuda_backend.hpp"

using namespace std;

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

namespace {
// the contributions of a half step in host order, grouped by target point
struct source_builder {
  struct contribution {
    const real *array; // the target's (device) field array, with idx its point
    ptrdiff_t idx;
    std::complex<double> amp;
    int grp;
  };
  vector<contribution> contributions;
  vector<source_group> groups;
  // the points of sv for which keep(index) is true (all if keep is NULL)
  template <typename F> void add(const src_vol &sv, const source_group &g, F keep) {
    const int ig = int(groups.size());
    groups.push_back(g);
    for (size_t j = 0; j < sv.num_points(); j++)
      if (keep(sv.index_at(j)))
        contributions.push_back(contribution{g.re, sv.index_at(j), sv.amplitude_at(j), ig});
  }
  void add(const src_vol &sv, const source_group &g) {
    add(sv, g, [](ptrdiff_t) { return true; });
  }
  void finish(source_list &l) {
    // a stable sort keeps the host order of the contributions to each point
    std::stable_sort(contributions.begin(), contributions.end(),
                     [](const contribution &a, const contribution &b) {
                       return a.array != b.array ? a.array < b.array : a.idx < b.idx;
                     });
    vector<size_t> start;
    vector<ptrdiff_t> idx;
    vector<double> amp;
    vector<int> grp;
    for (size_t k = 0; k < contributions.size(); k++) {
      const contribution &c = contributions[k];
      if (k == 0 || c.array != contributions[k - 1].array || c.idx != contributions[k - 1].idx) {
        start.push_back(k);
        idx.push_back(c.idx);
      }
      amp.push_back(std::real(c.amp));
      amp.push_back(imag(c.amp));
      grp.push_back(c.grp);
    }
    start.push_back(contributions.size());
    l.start.assign(start);
    l.idx.assign(idx);
    l.amp.assign(amp);
    l.grp.assign(grp);
    l.groups.assign(groups);
    l.p.n = idx.size();
    l.p.start = l.start.data();
    l.p.idx = l.idx.data();
    l.p.amp = l.amp.data();
    l.p.grp = l.grp.data();
    l.p.groups = l.groups.data();
  }
};
} // namespace

void cuda_backend::build_source_plan(fields &f) {
  src_times.clear();
  map<const src_time *, int> slot;
  auto slot_of = [&](const src_time *t) {
    auto it = slot.find(t);
    if (it != slot.end()) return it->second;
    const int s = int(src_times.size());
    src_times.push_back(t);
    slot[t] = s;
    return s;
  };

  source_builder currents_b[2], edge_currents_b[2], dipoles_b[2];
  for (int ic = 0; ic < f.num_chunks && why_not.empty(); ic++) {
    fields_chunk *fc = f.chunks[ic];
    if (!fc->is_mine()) continue;

    // step_source(B_stuff / D_stuff, false)
    for (int h = 0; h < 2; h++) {
      const field_type ft = h ? D_stuff : B_stuff;
      for (const src_vol &sv : fc->sources[ft]) {
        const component c =
            direction_component(first_field_component(ft), component_direction(sv.c));
        if (!sv.t()->is_integrated && fc->f[c][0] &&
            ((ft == D_stuff && is_electric(sv.c)) || (ft == B_stuff && is_magnetic(sv.c)))) {
          source_group g;
          g.re = dev(fc->f[c][0]);
          g.im = fc->is_real ? NULL : dev(fc->f[c][1]);
          const realnum *cndinv = fc->s->condinv[c][component_direction(sv.c)];
          g.cndinv = cndinv ? dev_structure(cndinv) : NULL;
          g.slot = slot_of(sv.t());
          if (!g.re || (!fc->is_real && !g.im) || (cndinv && !g.cndinv))
            internal_error("a source array has no device copy");
          // with an overlapped exchange, the points outside the interior first
          const bool split = overlap_curl[h] && regions[ic].split;
          currents_b[h].add(sv, g, [&](ptrdiff_t i) { return !split || inside(ic, i); });
          if (split) edge_currents_b[h].add(sv, g, [&](ptrdiff_t i) { return !inside(ic, i); });
        }
      }
    }

    // the integrated sources of update_eh(H_stuff / E_stuff)
    for (int h = 0; h < 2; h++) {
      const field_type ft = h ? E_stuff : H_stuff, ft2 = h ? D_stuff : B_stuff;
      bool have_f_minus_p = false;
      FOR_FT_COMPONENTS(ft2, dc) {
        if (fc->f_minus_p[dc][0]) {
          have_f_minus_p = true;
          break;
        }
      }
      if (!have_f_minus_p || doing_solve_cw(*fc)) continue;
      for (const src_vol &sv : fc->sources[ft2])
        if (sv.t()->is_integrated && fc->f[sv.c][0] && ft == type(sv.c)) {
          const component c = field_type_component(ft2, sv.c);
          source_group g; // f_minus_p, or D (B) where it is computed in place
          realnum *const *fmp = patch_mode(fc, ft) ? fc->f[c] : fc->f_minus_p[c];
          g.re = dev(fmp[0]);
          g.im = fc->is_real ? NULL : dev(fmp[1]);
          g.cndinv = NULL;
          g.slot = slot_of(sv.t());
          if (!g.re || (!fc->is_real && !g.im))
            internal_error("an integrated source without f_minus_p");
          dipoles_b[h].add(sv, g);
        }
    }
  }
  for (int h = 0; h < 2; h++) {
    currents_b[h].finish(currents[h]);
    edge_currents_b[h].finish(edge_currents[h]);
    dipoles_b[h].finish(dipoles[h]);
  }
  block_scalars = 8 * src_times.size(); // 4 half steps x complex<double>
}

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep
