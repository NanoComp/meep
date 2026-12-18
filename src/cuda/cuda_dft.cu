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

/* DFT accumulation on the device (dft_chunk::update_dft, dft.cpp).  Each dft_chunk becomes a
   descriptor: its loop, its interpolation weights (computed once on the host), and the slot of
   its per-step phases in the step block.  dft_chunks with equal frequencies, scale factor,
   field type (E or H time) and decimation share a slot, so the host computes each distinct
   set of phases once per step, exactly as update_dft does.

   Kernels derived from earlier CUDA work. */

#include <math.h>
#include <string.h>

#include <map>

#include "config.h"
#include "cuda_backend.hpp"

using namespace std;

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

// the interpolation weights w of update_dft, indexed by IVEC_LOOP_COUNTER
static vector<double> dft_weights_of(const dft_chunk *dc) {
  vector<double> w(dc->N);
  const grid_volume &gv = dc->fc->gv;
  LOOP_OVER_IVECS(gv, dc->is, dc->ie, idx) {
    (void)idx;
    double wi = IVEC_LOOP_WEIGHT(dc->s0, dc->s1, dc->e0, dc->e1, dc->dV0 + dc->dV1 * loop_i2);
    if (dc->sqrt_dV_and_interp_weights) wi = sqrt(wi);
    w[IVEC_LOOP_COUNTER] = wi;
  }
  return w;
}

void cuda_backend::build_dft_plan(fields &f) {
  flush_dfts(); // with the previous plan
  check(cudaStreamSynchronize(stream), "build_dft_plan");
  for (const auto &a : dft_arrays(f)) {
    auto it = dft_mirror.find(a.first);
    if (it == dft_mirror.end() || it->second.n != a.second)
      meep::abort("cuda backend: a dft array was allocated on the host without an upload");
  }
  sync_mirror(dft_mirror, dft_arrays(f)); // frees the arrays of deleted dft_chunks

  // descriptors (phase pointers are filled in once the step block exists)
  struct entry {
    dft_desc d;
    int decimation;
    int slot;
  };
  vector<entry> entries;
  phase_slots.clear();
  dft_weights.clear();
  block_phases = 0;
  for (int ic = 0; ic < f.num_chunks; ic++) {
    fields_chunk *fc = f.chunks[ic];
    if (!fc->is_mine()) continue;
    for (const dft_chunk *dc = fc->dft_chunks; dc; dc = dc->next_in_chunk) {
      if (!fc->f[dc->c][0] || dc->N * dc->omega.size() == 0) continue; // as update_dft
      entry e;
      memset(&e.d, 0, sizeof(e.d));
      e.d.f_re = dev(fc->f[dc->c][0]);
      e.d.f_im = fc->f[dc->c][1] ? dev(fc->f[dc->c][1]) : NULL;
      e.d.dft = dft_mirror[(const realnum *)dc->dft].d;
      if (!e.d.f_re || (fc->f[dc->c][1] && !e.d.f_im)) {
        internal_error("a dft_chunk's field has no device copy");
        return;
      }
      e.d.avg1 = dc->avg1;
      e.d.avg2 = dc->avg2;
      e.d.loop = make_loop_geom(fc->gv, dc->is, dc->ie);
      if (e.d.loop.count() != dc->N) {
        internal_error("unexpected dft_chunk loop");
        return;
      }
      e.d.N = dc->N;
      e.d.Nomega = int(dc->omega.size());
      if (dc->include_dV_and_interp_weights) {
        dft_weights.push_back(device_vector<double>(dft_weights_of(dc)));
        e.d.w = dft_weights.back().data();
      }
      e.decimation = dc->get_decimation_factor();
      const bool is_H = is_H_or_B(dc->c);
      e.slot = -1;
      for (size_t s = 0; s < phase_slots.size() && e.slot < 0; s++) {
        const dft_phase_slot &p = phase_slots[s];
        if (p.is_H == is_H && p.decimation == e.decimation && p.dc->scale == dc->scale &&
            p.dc->omega == dc->omega)
          e.slot = int(s);
      }
      if (e.slot < 0) {
        dft_phase_slot p = {dc, is_H, e.decimation, block_phases};
        e.slot = int(phase_slots.size());
        phase_slots.push_back(p);
        block_phases += 2 * dc->omega.size();
      }
      entries.push_back(e);
    }
  }

  ensure_block();
  const realnum *phases = (const realnum *)(block_dev.data() + phase_byte_offset());
  map<int, vector<dft_desc>> by_decimation;
  for (entry &e : entries) {
    e.d.phase = phases + phase_slots[e.slot].offset;
    e.d.phase_off = phase_slots[e.slot].offset;
    by_decimation[e.decimation].push_back(e.d);
  }
  dft_groups.clear();
  for (auto &g : by_decimation) {
    dft_group grp;
    grp.decimation = g.first;
    size_t total = 0;
    for (dft_desc &d : g.second) {
      d.off = total;
      total += d.N;
    }
    grp.descs.assign(g.second);
    grp.n = int(g.second.size());
    grp.total = total;
    /* the batch: at most DFT_BATCH, and the samples take at most half the memory of the
       accumulators (2 * Nomega realnums per point) */
    int nomega = 0;
    for (const dft_desc &d : g.second) {
      nomega = nomega ? std::min(nomega, d.Nomega) : d.Nomega;
      if (d.f_im) grp.stride = 2;
    }
    grp.batch = std::max(1, std::min(DFT_BATCH, nomega / grp.stride));
    if (grp.batch > 1) {
      grp.samples.resize(size_t(grp.batch) * total * grp.stride);
      grp.phases.resize(size_t(grp.batch) * block_phases);
    }
    dft_groups.push_back(std::move(grp));
  }
}

void cuda_backend::update_dfts(fields &f) {
  f.am_now_working_on(FourierTransforming);
  const realnum *phases = (const realnum *)(block_dev.data() + phase_byte_offset());
  for (dft_group &g : dft_groups)
    if (f.t % g.decimation == 0) {
      if (g.batch == 1) {
        launch_dft(g.descs.data(), g.n, g.total, stream);
        continue;
      }
      launch_dft_sample(g.descs.data(), g.n, g.total, g.stride,
                        g.samples.data() + size_t(g.pending) * g.total * g.stride, phases,
                        g.phases.data() + size_t(g.pending) * block_phases, block_phases, stream);
      if (++g.pending == g.batch) {
        launch_dft_accumulate(g.descs.data(), g.n, g.total, g.stride, g.samples.data(), g.pending,
                              g.phases.data(), block_phases, stream);
        g.pending = 0;
      }
    }
  f.finished_working();
}

void cuda_backend::flush_dfts() {
  for (dft_group &g : dft_groups)
    if (g.pending) {
      launch_dft_accumulate(g.descs.data(), g.n, g.total, g.stride, g.samples.data(), g.pending,
                            g.phases.data(), block_phases, stream);
      g.pending = 0;
    }
}

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep
