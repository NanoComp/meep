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
#include "meep_internals.hpp"
#include "config.h"

#ifdef HAVE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <map>
#include <utility>

namespace meep {

#ifdef HAVE_MPI
static MPI_Comm mycomm = MPI_COMM_WORLD;
#endif

// data structure for sending source information from one chunk to another
struct srcpt_info {
  std::complex<double> A; // amplitude
  ptrdiff_t index;        // index in chunk's fields array
  size_t src_time_id;
  int chunk_idx;
  int c; // component
};

// comparison function for sorting srcpt_info lexicographically
// by (processor, src_time_id, chunk_idx, c)
struct srcpt_info_compare {
  fields_chunk **chunks;
  bool operator()(srcpt_info a, srcpt_info b) {
    int aproc = chunks[a.chunk_idx]->n_proc();
    int bproc = chunks[b.chunk_idx]->n_proc();
    return (aproc != bproc
                ? aproc < bproc
                : (a.src_time_id != b.src_time_id
                       ? a.src_time_id < b.src_time_id
                       : (a.chunk_idx != b.chunk_idx ? a.chunk_idx < b.chunk_idx : a.c < b.c)));
  }
};

// send each srcpt_info to the process of its chunk, and call receive(srcdata, src_time_id) there
// for all points with the same chunk, component, and src_time
template <typename F>
static void exchange_srcpts(fields_chunk **chunks, std::vector<srcpt_info> &srcpts_out, F receive) {
  // we need each process's data to be contiguous
  srcpt_info_compare compare = {chunks};
  std::sort(srcpts_out.begin(), srcpts_out.end(), compare);

  // collect 2d (row-major) arrays offsets and numcomm,
  // where numcomm[i,j] is the number of srcpt_info items
  // to be set from process i to process j, and offsets[i,j]
  // is the corresponding offset in the srcpts_out input.
  int p = my_rank();
  int P = count_processors();
  std::vector<size_t> offsets(P * P, size_t(0));
  std::vector<size_t> numcomm_(P * P, size_t(0));
  size_t idx0 = 0;
  int p0 = 0;
  for (size_t idx = 0; idx < srcpts_out.size(); ++idx) {
    int pidx = chunks[srcpts_out[idx].chunk_idx]->n_proc();
    if (pidx != p0) {
      offsets[p * P + p0] = idx0;
      numcomm_[p * P + p0] = idx - idx0;
      p0 = pidx;
      idx0 = idx;
    }
  }
  offsets[p * P + p0] = idx0;
  numcomm_[p * P + p0] = srcpts_out.size() - idx0;

  // collect the numcomm data from all processes
  std::vector<size_t> numcomm(P * P, size_t(0));
  sum_to_all(numcomm_.data(), numcomm.data(), P * P);

#ifdef HAVE_MPI
  // declare an MPI datatype mirroring srcpt_info, so that we can send/receive srcpt_info arrays
  int srcpt_info_blocklengths[5] = {2, 1, 1, 1, 1};
  MPI_Datatype srcpt_info_types[5] = {
      MPI_DOUBLE, sizeof(ptrdiff_t) == sizeof(int) ? MPI_INT : MPI_LONG_LONG,
      sizeof(size_t) == sizeof(unsigned) ? MPI_UNSIGNED : MPI_UNSIGNED_LONG_LONG, MPI_INT, MPI_INT};
  MPI_Aint srcpt_info_offsets[5] = {offsetof(srcpt_info, A), offsetof(srcpt_info, index),
                                    offsetof(srcpt_info, src_time_id),
                                    offsetof(srcpt_info, chunk_idx), offsetof(srcpt_info, c)};
  MPI_Datatype mpi_srcpt_info;
  MPI_Type_create_struct(5, srcpt_info_blocklengths, srcpt_info_offsets, srcpt_info_types,
                         &mpi_srcpt_info);
  MPI_Type_commit(&mpi_srcpt_info);
#endif

  for (int psrc = 0; psrc < P; ++psrc)
    for (int pdest = 0; pdest < P; ++pdest) {
      size_t N = numcomm[psrc * P + pdest];
      if (N == 0) continue;
      if (pdest == p) {
        srcpt_info *srcpts;
#ifdef HAVE_MPI
        if (psrc != p) {
          srcpts = new srcpt_info[N];
          MPI_Status status;
          MPI_Recv(srcpts, N, mpi_srcpt_info, psrc, psrc * P + pdest, mycomm, &status);
        }
        else
#endif
          srcpts = srcpts_out.data() + offsets[psrc * P + pdest];
        int chunk_idx = srcpts[0].chunk_idx;
        size_t src_time_id = srcpts[0].src_time_id;
        int c = srcpts[0].c;
        size_t idx0 = 0;
        for (size_t idx = 0; idx <= N; ++idx) {
          if (idx == N || srcpts[idx].chunk_idx != chunk_idx ||
              srcpts[idx].src_time_id != src_time_id || srcpts[idx].c != c) {
            std::vector<ptrdiff_t> idx_arr(idx - idx0);
            std::vector<std::complex<double> > amp_arr(idx - idx0);
            for (size_t i = idx0; i < idx; ++i) {
              idx_arr[i - idx0] = srcpts[i].index;
              amp_arr[i - idx0] = srcpts[i].A;
            }
            sourcedata srcdata = {(component)c, idx_arr, chunk_idx, amp_arr};
            receive(srcdata, src_time_id);
            if (idx < N) {
              chunk_idx = srcpts[idx].chunk_idx;
              src_time_id = srcpts[idx].src_time_id;
              c = srcpts[idx].c;
              idx0 = idx;
            }
          }
        }

        if (psrc != p) delete[] srcpts;
      }
#ifdef HAVE_MPI
      else if (psrc == p) {
        srcpt_info *srcpts = srcpts_out.data() + offsets[psrc * P + pdest];
        MPI_Send(srcpts, N, mpi_srcpt_info, pdest, psrc * P + pdest, mycomm);
      }
#endif
    }

#ifdef HAVE_MPI
  MPI_Type_free(&mpi_srcpt_info);
#endif
}

void fields::fix_boundary_sources() {
  am_now_working_on(Connecting);

  std::vector<srcpt_info> boundarysources;

  // find all not-owned source points and figure out in which chunk
  // they are actually supposed to be located, storing info in boundarysources.
  for (int i = 0; i < num_chunks; i++) {
    FOR_FIELD_TYPES(ft) {
      for (src_vol &src : chunks[i]->sources[ft])
        if (src.needs_boundary_fix) {
          for (size_t ipt = 0; ipt < src.num_points(); ++ipt) {
            component c = src.c;
            ivec here = chunks[i]->gv.iloc(c, src.index_at(ipt));
            if (!chunks[i]->gv.owns(here) && src.amplitude(ipt) != 0.0) {
              if (src.t()->id == 0)
                abort("bug: fix_boundary_sources called for non-registered source");

              // find the chunk that owns this point, similar to logic in boundaries.cpp
              std::complex<double> thephase;
              if (locate_component_point(&c, &here, &thephase) && !on_metal_boundary(here)) {
                for (int j = 0; j < num_chunks; j++)
                  if (chunks[j]->gv.owns(here)) {
                    srcpt_info s = {src.amplitude(ipt) * conj(thephase),
                                    chunks[j]->gv.index(c, here), src.t()->id, chunks[j]->chunk_idx,
                                    c};
                    boundarysources.push_back(s);
                    break;
                  }
              }
              src.set_amplitude(ipt, 0.0); // will no longer be needed
            }
          }
          src.needs_boundary_fix = false;
        }
    }
  }

  exchange_srcpts(chunks, boundarysources, [this](const sourcedata &srcdata, size_t src_time_id) {
    src_time *srctime = lookup_src_time(src_time_id);
    if (srctime == NULL) abort("bug: unknown src_time_id (missing registration?)");
    add_srcdata(srcdata, srctime, size_t(0), NULL, false);
  });

  finished_working();
}

// src_time objects without an id are added by all processes in the same order,
// so they can be identified by their position in the list of sources.
static const size_t unregistered_src_time = ~(~size_t(0) >> 1);

static size_t src_time_position(const src_time *sources, const src_time *src) {
  size_t pos = 0;
  for (const src_time *s = sources; s && s != src; s = s->next)
    if (s->id == 0) ++pos;
  return pos;
}

static src_time *src_time_at_position(src_time *sources, size_t pos) {
  for (src_time *s = sources; s; s = s->next)
    if (s->id == 0 && pos-- == 0) return s;
  return NULL;
}

/* Integrated sources are subtracted from D in update_eh(E_stuff), and the resulting D-P at the
   not-owned points of a chunk is needed for non-diagonal chi1inv and for chi3 (similarly for H).
   So, each chunk needs a copy of the integrated sources at its not-owned points, which belong
   to other chunks (or to the same chunk, e.g. with symmetry). */
void fields::update_not_owned_sources() {
  am_now_working_on(Connecting);

  bool have_integrated = false;
  for (int i = 0; i < num_chunks; i++)
    FOR_FIELD_TYPES(ft) {
      std::vector<src_vol> srcs; // without the previous copies
      for (src_vol &src : chunks[i]->sources[ft])
        if (!src.is_not_owned) {
          have_integrated = have_integrated || src.t()->is_integrated;
          srcs.push_back(std::move(src));
        }
      chunks[i]->sources[ft].swap(srcs);
    }
  if (!or_to_all(have_integrated)) {
    finished_working();
    return;
  }

  // the integrated sources of each chunk, by component and index
  typedef std::pair<const src_vol *, size_t> srcpt; // src_vol and position in it
  std::vector<std::map<std::pair<component, ptrdiff_t>, std::vector<srcpt> > > srcpts(num_chunks);
  for (int j = 0; j < num_chunks; j++)
    FOR_FIELD_TYPES(ft) {
      for (const src_vol &src : chunks[j]->sources[ft])
        if (src.t()->is_integrated)
          for (size_t ipt = 0; ipt < src.num_points(); ++ipt)
            if (src.amplitude(ipt) != 0.0)
              srcpts[j][{src.c, src.index_at(ipt)}].push_back({&src, ipt});
    }

  // find the not-owned points, of all chunks, that belong to these points
  std::vector<srcpt_info> not_owned_srcpts;
  if (have_integrated)
    for (int i = 0; i < num_chunks; i++) {
      const grid_volume vi = chunks[i]->gv;
      FOR_E_AND_H(corig) {
        if (have_component(corig)) LOOP_OVER_VOL_NOTOWNED(vi, corig, n) {
            IVEC_LOOP_ILOC(vi, here);
            component c = corig;
            std::complex<double> thephase;
            // (metal boundaries are included, because the owner subtracts sources there, too)
            if (locate_component_point(&c, &here, &thephase))
              for (int j = 0; j < num_chunks; j++)
                if (!srcpts[j].empty() && chunks[j]->gv.owns(here)) {
                  auto it = srcpts[j].find({c, chunks[j]->gv.index(c, here)});
                  if (it == srcpts[j].end()) continue;
                  for (const srcpt &pt : it->second) {
                    const src_time *t = pt.first->t();
                    const size_t id =
                        t->id ? t->id : unregistered_src_time + src_time_position(sources, t);
                    not_owned_srcpts.push_back(
                        {pt.first->amplitude(pt.second) * thephase, n, id, i, corig});
                  }
                }
          }
      }
    }

  exchange_srcpts(chunks, not_owned_srcpts, [this](const sourcedata &srcdata, size_t id) {
    src_time *t = id >= unregistered_src_time
                      ? src_time_at_position(sources, id - unregistered_src_time)
                      : lookup_src_time(id);
    if (t == NULL) abort("bug: unknown src_time in update_not_owned_sources");
    std::vector<ptrdiff_t> index(srcdata.idx_arr);
    std::vector<std::complex<double> > amp(srcdata.amp_arr);
    src_vol src(srcdata.near_fd_comp, t, std::move(index), std::move(amp));
    src.is_not_owned = true;
    chunks[srcdata.fc_idx]->sources[is_magnetic(src.c) ? B_stuff : D_stuff].push_back(
        std::move(src));
  });

  finished_working();
}

} // namespace meep
