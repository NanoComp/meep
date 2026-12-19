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

/* The boundary exchange of fields::step_boundaries (step.cpp), from the host tables
   fields_chunk::zeroes, connections_out, connections_in and connection_phases translated to
   device addresses, and the exchange schedule of connect_chunks (comms_sequence_for_field).

   As on the host, the metal points of a field type are zeroed first, then every outgoing value
   is read into a buffer laid out as the messages of step_boundaries (for each send operation,
   the values of its chunk pair for each connection phase in turn), then the incoming points are
   written: first from the messages of chunk pairs within this process, which never leave the
   device, then from the messages received from other processes.  Messages to and from other
   processes go through pinned host buffers with the same operations, sizes and tags as
   step_boundaries uses, so that (with "cuda") a process stepping on the GPU exchanges with one
   stepping on the CPU in the same format; with "cuda-single" the values are floats.  Kernels
   derived from earlier CUDA work. */

#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <tuple>
#include <unordered_map>

#include "config.h"
#include "cuda_backend.hpp"

using namespace std;

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

#ifdef HAVE_NCCL
static void nccl_check(ncclResult_t r, const char *what) {
  if (r != ncclSuccess) meep::abort("NCCL error in %s: %s", what, ncclGetErrorString(r));
}
#endif

/* MPI messages of device values (real): in the precision of the device, so that a process sends
   half the bytes when real is float.  Every process uses the same backend, so the values sent and
   received have the same type. */
static void send_async(comms_manager &m, const real *buf, size_t n, int proc, int tag) {
#ifdef MEEP_CUDA_SINGLE
  m.send_float_async(buf, n, proc, tag);
#else
  m.send_real_async(buf, n, proc, tag);
#endif
}

static void receive_async(comms_manager &m, real *buf, size_t n, int proc, int tag) {
#ifdef MEEP_CUDA_SINGLE
  m.receive_float_async(buf, n, proc, tag, [] {});
#else
  m.receive_real_async(buf, n, proc, tag, [] {});
#endif
}

namespace {
struct pending_write { // an incoming point, in the order the host writes it
  const realnum *dst;
  bool local; // from a message within this process
  size_t src; // buffer index (of the real part, for phase writes)
  signed char mode;
  complex<realnum> phase;
};
} // namespace

/* The interiors of the chunks for overlapped exchanges (see cuda_backend.hpp): each point of a
   chunk whose B, H, D or E value goes to another process is assigned to the face of the chunk it
   is nearest to, and the interior is what lies farther from each face than its points.  Chunks
   without such points are all interior.  Not in cylindrical coordinates, or with
   MEEP_CUDA_OVERLAP=0. */
void cuda_backend::build_regions(fields &f) {
  regions.resize(f.num_chunks);
  chunk_gvs.resize(f.num_chunks);
  array_chunk.clear();
  for (int ic = 0; ic < f.num_chunks; ic++) {
    const fields_chunk *fc = f.chunks[ic];
    if (fc->is_mine()) FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
        const realnum *a[7] = {fc->f[c][cmp],        fc->f_u[c][cmp],     fc->f_w[c][cmp],
                               fc->f_cond[c][cmp],   fc->f_bfast[c][cmp], fc->f_w_prev[c][cmp],
                               fc->f_minus_p[c][cmp]};
        for (const realnum *p : a)
          if (dev(p)) array_chunk[dev(p)] = ic;
      }
    const grid_volume &gv = fc->gv;
    chunk_gvs[ic] = &fc->gv;
    chunk_region &r = regions[ic];
    r.split = false;
    for (int k = 0; k < 3; k++) {
      r.extent[k] = 1;
      r.stride[k] = 0;
    }
    LOOP_OVER_DIRECTIONS(gv.dim, d) {
      if (d > Z) continue;
      r.extent[d] = gv.num_direction(d) + 1;
      r.stride[d] = gv.stride(d);
    }
    for (int k = 0; k < 3; k++)
      r.lo[k] = 0, r.hi[k] = r.extent[k];
  }
  const char *env = getenv("MEEP_CUDA_OVERLAP");
  if (count_processors() < 2 || f.gv.dim == Dcyl || (env && !atoi(env))) return;

  vector<array<int, 6>> depth(f.num_chunks, array<int, 6>{{0, 0, 0, 0, 0, 0}}); // [2k + high]
  const field_type fts[4] = {B_stuff, H_stuff, D_stuff, E_stuff};
  for (field_type ft : fts) {
    const comms_sequence &seq = comms_schedule(f, ft);
    for (const comms_operation &op : seq.send_ops) {
      if (f.chunks[op.other_chunk_idx]->is_mine()) continue;
      const int ic = int(op.my_chunk_idx);
      const fields_chunk *fc = f.chunks[ic];
      const chunk_region &r = regions[ic];
      const chunk_pair pair(int(op.my_chunk_idx), int(op.other_chunk_idx));
      for (connect_phase ip : all_connect_phases) {
        const auto it = fc->connections_out.find(comms_key{ft, ip, pair});
        if (it == fc->connections_out.end()) continue;
        for (const realnum *p : it->second) {
          auto m = fields_mirror.upper_bound(p);
          if (m == fields_mirror.begin()) internal_error("an outgoing point outside the fields");
          --m;
          const ptrdiff_t idx = p - m->first;
          if (idx < 0 || size_t(idx) >= m->second.n || size_t(idx) >= fc->gv.ntot())
            internal_error("an outgoing point outside the fields");
          int best = -1, best_depth = 0;
          for (int k = 0; k < 3; k++) {
            if (r.extent[k] < 2) continue;
            const int c = int((idx / r.stride[k]) % r.extent[k]);
            const int dl = c, dh = r.extent[k] - 1 - c;
            if (best < 0 || dl < best_depth) best = 2 * k, best_depth = dl;
            if (dh < best_depth) best = 2 * k + 1, best_depth = dh;
          }
          if (best >= 0) depth[ic][best] = std::max(depth[ic][best], best_depth + 1);
        }
      }
    }
    /* the points received from other processes, with the points next to them, which read them
       (a step may run the interiors before the received values are written: step_pipelined) */
    for (const comms_operation &op : seq.receive_ops) {
      if (f.chunks[op.other_chunk_idx]->is_mine()) continue;
      const int ic = int(op.my_chunk_idx);
      const fields_chunk *fc = f.chunks[ic];
      const chunk_region &r = regions[ic];
      const chunk_pair pair(int(op.other_chunk_idx), int(op.my_chunk_idx));
      for (connect_phase ip : all_connect_phases) {
        const auto it = fc->connections_in.find(comms_key{ft, ip, pair});
        if (it == fc->connections_in.end()) continue;
        for (const realnum *p : it->second) {
          auto m = fields_mirror.upper_bound(p);
          if (m == fields_mirror.begin()) internal_error("an incoming point outside the fields");
          --m;
          const ptrdiff_t idx = p - m->first;
          if (idx < 0 || size_t(idx) >= m->second.n || size_t(idx) >= fc->gv.ntot())
            internal_error("an incoming point outside the fields");
          int best = -1, best_depth = 0;
          for (int k = 0; k < 3; k++) {
            if (r.extent[k] < 2) continue;
            const int c = int((idx / r.stride[k]) % r.extent[k]);
            const int dl = c, dh = r.extent[k] - 1 - c;
            if (best < 0 || dl < best_depth) best = 2 * k, best_depth = dl;
            if (dh < best_depth) best = 2 * k + 1, best_depth = dh;
          }
          if (best >= 0) depth[ic][best] = std::max(depth[ic][best], best_depth + 2);
        }
      }
    }
  }
  for (int ic = 0; ic < f.num_chunks; ic++) {
    chunk_region &r = regions[ic];
    for (int k = 0; k < 3; k++) {
      r.lo[k] = std::min(depth[ic][2 * k], r.extent[k]);
      r.hi[k] = std::max(r.extent[k] - depth[ic][2 * k + 1], r.lo[k]);
      if (depth[ic][2 * k] || depth[ic][2 * k + 1]) r.split = true;
    }
  }
}

int cuda_backend::chunk_of(const real *d) const {
  const auto it = array_chunk.find(d);
  if (it == array_chunk.end()) internal_error("an update of an array outside the fields");
  return it->second;
}

bool cuda_backend::inside(int ic, ptrdiff_t idx) const {
  const chunk_region &r = regions[ic];
  if (!r.split) return true;
  for (int k = 0; k < 3; k++) {
    if (r.extent[k] < 2) continue;
    const int c = int((idx / r.stride[k]) % r.extent[k]);
    if (c < r.lo[k] || c >= r.hi[k]) return false;
  }
  return true;
}

/* The writes of messages within the process as copy segments (copy_segment): the writes are
   grouped by destination array, source arrays and mode (their order does not matter, see
   build_boundary_plan).  With fold, the metal points of the field type are written by the
   same launch instead of zeroed before it: as on the host, where they are zeroed first, a write
   whose sources are metal points writes its value from zeros, and a metal point that a write
   overwrites is not zeroed. */
bool cuda_backend::build_local_copy(boundary_plan &b, const vector<real *> &dst,
                                    const vector<const realnum *> &dst_host,
                                    const vector<size_t> &src, const vector<signed char> &mode,
                                    const vector<real> &phase, const vector<real *> &out,
                                    const vector<const realnum *> &out_host,
                                    const vector<real *> &zero,
                                    const vector<const realnum *> &zero_host, bool fold) {
  auto base_of = [&](const realnum *p) -> real * { // the device array of host point p
    auto it = fields_mirror.upper_bound(p);
    if (it != fields_mirror.begin()) {
      --it;
      const ptrdiff_t off = p - it->first;
      if (off >= 0 && size_t(off) < it->second.n) return it->second.d;
    }
    auto sp = sparse_arrays.upper_bound(p);
    if (sp == sparse_arrays.begin()) internal_error("a boundary point outside the device arrays");
    return (--sp)->second.d;
  };
  auto offset = [&](const real *d, const real *base) {
    const ptrdiff_t o = d - base;
    if (o < 0 || o > ptrdiff_t(0xffffffffu)) internal_error("a boundary offset beyond 32 bits");
    return unsigned(o);
  };
  vector<uintptr_t> zeroed(zero.size()), written(dst.size());
  for (size_t j = 0; j < zero.size(); j++)
    zeroed[j] = uintptr_t(zero[j]);
  for (size_t j = 0; j < dst.size(); j++)
    written[j] = uintptr_t(dst[j]);
  sort(zeroed.begin(), zeroed.end());
  sort(written.begin(), written.end());
  auto has = [](const vector<uintptr_t> &v, const void *p) {
    return binary_search(v.begin(), v.end(), uintptr_t(p));
  };
  auto is_phase = [](int m) { return m == WRITE_PHASE_RE || m == WRITE_PHASE_IM; };
  for (size_t j = 0; j < dst.size() && fold; j++) { // a write from a half-zeroed complex point
    const real *s = out[src[j]], *si = is_phase(mode[j]) ? out[src[j] + 1] : s;
    if (has(zeroed, s) != has(zeroed, si)) fold = false;
  }

  // the segments, keyed by (dst array, src array, src_im array, mode, bits of the value)
  typedef std::tuple<uintptr_t, uintptr_t, uintptr_t, int, uint64_t> key;
  auto bits = [](real v) {
    const double x = v; // (the sign of a zero matters)
    uint64_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
  };
  struct entry {
    unsigned d, s;
    real pr, pi;
  };
  std::map<key, vector<entry>> groups;
  for (size_t j = 0; j < dst.size(); j++) {
    real *const db = base_of(dst_host[j]);
    const int m = mode[j];
    const real pr = phase[2 * j], pi = phase[2 * j + 1];
    const real *s = out[src[j]];
    if (fold && has(zeroed, s)) { // the value of the write from zeros, as the host computes it
      const real v = 0.0, w = 0.0;
      const real value = m == WRITE_COPY       ? v
                         : m == WRITE_NEGATE   ? -v
                         : m == WRITE_PHASE_RE ? pr * v - pi * w
                                               : pr * w + pi * v;
      groups[key(uintptr_t(db), 0, 0, WRITE_CONST, bits(value))].push_back(
          entry{offset(dst[j], db), 0, 0, 0});
      continue;
    }
    real *const sb = base_of(out_host[src[j]]);
    real *const sib = is_phase(m) ? base_of(out_host[src[j] + 1]) : NULL;
    const unsigned so = offset(s, sb);
    if (sib && offset(out[src[j] + 1], sib) != so)
      internal_error("the real and imaginary parts of a boundary point at different offsets");
    groups[key(uintptr_t(db), uintptr_t(sb), uintptr_t(sib), m, 0)].push_back(
        entry{offset(dst[j], db), so, pr, pi});
  }
  if (fold) {
    for (size_t j = 0; j < zero.size(); j++)
      if (!has(written, zero[j])) {
        real *const zb = base_of(zero_host[j]);
        groups[key(uintptr_t(zb), 0, 0, WRITE_CONST, bits(0.0))].push_back(
            entry{offset(zero[j], zb), 0, 0, 0});
      }
  }
  vector<unsigned> offsets;
  vector<real> phases;
  vector<copy_segment> &segs = b.local_copy.host;
  segs.clear();
  for (auto &g : groups) {
    vector<entry> &e = g.second;
    sort(e.begin(), e.end(), [](const entry &x, const entry &y) { return x.d < y.d; });
    copy_segment c;
    memset(&c, 0, sizeof(c));
    c.dst = (real *)std::get<0>(g.first);
    c.src = (const real *)std::get<1>(g.first);
    c.src_im = (const real *)std::get<2>(g.first);
    c.mode = std::get<3>(g.first);
    double value;
    const uint64_t u = std::get<4>(g.first);
    memcpy(&value, &u, sizeof(value));
    c.value = real(value);
    c.n = e.size();
    c.dst_off = (const unsigned *)offsets.size(); // offsets until the arrays exist
    for (const entry &x : e)
      offsets.push_back(x.d);
    c.src_off = (const unsigned *)offsets.size();
    if (c.mode != WRITE_CONST)
      for (const entry &x : e)
        offsets.push_back(x.s);
    c.phase = (const real *)phases.size();
    if (is_phase(c.mode))
      for (const entry &x : e) {
        phases.push_back(x.pr);
        phases.push_back(x.pi);
      }
    segs.push_back(c);
  }
  b.copy_offsets.assign(offsets);
  b.copy_phases.assign(phases);
  for (copy_segment &c : segs) {
    c.dst_off = b.copy_offsets.data() + size_t(c.dst_off);
    c.src_off = b.copy_offsets.data() + size_t(c.src_off);
    c.phase = b.copy_phases.data() + size_t(c.phase);
  }
  b.local_copy.build([](const copy_segment &c) { return c.n; });
  return fold;
}

void cuda_backend::build_boundary_plan(fields &f) {
  for (int ift = 0; ift < NUM_FIELD_TYPES; ift++) {
    const field_type ft = field_type(ift);
    const comms_sequence &seq = comms_schedule(f, ft);
    auto translate = [&](const realnum *p) {
      real *d = dev_point(p);
      if (!d) internal_error("a boundary connection outside the device copies of the fields");
      return d;
    };

    vector<real *> zero, out;
    vector<const realnum *> zero_host, out_host;
    vector<real *> zero_edge, zero_inner; // outside and inside the interiors of the chunks
    for (int i = 0; i < f.num_chunks; i++)
      if (f.chunks[i]->is_mine())
        for (size_t k = 0; k < f.chunks[i]->num_zeroes[ft]; k++) {
          const realnum *p = f.chunks[i]->zeroes[ft][k];
          zero.push_back(translate(p));
          zero_host.push_back(p);
          auto m = fields_mirror.upper_bound(p);
          bool in = false;
          if (m != fields_mirror.begin()) {
            --m;
            const ptrdiff_t idx = p - m->first;
            in = idx >= 0 && size_t(idx) < m->second.n && size_t(idx) < f.chunks[i]->gv.ntot() &&
                 inside(i, idx);
          }
          (in ? zero_inner : zero_edge).push_back(zero.back());
        }

    // outgoing messages: those to other processes first (a prefix of the buffer, copied to the
    // host), then those within the process
    vector<message> sends;
    unordered_map<int, size_t> local_offset; // pair_idx -> offset of its message
    auto gather = [&](const comms_operation &op) {
      const chunk_pair pair(int(op.my_chunk_idx), int(op.other_chunk_idx));
      const size_t start = out.size();
      for (connect_phase ip : all_connect_phases) {
        const comms_key key = {ft, ip, pair};
        const size_t n = comm_size(f, key);
        if (!n) continue;
        const auto it = f.chunks[op.my_chunk_idx]->connections_out.find(key);
        if (it == f.chunks[op.my_chunk_idx]->connections_out.end() || it->second.size() != n)
          internal_error("outgoing connections that do not match the exchange schedule");
        for (const realnum *p : it->second) {
          out.push_back(translate(p));
          out_host.push_back(p);
        }
      }
      if (out.size() - start != op.transfer_size)
        internal_error("an outgoing message of an unexpected size");
      return start;
    };
    for (const comms_operation &op : seq.send_ops)
      if (!f.chunks[op.other_chunk_idx]->is_mine())
        sends.push_back(message{op.other_proc_id, op.tag, gather(op), op.transfer_size});
    const size_t send_total = out.size();
    for (const comms_operation &op : seq.send_ops)
      if (f.chunks[op.other_chunk_idx]->is_mine()) local_offset[op.pair_idx] = gather(op);

    // incoming points, in the order step_boundaries writes them: the messages within the
    // process (process_incoming_chunk_data in the order of the receive operations), then the
    // received ones
    vector<pending_write> writes;
    auto scatter = [&](const comms_operation &op, bool local, size_t base) {
      const chunk_pair pair(int(op.other_chunk_idx), int(op.my_chunk_idx));
      fields_chunk *fc = f.chunks[op.my_chunk_idx];
      size_t pos = base;
      for (connect_phase ip : all_connect_phases) {
        const comms_key key = {ft, ip, pair};
        const size_t n = comm_size(f, key);
        if (!n) continue;
        const auto in = fc->connections_in.find(key);
        if (in == fc->connections_in.end() || in->second.size() != n)
          internal_error("incoming connections that do not match the exchange schedule");
        if (ip == CONNECT_PHASE) {
          const auto ph = fc->connection_phases.find(key);
          if (ph == fc->connection_phases.end() || 2 * ph->second.size() != n)
            internal_error("missing connection phases");
          for (size_t m = 0; m < n / 2; m++) {
            writes.push_back(pending_write{in->second[2 * m], local, pos + 2 * m, WRITE_PHASE_RE,
                                           ph->second[m]});
            writes.push_back(pending_write{in->second[2 * m + 1], local, pos + 2 * m,
                                           WRITE_PHASE_IM, ph->second[m]});
          }
        }
        else
          for (size_t m = 0; m < n; m++)
            writes.push_back(pending_write{
                in->second[m], local, pos + m,
                static_cast<signed char>(ip == CONNECT_NEGATE ? WRITE_NEGATE : WRITE_COPY),
                complex<realnum>(0)});
        pos += n;
      }
      if (pos - base != op.transfer_size)
        internal_error("an incoming message of an unexpected size");
    };
    for (const comms_operation &op : seq.receive_ops)
      if (f.chunks[op.other_chunk_idx]->is_mine()) {
        const auto it = local_offset.find(op.pair_idx);
        if (it == local_offset.end()) internal_error("a local message without its sender");
        scatter(op, true, it->second);
      }
    vector<message> receives;
    size_t receive_total = 0;
    for (const comms_operation &op : seq.receive_ops)
      if (!f.chunks[op.other_chunk_idx]->is_mine()) {
        receives.push_back(message{op.other_proc_id, op.tag, receive_total, op.transfer_size});
        scatter(op, false, receive_total);
        receive_total += op.transfer_size;
      }

    // the device writes all points of a list at once: keep the last write to each point, as
    // the host's sequential writes would leave it (the writes sorted by point, then by order)
    vector<pair<uintptr_t, size_t>> by_point(writes.size());
    for (size_t k = 0; k < writes.size(); k++)
      by_point[k] = make_pair(uintptr_t(writes[k].dst), k);
    sort(by_point.begin(), by_point.end());
    vector<bool> last(writes.size());
    for (size_t j = 0; j < by_point.size(); j++)
      last[by_point[j].second] =
          j + 1 == by_point.size() || by_point[j + 1].first != by_point[j].first;
    vector<real *> dst[2];
    vector<const realnum *> dst_host[2];
    vector<size_t> src[2];
    vector<signed char> mode[2];
    vector<real> phase[2];
    for (size_t k = 0; k < writes.size(); k++) {
      const pending_write &w = writes[k];
      if (!last[k]) continue;
      const int l = w.local ? 0 : 1;
      dst[l].push_back(translate(w.dst));
      dst_host[l].push_back(w.dst);
      src[l].push_back(w.src);
      mode[l].push_back(w.mode);
      phase[l].push_back(std::real(w.phase));
      phase[l].push_back(imag(w.phase));
    }

    boundary_plan &b = boundaries[ft];
    b.zero.assign(zero);
    b.out.assign(out);
    b.obuf.resize(out.size());
    b.gather.nzero = zero.size();
    b.gather.nout = out.size();
    b.gather.zero = b.zero.data();
    b.gather.out = b.out.data();
    b.gather.obuf = b.obuf.data();
    // the overlapped exchange: the metal points of the edges with the sends, the others after
    b.zero_edge.assign(zero_edge);
    b.zero_inner.assign(zero_inner);
    b.gather_edge.nzero = zero_edge.size();
    b.gather_edge.zero = b.zero_edge.data();
    b.gather_edge.nout = send_total;
    b.gather_edge.out = b.out.data();
    b.gather_edge.obuf = b.obuf.data();
    b.gather_inner.nzero = zero_inner.size();
    b.gather_inner.zero = b.zero_inner.data();
    for (int l = 0; l < 2; l++) {
      b.dst[l].assign(dst[l]);
      b.src[l].assign(src[l]);
      b.mode[l].assign(mode[l]);
      b.phase[l].assign(phase[l]);
      boundary_scatter &s = b.scatter[l];
      s.n = dst[l].size();
      s.dst = b.dst[l].data();
      s.src = b.src[l].data();
      s.mode = b.mode[l].data();
      s.phase = b.phase[l].data();
    }
    /* the writes within the process, straight from the outgoing points, unless one writes an
       outgoing point (the buffer keeps the values from before the writes, as on the host) */
    vector<uintptr_t> outgoing; // sorted, for the search below
    for (real *o : out)
      outgoing.push_back(uintptr_t(o));
    sort(outgoing.begin(), outgoing.end());
    b.direct_local = true;
    for (real *d : dst[0])
      if (binary_search(outgoing.begin(), outgoing.end(), uintptr_t(d))) b.direct_local = false;
    bool folded = false;
    if (b.direct_local) {
      folded = build_local_copy(b, dst[0], dst_host[0], src[0], mode[0], phase[0], out, out_host,
                                zero, zero_host, sends.empty() && receives.empty());
      b.gather_inner.nout = 0;
    }
    else { // gather the local messages into the buffer after the interior
      b.local_copy.host.clear();
      b.local_copy.build([](const copy_segment &c) { return c.n; });
      b.gather_inner.nout = out.size() - send_total;
    }
    b.gather_inner.out = b.out.data() + send_total;
    b.gather_inner.obuf = b.obuf.data() + send_total;
    b.gather_sends = b.gather;
    b.gather_sends.nout = send_total;
    if (folded) b.gather_sends.nzero = 0; // (the overlapped exchange zeroes them first: no matter)
    // in tag order for each peer: the order of NCCL's matching of sends and receives (the tags
    // of the messages between two processes are the same on both)
    auto by_peer_and_tag = [](const message &x, const message &y) {
      return x.proc != y.proc ? x.proc < y.proc : x.tag < y.tag;
    };
    std::sort(sends.begin(), sends.end(), by_peer_and_tag);
    std::sort(receives.begin(), receives.end(), by_peer_and_tag);
    b.sends = sends;
    b.receives = receives;
    b.send_total = send_total;
    b.receive_total = receive_total;
    b.ohost.resize(send_total);
    b.ihost.resize(receive_total);
    b.ibuf.resize(receive_total);
  }
}

/* One exchange of fields::step_boundaries for field type ft.  With messages to or from other
   processes: receives are posted first, the outgoing messages are copied to the host once the
   gather has run, and the received ones are written on the device after all messages have
   arrived; the messages within the process are written meanwhile. */
void cuda_backend::step_boundaries(fields &f, field_type ft, time_sink sink) {
  timing_scope timer = with_timing_scope(f, sink);
  f.am_now_working_on(Boundaries);
  boundary_plan &b = boundaries[ft];
#ifdef HAVE_NCCL
  if (use_nccl) { // GPU to GPU, ordered on the stream: the host never waits
    launch_boundary_gather(b.direct_local ? b.gather_sends : b.gather, stream);
    if (!b.sends.empty() || !b.receives.empty()) {
      const ncclDataType_t type = sizeof(real) == sizeof(double) ? ncclDouble : ncclFloat;
      check(cudaStreamWaitEvent(stream, nccl_order, 0), "boundaries"); // (see cuda_transport.hpp)
      nccl_check(ncclGroupStart(), "ncclGroupStart");
      for (const message &m : b.receives)
        nccl_check(ncclRecv(b.ibuf.data() + m.offset, m.size, type, m.proc, nccl, stream),
                   "ncclRecv");
      for (const message &m : b.sends)
        nccl_check(ncclSend(b.obuf.data() + m.offset, m.size, type, m.proc, nccl, stream),
                   "ncclSend");
      nccl_check(ncclGroupEnd(), "ncclGroupEnd");
      check(cudaEventRecord(nccl_order, stream), "boundaries");
    }
    if (b.direct_local)
      launch_copy_segments(b.local_copy.batch, stream);
    else
      launch_boundary_scatter(b.scatter[0], b.obuf.data(), stream);
    launch_boundary_scatter(b.scatter[1], b.ibuf.data(), stream);
    f.finished_working();
    return;
  }
#endif
  std::unique_ptr<comms_manager> manager;
  if (!b.sends.empty() || !b.receives.empty()) {
    manager = create_comms_manager();
    if (receive_pending[ft]) { // the previous copy out of the receive buffer
      check(cudaEventSynchronize(receive_done[ft]), "boundaries");
      receive_pending[ft] = false;
    }
    for (const message &m : b.receives)
      receive_async(*manager, b.ihost.data() + m.offset, m.size, m.proc, m.tag);
  }
  // (the messages within the process are written straight from the outgoing points, if they
  // can be: see build_boundary_plan)
  launch_boundary_gather(b.direct_local ? b.gather_sends : b.gather, stream);
  if (!b.sends.empty()) {
    check(cudaMemcpyAsync(b.ohost.data(), b.obuf.data(), b.send_total * sizeof(real),
                          cudaMemcpyDeviceToHost, stream),
          "boundaries");
    check(cudaStreamSynchronize(stream), "boundaries");
    for (const message &m : b.sends)
      send_async(*manager, b.ohost.data() + m.offset, m.size, m.proc, m.tag);
  }
  if (b.direct_local)
    launch_copy_segments(b.local_copy.batch, stream);
  else
    launch_boundary_scatter(b.scatter[0], b.obuf.data(), stream);
  if (manager) {
    f.am_now_working_on(MpiOneTime);
    manager.reset(); // waits for all messages
    f.finished_working();
    if (!b.receives.empty()) {
      check(cudaMemcpyAsync(b.ibuf.data(), b.ihost.data(), b.receive_total * sizeof(real),
                            cudaMemcpyHostToDevice, stream),
            "boundaries");
      check(cudaEventRecord(receive_done[ft], stream), "boundaries");
      receive_pending[ft] = true;
      launch_boundary_scatter(b.scatter[1], b.ibuf.data(), stream);
    }
  }
  f.finished_working();
}

/* An exchange of step_boundaries for field type ft in two parts, around the interior of the
   chunks (see cuda_backend.hpp).  start_exchange runs once the edges of the chunks are updated:
   it zeroes the metal points of the edges, gathers the values sent to other processes, and
   starts the messages (NCCL calls, or the copy to the host, on xstream).  finish_exchange runs
   after the interior: it zeroes the other metal points, writes the messages within the process,
   and, once the messages have arrived, the received ones, in the order of step_boundaries. */
void cuda_backend::start_exchange(fields &f, field_type ft) {
  boundary_plan &b = boundaries[ft];
  f.am_now_working_on(Boundaries);
  launch_boundary_gather(b.gather_edge, stream);
  if (b.sends.empty() && b.receives.empty()) {
    f.finished_working();
    return;
  }
  // (xstream also waits for the last use of ibuf, the scatter of the previous exchange)
  check(cudaEventRecord(gather_done, stream), "boundaries");
  check(cudaStreamWaitEvent(xstream, gather_done, 0), "boundaries");
#ifdef HAVE_NCCL
  if (use_nccl) {
    const ncclDataType_t type = sizeof(real) == sizeof(double) ? ncclDouble : ncclFloat;
    check(cudaStreamWaitEvent(xstream, nccl_order, 0), "boundaries"); // (see cuda_transport.hpp)
    nccl_check(ncclGroupStart(), "ncclGroupStart");
    for (const message &m : b.receives)
      nccl_check(ncclRecv(b.ibuf.data() + m.offset, m.size, type, m.proc, nccl, xstream),
                 "ncclRecv");
    for (const message &m : b.sends)
      nccl_check(ncclSend(b.obuf.data() + m.offset, m.size, type, m.proc, nccl, xstream),
                 "ncclSend");
    nccl_check(ncclGroupEnd(), "ncclGroupEnd");
    check(cudaEventRecord(nccl_order, xstream), "boundaries");
    check(cudaEventRecord(in_done, xstream), "boundaries");
    f.finished_working();
    return;
  }
#endif
  messages = create_comms_manager();
  if (receive_pending[ft]) { // the previous copy out of the receive buffer
    check(cudaEventSynchronize(receive_done[ft]), "boundaries");
    receive_pending[ft] = false;
  }
  for (const message &m : b.receives)
    receive_async(*messages, b.ihost.data() + m.offset, m.size, m.proc, m.tag);
  if (!b.sends.empty()) {
    check(cudaMemcpyAsync(b.ohost.data(), b.obuf.data(), b.send_total * sizeof(real),
                          cudaMemcpyDeviceToHost, xstream),
          "boundaries");
    check(cudaEventRecord(out_done, xstream), "boundaries");
  }
  f.finished_working();
}

void cuda_backend::finish_local(fields &f, field_type ft) {
  boundary_plan &b = boundaries[ft];
  launch_boundary_gather(b.gather_inner, stream);
  if (b.direct_local)
    launch_copy_segments(b.local_copy.batch, stream);
  else
    launch_boundary_scatter(b.scatter[0], b.obuf.data(), stream);
  (void)f;
}

void cuda_backend::finish_remote(fields &f, field_type ft) {
  boundary_plan &b = boundaries[ft];
  if (b.sends.empty() && b.receives.empty()) return;
  f.am_now_working_on(Boundaries);
#ifdef HAVE_NCCL
  if (use_nccl) {
    check(cudaStreamWaitEvent(stream, in_done, 0), "boundaries");
    launch_boundary_scatter(b.scatter[1], b.ibuf.data(), stream);
    f.finished_working();
    return;
  }
#endif
  if (!b.sends.empty()) {
    check(cudaEventSynchronize(out_done), "boundaries");
    for (const message &m : b.sends)
      send_async(*messages, b.ohost.data() + m.offset, m.size, m.proc, m.tag);
  }
  f.am_now_working_on(MpiOneTime);
  messages.reset(); // waits for all messages
  f.finished_working();
  if (!b.receives.empty()) {
    check(cudaMemcpyAsync(b.ibuf.data(), b.ihost.data(), b.receive_total * sizeof(real),
                          cudaMemcpyHostToDevice, xstream),
          "boundaries");
    check(cudaEventRecord(receive_done[ft], xstream), "boundaries");
    receive_pending[ft] = true;
    check(cudaStreamWaitEvent(stream, receive_done[ft], 0), "boundaries");
    launch_boundary_scatter(b.scatter[1], b.ibuf.data(), stream);
  }
  f.finished_working();
}

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep
