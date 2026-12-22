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

/* The CUDA backend: device memory, coherence with the host arrays, the support decision,
   and the timestep loop. */

#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <set>
#include <typeinfo>

#include "config.h"
#include "cuda_backend.hpp"
#include "cuda_transport.hpp"

using namespace std;

namespace meep {

namespace MEEP_CUDA_NAMESPACE {

void check(cudaError_t err, const char *what) {
  if (err != cudaSuccess) meep::abort("GPU error in %s: %s", what, cudaGetErrorString(err));
}

void internal_error(const char *what) { meep::abort("GPU backend: internal error: %s", what); }

/* Collective: choose the transport of boundary messages between processes.  NCCL needs a GPU of
   its own for each process: the processes compare the UUIDs of their GPUs, so that they all
   choose the same transport.  The NCCL communicator is created once per process for each group
   of processes and GPUs, and reused by later backends (cuda_transport.hpp). */
void cuda_backend::init_transport() {
  use_nccl = false;
#ifdef HAVE_NCCL
  const int n = count_processors();
  const char *t = getenv("MEEP_GPU_TRANSPORT");
  if (n < 2 || (t && !strcmp(t, "mpi"))) return;
  cudaDeviceProp prop;
  check(cudaGetDeviceProperties(&prop, device), "cudaGetDeviceProperties");
  // (the communicators are shared with the "cuda-single" backend, compiled in another namespace)
  const ::meep::cuda::nccl_link *l = ::meep::cuda::shared_nccl_link(prop.uuid.bytes);
  if (!l) {
    if (verbosity > 1)
      master_printf("GPU backend: processes share GPUs, exchanging boundaries through MPI\n");
    return;
  }
  nccl = l->comm;
  nccl_order = l->order;
  use_nccl = true;
#endif
}

// One process per GPU: the GPU is the process's rank on its node (as the MPI launcher reports
// it) modulo the number of visible GPUs.  MEEP_GPU_DEVICE=d puts every process on GPU d, for
// testing MPI runs on one GPU (the processes then share it).
static int choose_device() {
  int count = 0;
  check(cudaGetDeviceCount(&count), "cudaGetDeviceCount");
  if (count < 1) meep::abort("GPU backend: no GPU found");
  if (const char *s = getenv("MEEP_GPU_DEVICE")) return atoi(s) % count;
  const char *local_rank_vars[] = {"MPI_LOCALRANKID", "OMPI_COMM_WORLD_LOCAL_RANK",
                                   "MV2_COMM_WORLD_LOCAL_RANK", "SLURM_LOCALID"};
  for (const char *v : local_rank_vars)
    if (const char *s = getenv(v)) return atoi(s) % count;
  return my_rank() % count;
}

// MEEP_FINITE_CHECK = interval:N (default N = 100) | step | off
static int finite_check_interval() {
  const char *s = getenv("MEEP_FINITE_CHECK");
  if (!s || !*s) return 100;
  if (!strcmp(s, "off")) return 0;
  if (!strcmp(s, "step")) return 1;
  if (!strncmp(s, "interval:", 9) && atoi(s + 9) >= 0) return atoi(s + 9);
  meep::abort("MEEP_FINITE_CHECK must be interval:N, step or off, not \"%s\"", s);
}

template <typename D> void desc_list<D>::build(const vector<D> &host) {
  map<int, vector<D>> by_variant;
  for (const D &d : host)
    if (d.loop.count()) by_variant[d.variant].push_back(d);
  // variants with few blocks go to one mixed launch
  vector<D> mixed;
  size_t nmixed = 0;
  for (auto it = by_variant.begin(); it != by_variant.end();) {
    unsigned nb = 0;
    tile_geom t;
    for (const D &d : it->second)
      nb += make_tiles(d.loop, 0, t);
    if (nb < MIXED_MAX_BLOCKS) {
      mixed.insert(mixed.end(), it->second.begin(), it->second.end());
      nmixed++;
      it = by_variant.erase(it);
    }
    else
      ++it;
  }
  if (nmixed == 1) // one variant alone: no need for the mixed kernel
    by_variant[mixed[0].variant] = mixed;
  else if (nmixed > 1)
    by_variant[VARIANT_MIXED] = mixed;
  vector<D> all;
  vector<int> table;
  vector<pair<size_t, tiled_launch>> l; // the launches, with their first block in table
  for (auto &v : by_variant) {
    tiled_launch t;
    t.variant = v.first;
    t.nblocks = 0;
    const size_t first = table.size();
    for (D d : v.second) {
      const unsigned nb = make_tiles(d.loop, t.nblocks, d.tile);
      table.insert(table.end(), nb, int(all.size()));
      all.push_back(d);
      t.nblocks += nb;
    }
    l.push_back(make_pair(first, t));
  }
  descs.assign(all);
  block_desc.assign(table);
  launches.clear();
  for (auto &p : l) {
    p.second.descs = descs.data();
    p.second.block_desc = block_desc.data() + p.first;
    launches.push_back(p.second);
  }
}
template struct desc_list<curl_desc>;
template struct desc_list<curl3_desc>;
template struct desc_list<edhb_desc>;
template struct desc_list<pol_desc>;
template struct desc_list<gyro_desc>;
template struct desc_list<mlevel_n_desc>;
template struct desc_list<mlevel_p_desc>;

template <typename D> void item_list<D>::build(size_t (*count)(const D &), int block) {
  vector<int> table;
  for (size_t k = 0; k < host.size(); k++) {
    D &d = host[k];
    d.first = unsigned(table.size());
    table.insert(table.end(), (count(d) + block - 1) / block, int(k));
  }
  items.assign(host);
  block_item.assign(table);
  batch.items = items.data();
  batch.block_item = block_item.data();
  batch.nblocks = unsigned(table.size());
}
template struct item_list<rderiv_desc>;
template struct item_list<cyl_r0_desc>;
template struct item_list<zero_desc>;
template struct item_list<fmp_desc>;
template struct item_list<sparse_set>;
template struct item_list<patch_desc>;
template struct item_list<copy_segment>;

static string unsupported_susceptibility(const susceptibility &s, ndim dim) {
  if (is_lorentzian(s)) return string();
  if (typeid(s) == typeid(noisy_lorentzian_susceptibility))
    return "noisy Lorentzian susceptibilities (their noise is drawn on the host each step)";
  if (is_gyrotropic(s))
    return dim == Dcyl ? "gyrotropic susceptibilities in cylindrical coordinates" : string();
  if (is_multilevel(s))
    return static_cast<const multilevel_susceptibility &>(s).get_L() > MLEVEL_MAX_LEVELS
               ? "multilevel atoms with more than 16 levels"
               : string();
  return "a susceptibility of a type the backend does not know";
}

cuda_backend::cuda_backend()
    : device(-1), stream(NULL), pending_upload(0), plan_valid(false), dft_plan_valid(false),
      block_scalars(0), block_phases(0), ring_pos(0), device_version(0), cache_version(~0ul),
      fetch_host(NULL), fetch_host_size(0), finite_interval(100), finite_flag_dev(NULL),
      finite_flag_host(NULL) {
  use_nccl = false;
  for (int ft = 0; ft < NUM_FIELD_TYPES; ft++) {
    receive_done[ft] = NULL;
    receive_pending[ft] = false;
  }
  for (int r = 0; r < RING; r++) {
    block_host[r] = NULL;
    block_host_size[r] = 0;
    block_done[r] = NULL;
  }
  finite_done = NULL;
  finite_pending = false;
  side_stream = NULL;
  rderiv_start = rderiv_done = NULL;
  xstream = NULL;
  gather_done = out_done = in_done = NULL;
  for (int h = 0; h < 2; h++)
    overlap_curl[h] = overlap_update[h] = false;
  pipelined = false;
  pols_from_host = true;
}

cuda_backend::~cuda_backend() {
  if (device < 0) return;
  (void)cudaSetDevice(device);
  (void)cudaStreamSynchronize(stream);
  // the plans own device vectors: release them before the device memory of the arrays
  for (int i = 0; i < 2; i++) {
    curls[i] = desc_list<curl_desc>();
    curls3[i] = desc_list<curl3_desc>();
    edhbs[i] = desc_list<edhb_desc>();
    currents[i] = source_list();
    dipoles[i] = source_list();
  }
  for (int ft = 0; ft < NUM_FIELD_TYPES; ft++)
    boundaries[ft] = boundary_plan();
  dft_groups.clear();
  dft_weights.clear();
  block_dev.reset();
  dft_scratch.reset();
  fetch_re.reset();
  fetch_im.reset();
  fetch_idx.reset();
  fetch_out.reset();
  probe_start.reset();
  probe_re.reset();
  probe_im.reset();
  probe_idx.reset();
  probe_w.reset();
  probe_phase.reset();
  probe_out.reset();
  rderiv_scratch.clear();
  if (fetch_host) (void)cudaFreeHost(fetch_host);
  for (mirror_map<real> *m : {&fields_mirror, &structure_mirror})
    for (auto &e : *m)
      (void)cudaFree(e.second.d);
  for (auto &e : dft_mirror)
    (void)cudaFree(e.second.d);
  staging.reset();
  for (int r = 0; r < RING; r++) {
    if (block_host[r]) (void)cudaFreeHost(block_host[r]);
    if (block_done[r]) (void)cudaEventDestroy(block_done[r]);
  }
  for (int ft = 0; ft < NUM_FIELD_TYPES; ft++)
    if (receive_done[ft]) (void)cudaEventDestroy(receive_done[ft]);
  if (finite_flag_dev) (void)cudaFree(finite_flag_dev);
  if (finite_flag_host) (void)cudaFreeHost(finite_flag_host);
  if (finite_done) (void)cudaEventDestroy(finite_done);
  if (rderiv_start) (void)cudaEventDestroy(rderiv_start);
  if (rderiv_done) (void)cudaEventDestroy(rderiv_done);
  if (side_stream) (void)cudaStreamDestroy(side_stream);
  if (gather_done) (void)cudaEventDestroy(gather_done);
  if (out_done) (void)cudaEventDestroy(out_done);
  if (in_done) (void)cudaEventDestroy(in_done);
  if (xstream) (void)cudaStreamDestroy(xstream);
  if (stream) (void)cudaStreamDestroy(stream);
}

void cuda_backend::attach(fields &f) {
  (void)f;
  device = choose_device();
  check(cudaSetDevice(device), "cudaSetDevice");
  // a blocking stream: work on it is ordered with the synchronous copies (cudaMemcpy on the
  // default stream) that fill device_vectors, whose DMA can finish after cudaMemcpy returns
  check(cudaStreamCreate(&stream), "cudaStreamCreate");
  for (int r = 0; r < RING; r++)
    check(cudaEventCreateWithFlags(&block_done[r], cudaEventDisableTiming), "cudaEventCreate");
  for (int ft = 0; ft < NUM_FIELD_TYPES; ft++)
    check(cudaEventCreateWithFlags(&receive_done[ft], cudaEventDisableTiming), "cudaEventCreate");
  check(cudaMalloc(&finite_flag_dev, sizeof(int)), "cudaMalloc");
  check(cudaMallocHost(&finite_flag_host, sizeof(int)), "cudaMallocHost");
  finite_interval = finite_check_interval();
  check(cudaEventCreateWithFlags(&finite_done, cudaEventDisableTiming), "cudaEventCreate");
  check(cudaStreamCreate(&side_stream), "cudaStreamCreate");
  check(cudaEventCreateWithFlags(&rderiv_start, cudaEventDisableTiming), "cudaEventCreate");
  check(cudaEventCreateWithFlags(&rderiv_done, cudaEventDisableTiming), "cudaEventCreate");
  check(cudaStreamCreate(&xstream), "cudaStreamCreate");
  check(cudaEventCreateWithFlags(&gather_done, cudaEventDisableTiming), "cudaEventCreate");
  check(cudaEventCreateWithFlags(&out_done, cudaEventDisableTiming), "cudaEventCreate");
  check(cudaEventCreateWithFlags(&in_done, cudaEventDisableTiming), "cudaEventCreate");
  init_transport();
}

/***************************************************************************************/
/* device copies of host arrays */

// Make the device copies in m exactly those of `arrays` (allocating, resizing and freeing);
// returns true if any device array was (re)allocated.
template <typename T> bool cuda_backend::sync_mirror(mirror_map<T> &m, const host_arrays &arrays) {
  bool changed = false;
  set<const realnum *> keep;
  for (const auto &a : arrays) {
    keep.insert(a.first);
    auto it = m.find(a.first);
    if (it != m.end() && it->second.n == a.second) continue;
    if (it != m.end()) {
      check(cudaFree(it->second.d), "cudaFree");
      m.erase(it);
    }
    mirror_entry<T> e = {NULL, a.second};
    if (a.second) check(cudaMalloc(&e.d, a.second * sizeof(T)), "cudaMalloc");
    m[a.first] = e;
    changed = true;
  }
  for (auto it = m.begin(); it != m.end();)
    if (!keep.count(it->first)) {
      check(cudaFree(it->second.d), "cudaFree");
      it = m.erase(it);
      changed = true;
    }
    else
      ++it;
  return changed;
}

template bool cuda_backend::sync_mirror<real>(mirror_map<real> &m, const host_arrays &arrays);
#ifdef MEEP_CUDA_SINGLE
template bool cuda_backend::sync_mirror<realnum>(mirror_map<realnum> &m, const host_arrays &arrays);
#endif

real *cuda_backend::dev(const realnum *host) const {
  if (!host) return NULL;
  auto it = fields_mirror.find(host);
  return it == fields_mirror.end() ? NULL : it->second.d;
}

real *cuda_backend::dev_structure(const realnum *host) const {
  if (!host) return NULL;
  auto it = structure_mirror.find(host);
  return it == structure_mirror.end() ? NULL : it->second.d;
}

real *cuda_backend::dev_point(const realnum *p) const {
  auto it = fields_mirror.upper_bound(p);
  if (it == fields_mirror.begin()) return dev_sparse(p);
  --it;
  const ptrdiff_t off = p - it->first;
  if (off < 0 || size_t(off) >= it->second.n) return dev_sparse(p);
  return it->second.d + off;
}

/* Copies between the host arrays and their device copies.  When real is not realnum (the
   "cuda-single" backend), the host values are copied to a device staging buffer and converted
   there (in our tests twice as fast as converting on the host), in pieces of at most STAGE
   values, and the buffer is freed after each upload or download.  After a download the host
   holds the device values widened to realnum. */
#ifdef MEEP_CUDA_SINGLE
static const size_t STAGE = size_t(1) << 23;
#endif

void cuda_backend::to_device(real *d, const realnum *h, size_t n) {
#ifdef MEEP_CUDA_SINGLE
  staging.resize(std::max(staging.size(), std::min(n, STAGE)));
  for (size_t k = 0; k < n; k += STAGE) {
    const size_t m = std::min(STAGE, n - k);
    check(
        cudaMemcpyAsync(staging.data(), h + k, m * sizeof(realnum), cudaMemcpyHostToDevice, stream),
        "upload");
    launch_convert(staging.data(), d + k, m, stream);
  }
#else
  check(cudaMemcpyAsync(d, h, n * sizeof(realnum), cudaMemcpyHostToDevice, stream), "upload");
#endif
}

void cuda_backend::to_host(realnum *h, const real *d, size_t n) {
#ifdef MEEP_CUDA_SINGLE
  staging.resize(std::max(staging.size(), std::min(n, STAGE)));
  for (size_t k = 0; k < n; k += STAGE) {
    const size_t m = std::min(STAGE, n - k);
    launch_convert(d + k, staging.data(), m, stream);
    check(
        cudaMemcpyAsync(h + k, staging.data(), m * sizeof(realnum), cudaMemcpyDeviceToHost, stream),
        "download");
  }
#else
  check(cudaMemcpyAsync(h, d, n * sizeof(realnum), cudaMemcpyDeviceToHost, stream), "download");
#endif
}

// the arrays of the BACKEND_FIELDS scope, each once (H and B, or E and D, may share an array),
// with the P and P_prev arrays of the polarizations the backend updates
host_arrays cuda_backend::scope_field_arrays(const fields &f) {
  map<const realnum *, size_t> found;
  for (int i = 0; i < f.num_chunks; i++) {
    const fields_chunk *fc = f.chunks[i];
    if (!fc->is_mine()) continue;
    const size_t ntot = fc->gv.ntot();
    FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
      const realnum *a[6] = {fc->f[c][cmp],      fc->f_u[c][cmp],     fc->f_w[c][cmp],
                             fc->f_cond[c][cmp], fc->f_bfast[c][cmp], fc->f_w_prev[c][cmp]};
      for (const realnum *p : a)
        if (p) found[p] = ntot;
    }
    FOR_FIELD_TYPES(ft) {
      if (sparse_pols(fc, ft)) continue; // not mirrored (cuda_pols.cu)
      for (const polarization_state *p = fc->pol[ft]; p; p = p->next) {
        if (!p->data) continue;
        if (is_lorentzian(*p->s)) {
          const lorentzian_data *d = static_cast<const lorentzian_data *>(p->data);
          FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) if (d->P[c][cmp]) {
            found[d->P[c][cmp]] = d->ntot;
            found[d->P_prev[c][cmp]] = d->ntot;
          }
        }
        else if (is_gyrotropic(*p->s)) {
          const gyrotropy_data *d = static_cast<const gyrotropy_data *>(p->data);
          FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) for (int k = 0; k < 3; k++) {
            if (d->P[c][cmp][k]) found[d->P[c][cmp][k]] = d->ntot;
            if (d->P_prev[c][cmp][k]) found[d->P_prev[c][cmp][k]] = d->ntot;
          }
        }
        else if (is_multilevel(*p->s)) {
          const multilevel_susceptibility *s = static_cast<const multilevel_susceptibility *>(p->s);
          const multilevel_data *d = static_cast<const multilevel_data *>(p->data);
          FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) if (d->P[c][cmp]) {
            for (int t = 0; t < s->get_T(); t++) {
              found[d->P[c][cmp][t]] = d->ntot;
              found[d->P_prev[c][cmp][t]] = d->ntot;
            }
          }
          found[d->N] = d->ntot * size_t(s->get_L());
        }
      }
    }
  }
  return vector<pair<const realnum *, size_t>>(found.begin(), found.end());
}

// the arrays the device needs beyond the scope: f_minus_p scratch, unless computed in place
host_arrays cuda_backend::all_field_arrays(const fields &f) {
  vector<pair<const realnum *, size_t>> arrays = scope_field_arrays(f);
  for (int i = 0; i < f.num_chunks; i++) {
    const fields_chunk *fc = f.chunks[i];
    if (!fc->is_mine()) continue;
    FOR_COMPONENTS(c)
    for (int cmp = 0; cmp < 2; cmp++)
      if (fc->f_minus_p[c][cmp] && !patch_mode(fc, type(c) == D_stuff ? E_stuff : H_stuff))
        arrays.push_back(make_pair((const realnum *)fc->f_minus_p[c][cmp], fc->gv.ntot()));
  }
  return arrays;
}

host_arrays dft_arrays(const fields &f) {
  vector<pair<const realnum *, size_t>> arrays;
  for (int i = 0; i < f.num_chunks; i++)
    if (f.chunks[i]->is_mine())
      for (const dft_chunk *dc = f.chunks[i]->dft_chunks; dc; dc = dc->next_in_chunk)
        if (dc->dft && dc->N * dc->omega.size() > 0)
          arrays.push_back(make_pair((const realnum *)dc->dft, 2 * dc->N * dc->omega.size()));
  return arrays;
}

void cuda_backend::copy_fields_to_device(fields &f) {
  if (sync_mirror(fields_mirror, all_field_arrays(f))) {
    plan_valid = false;
    forget_reads();
  }
  device_version++;
  for (const auto &a : scope_field_arrays(f))
    to_device(dev(a.first), a.first, a.second);
  check(cudaStreamSynchronize(stream), "upload");
  staging.reset();
  // sparse polarizations: the plan copies them into its sets
  pols_from_host = true;
  for (int i = 0; i < f.num_chunks; i++)
    FOR_FIELD_TYPES(ft) {
      if (f.chunks[i]->is_mine() && sparse_pols(f.chunks[i], ft)) plan_valid = false;
    }
}

void cuda_backend::copy_dfts_to_device(fields &f) {
  for (dft_group &g : dft_groups) // the host data replaces the device's, pending samples included
    g.pending = 0;
  const auto arrays = dft_arrays(f);
  if (sync_mirror(dft_mirror, arrays)) dft_plan_valid = false;
  for (int i = 0; i < f.num_chunks; i++)
    if (f.chunks[i]->is_mine())
      for (const dft_chunk *dc = f.chunks[i]->dft_chunks; dc; dc = dc->next_in_chunk)
        if (dc->dft && dc->N * dc->omega.size() > 0) {
          const size_t n = 2 * dc->N * dc->omega.size();
          dft_scratch.resize(std::max<size_t>(dft_scratch.size(), n));
          check(cudaMemcpyAsync(dft_scratch.data(), dc->dft, n * sizeof(realnum),
                                cudaMemcpyHostToDevice, stream),
                "upload");
          dft_transpose(dft_scratch.data(), dft_mirror[(const realnum *)dc->dft].d, dc->N,
                        int(dc->omega.size()), true, stream);
        }
  check(cudaStreamSynchronize(stream), "upload");
}

void cuda_backend::upload(fields &f, int scope) {
  (void)f;
  // copied by the next advance, which is the next call, if it can take the step
  pending_upload |= scope;
}

void cuda_backend::download(fields &f, int scope) {
  check(cudaSetDevice(device), "cudaSetDevice");
  if (scope & BACKEND_DFT) flush_dfts();
  check(cudaStreamSynchronize(stream), "download");
  finite_result();
  if (scope & BACKEND_FIELDS)
    for (const auto &a : scope_field_arrays(f)) {
      real *d = dev(a.first);
      if (!d || fields_mirror[a.first].n != a.second)
        meep::abort("GPU backend: a field array was allocated on the host after the last upload");
      to_host(const_cast<realnum *>(a.first), d, a.second);
    }
  if (scope & BACKEND_DFT)
    for (int i = 0; i < f.num_chunks; i++)
      if (f.chunks[i]->is_mine())
        for (dft_chunk *dc = f.chunks[i]->dft_chunks; dc; dc = dc->next_in_chunk)
          if (dc->dft && dc->N * dc->omega.size() > 0) {
            const size_t n = 2 * dc->N * dc->omega.size();
            auto it = dft_mirror.find((const realnum *)dc->dft);
            if (it == dft_mirror.end() || it->second.n != n)
              meep::abort("GPU backend: a dft array was allocated on the host after the last "
                          "upload");
            dft_scratch.resize(std::max<size_t>(dft_scratch.size(), n));
            dft_transpose(it->second.d, dft_scratch.data(), dc->N, int(dc->omega.size()), false,
                          stream);
            check(cudaMemcpyAsync(dc->dft, dft_scratch.data(), n * sizeof(realnum),
                                  cudaMemcpyDeviceToHost, stream),
                  "download");
          }
  check(cudaStreamSynchronize(stream), "download");
  staging.reset();
  if (scope & BACKEND_FIELDS) download_pols(f);
}

void cuda_backend::forget_reads() {
  reads_prev.clear();
  reads_cur.clear();
  reads_cur_keys.clear();
  read_cache.clear();
  fetched.clear();
  cache_version = ~0ul;
}

// reads the given points from the device in one transfer
void cuda_backend::fetch_points(const vector<point_ref> &pts, complex<double> *out) {
  const size_t n = pts.size();
  if (!n) return;
  bool same = fetched.size() == n;
  for (size_t j = 0; same && j < n; j++)
    same = fetched[j].re == pts[j].re && fetched[j].im == pts[j].im && fetched[j].idx == pts[j].idx;
  if (!same) { // a new point list
    vector<const real *> re(n), im(n);
    vector<ptrdiff_t> idx(n);
    for (size_t j = 0; j < n; j++) {
      re[j] = pts[j].re;
      im[j] = pts[j].im;
      idx[j] = pts[j].idx;
    }
    fetch_re.assign(re);
    fetch_im.assign(im);
    fetch_idx.assign(idx);
    fetch_out.resize(2 * n);
    fetched = pts;
  }
  if (2 * n * sizeof(double) > fetch_host_size) {
    if (fetch_host) check(cudaFreeHost(fetch_host), "cudaFreeHost");
    check(cudaMallocHost(&fetch_host, 2 * n * sizeof(double)), "cudaMallocHost");
    fetch_host_size = 2 * n * sizeof(double);
  }
  launch_gather_points(fetch_re.data(), fetch_im.data(), fetch_idx.data(), n, fetch_out.data(),
                       stream);
  check(cudaMemcpyAsync(fetch_host, fetch_out.data(), 2 * n * sizeof(double),
                        cudaMemcpyDeviceToHost, stream),
        "gather");
  check(cudaStreamSynchronize(stream), "gather");
  finite_result();
  for (size_t j = 0; j < n; j++)
    out[j] = complex<double>(fetch_host[2 * j], fetch_host[2 * j + 1]);
}

bool cuda_backend::gather(const fields &f, int chunk, component c, size_t n, const ptrdiff_t *idx,
                          complex<double> *out) {
  const fields_chunk *fc = f.chunks[chunk];
  const real *re = dev(fc->f[c][0]), *im = dev(fc->f[c][1]);
  if (!re || (fc->f[c][1] && !im)) return false;
  check(cudaSetDevice(device), "cudaSetDevice");
  if (cache_version != device_version) {
    // the fields changed: read the points read before the change all at once
    if (!reads_cur.empty()) reads_prev.swap(reads_cur);
    reads_cur.clear();
    reads_cur_keys.clear();
    read_cache.clear();
    cache_version = device_version;
    vector<complex<double>> v(reads_prev.size());
    fetch_points(reads_prev, v.data());
    for (size_t j = 0; j < reads_prev.size(); j++)
      read_cache[point_key(reads_prev[j].re, reads_prev[j].idx)] = v[j];
  }
  vector<point_ref> missing;
  for (size_t j = 0; j < n; j++)
    if (!read_cache.count(point_key(re, idx[j]))) missing.push_back(point_ref{re, im, idx[j]});
  if (!missing.empty()) {
    vector<complex<double>> v(missing.size());
    fetch_points(missing, v.data());
    for (size_t j = 0; j < missing.size(); j++)
      read_cache[point_key(re, missing[j].idx)] = v[j];
  }
  const size_t max_recorded = 65536;
  for (size_t j = 0; j < n; j++) {
    const point_key key(re, idx[j]);
    out[j] = read_cache[key];
    if (reads_cur.size() < max_recorded && reads_cur_keys.insert(key).second)
      reads_cur.push_back(point_ref{re, im, idx[j]});
  }
  return true;
}

/***************************************************************************************/
/* the support decision and the step plan */

/* What the backend cannot run on the GPU, decided from state that is identical on every
   process (as advance() must be): the susceptibilities of every chunk, owned or not, which
   structure::add_susceptibility adds to all chunks. */
string cuda_backend::unsupported_features(const fields &f) {
  if (f.gv.dim == Dcyl)
    for (double k : f.bfast_scaled_k)
      if (k != 0) return "bfast in cylindrical coordinates";
  if (f.fluxes) return "legacy flux_vol monitors";
  if (const_cast<fields &>(f).is_phasing()) return "phasing in materials";
  if (synchronized_magnetic_fields(f)) return "stepping with synchronized magnetic fields";
  for (int i = 0; i < f.num_chunks; i++) {
    const fields_chunk *fc = f.chunks[i];
    if (doing_solve_cw(*fc)) return "solve_cw";
    FOR_FIELD_TYPES(ft) {
      for (const susceptibility *s = fc->s->chiP[ft]; s; s = s->next) {
        const string why = unsupported_susceptibility(*s, f.gv.dim);
        if (!why.empty()) return why;
      }
      for (const polarization_state *p = fc->pol[ft]; p; p = p->next) {
        const string why = unsupported_susceptibility(*p->s, f.gv.dim);
        if (!why.empty()) return why;
      }
    }
  }
  return string();
}

// The host state the step plan is built from: when it changes, the plan is rebuilt.  (The
// chunk connections and metal points change only with epochs.layout, which connect_chunks
// bumps.)
vector<unsigned long> cuda_backend::fields_signature(const fields &f) {
  vector<unsigned long> s;
  s.push_back(f.epochs.sources);
  s.push_back(f.epochs.materials);
  s.push_back(f.epochs.layout);
  s.push_back(f.epochs.cyl_m);
  s.push_back(f.num_chunks);
  s.push_back(f.is_real);
  s.push_back(f.beta != 0);
  s.push_back((unsigned long)f.fluxes);
  s.push_back(f.phasein_time > 0);
  for (double k : f.bfast_scaled_k)
    s.push_back(k != 0);
  for (int i = 0; i < f.num_chunks; i++) {
    const fields_chunk *fc = f.chunks[i];
    if (!fc->is_mine()) continue;
    s.push_back((unsigned long)fc->s);
    FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
      s.push_back((unsigned long)fc->f[c][cmp]);
      s.push_back((unsigned long)fc->f_u[c][cmp]);
      s.push_back((unsigned long)fc->f_w[c][cmp]);
      s.push_back((unsigned long)fc->f_cond[c][cmp]);
      s.push_back((unsigned long)fc->f_minus_p[c][cmp]);
      s.push_back((unsigned long)fc->f_w_prev[c][cmp]);
      s.push_back((unsigned long)fc->f_bfast[c][cmp]);
    }
    FOR_FIELD_TYPES(ft) {
      for (const polarization_state *p = fc->pol[ft]; p; p = p->next) {
        s.push_back((unsigned long)p);
        s.push_back((unsigned long)p->data);
      }
      s.push_back((unsigned long)fc->zeroes[ft]);
      s.push_back(fc->num_zeroes[ft]);
      s.push_back(fc->sources[ft].size());
      s.push_back((unsigned long)fc->gvs_eh[ft].size());
    }
    s.push_back(doing_solve_cw(*fc));
  }
  return s;
}

vector<unsigned long> cuda_backend::dfts_signature(const fields &f) {
  vector<unsigned long> s;
  s.push_back(f.epochs.dfts);
  for (int i = 0; i < f.num_chunks; i++)
    if (f.chunks[i]->is_mine())
      for (const dft_chunk *dc = f.chunks[i]->dft_chunks; dc; dc = dc->next_in_chunk) {
        s.push_back((unsigned long)dc);
        s.push_back((unsigned long)dc->dft);
        s.push_back(dc->N);
        s.push_back(dc->omega.size());
        s.push_back(dc->get_decimation_factor());
      }
  return s;
}

string cuda_backend::unsupported(const fields &f) const {
  if (plan_valid && fields_signature(f) == signature) return why_not;
  return unsupported_features(f);
}

// device copies of the structure arrays that the step reads
void cuda_backend::upload_structure(fields &f) {
  vector<pair<const realnum *, size_t>> arrays;
  set<const realnum *> seen;
  auto add = [&](const realnum *p, size_t n) {
    if (p && n && seen.insert(p).second) arrays.push_back(make_pair(p, n));
  };
  for (int i = 0; i < f.num_chunks; i++) {
    const fields_chunk *fc = f.chunks[i];
    if (!fc->is_mine()) continue;
    const structure_chunk *s = fc->s;
    const size_t ntot = s->gv.ntot();
    FOR_COMPONENTS(c) {
      add(s->chi2[c], ntot);
      add(s->chi3[c], ntot);
    }
    FOR_COMPONENTS(c) for (int d = 0; d < 5; d++) {
      add(s->chi1inv[c][d], ntot);
      add(s->conductivity[c][d], ntot);
      add(s->condinv[c][d], ntot);
    }
    for (int d = 0; d < 6; d++) {
      add(s->sig[d], s->sigsize[d]);
      add(s->kap[d], s->sigsize[d]);
      add(s->siginv[d], s->sigsize[d]);
    }
    FOR_FIELD_TYPES(ft) {
      if (sparse_pols(fc, ft)) continue; // their sigma values are in the sets
      for (const polarization_state *p = fc->pol[ft]; p; p = p->next)
        FOR_COMPONENTS(c) for (int d = 0; d < 5; d++) add(p->s->sigma[c][d], ntot);
    }
  }
  sync_mirror(structure_mirror, arrays);
  for (const auto &a : arrays)
    to_device(dev_structure(a.first), a.first, a.second);
  check(cudaStreamSynchronize(stream), "structure upload");
  staging.reset();
}

static size_t zero_count(const zero_desc &d) { return d.n; }

void cuda_backend::build_plan(fields &f) {
  check(cudaStreamSynchronize(stream), "build_plan");
  why_not.clear();
  forget_reads();
  // f_minus_p is scratch; every array of the scope must have been uploaded
  for (const auto &a : scope_field_arrays(f)) {
    auto it = fields_mirror.find(a.first);
    if (it == fields_mirror.end() || it->second.n != a.second)
      meep::abort("GPU backend: a field array was allocated on the host without an upload");
  }
  sync_mirror(fields_mirror, all_field_arrays(f));
  upload_structure(f);
  // overlapped exchanges (see cuda_backend.hpp): the update of E (H) can only be split when it
  // is the last kernel before the exchange of E (H), without polarizations
  build_regions(f);
  bool split = false;
  for (int i = 0; i < f.num_chunks; i++)
    if (f.chunks[i]->is_mine() && regions[i].split) split = true;
  for (int h = 0; h < 2; h++) {
    overlap_curl[h] = overlap_update[h] = split;
    const field_type ft = h ? E_stuff : H_stuff;
    for (int i = 0; i < f.num_chunks; i++)
      if (f.chunks[i]->is_mine())
        for (const polarization_state *p = f.chunks[i]->pol[ft]; p; p = p->next)
          if (p->data) overlap_update[h] = false;
    const field_type wp[2] = {h ? WE_stuff : WH_stuff, h ? PE_stuff : PH_stuff};
    for (field_type t : wp) {
      const comms_sequence &seq = comms_schedule(f, t);
      for (const comms_operation &op : seq.send_ops)
        if (!f.chunks[op.other_chunk_idx]->is_mine()) overlap_update[h] = false;
      for (const comms_operation &op : seq.receive_ops)
        if (!f.chunks[op.other_chunk_idx]->is_mine()) overlap_update[h] = false;
    }
  }
  build_chunk_plan(f);
  if (why_not.empty()) build_pol_plan(f);
  if (why_not.empty()) build_source_plan(f);
  if (why_not.empty()) build_boundary_plan(f);
  // step_pipelined: every exchange overlapped, and nothing else in the step but the curls, the
  // E and H updates (with their corrections) and current sources
  pipelined = true;
  for (int h = 0; h < 2; h++) {
    if (!overlap_curl[h] || !overlap_update[h] || fmps[h].batch.nblocks ||
        patches[h].batch.nblocks || dipoles[h].p.n || !w_prev_copies[h].empty() ||
        rderivs[h].batch.nblocks || !curls_rd[h].launches.empty() || cyl_r0s[h].batch.nblocks ||
        zero_rows[h].batch.nblocks || !edhb_r0s[h].launches.empty())
      pipelined = false;
    const field_type others[2] = {h ? WE_stuff : WH_stuff, h ? PE_stuff : PH_stuff};
    for (field_type t : others) {
      const boundary_plan &b = boundaries[t];
      if (b.gather.nzero || b.gather.nout || b.scatter[0].n || b.scatter[1].n || !b.sends.empty() ||
          !b.receives.empty())
        pipelined = false;
    }
  }
  if (split && verbosity > 1)
    printf("GPU backend, process %d: exchanges of B and D%s overlapped with the interiors%s\n",
           my_rank(), overlap_update[0] || overlap_update[1] ? ", H and E" : "",
           pipelined ? " (pipelined)" : "");
  finite_result(); // a pending check reads the old arrays
  finite_arrays.host.clear();
  set<const real *> seen;
  for (int i = 0; i < f.num_chunks; i++) {
    const fields_chunk *fc = f.chunks[i];
    if (!fc->is_mine()) continue;
    FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
      real *d = dev(fc->f[c][cmp]);
      if (d && seen.insert(d).second) finite_arrays.host.push_back(zero_desc{d, fc->gv.ntot(), 0});
    }
  }
  finite_arrays.build(zero_count);
}

/***************************************************************************************/
/* stepping */

size_t cuda_backend::block_bytes() const {
  if (!block_scalars && !block_phases) return 0;
  return phase_byte_offset() + block_phases * sizeof(realnum);
}

size_t cuda_backend::phase_byte_offset() const {
  return (block_scalars * sizeof(double) + 15) / 16 * 16;
}

double *cuda_backend::scalars_dev(int half) const {
  return (double *)block_dev.data() + 2 * half * src_times.size();
}

void cuda_backend::ensure_block() {
  check(cudaStreamSynchronize(stream), "ensure_block");
  block_dev.resize(block_bytes());
}

/* Calls calc_sources at the times of the four half steps of the next step, as cpu_step does,
   and stores the src_time values each half step uses (current for B and D, dipole for H and
   E), then the DFT phases of the dft_chunks the step updates. */
void cuda_backend::fill_step_block(fields &f, char *block) {
  const size_t nst = src_times.size();
  double *sc = (double *)block;
  const double T0 = f.time(), dt = f.dt;
  auto store = [&](int half, bool dipole) {
    for (size_t s = 0; s < nst; s++) {
      const complex<double> v = dipole ? src_times[s]->dipole() : src_times[s]->current();
      sc[2 * (half * nst + s)] = std::real(v);
      sc[2 * (half * nst + s) + 1] = imag(v);
    }
  };
  calc_sources(f, T0); // for B sources
  if (nst) store(0, false);
  calc_sources(f, T0 + 0.5 * dt); // for integrated H sources, and D sources
  if (nst) {
    store(1, true);
    store(2, false);
  }
  calc_sources(f, T0 + dt); // for integrated E sources
  if (nst) store(3, true);

  if (block_phases) {
    realnum *ph = (realnum *)(block + phase_byte_offset());
    const int t1 = f.t + 1; // update_dfts runs after t += 1
    const double timeE = t1 * dt, timeH = timeE - 0.5 * dt;
    for (const dft_phase_slot &slot : phase_slots)
      if (t1 % slot.decimation == 0) {
        const dft_chunk *dc = slot.dc;
        const double time = slot.is_H ? timeH : timeE;
        for (size_t i = 0; i < dc->omega.size(); ++i) {
          // complex<double> to complex<realnum>, as dft_phase[i] = ... in update_dft
          const complex<realnum> p(polar(1.0, dc->omega[i] * time) * dc->scale);
          ph[slot.offset + 2 * i] = std::real(p);
          ph[slot.offset + 2 * i + 1] = imag(p);
        }
      }
  }
}

// one timestep, as fields::cpu_step takes it
void cuda_backend::step(fields &f) {
  const int r = ring_pos;
  ring_pos = (ring_pos + 1) % RING;
  check(cudaEventSynchronize(block_done[r]), "step");
  const size_t bytes = block_bytes();
  if (bytes > block_host_size[r]) {
    if (block_host[r]) check(cudaFreeHost(block_host[r]), "cudaFreeHost");
    check(cudaMallocHost(&block_host[r], bytes), "cudaMallocHost");
    block_host_size[r] = bytes;
  }
  fill_step_block(f, block_host[r]);
  if (bytes)
    check(cudaMemcpyAsync(block_dev.data(), block_host[r], bytes, cudaMemcpyHostToDevice, stream),
          "step");
  check(cudaEventRecord(block_done[r], stream), "step");

  for (int h = 0; h < 2; h++) { // h = 0: B and H; h = 1: D and E
    {
      timing_scope timer = with_timing_scope(f, h ? FieldUpdateD : FieldUpdateB);
      // f_rderiv_int on the side stream (it is sequential along r, and occupies few
      // multiprocessors) while the curls that do not read it run
      const bool rd = rderivs[h].batch.nblocks > 0;
      if (rd) {
        check(cudaEventRecord(rderiv_start, stream), "rderiv");
        check(cudaStreamWaitEvent(side_stream, rderiv_start, 0), "rderiv");
        launch_rderiv(rderivs[h].batch, side_stream);
        check(cudaEventRecord(rderiv_done, side_stream), "rderiv");
      }
      if (overlap_curl[h]) { // the edges first, then the exchange starts (see cuda_backend.hpp)
        for (const tiled_launch &l : edge_curls3[h].launches)
          launch_curl3(l, stream);
        for (const tiled_launch &l : edge_curls[h].launches)
          launch_curl(l, stream);
        for (const tiled_launch &l : edge_bfasts[h].launches)
          launch_bfast(l, stream);
        for (const tiled_launch &l : edge_betas[h].launches)
          launch_beta(l, stream);
        launch_source_current(edge_currents[h].p, scalars_dev(2 * h), f.dt, stream);
        start_exchange(f, h ? D_stuff : B_stuff);
      }
      for (const tiled_launch &l : curls3[h].launches)
        launch_curl3(l, stream);
      for (const tiled_launch &l : curls[h].launches)
        launch_curl(l, stream);
      if (rd) check(cudaStreamWaitEvent(stream, rderiv_done, 0), "rderiv");
      for (const tiled_launch &l : curls_rd[h].launches)
        launch_curl(l, stream);
      for (const tiled_launch &l : bfasts[h].launches)
        launch_bfast(l, stream);
      for (const tiled_launch &l : betas[h].launches)
        launch_beta(l, stream);
      launch_cyl_r0(cyl_r0s[h].batch, stream);
      launch_zero(zero_rows[h].batch, stream);
    }
    launch_source_current(currents[h].p, scalars_dev(2 * h), f.dt, stream);
    if (overlap_curl[h]) {
      timing_scope timer = with_timing_scope(f, h ? BoundarySteppingD : BoundarySteppingB);
      finish_exchange(f, h ? D_stuff : B_stuff);
    }
    else
      step_boundaries(f, h ? D_stuff : B_stuff, h ? BoundarySteppingD : BoundarySteppingB);
    {
      timing_scope timer = with_timing_scope(f, h ? FieldUpdateE : FieldUpdateH);
      launch_fmp(fmps[h].batch, stream);
      launch_patch(patches[h].batch, stream);
      launch_source_dipole(dipoles[h].p, scalars_dev(2 * h + 1), stream);
      for (const d2d_copy &c : w_prev_copies[h])
        check(cudaMemcpyAsync(c.dst, c.src, c.n * sizeof(real), cudaMemcpyDeviceToDevice, stream),
              "f_w_prev");
      if (overlap_update[h]) { // (no polarizations: the update is the last before the exchange)
        for (const tiled_launch &l : edge_edhbs[h].launches)
          launch_edhb(l, stream);
        launch_eh_fix(edge_eh_fixes[h].data(), edge_eh_fixes[h].size(), stream);
        start_exchange(f, h ? E_stuff : H_stuff);
      }
      for (const tiled_launch &l : edhbs[h].launches)
        launch_edhb(l, stream);
      launch_eh_fix(eh_fixes[h].data(), eh_fixes[h].size(), stream);
      for (const tiled_launch &l : edhb_r0s[h].launches)
        launch_edhb(l, stream);
      launch_unpatch(patches[h].batch, stream);
    }
    if (overlap_update[h]) {
      timing_scope timer = with_timing_scope(f, h ? BoundarySteppingE : BoundarySteppingH);
      finish_exchange(f, h ? E_stuff : H_stuff);
    }
    step_boundaries(f, h ? WE_stuff : WH_stuff, h ? BoundarySteppingWE : BoundarySteppingWH);
    for (const tiled_launch &l : pols[h].launches)
      launch_pol(l, stream);
    for (const tiled_launch &l : gyros[h].launches)
      launch_gyro(l, stream);
    for (const tiled_launch &l : mlevel_ns[h].launches) // populations before polarizations
      launch_mlevel_n(l, stream);
    for (const tiled_launch &l : mlevel_ps[h].launches)
      launch_mlevel_p(l, stream);
    launch_sparse_pol(sparse_sets[h].batch, stream);
    step_boundaries(f, h ? PE_stuff : PH_stuff, h ? BoundarySteppingPE : BoundarySteppingPH);
    if (!overlap_update[h])
      step_boundaries(f, h ? E_stuff : H_stuff, h ? BoundarySteppingE : BoundarySteppingH);
  }

  f.t += 1;
  update_dfts(f);
  check(cudaGetLastError(), "step kernels");

  if (finite_interval && f.t % finite_interval == 0) finite_check();
}

/* step() when every exchange is overlapped and the step has nothing but the curls, the E and H
   updates and current sources (see cuda_backend.hpp): the interiors of the update after an
   exchange read neither the points it receives nor their neighbors (the interiors leave them
   out), so they run while its messages are still in flight, after the writes within the
   process.  Every point gets the same updates in the same order as in step(), and before its
   value is sent or zeroed. */
void cuda_backend::step_pipelined(fields &f) {
  const int r = ring_pos;
  ring_pos = (ring_pos + 1) % RING;
  check(cudaEventSynchronize(block_done[r]), "step");
  const size_t bytes = block_bytes();
  if (bytes > block_host_size[r]) {
    if (block_host[r]) check(cudaFreeHost(block_host[r]), "cudaFreeHost");
    check(cudaMallocHost(&block_host[r], bytes), "cudaMallocHost");
    block_host_size[r] = bytes;
  }
  fill_step_block(f, block_host[r]);
  if (bytes)
    check(cudaMemcpyAsync(block_dev.data(), block_host[r], bytes, cudaMemcpyHostToDevice, stream),
          "step");
  check(cudaEventRecord(block_done[r], stream), "step");

  auto curls_edge = [&](int h) { // step_db and step_source, outside the interiors
    timing_scope timer = with_timing_scope(f, h ? FieldUpdateD : FieldUpdateB);
    for (const tiled_launch &l : edge_curls3[h].launches)
      launch_curl3(l, stream);
    for (const tiled_launch &l : edge_curls[h].launches)
      launch_curl(l, stream);
    for (const tiled_launch &l : edge_bfasts[h].launches)
      launch_bfast(l, stream);
    for (const tiled_launch &l : edge_betas[h].launches)
      launch_beta(l, stream);
    launch_source_current(edge_currents[h].p, scalars_dev(2 * h), f.dt, stream);
  };
  /* inside; the sources of the interior come after every curl, since a fused curl can update
     points of the interior with the edge (cuda_chunk.cu), and D's edge comes second */
  auto curls_inner = [&](int h, bool sources) {
    timing_scope timer = with_timing_scope(f, h ? FieldUpdateD : FieldUpdateB);
    for (const tiled_launch &l : curls3[h].launches)
      launch_curl3(l, stream);
    for (const tiled_launch &l : curls[h].launches)
      launch_curl(l, stream);
    for (const tiled_launch &l : bfasts[h].launches)
      launch_bfast(l, stream);
    for (const tiled_launch &l : betas[h].launches)
      launch_beta(l, stream);
    if (sources) launch_source_current(currents[h].p, scalars_dev(2 * h), f.dt, stream);
  };
  auto updates_edge = [&](int h) { // update_eh, outside
    timing_scope timer = with_timing_scope(f, h ? FieldUpdateE : FieldUpdateH);
    for (const tiled_launch &l : edge_edhbs[h].launches)
      launch_edhb(l, stream);
    launch_eh_fix(edge_eh_fixes[h].data(), edge_eh_fixes[h].size(), stream);
  };
  auto updates_inner = [&](int h) { // inside
    timing_scope timer = with_timing_scope(f, h ? FieldUpdateE : FieldUpdateH);
    for (const tiled_launch &l : edhbs[h].launches)
      launch_edhb(l, stream);
    launch_eh_fix(eh_fixes[h].data(), eh_fixes[h].size(), stream);
  };
  auto remote = [&](field_type ft, time_sink sink) {
    timing_scope timer = with_timing_scope(f, sink);
    finish_remote(f, ft);
  };

  curls_edge(0);
  start_exchange(f, B_stuff);
  curls_inner(0, true);
  finish_local(f, B_stuff);
  updates_inner(0); // (H inside the interiors reads no received B)
  remote(B_stuff, BoundarySteppingB);
  updates_edge(0);
  start_exchange(f, H_stuff);
  finish_local(f, H_stuff);
  curls_inner(1, false); // (D inside reads no received H)
  remote(H_stuff, BoundarySteppingH);
  curls_edge(1);
  launch_source_current(currents[1].p, scalars_dev(2), f.dt, stream);
  start_exchange(f, D_stuff);
  finish_local(f, D_stuff);
  updates_inner(1); // (E inside reads no received D)
  remote(D_stuff, BoundarySteppingD);
  updates_edge(1);
  start_exchange(f, E_stuff);
  finish_local(f, E_stuff);
  remote(E_stuff, BoundarySteppingE);

  f.t += 1;
  update_dfts(f);
  check(cudaGetLastError(), "step kernels");

  if (finite_interval && f.t % finite_interval == 0) finite_check();
}

/* The finite check runs on the stream without waiting for it: its result is read at the next
   check (so an interval of N steps reports NaN or Inf at most 2N steps late, and "step" one step
   late), or when the host next waits for the device. */
void cuda_backend::finite_check() {
  finite_result();
  check(cudaMemsetAsync(finite_flag_dev, 0, sizeof(int), stream), "finite check");
  launch_finite_check(finite_arrays.batch, finite_flag_dev, stream);
  check(cudaMemcpyAsync(finite_flag_host, finite_flag_dev, sizeof(int), cudaMemcpyDeviceToHost,
                        stream),
        "finite check");
  check(cudaEventRecord(finite_done, stream), "finite check");
  finite_pending = true;
}

void cuda_backend::finite_result() {
  if (!finite_pending) return;
  check(cudaEventSynchronize(finite_done), "finite check");
  finite_pending = false;
  if (*finite_flag_host) meep::abort("simulation fields are NaN or Inf");
}

// advance() declines: the core takes a host step; say why, once per reason
int cuda_backend::host_steps() {
  if (why_not != reported && verbosity > 0)
    master_printf("GPU backend: taking host steps (unsupported: %s)\n", why_not.c_str());
  reported = why_not;
  return 0;
}

// the uploads and plan updates before steps: false if the configuration is unsupported
bool cuda_backend::ready(fields &f) {
  check(cudaSetDevice(device), "cudaSetDevice");
  const vector<unsigned long> sig = fields_signature(f);
  if (!plan_valid || changed_materials(f) || sig != signature) {
    signature = sig;
    plan_valid = false;
    why_not = unsupported_features(f);
  }
  if (!why_not.empty()) return false;

  if (pending_upload & BACKEND_FIELDS) {
    copy_fields_to_device(f);
    pending_upload &= ~BACKEND_FIELDS;
  }
  if (!plan_valid) {
    build_plan(f);
    plan_valid = true;
    dft_plan_valid = false; // the step block layout may have changed
    if (!why_not.empty()) return false;
  }
  const vector<unsigned long> dsig = dfts_signature(f);
  if (dsig != dft_signature) {
    dft_signature = dsig;
    dft_plan_valid = false;
  }
  if (pending_upload & BACKEND_DFT) {
    copy_dfts_to_device(f);
    pending_upload &= ~BACKEND_DFT;
  }
  if (!dft_plan_valid) {
    build_dft_plan(f);
    dft_plan_valid = true;
    if (!why_not.empty()) return false;
  }
  return true;
}

void cuda_backend::take_step(fields &f) {
  if (!f.t) {
    f.last_step_output_wall_time = wall_time();
    f.last_step_output_t = f.t;
  }
  if (verbosity > 0 && wall_time() > f.last_step_output_wall_time + MEEP_MIN_OUTPUT_TIME) {
    master_printf("on time step %d (time=%g), %g s/step\n", f.t, f.time(),
                  (wall_time() - f.last_step_output_wall_time) / (f.t - f.last_step_output_t));
    f.last_step_output_wall_time = wall_time();
    f.last_step_output_t = f.t;
  }
  if (pipelined)
    step_pipelined(f);
  else
    step(f);
}

int cuda_backend::advance(fields &f, int n) {
  if (!ready(f)) return host_steps();
  for (int k = 0; k < n; k++)
    take_step(f);
  device_version++;
  return n;
}

int cuda_backend::advance_with_probes(fields &f, int n, const probe_plan &plan, int stride,
                                      complex<double> *out) {
  if (!ready(f)) return host_steps();
  // the probe terms, on the device
  vector<size_t> start(1, 0);
  vector<const real *> re, im;
  vector<ptrdiff_t> idx;
  vector<double> w, phase;
  for (const vector<probe_term> &terms : plan) {
    for (const probe_term &t : terms) {
      const fields_chunk *fc = f.chunks[t.chunk];
      re.push_back(dev(fc->f[t.c][0]));
      im.push_back(fc->f[t.c][1] ? dev(fc->f[t.c][1]) : NULL);
      idx.push_back(re.back() ? t.idx : -1);
      w.push_back(t.w);
      phase.push_back(std::real(t.phase));
      phase.push_back(imag(t.phase));
    }
    start.push_back(re.size());
  }
  probe_start.assign(start);
  probe_re.assign(re);
  probe_im.assign(im);
  probe_idx.assign(idx);
  probe_w.assign(w);
  probe_phase.assign(phase);
  probe_terms terms;
  terms.nprobes = int(plan.size());
  terms.start = probe_start.data();
  terms.re = probe_re.data();
  terms.im = probe_im.data();
  terms.idx = probe_idx.data();
  terms.w = probe_w.data();
  terms.phase = probe_phase.data();

  int samples = 0;
  for (int k = 1; k <= n; k++)
    if ((f.t + k) % stride == 0) samples++;
  probe_out.resize(2 * size_t(samples) * plan.size());
  int sample = 0;
  for (int k = 0; k < n; k++) {
    take_step(f);
    if (f.t % stride == 0)
      launch_probes(terms, probe_out.data() + 2 * size_t(sample++) * plan.size(), stream);
  }
  device_version++;
  if (probe_out.size())
    check(cudaMemcpyAsync(out, probe_out.data(), probe_out.size() * sizeof(double),
                          cudaMemcpyDeviceToHost, stream),
          "probes");
  check(cudaStreamSynchronize(stream), "probes");
  finite_result();
  return n;
}

} // namespace MEEP_CUDA_NAMESPACE

#ifdef MEEP_CUDA_SINGLE
fields_backend *make_cuda_single_backend(const fields &f) {
#else
fields_backend *make_cuda_backend(const fields &f) {
#endif
  (void)f;
  return new MEEP_CUDA_NAMESPACE::cuda_backend();
}

#ifndef MEEP_CUDA_SINGLE
#if !MEEP_SINGLE
fields_backend *make_cuda_single_backend(const fields &f); // cuda_single_backend.cu
#endif

/* The entry point of the backend library (meep-cuda.so, or meep-hip.so), which libmeep calls when
   it loads the library (see src/backend.cpp): registers the backends, unless libmeep comes from
   another build or this process has no GPU, and then returns the reason. */
extern "C" const char *meep_backend_library_init(const char *build_id) {
  if (strcmp(build_id, MEEP_BUILD_ID)) return "from another build of Meep";
  int count = 0;
  const cudaError_t err = cudaGetDeviceCount(&count);
  if (err != cudaSuccess) {
    static string why;
    why = string("no usable GPU (") + cudaGetErrorString(err) + ")";
    return why.c_str();
  }
  if (count < 1) return "no GPU found";
  register_backend(MEEP_GPU_NAME, make_cuda_backend);
#if MEEP_SINGLE // single-precision fields on the GPU: the same backend in this build
  register_backend(MEEP_GPU_NAME "-single", make_cuda_backend);
#else
  register_backend(MEEP_GPU_NAME "-single", make_cuda_single_backend);
#endif
  return NULL;
}
#endif

} // namespace meep
