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

/* The CUDA backend (configure --with-cuda): takes Meep's timesteps on an NVIDIA GPU through
   the fields_backend interface of src/meep/backend.hpp.

   The device holds a copy of every host array of the BACKEND_FIELDS and BACKEND_DFT scopes
   (with the P and P_prev arrays of Lorentzian polarizations), keyed by the host pointer, plus
   the structure arrays the step reads (chi1inv, chi2/chi3, conductivity, PML coefficients,
   susceptibility sigma) and scratch arrays (f_minus_p, f_rderiv_int).  A step plan, built from
   the host data structures whenever they change, lists the kernel launches of one timestep in
   the order of fields::cpu_step: the curl and E = chi1inv D updates of every chunk with their
   bfast, special-kz and cylindrical terms, and the polarization updates (cuda_chunk.cu),
   sources (cuda_sources.cu), the boundary exchange (cuda_boundaries.cu) and DFT accumulation
   (cuda_dft.cu).  Values that the host computes each step (src_time values and DFT phases) are
   copied to the device once per step.  The kernels round like the host loops they mirror, so
   in double precision a GPU step reproduces the CPU step bit for bit.

   The device arrays of the fields and structure have the type real (cuda_kernels.hpp): realnum
   for the "cuda" backend, float for "cuda-single" in a double-precision build, whose copies to
   and from the host arrays convert the values on the device (to_device, to_host).  The DFT
   arrays, the per-step values and the values read back (gather, probes) keep the host's
   precision.

   Under MPI each process steps its own chunks on its own GPU, and the boundary exchange
   between processes sends the messages of fields::step_boundaries from pinned host buffers
   with MPI or, in a build with NCCL when every process has its own GPU, from GPU to GPU with
   NCCL (cuda_boundaries.cu).  Whether the backend takes a step is decided from state that is the
   same on every process, so all processes step on the GPU or all on the host. */

#ifndef MEEP_CUDA_BACKEND_H
#define MEEP_CUDA_BACKEND_H

#include <cuda_runtime.h>
#ifdef HAVE_NCCL
#include <nccl.h>
#endif

#include <complex>
#include <map>
#include <set>
#include <string>
#include <typeinfo>
#include <vector>

#include "meep.hpp"
#include "meep_internals.hpp" // lorentzian_data, gyrotropy_data, multilevel_data
#include "meep/backend.hpp"
#include "cuda_kernels.hpp"

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

void check(cudaError_t err, const char *what); // aborts with a message on error
[[noreturn]] void internal_error(const char *what);

// the susceptibilities whose polarizations the backend updates (exactly these types)
inline bool is_lorentzian(const susceptibility &s) {
  return typeid(s) == typeid(lorentzian_susceptibility); // or Drude
}
inline bool is_gyrotropic(const susceptibility &s) {
  return typeid(s) == typeid(gyrotropic_susceptibility);
}
inline bool is_multilevel(const susceptibility &s) {
  return typeid(s) == typeid(multilevel_susceptibility);
}

// host arrays (and their lengths) that have device copies, each once
typedef std::vector<std::pair<const realnum *, size_t>> host_arrays;
host_arrays dft_arrays(const fields &f); // the BACKEND_DFT scope

// a device array owned by the backend
template <typename T> class device_vector {
public:
  device_vector() : p(NULL), n(0) {}
  explicit device_vector(const std::vector<T> &h) : p(NULL), n(0) { assign(h); }
  ~device_vector() { reset(); }
  device_vector(const device_vector &) = delete;
  device_vector &operator=(const device_vector &) = delete;
  device_vector(device_vector &&o) : p(o.p), n(o.n) { o.p = NULL, o.n = 0; }
  device_vector &operator=(device_vector &&o) {
    if (this != &o) {
      reset();
      p = o.p, n = o.n;
      o.p = NULL, o.n = 0;
    }
    return *this;
  }
  void resize(size_t count) { // contents undefined
    if (count == n) return;
    reset();
    if (count) check(cudaMalloc(&p, count * sizeof(T)), "cudaMalloc");
    n = count;
  }
  void assign(const std::vector<T> &h) { // ordered before later work on blocking streams
    resize(h.size());
    if (n) check(cudaMemcpy(p, h.data(), n * sizeof(T), cudaMemcpyHostToDevice), "cudaMemcpy");
  }
  void reset() {
    if (p) cudaFree(p);
    p = NULL, n = 0;
  }
  T *data() const { return p; }
  size_t size() const { return n; }

private:
  T *p;
  size_t n;
};

/* Launches: the loops of one phase of the step, for all chunks and components, run in one
   launch per kernel variant, and the variants with few blocks share one launch (tiled_launch,
   cuda_kernels.hpp); the 1-d loops of a phase run in one launch (item_batch).  The P arrays of
   most Lorentzian polarizations, and f_minus_p, are not mirrored densely: see cuda_pols.cu. */

// a list of curl, EDHB or polarization descriptors, run by one tiled launch per variant
template <typename D> struct desc_list {
  device_vector<D> descs;
  device_vector<int> block_desc;
  std::vector<tiled_launch> launches;
  void build(const std::vector<D> &host);
};

// a list of 1-d loops (descriptors with a block field `first`), run by one launch
template <typename D> struct item_list {
  std::vector<D> host; // the descriptors (build sets their first block)
  device_vector<D> items;
  device_vector<int> block_item;
  item_batch batch;
  item_list() { batch.items = NULL, batch.block_item = NULL, batch.nblocks = 0; }
  void build(size_t (*count)(const D &), int block = BLOCK); // from host
};

struct source_list { // the source points of one half step, all chunks
  device_vector<size_t> start;
  device_vector<ptrdiff_t> idx;
  device_vector<double> amp;
  device_vector<int> grp;
  device_vector<source_group> groups;
  source_points p;
  source_list() { p.n = 0; }
};

// a pinned (page-locked) host array owned by the backend
template <typename T> class pinned_vector {
public:
  pinned_vector() : p(NULL), n(0) {}
  ~pinned_vector() { reset(); }
  pinned_vector(const pinned_vector &) = delete;
  pinned_vector &operator=(const pinned_vector &) = delete;
  pinned_vector(pinned_vector &&o) : p(o.p), n(o.n) { o.p = NULL, o.n = 0; }
  pinned_vector &operator=(pinned_vector &&o) {
    if (this != &o) {
      reset();
      p = o.p, n = o.n;
      o.p = NULL, o.n = 0;
    }
    return *this;
  }
  void resize(size_t count) { // contents undefined
    if (count == n) return;
    reset();
    if (count) check(cudaMallocHost(&p, count * sizeof(T)), "cudaMallocHost");
    n = count;
  }
  void reset() {
    if (p) cudaFreeHost(p);
    p = NULL, n = 0;
  }
  T *data() const { return p; }
  size_t size() const { return n; }

private:
  T *p;
  size_t n;
};

struct message { // a message of step_boundaries to or from another process
  int proc, tag;
  size_t offset, size; // in reals, in the outgoing or incoming buffer
};

struct boundary_plan { // one field type, all chunks of this process
  device_vector<real *> zero, out;
  device_vector<real> obuf, ibuf;
  // the writes of messages within the process [0] and from other processes [1]
  device_vector<real *> dst[2];
  device_vector<size_t> src[2];
  device_vector<signed char> mode[2];
  device_vector<real> phase[2];
  boundary_gather gather;
  boundary_scatter scatter[2];
  // messages to and from other processes: sends are a prefix of obuf, receives fill ibuf
  std::vector<message> sends, receives;
  size_t send_total, receive_total;
  pinned_vector<real> ohost, ihost;
  /* For an exchange overlapped with the interior of the chunks (start_exchange): the metal
     points outside the interiors, zeroed before the sends are gathered (gather_edge), and those
     inside, zeroed after the interior (gather_inner); the writes of messages within the
     process read the outgoing points directly (local_copy), unless one of them is written. */
  device_vector<real *> zero_edge, zero_inner;
  boundary_gather gather_edge, gather_inner;
  boundary_gather gather_sends; // with direct_local, for step_boundaries: all metal, the sends
  item_list<copy_segment> local_copy; // with direct_local (copy_segment)
  device_vector<unsigned> copy_offsets;
  device_vector<real> copy_phases;
  bool direct_local;
  boundary_plan() : send_total(0), receive_total(0), direct_local(false) {
    gather.nzero = gather.nout = 0;
    gather_edge.nzero = gather_edge.nout = gather_inner.nzero = gather_inner.nout = 0;
    gather_sends.nzero = gather_sends.nout = 0;
    scatter[0].n = scatter[1].n = 0;
  }
};

struct d2d_copy {
  real *dst;
  const real *src;
  size_t n;
};

struct dft_group { // dft_chunks with one decimation factor
  int decimation;
  device_vector<dft_desc> descs;
  int n;
  size_t total;
  /* With batch > 1, the samples of up to batch steps are stored (launch_dft_sample) with
     their phases, and added to the accumulators batch at a time (launch_dft_accumulate):
     pending samples are added before the DFT data is downloaded or the plan is rebuilt. */
  int batch = 1, stride = 1, pending = 0;
  device_vector<realnum> samples, phases; // batch x total x stride, batch x block_phases
};

struct dft_phase_slot { // dft_chunks that share their per-step phases
  const dft_chunk *dc;  // a representative: omega, scale
  bool is_H;            // updated at time - dt/2
  int decimation;
  size_t offset; // in realnums, into the phase area of the step block (phases keep the precision
                 // of the build)
};

class cuda_backend : public fields_backend {
public:
  cuda_backend();
  ~cuda_backend();

  const char *name() const { return MEEP_CUDA_BACKEND_NAME; }
  void attach(fields &f);
  int advance(fields &f, int n);
  int advance_with_probes(fields &f, int n, const probe_plan &plan, int stride,
                          std::complex<double> *out);
  void download(fields &f, int scope);
  void upload(fields &f, int scope);
  bool gather(const fields &f, int chunk, component c, size_t n, const ptrdiff_t *idx,
              std::complex<double> *out);
  std::string unsupported(const fields &f) const;

private:
  int device;
  cudaStream_t stream;

  /* Device copies, keyed by host array: the BACKEND_FIELDS arrays and f_minus_p (fields),
     the structure arrays (structure), both of type real, and the dft arrays (dfts,
     frequency-major), in the precision of the host. */
  template <typename T> struct mirror_entry {
    T *d;
    size_t n;
  };
  template <typename T> using mirror_map = std::map<const realnum *, mirror_entry<T>>;
  mirror_map<real> fields_mirror, structure_mirror;
  mirror_map<realnum> dft_mirror;
  template <typename T> bool sync_mirror(mirror_map<T> &m, const host_arrays &arrays);
  real *dev(const realnum *host) const;           // the device copy of a host array, or NULL
  real *dev_structure(const realnum *host) const; // likewise for structure arrays
  real *dev_point(const realnum *p) const;        // a point inside a fields array, or NULL
  /* host <-> device copies of n values, ordered on the stream; when real is not realnum, the
     values are converted on the device through the staging buffer */
  void to_device(real *d, const realnum *h, size_t n);
  void to_host(realnum *h, const real *d, size_t n);
  device_vector<realnum> staging;
  static host_arrays scope_field_arrays(const fields &f); // BACKEND_FIELDS, with polarizations
  static host_arrays all_field_arrays(const fields &f);   // the scope and f_minus_p

  // scopes uploaded by the core but not yet copied (copied by the next advance)
  int pending_upload;
  void copy_fields_to_device(fields &f);
  void copy_dfts_to_device(fields &f);

  /* Whether the step plan is current: the host state it was built from. */
  std::vector<unsigned long> signature, dft_signature;
  static std::vector<unsigned long> fields_signature(const fields &f);
  static std::vector<unsigned long> dfts_signature(const fields &f);
  std::string why_not;  // non-empty: the configuration the plan was built for is unsupported
  std::string reported; // the last reason printed by host_steps()
  int host_steps();
  bool plan_valid, dft_plan_valid;
  static std::string unsupported_features(const fields &f);
  void build_plan(fields &f);
  void upload_structure(fields &f);

  // the step plan (cuda_chunk.cu): index 0 for B/H, 1 for D/E
  desc_list<curl3_desc> curls3[2]; // fused curls
  desc_list<curl_desc> curls[2];   // the others
  desc_list<curl_desc> bfasts[2];  // step_bfast, after the curls
  desc_list<curl_desc>
      betas[2]; // step_beta (2d, beta != 0) or i*m/r (cylindrical), after the curls
  // cylindrical coordinates: f_rderiv_int (before the curls), the r = 0 conditions (after
  // them), and the r = 0 line of the E/H update (after it)
  item_list<rderiv_desc> rderivs[2];
  desc_list<curl_desc> curls_rd[2]; // the curls that read f_rderiv_int
  // f_rderiv_int runs on side_stream, beside the other curls
  cudaStream_t side_stream;
  cudaEvent_t rderiv_start, rderiv_done;
  std::vector<device_vector<real>> rderiv_scratch;
  item_list<cyl_r0_desc> cyl_r0s[2];
  item_list<zero_desc> zero_rows[2];
  desc_list<edhb_desc> edhb_r0s[2];
  void build_cyl_r0(fields_chunk *fc, int h, int ncmp);
  desc_list<edhb_desc> edhbs[2];
  std::vector<eh_fix> eh_fix_host[2]; // E updates fused into curls: the points to redo
  device_vector<eh_fix> eh_fixes[2];
  item_list<fmp_desc> fmps[2];                // f_minus_p = D - P (or B - P)
  device_vector<const real *> fmp_pols[2];    // their P arrays
  std::vector<d2d_copy> w_prev_copies[2];     // f_w_prev, for polarizations that need it
  desc_list<pol_desc> pols[2];                // update_pols: Lorentzian polarizations
  desc_list<gyro_desc> gyros[2];              // gyrotropic polarizations
  desc_list<mlevel_n_desc> mlevel_ns[2];      // multilevel atoms: populations,
  desc_list<mlevel_p_desc> mlevel_ps[2];      // then polarizations
  device_vector<real> mlevel_coefs[2];        // their matrices and coefficients
  device_vector<const real *> mlevel_ptrs[2]; // their P and P_prev arrays
  void build_chunk_plan(fields &f);
  // the update_P loops of a gyrotropic or multilevel polarization of chunk fc (cuda_chunk.cu)
  void build_gyro(const fields_chunk *fc, const polarization_state *p,
                  const realnum *W[NUM_FIELD_COMPONENTS][2], std::vector<gyro_desc> &out);
  void build_mlevel(const fields_chunk *fc, const polarization_state *p,
                    const realnum *W[NUM_FIELD_COMPONENTS][2], std::vector<mlevel_n_desc> &nout,
                    std::vector<mlevel_p_desc> &pout, std::vector<real> &coefs,
                    std::vector<const real *> &ptrs);
  void fuse_eh(fields_chunk *fc, std::vector<curl_desc> *curl_host,
               std::vector<edhb_desc> *edhb_host, const size_t *curl0, const size_t *edhb0,
               bool late_terms);

  // sparse polarizations and f_minus_p in place (cuda_pols.cu)
  struct pol_set {                             // the host side of a sparse_set
    std::vector<const lorentzian_data *> data; // of its polarizations
    component c;
    int cmp, h;
    size_t ntot;
    std::vector<ptrdiff_t> idx; // its points: the n_owned live owned ones first
    std::vector<char> live;     // per point: P can be nonzero (else it stays +0)
    unsigned n_owned;
    std::vector<std::pair<ptrdiff_t, unsigned>> lookup; // (point, position), sorted
    size_t offset; // of its P (npol x n) in pol_p, and of its P_prev in pol_pp
  };
  std::vector<pol_set> pol_sets;
  device_vector<real> pol_p, pol_pp, pol_sigma, patch_save;
  device_vector<ptrdiff_t> pol_idx;
  device_vector<int> patch_pos;
  device_vector<sparse_pol> pol_params;
  item_list<sparse_set> sparse_sets[2]; // index 0 for H, 1 for E
  item_list<patch_desc> patches[2];
  struct sparse_ref { // the device storage of a host P array
    real *d;
    size_t set;
  };
  std::map<const realnum *, sparse_ref> sparse_arrays;
  real *dev_sparse(const realnum *p) const; // a point of a sparse P array, or NULL
  bool pols_from_host;                      // the host P arrays are newer than the device sets
  static bool sparse_pols(const fields_chunk *fc, field_type ft);
  static bool patch_mode(const fields_chunk *fc, field_type ft);
  void build_pol_plan(fields &f);
  void download_pols(fields &f);

  // sources (cuda_sources.cu)
  std::vector<const src_time *> src_times; // slot -> src_time
  source_list currents[2], dipoles[2];     // step_source(B/D); update_eh(H/E)
  void build_source_plan(fields &f);

  // boundaries (cuda_boundaries.cu)
  boundary_plan boundaries[NUM_FIELD_TYPES];
  void build_boundary_plan(fields &f);
  bool build_local_copy(boundary_plan &b, const std::vector<real *> &dst,
                        const std::vector<const realnum *> &dst_host,
                        const std::vector<size_t> &src, const std::vector<signed char> &mode,
                        const std::vector<real> &phase, const std::vector<real *> &out,
                        const std::vector<const realnum *> &out_host,
                        const std::vector<real *> &zero,
                        const std::vector<const realnum *> &zero_host, bool fold);
  void step_boundaries(fields &f, field_type ft, time_sink sink);

  /* Exchanges with other processes overlapped with the interior of the chunks (step()): the
     kernels that update B, H, D or E run first outside the interior of each chunk (the edge:
     the points near the faces whose values other processes receive), then the exchange of that
     field type starts, then they run inside the interior while the messages travel, and the
     exchange finishes (start_exchange, finish_exchange).  regions[ic] is the interior of chunk
     ic, a box in grid coordinates (X, Y, Z); without a split, all of the chunk. */
  struct chunk_region {
    bool split;
    int lo[3], hi[3];
    int extent[3];       // of the chunk's grid (1 for the directions it does not have)
    ptrdiff_t stride[3]; // of its arrays
  };
  std::vector<chunk_region> regions;
  std::vector<const grid_volume *> chunk_gvs;
  std::map<const real *, int> array_chunk; // device field arrays -> chunk
  void build_regions(fields &f);
  bool inside(int ic, ptrdiff_t idx) const; // whether point idx of chunk ic is in its interior
  int chunk_of(const real *d) const;        // the chunk of a device field array
  void interior_range(int ic, const loop_geom &g, int a[3], int b[3]) const;
  template <typename D>
  void split_descs(const std::vector<D> &descs, bool split, std::vector<D> &edge,
                   std::vector<D> &inner) const;
  bool overlap_curl[2], overlap_update[2]; // h = 0: B and H, 1: D and E
  desc_list<curl3_desc> edge_curls3[2];    // the edge parts of the update kernels
  desc_list<curl_desc> edge_curls[2], edge_bfasts[2], edge_betas[2];
  desc_list<edhb_desc> edge_edhbs[2];
  std::vector<eh_fix> edge_eh_fix_host[2];
  device_vector<eh_fix> edge_eh_fixes[2];
  source_list edge_currents[2];
  cudaStream_t xstream; // the host copies and NCCL calls of overlapped exchanges
  cudaEvent_t gather_done, out_done, in_done;
  std::unique_ptr<comms_manager> messages; // of the exchange in flight
  void start_exchange(fields &f, field_type ft);
  void finish_exchange(fields &f, field_type ft) { finish_local(f, ft), finish_remote(f, ft); }
  void finish_local(fields &f, field_type ft);  // the metal points and messages of the interiors
  void finish_remote(fields &f, field_type ft); // the received messages
  /* With every exchange overlapped and nothing but the curls and the E and H updates (and
     current sources) in the step, the step is pipelined further (step_pipelined): the interiors
     of the update after an exchange run before its received messages are written, since they
     do not read them. */
  bool pipelined;
  void step_pipelined(fields &f);
  cudaEvent_t receive_done[NUM_FIELD_TYPES]; // the copy out of boundaries[ft].ihost is done
  bool receive_pending[NUM_FIELD_TYPES];
  /* NCCL transport (configure --with-nccl): used when there are several processes and each has
     its own GPU, unless MEEP_CUDA_TRANSPORT=mpi.  The communicator belongs to the process and is
     shared by its backends (cuda_transport.hpp). */
  bool use_nccl;
#ifdef HAVE_NCCL
  ncclComm_t nccl;
  cudaEvent_t nccl_order; // every group of NCCL calls waits for it and records it again
#endif
  void init_transport();

  // DFTs (cuda_dft.cu)
  std::vector<dft_group> dft_groups;
  std::vector<dft_phase_slot> phase_slots;
  std::vector<device_vector<double>> dft_weights;
  device_vector<realnum> dft_scratch; // transposes on upload and download
  void build_dft_plan(fields &f);
  void update_dfts(fields &f); // the DFT updates of a step
  void flush_dfts();           // adds the pending samples (see dft_group)

  /* The per-step block: the src_time values of the four half steps (4 x src_times.size()
     complex<double>), then the DFT phases.  Host staging buffers form a ring so that the
     host can fill one while earlier copies are in flight. */
  size_t block_scalars, block_phases; // sizes in doubles and realnums
  size_t block_bytes() const;
  size_t phase_byte_offset() const;
  void ensure_block(); // (re)allocates block_dev for the current layout
  device_vector<char> block_dev;
  static const int RING = 4;
  char *block_host[RING];
  size_t block_host_size[RING];
  cudaEvent_t block_done[RING];
  int ring_pos;
  double *scalars_dev(int half) const;
  void fill_step_block(fields &f, char *block);

  // one timestep
  void step(fields &f);

  // the device fields change with each step and upload: device_version counts the changes
  unsigned long device_version;
  bool ready(fields &f);     // the uploads and plan updates before steps; false if unsupported
  void take_step(fields &f); // step(), with the progress output of fields::cpu_step

  /* gather(): point reads are cached per device_version, and the points read in one version
     are read together, in one transfer, at the first read of the next: a probe read after
     every step costs one transfer per step. */
  struct point_ref {
    const real *re, *im; // device arrays (im NULL for real fields)
    ptrdiff_t idx;
  };
  typedef std::pair<const real *, ptrdiff_t> point_key;
  std::vector<point_ref> reads_prev, reads_cur;
  std::set<point_key> reads_cur_keys;
  std::map<point_key, std::complex<double>> read_cache;
  unsigned long cache_version;
  std::vector<point_ref> fetched; // the point list on the device
  device_vector<const real *> fetch_re, fetch_im;
  device_vector<ptrdiff_t> fetch_idx;
  device_vector<double> fetch_out;
  double *fetch_host; // pinned
  size_t fetch_host_size;
  void fetch_points(const std::vector<point_ref> &pts, std::complex<double> *out);
  void forget_reads(); // after the device arrays moved

  // advance_with_probes()
  device_vector<size_t> probe_start;
  device_vector<const real *> probe_re, probe_im;
  device_vector<ptrdiff_t> probe_idx;
  device_vector<double> probe_w, probe_phase, probe_out;

  // finite check (MEEP_FINITE_CHECK=interval:N|step|off)
  int finite_interval;                // 0: off
  item_list<zero_desc> finite_arrays; // E, H, D, B device arrays
  int *finite_flag_dev, *finite_flag_host;
  cudaEvent_t finite_done; // the flag of the last check is in finite_flag_host
  bool finite_pending;
  void finite_check();
  void finite_result(); // waits for the pending check, aborts if it failed
};

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep

#endif // MEEP_CUDA_BACKEND_H
