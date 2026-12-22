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

/* Kernels of the CUDA backend: the device counterparts of step_generic.cpp (step_curl,
   step_update_EDHB), of the source, boundary and DFT loops of step.cpp, boundaries.cpp and
   dft.cpp, and their launch descriptors.

   Every kernel evaluates its expression in the same order as the CPU loop it mirrors, and the
   kernels are compiled without floating-point contraction (nvcc -fmad=false), so that a GPU step
   rounds like the CPU step.

   Kernels derived from earlier CUDA work. */

#ifndef MEEP_CUDA_KERNELS_H
#define MEEP_CUDA_KERNELS_H

#include "cuda_hip.hpp"

#include <stddef.h>

#include "meep.hpp"

/* Precision.  The kernels and the step plan use the type `real` for the device field and
   structure arrays and their arithmetic.  Normally real is realnum, and the backend is "cuda" in
   namespace meep::cuda.  A double-precision build also compiles every source file of the backend
   a second time with MEEP_CUDA_SINGLE defined (the cuda_single_*.cu files): real is float there,
   in namespace meep::cuda_single, and the backend is "cuda-single".  The host arrays (realnum)
   and the device DFT accumulators keep the precision of the build.  (In a HIP build, the
   backends are "hip" and "hip-single".) */
#ifdef MEEP_GPU_HIP
#define MEEP_GPU_NAME "hip"
#else
#define MEEP_GPU_NAME "cuda"
#endif
#ifdef MEEP_CUDA_SINGLE
#define MEEP_CUDA_NAMESPACE cuda_single
#define MEEP_CUDA_BACKEND_NAME MEEP_GPU_NAME "-single"
#else
#define MEEP_CUDA_NAMESPACE cuda
#define MEEP_CUDA_BACKEND_NAME MEEP_GPU_NAME
#endif

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

#ifdef MEEP_CUDA_SINGLE
typedef float real;
#else
typedef realnum real;
#endif

/* The index space of one LOOP_OVER_IVECS(gv, is, ie, idx) loop (src/meep/vec.hpp):
   idx = idx0 + i1 * s1 + i2 * s2 + i3 * s3 for 0 <= ik < nk. */
struct loop_geom {
  int n1, n2, n3;
  int idx0, s1, s2, s3;
  __host__ __device__ size_t count() const {
    return (n1 > 0 && n2 > 0 && n3 > 0) ? size_t(n1) * n2 * n3 : 0;
  }
};

// KSTRIDE_DEF (src/meep_internals.hpp): the PML coefficient index k = k0 + sum_k sk * ik
struct kstride {
  int k0, s1, s2, s3;
};

loop_geom make_loop_geom(const grid_volume &gv, const ivec &is, const ivec &ie);
kstride make_kstride(const grid_volume &gv, direction d, const ivec &is);

/* Tiled launches.  One launch runs a list of descriptors with the same variant (all chunks and
   components of one phase of the step): each descriptor's loop is cut into tiles of
   TILE * TILE_ROWS consecutive points of one i1 plane (in the order of i2 * n3 + i3), and block
   b of the launch runs tile b - first of descriptor block_desc[b], each thread TILE_ROWS points
   TILE apart. */
static const int TILE = 128;    // threads per block of tiled launches
static const int TILE_ROWS = 2; // points per thread
struct tile_geom {
  unsigned first;              // the first block of the descriptor in its launch
  unsigned ntiles;             // tiles per i1 plane
  unsigned ntiles_m, ntiles_s; // unsigned multiply-shift for / ntiles (m == 0: divisor == 1)
  unsigned n3_m, n3_s;         // unsigned multiply-shift for / loop.n3 (m == 0: divisor == 1)
};
// sets t for loop g, starting at block `first`; returns the number of blocks (tiles)
unsigned make_tiles(const loop_geom &g, unsigned first, tile_geom &t);
struct tiled_launch {
  const void *descs;     // device array of descriptors
  const int *block_desc; // per block: the index of its descriptor in descs
  unsigned nblocks;
  int variant; // of all its descriptors, or VARIANT_MIXED
};
/* Variants with few blocks share one launch (VARIANT_MIXED), whose kernel selects the code by
   the variant of each block's descriptor: small simulations then take fewer launches. */
static const int VARIANT_MIXED = -1;
static const unsigned MIXED_MAX_BLOCKS = 2048; // variants with fewer blocks are mixed

/* A batch of 1-d loops (items) in one launch: block b runs points BLOCK * (b - first) to
   BLOCK * (b - first + 1) - 1 of item block_item[b], where first is the item's first block. */
static const int BLOCK = 256; // threads per block of 1-d kernels
struct item_batch {
  const void *items;     // device array of item descriptors
  const int *block_item; // per block: the index of its item
  unsigned nblocks;
};

// in a kernel of a tiled launch or item batch: the descriptor of this block
template <typename D>
__device__ __forceinline__ const D &block_desc(const D *__restrict__ descs,
                                               const int *__restrict__ block_index) {
  return descs[__ldg(&block_index[blockIdx.x])];
}
// in a kernel of an item batch: the point of this thread in item D
#define ITEM_INDEX(D) (size_t(blockIdx.x - (D).first) * BLOCK + threadIdx.x)
// launches kernel(items, block_item, ...) over item batch b
#define LAUNCH_ITEMS(kernel, b, stream, D, ...)                                                    \
  if ((b).nblocks)                                                                                 \
  kernel<<<(b).nblocks, BLOCK, 0, stream>>>((const D *)(b).items, (b).block_item, ##__VA_ARGS__)

/* One step_curl call (step_db): df/dt = curl g, with the PML and conductivity variants.
   variant bits: CURL_PML (dsig), CURL_FU (dsigu), CURL_CND (conductivity), CURL_G2.  The same
   descriptor describes a step_bfast call (F, k1, k2) and a step_beta call (g1 is g, dtdx is
   betadt, and CURL_CND means cndinv).  The i*m/r terms of step_db in cylindrical coordinates
   are step_beta loops whose coefficient is dtdx / (r_is2 + 2 * i2) (BETA_RDIV). */
enum { CURL_G2 = 1, CURL_CND = 2, CURL_FU = 4, CURL_PML = 8 };
enum { BETA_RDIV = CURL_G2 };
struct curl_desc {
  real *f, *fu, *fcnd, *F;
  const real *g1, *g2;
  int s1, s2;
  const real *sig, *kap, *siginv;    // dsig
  const real *sigu, *kapu, *siginvu; // dsigu
  const real *cnd, *cndinv;
  loop_geom loop;
  kstride k, ku;
  real dtdx, dt, k1, k2;
  int r_is2; // BETA_RDIV: loop_is2 of the loop
  real *e;   // if not NULL, the E (H) update of this point too: e = eu * f (or f)
  const real *eu;
  int variant;
  tile_geom tile;
};

/* E = chi1inv D (H = mu^-1 B) at points where D changed after the curl that updated E (the
   e field of curl_desc): e[i] = u ? d[i] * u[i] : d[i]. */
struct eh_fix {
  real *e;
  const real *d, *u;
  ptrdiff_t i;
};
void launch_eh_fix(const eh_fix *f, size_t n, cudaStream_t stream);

/* Fused curls: the step_curl calls of the components of one field type of a chunk (for one
   tile of gvs_tiled and one cmp) in one descriptor, so that a thread updates every component at
   its point and each field is read from memory once for all the curls that read it.  The
   components' loops differ by at most one point per direction: the tiles cover the largest,
   and each component skips the points outside its own loop. */
static const int MAX_FUSED_CURLS = 3;
struct curl3_desc {
  curl_desc c[MAX_FUSED_CURLS];
  int n;
  loop_geom loop; // the extent of the tiles: the largest n1, n2 and n3 of the components
  int variant;    // of every component, or VARIANT_MIXED
  tile_geom tile;
};
void launch_curl3(const tiled_launch &l, cudaStream_t stream);

/* Cylindrical coordinates (step_db): out = the integral of 1/r d(r fp)/dr along r, that the
   curl of the z component takes in place of fp (f_rderiv_int), for an (nr+1) x (nz+1) grid. */
struct rderiv_desc {
  real *out;
  const real *fp;
  int nr, nz;
  real ir0;
  unsigned first; // block, in an item_batch over the nz + 1 columns (RDERIV_BLOCK per block)
};
static const int RDERIV_BLOCK = 32;
void launch_rderiv(const item_batch &b, cudaStream_t stream);

/* Cylindrical coordinates (step_db): the update of one component on the r = 0 line, for m = 0
   (Dz, from Hp) or |m| = 1 (Dp or Br).  As in step_db, the_f is f_u and fu is f when the
   component has f_u in PML. */
struct cyl_r0_desc {
  real *the_f, *fu, *fcnd;
  const real *g;       // m = 0: Hp
  const real *fp, *fm; // |m| = 1
  const real *cnd, *cndinv, *sig, *kap, *siginv, *sigu, *kapu, *siginvu;
  loop_geom loop;
  kstride k, ku;
  double courant;
  real dt2, f_m_mult;
  int sd;
  int m_one;      // |m| = 1 (else m = 0)
  unsigned first; // block, in an item_batch
};
void launch_cyl_r0(const item_batch &b, cudaStream_t stream);

// rows of fields set to zero (cylindrical coordinates, near r = 0)
struct zero_desc {
  real *p;
  size_t n;
  unsigned first; // block, in an item_batch
};
void launch_zero(const item_batch &b, cudaStream_t stream);

/* One step_update_EDHB call (update_eh): f = u * g (+ off-diagonal terms), times the
   nonlinear factor of chi2/chi3, or in PML (EDHB_PML) fw = that and the f update from fw.
   variant = mode | EDHB_PML | EDHB_NL * nl.  mode: EDHB_COPY (f = g), EDHB_DIAG,
   EDHB_OFFDIAG1, EDHB_OFFDIAG2 (both off-diagonal terms).  nl: 0 without chi3, else the
   number of terms of |D|^2 in calc_nonlinear_u: 1 (D alone), 2 (with g1), 3 (with g1, g2). */
enum { EDHB_COPY = 0, EDHB_DIAG = 1, EDHB_OFFDIAG1 = 2, EDHB_OFFDIAG2 = 3, EDHB_PML = 4 };
enum { EDHB_NL = 8 };
struct edhb_desc {
  real *f, *fw;
  const real *g, *g1, *g2, *u, *u1, *u2, *chi2, *chi3;
  const real *sigw, *kapw;
  int s, s1, s2;
  loop_geom loop;
  kstride kw;
  int variant;
  tile_geom tile;
};

/* Tiled launches of curl_desc (step_curl, step_bfast, step_beta) and edhb_desc lists.  The
   descriptors of one list write disjoint points and read only arrays that the list does not
   write, so their order does not matter. */
void launch_curl(const tiled_launch &l, cudaStream_t stream);
void launch_bfast(const tiled_launch &l, cudaStream_t stream); // step_bfast (fixed-angle sources)
void launch_beta(const tiled_launch &l, cudaStream_t stream);  // step_beta (2d with beta != 0)
void launch_edhb(const tiled_launch &l, cudaStream_t stream);

/* One loop of lorentzian_susceptibility::update_P (susceptibility.cpp): the polarization P of
   one component, with the off-diagonal sigma terms of POL_OFFDIAG1 (s1) and POL_OFFDIAG2
   (s1 and s2).  The coefficients are computed on the host as update_P computes them. */
enum { POL_ISO = 0, POL_OFFDIAG1 = 1, POL_OFFDIAG2 = 2 };
struct pol_desc {
  real *p, *pp;
  const real *w, *w1, *w2, *s, *s1, *s2;
  ptrdiff_t is, is1, is2;
  real gamma1inv, gamma1, omega0dtsqr,
      two_minus_denom; // two_minus_denom = 2 - omega0dtsqr_denom
  loop_geom loop;
  int variant;
  tile_geom tile;
};
void launch_pol(const tiled_launch &l, cudaStream_t stream);

/* f_minus_p = D - P_1 - ... - P_np over all n points (the copy and subtract_P of update_eh, in
   the order of the polarizations). */
struct fmp_desc {
  real *fmp;
  const real *d;
  const real *const *p; // np device pointers
  int np;
  size_t n;
  unsigned first; // block, in an item_batch
};
void launch_fmp(const item_batch &b, cudaStream_t stream);

/* One loop of gyrotropic_susceptibility::update_P (susceptibility.cpp): the three components
   P_0, P_1, P_2 (along the directions d0 = the direction of c, d1, d2) of the polarization at
   the points of component c, driven by W_0 = W_c at the point and the average of W_1 and W_2
   around it.  g[a][b] is gyro_tensor[d_a][d_b] and inv[a][b] the inverse matrix of update_P
   (inv[d_a][d_b]); the coefficients are computed on the host as update_P computes them. */
enum { GYRO_LORENTZIAN = 0, GYRO_SATURATED = 1 }; // GYRO_LORENTZIAN: Lorentzian and Drude
struct gyro_desc {
  real *p0, *p1, *p2, *pp0, *pp1, *pp2;
  const real *w0, *w1, *w2, *s; // w1, w2: NULL if absent
  ptrdiff_t is, is1, is2;
  real g[3][3], inv[3][3];
  real diag, gamma1, omega0dtsqr, pt;    // GYRO_LORENTZIAN
  real omega2pidt, alpha, dt2pi, g2pidt; // GYRO_SATURATED
  loop_geom loop;
  int variant;
  tile_geom tile;
};
void launch_gyro(const tiled_launch &l, cudaStream_t stream);

/* multilevel_susceptibility::update_P (multilevel-atom.cpp), in two loops.  First the
   populations N (L per point) at the centered points: N = GammaInv * ((I - Gamma dt/2) N +
   the E dP and E P terms of each transition), from W and W_prev (ndot components) and P and
   P_prev averaged to the point (yee2cent offsets o1, o2).  Then each P of each transition t and
   component as a damped oscillator driven by the population inversion between its levels lp
   and lm (averaged with the cent2yee offsets o1, o2, multiplied by L).  The coefficients are
   computed on the host as update_P computes them. */
static const int MLEVEL_MAX_LEVELS = 16; // more levels: host steps
static const int MLEVEL_MAX_DOT = 3;
struct mlevel_n_desc {
  real *N; // ntot x L
  const real *A,
      *GammaInv;       // L x L: (l1 == l2) - Gamma[l1 * L + l2] * dt / 2, inv(I + Gamma dt/2)
  const real *alpha;   // L x T
  const real *gperpdt; // T
  const real *w[MLEVEL_MAX_DOT][2], *wp[MLEVEL_MAX_DOT][2]; // W, W_prev (NULL: real fields)
  const real *const *p; // P (cmp 0, 1) of each component and transition: [(idot * 2 + cmp) * T + t]
  const real *const *pp; // P_prev, likewise (NULL entries: real fields)
  ptrdiff_t o1[MLEVEL_MAX_DOT], o2[MLEVEL_MAX_DOT];
  int L, T, ndot;
  loop_geom loop;
  int variant; // 0
  tile_geom tile;
};
void launch_mlevel_n(const tiled_launch &l, cudaStream_t stream);
struct mlevel_p_desc {
  real *p, *pp;
  const real *w, *s, *N;
  ptrdiff_t o1, o2; // cent2yee offsets times L
  int L, lp, lm;
  real gamma1inv, gamma1, two_minus_omega0dtsqr, dtsqr, st;
  loop_geom loop;
  int variant; // 0
  tile_geom tile;
};
void launch_mlevel_p(const tiled_launch &l, cudaStream_t stream);

/* Sparse polarizations (cuda_pols.cu): the P arrays of the polarizations of one chunk,
   component and cmp at the n points of a set, of which the first n_owned are owned. */
struct sparse_pol { // one polarization of a set: update_P's coefficients and sigma
  real gamma1inv, gamma1, omega0dtsqr, two_minus_denom;
  int variant;                       // POL_ISO, POL_OFFDIAG1 or POL_OFFDIAG2
  const real *s;                     // n_owned diagonal sigma values, or NULL: no update
  const real *s1a, *s1b, *s2a, *s2b; // off-diagonal sigma at the points i and i + is
  const real *w1, *w2;               // off-diagonal W (dense)
  ptrdiff_t is1, is2;
};
struct sparse_set {
  const ptrdiff_t *idx; // n points
  unsigned n, n_owned;
  real *p, *pp;  // P and P_prev, npol x n
  const real *w; // W (dense)
  ptrdiff_t is;
  const sparse_pol *pols;
  int npol;
  unsigned first; // block, in an item_batch over the owned points
};
void launch_sparse_pol(const item_batch &b, cudaStream_t stream);

/* f_minus_p in place: launch_patch saves D (or B) at n points and subtracts the P of a set's
   polarizations there; launch_unpatch restores D. */
struct patch_desc {
  real *d, *save;
  const ptrdiff_t *idx; // n points
  const int *pos;       // their positions in the set, or -1 (NULL: no set)
  const real *p;        // the set's P, npol x set_n
  unsigned set_n;
  int npol;
  unsigned n;
  unsigned first; // block, in an item_batch
};
void launch_patch(const item_batch &b, cudaStream_t stream);
void launch_unpatch(const item_batch &b, cudaStream_t stream);

/* Sources.  Each of the n target points idx[t] receives the contributions start[t] to
   start[t + 1] - 1, in the order the host applies them (src_vols, then their points), so that
   points where several sources meet are summed as on the host.  Contribution k belongs to
   group grp[k] (one src_vol): its field arrays, its conductivity factor and the slot of its
   src_time value in the per-step scalar table. */
struct source_group {
  real *re, *im;      // im is NULL for real fields
  const real *cndinv; // step_source only; may be NULL
  int slot;           // index into the scalar table of the half step
};
struct source_points {
  size_t n;
  const size_t *start;  // n + 1
  const ptrdiff_t *idx; // n
  const double *amp;    // 2 per contribution: complex amplitudes
  const int *grp;       // per contribution
  const source_group *groups;
};
// step_source: f -= amp * current * dt [* cndinv], current = scalars[slot]
void launch_source_current(const source_points &p, const double *scalars, double dt,
                           cudaStream_t stream);
// update_eh: f_minus_p -= amp * dipole, dipole = scalars[slot]
void launch_source_dipole(const source_points &p, const double *scalars, cudaStream_t stream);

/* Boundaries (step_boundaries): the metal points are zeroed, then every outgoing connection
   value is gathered into obuf; incoming points are then written from a buffer of messages, each
   as a copy, negated, or as the real or imaginary part of the product of its connection phase
   and the complex value at src. */
struct boundary_gather {
  size_t nzero, nout;
  real *const *zero; // metal points
  real *const *out;  // gathered into obuf[0..nout)
  real *obuf;
};
enum { WRITE_COPY = 0, WRITE_NEGATE = 1, WRITE_PHASE_RE = 2, WRITE_PHASE_IM = 3 };
struct boundary_scatter {
  size_t n;
  real *const *dst;
  const size_t *src;       // buffer index (of the real part, for phase writes)
  const signed char *mode; // WRITE_*
  const real *phase;       // 2 per write: the connection phase of phase writes
};
void launch_boundary_gather(const boundary_gather &g, cudaStream_t stream);
void launch_boundary_scatter(const boundary_scatter &s, const real *buf, cudaStream_t stream);
/* The writes of messages within a process without the buffer (as boundary_scatter, with the
   values read from the outgoing points), in segments of points with one destination array,
   source arrays and mode: a
   point carries two 32-bit offsets instead of three pointers and a mode.  WRITE_CONST writes
   the segment's value (the metal points, folded into the same launch when nothing is sent to
   other processes, and the writes whose sources are metal points). */
enum { WRITE_CONST = 4 };
struct copy_segment {
  real *dst;
  const real *src, *src_im;          // src_im: the imaginary parts, for phase writes
  const unsigned *dst_off, *src_off; // per point
  const real *phase;                 // 2 per point, for phase writes
  real value;                        // WRITE_CONST
  int mode;
  size_t n;
  unsigned first; // block, in an item_batch
};
void launch_copy_segments(const item_batch &b, cudaStream_t stream);

/* DFT accumulation (dft_chunk::update_dft) of a batch of dft_chunks.  The device dft array is
   frequency-major: entry (omega i, point p) is at 2 * (i * N + p). */
struct dft_desc {
  const real *f_re, *f_im; // f_im is NULL for real fields
  const double *w;         // per-point weights, or NULL for 1
  realnum *dft;            // in the precision of the build, accumulated from widened fields
  const realnum *phase;    // 2 * Nomega: this step's dft_phase values (complex<realnum>)
  size_t phase_off;        // the offset of phase in the phase area of the step block
  ptrdiff_t avg1, avg2;
  loop_geom loop;
  size_t N;
  int Nomega;
  size_t off;
};
void launch_dft(const dft_desc *d_descs, int n, size_t total, cudaStream_t stream);

/* The same in two parts, so that each accumulator is read and written once per DFT_BATCH
   samples instead of once per sample: launch_dft_sample stores the values update_dft multiplies
   by the phases (stride 2 per point if the batch has complex fields, else 1) and copies this
   step's nphases phases; launch_dft_accumulate adds nsamples stored samples to the
   accumulators, in the order of the steps, with the operations of launch_dft. */
static const int DFT_BATCH = 8;
void launch_dft_sample(const dft_desc *d_descs, int n, size_t total, int stride, realnum *samples,
                       const realnum *phases, realnum *phase_copy, size_t nphases,
                       cudaStream_t stream);
void launch_dft_accumulate(const dft_desc *d_descs, int n, size_t total, int stride,
                           const realnum *samples, int nsamples, const realnum *phase_history,
                           size_t nphases, cudaStream_t stream);
// host point-major (p * Nomega + i) <-> device frequency-major
void dft_transpose(const realnum *src, realnum *dst, size_t N, int Nomega, bool to_freq_major,
                   cudaStream_t stream);

#ifdef MEEP_CUDA_SINGLE
/* Conversions between the host arrays (realnum) and the device arrays (real): dst[j] = src[j]
   for n values. */
void launch_convert(const realnum *src, real *dst, size_t n, cudaStream_t stream);
void launch_convert(const real *src, realnum *dst, size_t n, cudaStream_t stream);
#endif

// point reads: out[j] = complex(re[j][idx[j]], im[j] ? im[j][idx[j]] : 0)
void launch_gather_points(const real *const *re, const real *const *im, const ptrdiff_t *idx,
                          size_t n, double *out, cudaStream_t stream);

/* Field probes (advance_with_probes): out[p] = sum over the terms t of probe p of
   w[t] * (phase[t] * field), field = (re[t][idx[t]], im[t][idx[t]]) or 0 if idx[t] < 0, summed
   in term order as fields::backend_probe_value does on the host. */
struct probe_terms {
  int nprobes;
  const size_t *start; // nprobes + 1
  const real *const *re;
  const real *const *im; // NULL entries for real fields
  const ptrdiff_t *idx;
  const double *w, *phase; // phase: 2 per term
};
void launch_probes(const probe_terms &p, double *out, cudaStream_t stream);

// sets *flag to 1 if any entry of the arrays (items: zero_desc) is NaN or infinite
void launch_finite_check(const item_batch &b, int *flag, cudaStream_t stream);

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep

#endif // MEEP_CUDA_KERNELS_H
