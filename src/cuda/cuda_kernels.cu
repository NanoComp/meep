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

/* Kernels of the CUDA backend (see cuda_kernels.hpp).

   Kernels derived from earlier CUDA work. */

#include "config.h"
#include "cuda_kernels.hpp"

namespace meep {
namespace MEEP_CUDA_NAMESPACE {

static unsigned blocks_for(size_t n) { return unsigned((n + BLOCK - 1) / BLOCK); }

/* The values of LOOP_OVER_IVECS(gv, is, ie, idx), spelled as in the macro. */
loop_geom make_loop_geom(const grid_volume &gv, const ivec &is, const ivec &ie) {
  if (gv.ntot() > size_t(INT32_MAX)) meep::abort("GPU backend: chunk too large for 32-bit index");
  loop_geom g;
  const ptrdiff_t is1 = is.nested_loop_val(0), is2 = is.nested_loop_val(1),
                  is3 = is.nested_loop_val(2);
  g.n1 = int((ie.nested_loop_val(0) - is1) / 2 + 1);
  g.n2 = int((ie.nested_loop_val(1) - is2) / 2 + 1);
  g.n3 = int((ie.nested_loop_val(2) - is3) / 2 + 1);
  g.s1 = int(gv.stride((direction)gv.nested_loop_direction(0)));
  g.s2 = int(gv.stride((direction)gv.nested_loop_direction(1)));
  g.s3 = int(gv.stride((direction)gv.nested_loop_direction(2)));
  const ivec d = is - gv.little_corner();
  g.idx0 = int(d.nested_loop_val(0) / 2 * g.s1 + d.nested_loop_val(1) / 2 * g.s2 +
               d.nested_loop_val(2) / 2 * g.s3);
  return g;
}

kstride make_kstride(const grid_volume &gv, direction dsig, const ivec &is) {
  kstride k = {0, 0, 0, 0};
  if (dsig == NO_DIRECTION) return k;
  k.k0 = is.in_direction(dsig) - gv.little_corner().in_direction(dsig);
  k.s1 = gv.nested_loop_direction(0) == dsig ? 2 : 0;
  k.s2 = gv.nested_loop_direction(1) == dsig ? 2 : 0;
  k.s3 = gv.nested_loop_direction(2) == dsig ? 2 : 0;
  return k;
}

// exact unsigned division q / d for 0 <= q < 2^31 and d >= 1 (m == 0 means d == 1)
static void make_udiv(unsigned d, unsigned &m, unsigned &s) {
  if (d <= 1) {
    m = 0, s = 0;
    return;
  }
  unsigned l = 1;
  while ((1u << l) < d)
    l++;
  m = unsigned((((unsigned long long)(1) << (31 + l)) + d - 1) / d);
  s = l - 1;
}

__device__ __forceinline__ unsigned fast_udiv(unsigned q, unsigned m, unsigned s) {
  return m ? (__umulhi(q, m) >> s) : q;
}

// the tiles of a loop (see tile_geom)
unsigned make_tiles(const loop_geom &g, unsigned first, tile_geom &t) {
  const size_t plane = size_t(g.n2) * g.n3, tile = size_t(TILE) * TILE_ROWS;
  t.first = first;
  t.ntiles = unsigned((plane + tile - 1) / tile);
  make_udiv(t.ntiles, t.ntiles_m, t.ntiles_s);
  make_udiv(g.n3 > 0 ? unsigned(g.n3) : 1u, t.n3_m, t.n3_s);
  return g.count() ? t.ntiles * unsigned(g.n1) : 0;
}

/* The plane i1 of tile blockIdx.x - t.first, and the first index q (= i2 * n3 + i3) of this
   thread in it: the thread's points are q, q + TILE, ... */
__device__ __forceinline__ void tile_point(const tile_geom &t, int &i1, unsigned &q) {
  const unsigned local = blockIdx.x - t.first;
  const unsigned p = fast_udiv(local, t.ntiles_m, t.ntiles_s);
  i1 = int(p);
  q = (local - p * t.ntiles) * (TILE * TILE_ROWS) + threadIdx.x;
}

// runs POINT(i1, i2, i3) for the points of this thread in its tile of descriptor D
#define FOR_TILE_POINTS(D, POINT)                                                                  \
  {                                                                                                \
    int i1;                                                                                        \
    unsigned q;                                                                                    \
    tile_point(D.tile, i1, q);                                                                     \
    const unsigned n3 = unsigned(D.loop.n3), plane = unsigned(D.loop.n2) * n3;                     \
    const unsigned n3_m = D.tile.n3_m, n3_s = D.tile.n3_s;                                         \
    for (int row = 0; row < TILE_ROWS && q < plane; row++, q += TILE) {                            \
      const int i2 = int(fast_udiv(q, n3_m, n3_s)), i3 = int(q - unsigned(i2) * n3);               \
      POINT;                                                                                       \
    }                                                                                              \
  }

// the descriptor of this block of a tiled launch, copied to shared memory
template <typename D>
__device__ __forceinline__ const D &shared_desc(const D *__restrict__ descs,
                                                const int *__restrict__ block_index, D &sh) {
  static_assert(sizeof(D) % sizeof(int) == 0, "descriptor size");
  const int *src = (const int *)(descs + __ldg(&block_index[blockIdx.x]));
  int *dst = (int *)&sh;
  for (int w = threadIdx.x; w < int(sizeof(D) / sizeof(int)); w += blockDim.x)
    dst[w] = __ldg(&src[w]);
  __syncthreads();
  return sh;
}

__device__ __forceinline__ int loop_index(const loop_geom &g, int i1, int i2, int i3) {
  return g.idx0 + i1 * g.s1 + i2 * g.s2 + i3 * g.s3;
}

__device__ __forceinline__ int kindex(const kstride &k, int i1, int i2, int i3) {
  return ((k.k0 + k.s1 * i1) + k.s2 * i2) + k.s3 * i3;
}

// flat index r of a 1-d loop over a loop_geom -> (i1, i2, i3)
__device__ __forceinline__ void split_flat(const loop_geom &g, size_t r, int &i1, int &i2,
                                           int &i3) {
  i3 = int(r % g.n3);
  const size_t q = r / g.n3;
  i2 = int(q % g.n2);
  i1 = int(q / g.n2);
}

template <typename D>
__device__ __forceinline__ const D &find_desc(const D *descs, int n, size_t t) {
  int lo = 0, hi = n - 1; // last descriptor with off <= t
  while (lo < hi) {
    const int mid = (lo + hi + 1) / 2;
    if (descs[mid].off <= t)
      lo = mid;
    else
      hi = mid - 1;
  }
  return descs[lo];
}

#define LAUNCH_TILED(kernel, l, stream, D)                                                         \
  kernel<<<(l).nblocks, TILE, 0, stream>>>((const D *)(l).descs, (l).block_desc)

/***************************************************************************************/
/* step_curl (step_generic.cpp) */

/* The variant flags are arguments: constants in the templated kernels (curl_point), run-time
   values in the kernels of mixed variants. */
__device__ __forceinline__ real curl_point_rt(const curl_desc &D, int i, int i1, int i2, int i3,
                                              bool PML, bool FU, bool CND, bool G2) {
  real *__restrict__ f = D.f;
  const real *__restrict__ g1 = D.g1;
  const real *__restrict__ g2 = D.g2;
  const int s1 = D.s1, s2 = D.s2;
  const real dtdx = D.dtdx;
  real curl;
  if (G2)
    curl = g1[i + s1] - g1[i] + g2[i] - g2[i + s2];
  else
    curl = g1[i + s1] - g1[i];

  real fval;
  if (!PML) {
    if (!FU) {
      if (CND) {
        const real dt2 = D.dt * 0.5;
        fval = ((1 - dt2 * D.cnd[i]) * f[i] - dtdx * curl) * D.cndinv[i];
      }
      else
        fval = f[i] - dtdx * curl;
    }
    else {
      const int ku = kindex(D.ku, i1, i2, i3);
      real *__restrict__ fu = D.fu;
      const real fprev = fu[i];
      real funew;
      if (CND) {
        const real dt2 = D.dt * 0.5;
        funew = ((1 - dt2 * D.cnd[i]) * fprev - dtdx * curl) * D.cndinv[i];
      }
      else
        funew = fprev - dtdx * curl;
      fu[i] = funew;
      fval = D.siginvu[ku] * ((D.kapu[ku] - D.sigu[ku]) * f[i] + funew - fprev);
    }
  }
  else {
    const int k = kindex(D.k, i1, i2, i3);
    if (!FU) {
      if (CND) {
        const real dt2 = D.dt * 0.5;
        real *__restrict__ fcnd = D.fcnd;
        const real fcnd_prev = fcnd[i];
        const real fcnd_new = ((1 - dt2 * D.cnd[i]) * fcnd_prev - dtdx * curl) * D.cndinv[i];
        fcnd[i] = fcnd_new;
        fval = ((D.kap[k] - D.sig[k]) * f[i] + (fcnd_new - fcnd_prev)) * D.siginv[k];
      }
      else
        fval = ((D.kap[k] - D.sig[k]) * f[i] - dtdx * curl) * D.siginv[k];
    }
    else {
      const int ku = kindex(D.ku, i1, i2, i3);
      real *__restrict__ fu = D.fu;
      const real fprev = fu[i];
      real funew;
      if (CND) {
        const real dt2 = D.dt * 0.5;
        real *__restrict__ fcnd = D.fcnd;
        const real fcnd_prev = fcnd[i];
        const real fcnd_new = ((1 - dt2 * D.cnd[i]) * fcnd_prev - dtdx * curl) * D.cndinv[i];
        fcnd[i] = fcnd_new;
        funew = ((D.kap[k] - D.sig[k]) * fprev + (fcnd_new - fcnd_prev)) * D.siginv[k];
      }
      else
        funew = ((D.kap[k] - D.sig[k]) * fprev - dtdx * curl) * D.siginv[k];
      fu[i] = funew;
      fval = D.siginvu[ku] * ((D.kapu[ku] - D.sigu[ku]) * f[i] + funew - fprev);
    }
  }
  f[i] = fval;
  return fval;
}

template <bool PML, bool FU, bool CND, bool G2>
__device__ __forceinline__ void curl_point_idx(const curl_desc &D, int i, int i1, int i2, int i3) {
  const real fval = curl_point_rt(D, i, i1, i2, i3, PML, FU, CND, G2);
  if (D.e) // the E = chi1inv D update of this point (step_update_EDHB)
    D.e[i] = D.eu ? fval * D.eu[i] : fval;
}

template <bool PML, bool FU, bool CND, bool G2>
__device__ __forceinline__ void curl_point(const curl_desc &D, int i1, int i2, int i3) {
  curl_point_idx<PML, FU, CND, G2>(D, loop_index(D.loop, i1, i2, i3), i1, i2, i3);
}

__global__ void __launch_bounds__(BLOCK) eh_fix_kernel(const eh_fix *__restrict__ f, size_t n) {
  const size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (j >= n) return;
  const eh_fix &F = f[j];
  F.e[F.i] = F.u ? F.d[F.i] * F.u[F.i] : F.d[F.i];
}

void launch_eh_fix(const eh_fix *f, size_t n, cudaStream_t stream) {
  if (n) eh_fix_kernel<<<blocks_for(n), BLOCK, 0, stream>>>(f, n);
}

#define DISPATCH_CURL(variant, CALL)                                                               \
  switch (variant) {                                                                               \
    case 0: CALL(false, false, false, false); break;                                               \
    case 1: CALL(false, false, false, true); break;                                                \
    case 2: CALL(false, false, true, false); break;                                                \
    case 3: CALL(false, false, true, true); break;                                                 \
    case 4: CALL(false, true, false, false); break;                                                \
    case 5: CALL(false, true, false, true); break;                                                 \
    case 6: CALL(false, true, true, false); break;                                                 \
    case 7: CALL(false, true, true, true); break;                                                  \
    case 8: CALL(true, false, false, false); break;                                                \
    case 9: CALL(true, false, false, true); break;                                                 \
    case 10: CALL(true, false, true, false); break;                                                \
    case 11: CALL(true, false, true, true); break;                                                 \
    case 12: CALL(true, true, false, false); break;                                                \
    case 13: CALL(true, true, false, true); break;                                                 \
    case 14: CALL(true, true, true, false); break;                                                 \
    default: CALL(true, true, true, true); break;                                                  \
  }

template <bool PML, bool FU, bool CND, bool G2>
__global__ void __launch_bounds__(TILE)
    curl_kernel(const curl_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl_desc sh;
  const curl_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (curl_point<PML, FU, CND, G2>(D, i1, i2, i3)))
}

// a launch whose descriptors have several variants (VARIANT_MIXED): the variant of each block's
// descriptor selects the code, as in the templated kernels
__global__ void __launch_bounds__(TILE)
    curl_mixed_kernel(const curl_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl_desc sh;
  const curl_desc &D = shared_desc(descs, block_index, sh);
#define CURL_POINTS(P, F, C, G) FOR_TILE_POINTS(D, (curl_point<P, F, C, G>(D, i1, i2, i3)))
  DISPATCH_CURL(D.variant, CURL_POINTS)
#undef CURL_POINTS
}

// the components of a fused curl at loop point (i1, i2, i3)
template <bool PML, bool FU, bool CND, bool G2>
__device__ __forceinline__ void curl3_point(const curl3_desc &D, int i1, int i2, int i3) {
  const int base = i1 * D.loop.s1 + i2 * D.loop.s2 + i3 * D.loop.s3;
#pragma unroll
  for (int k = 0; k < MAX_FUSED_CURLS; k++) {
    if (k < D.n) {
      const curl_desc &C = D.c[k];
      if (i1 < C.loop.n1 && i2 < C.loop.n2 && i3 < C.loop.n3)
        curl_point_idx<PML, FU, CND, G2>(C, C.loop.idx0 + base, i1, i2, i3);
    }
  }
}

__device__ __forceinline__ void curl3_mixed_point(const curl3_desc &D, int i1, int i2, int i3) {
  const int base = i1 * D.loop.s1 + i2 * D.loop.s2 + i3 * D.loop.s3;
  for (int k = 0; k < D.n; k++) {
    const curl_desc &C = D.c[k];
    const int v = C.variant;
    if (i1 < C.loop.n1 && i2 < C.loop.n2 && i3 < C.loop.n3) {
      const int i = C.loop.idx0 + base;
      const real fval =
          curl_point_rt(C, i, i1, i2, i3, v & CURL_PML, v & CURL_FU, v & CURL_CND, v & CURL_G2);
      if (C.e) C.e[i] = C.eu ? fval * C.eu[i] : fval;
    }
  }
}

template <bool PML, bool FU, bool CND, bool G2>
__global__ void __launch_bounds__(TILE)
    curl3_kernel(const curl3_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl3_desc sh;
  const curl3_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (curl3_point<PML, FU, CND, G2>(D, i1, i2, i3)))
}

__global__ void __launch_bounds__(TILE)
    curl3_mixed_kernel(const curl3_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl3_desc sh;
  const curl3_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (curl3_mixed_point(D, i1, i2, i3)))
}

void launch_curl3(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED) {
    LAUNCH_TILED(curl3_mixed_kernel, l, stream, curl3_desc);
    return;
  }
#define LAUNCH_CURL3(P, F, C, G) LAUNCH_TILED((curl3_kernel<P, F, C, G>), l, stream, curl3_desc)
  DISPATCH_CURL(l.variant, LAUNCH_CURL3)
#undef LAUNCH_CURL3
}

void launch_curl(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED) {
    LAUNCH_TILED(curl_mixed_kernel, l, stream, curl_desc);
    return;
  }
#define LAUNCH_CURL(P, F, C, G) LAUNCH_TILED((curl_kernel<P, F, C, G>), l, stream, curl_desc)
  DISPATCH_CURL(l.variant, LAUNCH_CURL)
#undef LAUNCH_CURL
}

/***************************************************************************************/
/* step_bfast and step_beta (step_generic.cpp) */

template <bool PML, bool FU, bool CND, bool G2>
__device__ __forceinline__ void bfast_point(const curl_desc &D, int i1, int i2, int i3) {
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  real *__restrict__ f = D.f;
  real *__restrict__ F = D.F;
  const real *__restrict__ g1 = D.g1;
  const real *__restrict__ g2 = D.g2;
  const ptrdiff_t s1 = D.s1, s2 = D.s2;
  const real k1 = D.k1, k2 = D.k2;
  const real F_prev = F[i];
  if (G2)
    F[i] = (k1 * (g1[i + s1] + g1[i]) - k2 * (g2[i + s2] + g2[i])) - F[i];
  else if (!PML && !FU && !CND) // as step_bfast, which omits "- F[i]" in this case only
    F[i] = k1 * (g1[i + s1] + g1[i]);
  else
    F[i] = k1 * (g1[i + s1] + g1[i]) - F[i];
  if (!PML) {
    if (!FU) {
      if (CND)
        f[i] += (F[i] - F_prev) * D.cndinv[i];
      else
        f[i] += (F[i] - F_prev);
    }
    else {
      const int ku = kindex(D.ku, i1, i2, i3);
      real df;
      if (CND)
        D.fu[i] += (df = (F[i] - F_prev) * D.cndinv[i]);
      else
        D.fu[i] += (df = (F[i] - F_prev));
      f[i] += D.siginvu[ku] * df;
    }
  }
  else {
    const int k = kindex(D.k, i1, i2, i3);
    if (!FU) {
      if (CND) {
        real dfcnd = (F[i] - F_prev) * D.cndinv[i];
        D.fcnd[i] += dfcnd;
        f[i] += dfcnd * D.siginv[k];
      }
      else
        f[i] += (F[i] - F_prev) * D.siginv[k];
    }
    else {
      const int ku = kindex(D.ku, i1, i2, i3);
      real df;
      if (CND) {
        real dfcnd = (F[i] - F_prev) * D.cndinv[i];
        D.fcnd[i] += dfcnd;
        D.fu[i] += (df = dfcnd * D.siginv[k]);
      }
      else
        D.fu[i] += (df = (F[i] - F_prev) * D.siginv[k]);
      f[i] += D.siginvu[ku] * df;
    }
  }
}

// RDIV (the CURL_G2 bit): the coefficient is dtdx / (r_is2 + 2 * i2), as for the i*m/r terms
template <bool PML, bool FU, bool CND, bool RDIV>
__device__ __forceinline__ void beta_point(const curl_desc &D, int i1, int i2, int i3) {
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  real *__restrict__ f = D.f;
  const real *__restrict__ g = D.g1;
  const real betadt = RDIV ? D.dtdx / (D.r_is2 + 2 * ptrdiff_t(i2)) : D.dtdx;
  if (PML) {
    const int k = kindex(D.k, i1, i2, i3);
    if (FU) {
      const int ku = kindex(D.ku, i1, i2, i3);
      real df;
      if (CND) {
        real dfcnd = betadt * g[i] * D.cndinv[i];
        D.fcnd[i] += dfcnd;
        D.fu[i] += (df = dfcnd * D.siginv[k]);
      }
      else
        D.fu[i] += (df = betadt * g[i] * D.siginv[k]);
      f[i] += D.siginvu[ku] * df;
    }
    else {
      if (CND) {
        real dfcnd = betadt * g[i] * D.cndinv[i];
        D.fcnd[i] += dfcnd;
        f[i] += dfcnd * D.siginv[k];
      }
      else
        f[i] += betadt * g[i] * D.siginv[k];
    }
  }
  else {
    if (FU) {
      const int ku = kindex(D.ku, i1, i2, i3);
      real df;
      if (CND)
        D.fu[i] += (df = betadt * g[i] * D.cndinv[i]);
      else
        D.fu[i] += (df = betadt * g[i]);
      f[i] += D.siginvu[ku] * df;
    }
    else {
      if (CND)
        f[i] += betadt * g[i] * D.cndinv[i];
      else
        f[i] += betadt * g[i];
    }
  }
}

template <bool PML, bool FU, bool CND, bool G2>
__global__ void __launch_bounds__(TILE)
    bfast_kernel(const curl_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl_desc sh;
  const curl_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (bfast_point<PML, FU, CND, G2>(D, i1, i2, i3)))
}

template <bool PML, bool FU, bool CND, bool G2>
__global__ void __launch_bounds__(TILE)
    beta_kernel(const curl_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl_desc sh;
  const curl_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (beta_point<PML, FU, CND, G2>(D, i1, i2, i3)))
}

__global__ void __launch_bounds__(TILE)
    bfast_mixed_kernel(const curl_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl_desc sh;
  const curl_desc &D = shared_desc(descs, block_index, sh);
#define BFAST_POINTS(P, F, C, G) FOR_TILE_POINTS(D, (bfast_point<P, F, C, G>(D, i1, i2, i3)))
  DISPATCH_CURL(D.variant, BFAST_POINTS)
#undef BFAST_POINTS
}

__global__ void __launch_bounds__(TILE)
    beta_mixed_kernel(const curl_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ curl_desc sh;
  const curl_desc &D = shared_desc(descs, block_index, sh);
#define BETA_POINTS(P, F, C, G) FOR_TILE_POINTS(D, (beta_point<P, F, C, G>(D, i1, i2, i3)))
  DISPATCH_CURL(D.variant, BETA_POINTS)
#undef BETA_POINTS
}

void launch_bfast(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED) {
    LAUNCH_TILED(bfast_mixed_kernel, l, stream, curl_desc);
    return;
  }
#define LAUNCH_BFAST(P, F, C, G) LAUNCH_TILED((bfast_kernel<P, F, C, G>), l, stream, curl_desc)
  DISPATCH_CURL(l.variant, LAUNCH_BFAST)
#undef LAUNCH_BFAST
}

void launch_beta(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED) {
    LAUNCH_TILED(beta_mixed_kernel, l, stream, curl_desc);
    return;
  }
#define LAUNCH_BETA(P, F, C, G) LAUNCH_TILED((beta_kernel<P, F, C, G>), l, stream, curl_desc)
  DISPATCH_CURL(l.variant, LAUNCH_BETA)
#undef LAUNCH_BETA
}

/***************************************************************************************/
/* cylindrical coordinates (step_db.cpp) */

/* One column iz of f_rderiv_int, a running sum along r with the values of the host loop.  The
   sum and the previous fp value stay in registers, and fp is read RDERIV_BATCH rows ahead, since
   the columns are few (one thread each) and the sum is sequential: the loop is latency bound.
   The 1/r factors of a batch are computed once per block, in shared memory.  Blocks of
   RDERIV_BLOCK threads spread the columns over the multiprocessors. */
static const int RDERIV_BATCH = sizeof(real) == 4 ? 64 : 32;
__global__ void __launch_bounds__(RDERIV_BLOCK)
    rderiv_kernel(const rderiv_desc *__restrict__ items, const int *__restrict__ block_item) {
  const rderiv_desc &D = block_desc(items, block_item);
  const int iz = int(blockIdx.x - D.first) * RDERIV_BLOCK + int(threadIdx.x);
  const bool active = iz <= D.nz; // (all threads take part in the __syncthreads below)
  const int sr = D.nz + 1, nr = D.nr;
  const real ir0 = D.ir0;
  real *__restrict__ out = D.out;
  const real *__restrict__ fp = D.fp;
  real sum = 0, fp_prev = active ? fp[iz] : 0;
  if (active) out[iz] = 0;
  __shared__ real rinv[RDERIV_BATCH]; // 1/r of the rows of a batch, computed once per block
  for (int irb = 1; irb <= nr; irb += RDERIV_BATCH) {
    for (int k = threadIdx.x; k < RDERIV_BATCH; k += RDERIV_BLOCK)
      rinv[k] = 1.0 / ((irb + k + ir0) - 0.5);
    __syncthreads();
    real v[RDERIV_BATCH];
#pragma unroll
    for (int k = 0; k < RDERIV_BATCH; k++)
      if (active && irb + k <= nr) v[k] = fp[ptrdiff_t(irb + k) * sr + iz];
#pragma unroll
    for (int k = 0; k < RDERIV_BATCH; k++) {
      const int ir = irb + k;
      if (!active || ir > nr) break;
      sum = sum + rinv[k] * (v[k] * (ir + ir0) - fp_prev * ((ir - 1) + ir0));
      out[ptrdiff_t(ir) * sr + iz] = sum;
      fp_prev = v[k];
    }
    __syncthreads();
  }
}

void launch_rderiv(const item_batch &b, cudaStream_t stream) {
  if (b.nblocks)
    rderiv_kernel<<<b.nblocks, RDERIV_BLOCK, 0, stream>>>((const rderiv_desc *)b.items,
                                                          b.block_item);
}

__global__ void __launch_bounds__(BLOCK)
    cyl_r0_kernel(const cyl_r0_desc *__restrict__ items, const int *__restrict__ block_item) {
  const cyl_r0_desc &D = block_desc(items, block_item);
  const size_t t = ITEM_INDEX(D);
  if (t >= D.loop.count()) return;
  int i1, i2, i3;
  split_flat(D.loop, t, i1, i2, i3);
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  real *__restrict__ the_f = D.the_f;
  real fprev = the_f[i];
  real dfcnd;
  if (D.m_one)
    dfcnd = (D.sd * D.courant) * (D.fp[i] - D.fp[i - D.sd] - D.f_m_mult * D.fm[i]);
  else
    dfcnd = D.g[i] * (D.courant * 4);
  if (D.fcnd) {
    real fcnd_prev = D.fcnd[i];
    D.fcnd[i] = ((1 - D.dt2 * D.cnd[i]) * D.fcnd[i] + dfcnd) * D.cndinv[i];
    dfcnd = D.fcnd[i] - fcnd_prev;
  }
  else if (D.cnd) // conductivity without PML in this direction has no f_cond
    dfcnd = ((1 - D.dt2 * D.cnd[i]) * the_f[i] + dfcnd) * D.cndinv[i] - the_f[i];
  const int k = kindex(D.k, i1, i2, i3), ku = kindex(D.ku, i1, i2, i3);
  the_f[i] = ((D.kap ? D.kap[k] - D.sig[k] : 1) * the_f[i] + dfcnd) * (D.siginv ? D.siginv[k] : 1);
  if (D.fu)
    D.fu[i] = D.siginvu[ku] * ((D.kapu ? D.kapu[ku] - D.sigu[ku] : 1) * D.fu[i] + the_f[i] - fprev);
}

void launch_cyl_r0(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(cyl_r0_kernel, b, stream, cyl_r0_desc);
}

__global__ void __launch_bounds__(BLOCK)
    zero_rows_kernel(const zero_desc *__restrict__ items, const int *__restrict__ block_item) {
  const zero_desc &D = block_desc(items, block_item);
  const size_t j = ITEM_INDEX(D);
  if (j < D.n) D.p[j] = 0;
}

void launch_zero(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(zero_rows_kernel, b, stream, zero_desc);
}

/***************************************************************************************/
/* step_update_EDHB (step_generic.cpp), without chi2/chi3 */

/* OFFDIAG(u, g, sx) of step_generic.cpp.  In double precision this rounds like the macro.  In
   single precision the macro's 0.25 promotes the term (and the sum it is added to) to double;
   here it stays in single precision, which is much faster on most GPUs and differs from the CPU
   only in rounding (single-precision GPU steps do not match the CPU bitwise anyway). */
__device__ __forceinline__ real offdiag(const real *__restrict__ u, const real *__restrict__ g,
                                        ptrdiff_t i, ptrdiff_t sx, ptrdiff_t s) {
  return real(0.25) * ((g[i] + g[i - sx]) * u[i] + (g[i + s] + g[(i + s) - sx]) * u[i + s]);
}

// calc_nonlinear_u of step_generic.cpp
__device__ __forceinline__ real nonlinear_u(const real Dsqr, const real Di, const real chi1inv,
                                            const real chi2, const real chi3) {
  real c2 = Di * chi2 * (chi1inv * chi1inv);
  real c3 = Dsqr * chi3 * (chi1inv * chi1inv * chi1inv);
  return (1 + c2 + 2 * c3) / (1 + 2 * c2 + 3 * c3);
}

template <bool PML, int MODE, int NL>
__device__ __forceinline__ void edhb_point(const edhb_desc &D, int i1, int i2, int i3) {
  const int i = loop_index(D.loop, i1, i2, i3);
  real val;
  if (NL == 0) {
    if (MODE == EDHB_COPY)
      val = D.g[i];
    else if (MODE == EDHB_DIAG)
      val = D.g[i] * D.u[i];
    else if (MODE == EDHB_OFFDIAG1)
      val = D.g[i] * D.u[i] + offdiag(D.u1, D.g1, i, D.s1, D.s);
    else
      val = D.g[i] * D.u[i] + offdiag(D.u1, D.g1, i, D.s1, D.s) + offdiag(D.u2, D.g2, i, D.s2, D.s);
  }
  else { // the chi3 loops of step_update_EDHB
    const real gs = D.g[i], us = D.u[i];
    const int s = D.s, s1 = D.s1, s2 = D.s2;
    real nlu;
    if (NL == 1)
      nlu = nonlinear_u(gs * gs, gs, us, D.chi2[i], D.chi3[i]);
    else if (NL == 2) {
      const real *g1 = D.g1;
      real g1s = g1[i] + g1[i + s] + g1[i - s1] + g1[i + (s - s1)];
      nlu = nonlinear_u(gs * gs + 0.0625 * (g1s * g1s), gs, us, D.chi2[i], D.chi3[i]);
    }
    else {
      const real *g1 = D.g1, *g2 = D.g2;
      real g1s = g1[i] + g1[i + s] + g1[i - s1] + g1[i + (s - s1)];
      real g2s = g2[i] + g2[i + s] + g2[i - s2] + g2[i + (s - s2)];
      nlu = nonlinear_u(gs * gs + 0.0625 * (g1s * g1s + g2s * g2s), gs, us, D.chi2[i], D.chi3[i]);
    }
    if (MODE == EDHB_OFFDIAG1)
      val = (gs * us + offdiag(D.u1, D.g1, i, s1, s)) * nlu;
    else if (MODE == EDHB_OFFDIAG2)
      val = (gs * us + offdiag(D.u1, D.g1, i, s1, s) + offdiag(D.u2, D.g2, i, s2, s)) * nlu;
    else
      val = (gs * us) * nlu;
  }
  if (PML) {
    const int kw = kindex(D.kw, i1, i2, i3);
    const real fwprev = D.fw[i], kapwkw = D.kapw[kw], sigwkw = D.sigw[kw];
    D.fw[i] = val;
    D.f[i] += (kapwkw + sigwkw) * val - (kapwkw - sigwkw) * fwprev;
  }
  else
    D.f[i] = val;
}

#define DISPATCH_EDHB(variant, CALL)                                                               \
  switch (variant) {                                                                               \
    case EDHB_DIAG + EDHB_NL: CALL(false, EDHB_DIAG, 1); break;                                    \
    case EDHB_DIAG + 2 * EDHB_NL: CALL(false, EDHB_DIAG, 2); break;                                \
    case EDHB_DIAG + 3 * EDHB_NL: CALL(false, EDHB_DIAG, 3); break;                                \
    case EDHB_OFFDIAG1 + 2 * EDHB_NL: CALL(false, EDHB_OFFDIAG1, 2); break;                        \
    case EDHB_OFFDIAG2 + 3 * EDHB_NL: CALL(false, EDHB_OFFDIAG2, 3); break;                        \
    case EDHB_PML + EDHB_DIAG + EDHB_NL: CALL(true, EDHB_DIAG, 1); break;                          \
    case EDHB_PML + EDHB_DIAG + 2 * EDHB_NL: CALL(true, EDHB_DIAG, 2); break;                      \
    case EDHB_PML + EDHB_DIAG + 3 * EDHB_NL: CALL(true, EDHB_DIAG, 3); break;                      \
    case EDHB_PML + EDHB_OFFDIAG1 + 2 * EDHB_NL: CALL(true, EDHB_OFFDIAG1, 2); break;              \
    case EDHB_PML + EDHB_OFFDIAG2 + 3 * EDHB_NL: CALL(true, EDHB_OFFDIAG2, 3); break;              \
    case 0: CALL(false, 0, 0); break;                                                              \
    case 1: CALL(false, 1, 0); break;                                                              \
    case 2: CALL(false, 2, 0); break;                                                              \
    case 3: CALL(false, 3, 0); break;                                                              \
    case 4: CALL(true, 0, 0); break;                                                               \
    case 5: CALL(true, 1, 0); break;                                                               \
    case 6: CALL(true, 2, 0); break;                                                               \
    default: CALL(true, 3, 0); break;                                                              \
  }

template <bool PML, int MODE, int NL>
__global__ void __launch_bounds__(TILE)
    edhb_kernel(const edhb_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ edhb_desc sh;
  const edhb_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (edhb_point<PML, MODE, NL>(D, i1, i2, i3)))
}

__global__ void __launch_bounds__(TILE)
    edhb_mixed_kernel(const edhb_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ edhb_desc sh;
  const edhb_desc &D = shared_desc(descs, block_index, sh);
#define EDHB_POINTS(P, M, N) FOR_TILE_POINTS(D, (edhb_point<P, M, N>(D, i1, i2, i3)))
  DISPATCH_EDHB(D.variant, EDHB_POINTS)
#undef EDHB_POINTS
}

void launch_edhb(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED) {
    LAUNCH_TILED(edhb_mixed_kernel, l, stream, edhb_desc);
    return;
  }
#define LAUNCH_EDHB(P, M, N) LAUNCH_TILED((edhb_kernel<P, M, N>), l, stream, edhb_desc)
  DISPATCH_EDHB(l.variant, LAUNCH_EDHB)
#undef LAUNCH_EDHB
}

/***************************************************************************************/
/* polarizations: lorentzian_susceptibility::update_P and subtract_P (susceptibility.cpp) */

template <int MODE>
__device__ __forceinline__ void pol_point(const pol_desc &D, int i1, int i2, int i3) {
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  real *__restrict__ p = D.p;
  real *__restrict__ pp = D.pp;
  const real *__restrict__ w = D.w;
  const real *__restrict__ s = D.s;
  if (MODE == POL_ISO) {
    const real pcur = p[i];
    p[i] =
        D.gamma1inv * (pcur * D.two_minus_denom - D.gamma1 * pp[i] + D.omega0dtsqr * (s[i] * w[i]));
    pp[i] = pcur;
  }
  else if (s[i] != 0) { // as update_P: see the comment there
    const real pcur = p[i];
    if (MODE == POL_OFFDIAG1)
      p[i] = D.gamma1inv * (pcur * D.two_minus_denom - D.gamma1 * pp[i] +
                            D.omega0dtsqr * (s[i] * w[i] + offdiag(D.s1, D.w1, i, D.is1, D.is)));
    else
      p[i] = D.gamma1inv * (pcur * D.two_minus_denom - D.gamma1 * pp[i] +
                            D.omega0dtsqr * (s[i] * w[i] + offdiag(D.s1, D.w1, i, D.is1, D.is) +
                                             offdiag(D.s2, D.w2, i, D.is2, D.is)));
    pp[i] = pcur;
  }
}

#define DISPATCH_POL(variant, CALL)                                                                \
  switch (variant) {                                                                               \
    case POL_ISO: CALL(POL_ISO); break;                                                            \
    case POL_OFFDIAG1: CALL(POL_OFFDIAG1); break;                                                  \
    default: CALL(POL_OFFDIAG2); break;                                                            \
  }

template <int MODE>
__global__ void __launch_bounds__(TILE)
    pol_kernel(const pol_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ pol_desc sh;
  const pol_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (pol_point<MODE>(D, i1, i2, i3)))
}

__global__ void __launch_bounds__(TILE)
    pol_mixed_kernel(const pol_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ pol_desc sh;
  const pol_desc &D = shared_desc(descs, block_index, sh);
#define POL_POINTS(M) FOR_TILE_POINTS(D, (pol_point<M>(D, i1, i2, i3)))
  DISPATCH_POL(D.variant, POL_POINTS)
#undef POL_POINTS
}

void launch_pol(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED) {
    LAUNCH_TILED(pol_mixed_kernel, l, stream, pol_desc);
    return;
  }
#define LAUNCH_POL(M) LAUNCH_TILED(pol_kernel<M>, l, stream, pol_desc)
  DISPATCH_POL(l.variant, LAUNCH_POL)
#undef LAUNCH_POL
}

__global__ void __launch_bounds__(BLOCK)
    fmp_kernel(const fmp_desc *__restrict__ items, const int *__restrict__ block_item) {
  const fmp_desc &D = block_desc(items, block_item);
  const size_t i = ITEM_INDEX(D);
  if (i >= D.n) return;
  real v = D.d[i];
  for (int k = 0; k < D.np; k++)
    v = v - D.p[k][i];
  D.fmp[i] = v;
}

void launch_fmp(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(fmp_kernel, b, stream, fmp_desc);
}

/* gyrotropic_susceptibility::update_P (susceptibility.cpp), with its expressions and their
   order of evaluation.  The P arrays are not __restrict__: update_P reads and writes them in
   this order. */
#define OFFDIAGW(g, sx, s) (0.25 * (g[i] + g[i - sx] + g[i + s] + g[i + s - sx]))

template <int MODEL>
__device__ __forceinline__ void gyro_point(const gyro_desc &D, int i1, int i2, int i3) {
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  real *p0 = D.p0, *pp0 = D.pp0, *p1 = D.p1, *pp1 = D.pp1, *p2 = D.p2, *pp2 = D.pp2;
  const real *w0 = D.w0, *w1 = D.w1, *w2 = D.w2, *s = D.s;
  const ptrdiff_t is = D.is, is1 = D.is1, is2 = D.is2;
  real r0, r1, r2;
  if (MODEL == GYRO_LORENTZIAN) {
    const real diag = D.diag, gamma1 = D.gamma1, omega0dtsqr = D.omega0dtsqr, pt = D.pt;
    r0 = diag * p0[i] - gamma1 * pp0[i] + omega0dtsqr * s[i] * w0[i] - pt * D.g[0][1] * pp1[i] -
         pt * D.g[0][2] * pp2[i];
    r1 = diag * p1[i] - gamma1 * pp1[i] + (w1 ? omega0dtsqr * s[i] * OFFDIAGW(w1, is1, is) : 0) -
         pt * D.g[1][0] * pp0[i] - pt * D.g[1][2] * pp2[i];
    r2 = diag * p2[i] - gamma1 * pp2[i] + (w2 ? omega0dtsqr * s[i] * OFFDIAGW(w2, is2, is) : 0) -
         pt * D.g[2][1] * pp1[i] - pt * D.g[2][0] * pp0[i];
  }
  else {
    const real omega2pidt = D.omega2pidt, alpha = D.alpha, dt2pi = D.dt2pi, g2pidt = D.g2pidt;
    real q0, q1, q2;
    q0 = -omega2pidt * p0[i] + 0.5 * alpha * pp0[i] + dt2pi * s[i] * w0[i];
    q1 = -omega2pidt * p1[i] + 0.5 * alpha * pp1[i] +
         dt2pi * s[i] * (w1 ? OFFDIAGW(w1, is1, is) : 0);
    q2 = -omega2pidt * p2[i] + 0.5 * alpha * pp2[i] +
         dt2pi * s[i] * (w2 ? OFFDIAGW(w2, is2, is) : 0);
    r0 = 0.5 * pp0[i] - g2pidt * p0[i] + D.g[0][1] * q1 + D.g[0][2] * q2;
    r1 = 0.5 * pp1[i] - g2pidt * p1[i] + D.g[1][2] * q2 + D.g[1][0] * q0;
    r2 = 0.5 * pp2[i] - g2pidt * p2[i] + D.g[2][0] * q0 + D.g[2][1] * q1;
  }
  pp0[i] = p0[i];
  pp1[i] = p1[i];
  pp2[i] = p2[i];
  p0[i] = D.inv[0][0] * r0 + D.inv[0][1] * r1 + D.inv[0][2] * r2;
  p1[i] = D.inv[1][0] * r0 + D.inv[1][1] * r1 + D.inv[1][2] * r2;
  p2[i] = D.inv[2][0] * r0 + D.inv[2][1] * r1 + D.inv[2][2] * r2;
}
#undef OFFDIAGW

template <int MODEL>
__global__ void __launch_bounds__(TILE)
    gyro_kernel(const gyro_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ gyro_desc sh;
  const gyro_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (gyro_point<MODEL>(D, i1, i2, i3)))
}

__global__ void __launch_bounds__(TILE)
    gyro_mixed_kernel(const gyro_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ gyro_desc sh;
  const gyro_desc &D = shared_desc(descs, block_index, sh);
  if (D.variant == GYRO_LORENTZIAN)
    FOR_TILE_POINTS(D, (gyro_point<GYRO_LORENTZIAN>(D, i1, i2, i3)))
  else
    FOR_TILE_POINTS(D, (gyro_point<GYRO_SATURATED>(D, i1, i2, i3)))
}

void launch_gyro(const tiled_launch &l, cudaStream_t stream) {
  if (!l.nblocks) return;
  if (l.variant == VARIANT_MIXED)
    LAUNCH_TILED(gyro_mixed_kernel, l, stream, gyro_desc);
  else if (l.variant == GYRO_LORENTZIAN)
    LAUNCH_TILED(gyro_kernel<GYRO_LORENTZIAN>, l, stream, gyro_desc);
  else
    LAUNCH_TILED(gyro_kernel<GYRO_SATURATED>, l, stream, gyro_desc);
}

/* multilevel_susceptibility::update_P (multilevel-atom.cpp), with its expressions and their
   order of evaluation: first the populations at the centered points... */
__device__ __forceinline__ void mlevel_n_point(const mlevel_n_desc &D, int i1, int i2, int i3) {
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  const int L = D.L, T = D.T;
  real *N = D.N + i * L; // N at current point, to update

  // Ntmp = (I - Gamma * dt/2) * N
  real Ntmp[MLEVEL_MAX_LEVELS];
  for (int l1 = 0; l1 < L; ++l1) {
    Ntmp[l1] = 0;
    for (int l2 = 0; l2 < L; ++l2)
      Ntmp[l1] += D.A[l1 * L + l2] * N[l2];
  }

  // compute E*8 at point i
  real E8[MLEVEL_MAX_DOT][2] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
  for (int idot = 0; idot < D.ndot; ++idot) {
    const ptrdiff_t o1 = D.o1[idot], o2 = D.o2[idot];
    const real *w = D.w[idot][0], *wp = D.wp[idot][0];
    E8[idot][0] = w[i] + w[i + o1] + w[i + o2] + w[i + o1 + o2] + wp[i] + wp[i + o1] + wp[i + o2] +
                  wp[i + o1 + o2];
    if (D.w[idot][1]) {
      w = D.w[idot][1];
      wp = D.wp[idot][1];
      E8[idot][1] = w[i] + w[i + o1] + w[i + o2] + w[i + o1 + o2] + wp[i] + wp[i + o1] +
                    wp[i + o2] + wp[i + o1 + o2];
    }
    else
      E8[idot][1] = 0;
  }

  // Ntmp = Ntmp + alpha * E * dP
  for (int t = 0; t < T; ++t) {
    // compute 32 * E * dP and 64 * E * P at point i
    real EdP32 = 0;
    real EPave64 = 0;
    const real gperpdt = D.gperpdt[t];
    for (int idot = 0; idot < D.ndot; ++idot) {
      const ptrdiff_t o1 = D.o1[idot], o2 = D.o2[idot];
      const real *p = D.p[(idot * 2) * T + t], *pp = D.pp[(idot * 2) * T + t];
      real dP = p[i] + p[i + o1] + p[i + o2] + p[i + o1 + o2] -
                (pp[i] + pp[i + o1] + pp[i + o2] + pp[i + o1 + o2]);
      real Pave2 = p[i] + p[i + o1] + p[i + o2] + p[i + o1 + o2] +
                   (pp[i] + pp[i + o1] + pp[i + o2] + pp[i + o1 + o2]);
      EdP32 += dP * E8[idot][0];
      EPave64 += Pave2 * E8[idot][0];
      if (D.p[(idot * 2 + 1) * T + t]) {
        p = D.p[(idot * 2 + 1) * T + t];
        pp = D.pp[(idot * 2 + 1) * T + t];
        dP = p[i] + p[i + o1] + p[i + o2] + p[i + o1 + o2] -
             (pp[i] + pp[i + o1] + pp[i + o2] + pp[i + o1 + o2]);
        Pave2 = p[i] + p[i + o1] + p[i + o2] + p[i + o1 + o2] +
                (pp[i] + pp[i + o1] + pp[i + o2] + pp[i + o1 + o2]);
        EdP32 += dP * E8[idot][1];
        EPave64 += Pave2 * E8[idot][1];
      }
    }
    EdP32 *= 0.03125;    /* divide by 32 */
    EPave64 *= 0.015625; /* divide by 64 (extra factor of 1/2 is from P_current + P_previous) */
    for (int l = 0; l < L; ++l)
      Ntmp[l] += D.alpha[l * T + t] * EdP32 + D.alpha[l * T + t] * gperpdt * EPave64;
  }

  // N = GammaInv * Ntmp
  for (int l1 = 0; l1 < L; ++l1) {
    real n = 0;
    for (int l2 = 0; l2 < L; ++l2)
      n += D.GammaInv[l1 * L + l2] * Ntmp[l2];
    N[l1] = n;
  }
}

__global__ void __launch_bounds__(TILE)
    mlevel_n_kernel(const mlevel_n_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ mlevel_n_desc sh;
  const mlevel_n_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (mlevel_n_point(D, i1, i2, i3)))
}

void launch_mlevel_n(const tiled_launch &l, cudaStream_t stream) {
  if (l.nblocks) LAUNCH_TILED(mlevel_n_kernel, l, stream, mlevel_n_desc);
}

// ... then each P as a damped harmonic oscillator
__device__ __forceinline__ void mlevel_p_point(const mlevel_p_desc &D, int i1, int i2, int i3) {
  const ptrdiff_t i = loop_index(D.loop, i1, i2, i3);
  real *__restrict__ p = D.p;
  real *__restrict__ pp = D.pp;
  const ptrdiff_t o1 = D.o1, o2 = D.o2;
  const int lp = D.lp, lm = D.lm;
  real pcur = p[i];
  const real *Ni = D.N + i * D.L;
  // dNi is population inversion for this transition
  real dNi = 0.25 * (Ni[lp] + Ni[lp + o1] + Ni[lp + o2] + Ni[lp + o1 + o2] - Ni[lm] - Ni[lm + o1] -
                     Ni[lm + o2] - Ni[lm + o1 + o2]);
  p[i] = D.gamma1inv * (pcur * D.two_minus_omega0dtsqr - D.gamma1 * pp[i] -
                        D.dtsqr * (D.st * D.s[i] * D.w[i]) * dNi);
  pp[i] = pcur;
}

__global__ void __launch_bounds__(TILE)
    mlevel_p_kernel(const mlevel_p_desc *__restrict__ descs, const int *__restrict__ block_index) {
  __shared__ mlevel_p_desc sh;
  const mlevel_p_desc &D = shared_desc(descs, block_index, sh);
  FOR_TILE_POINTS(D, (mlevel_p_point(D, i1, i2, i3)))
}

void launch_mlevel_p(const tiled_launch &l, cudaStream_t stream) {
  if (l.nblocks) LAUNCH_TILED(mlevel_p_kernel, l, stream, mlevel_p_desc);
}

/***************************************************************************************/
/* sources (fields_chunk::step_source and the integrated-source loop of update_eh) */

__global__ void __launch_bounds__(BLOCK)
    source_current_kernel(const source_points p, const double *scalars, double dt) {
  const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (t >= p.n) return;
  const ptrdiff_t i = p.idx[t];
  const source_group &G0 = p.groups[p.grp[p.start[t]]]; // the same arrays for all contributions
  real re = G0.re[i], im = G0.im ? G0.im[i] : 0;
  for (size_t k = p.start[t]; k < p.start[t + 1]; k++) {
    const source_group &G = p.groups[p.grp[k]];
    const double ar = p.amp[2 * k], ai = p.amp[2 * k + 1];
    const double cr = scalars[2 * G.slot], ci = scalars[2 * G.slot + 1];
    // A = sv.current(j) * dt [* cndinv[i]], evaluated as std::complex<double> does
    double Ar = (ar * cr - ai * ci) * dt, Ai = (ar * ci + ai * cr) * dt;
    if (G.cndinv) {
      const double c = double(G.cndinv[i]);
      Ar = Ar * c;
      Ai = Ai * c;
    }
    re = re - Ar;
    im = im - Ai;
  }
  G0.re[i] = re;
  if (G0.im) G0.im[i] = im;
}

__global__ void __launch_bounds__(BLOCK)
    source_dipole_kernel(const source_points p, const double *scalars) {
  const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (t >= p.n) return;
  const ptrdiff_t i = p.idx[t];
  const source_group &G0 = p.groups[p.grp[p.start[t]]];
  real re = G0.re[i], im = G0.im ? G0.im[i] : 0;
  for (size_t k = p.start[t]; k < p.start[t + 1]; k++) {
    const source_group &G = p.groups[p.grp[k]];
    const double ar = p.amp[2 * k], ai = p.amp[2 * k + 1];
    const double cr = scalars[2 * G.slot], ci = scalars[2 * G.slot + 1];
    re = re - (ar * cr - ai * ci);
    im = im - (ar * ci + ai * cr);
  }
  G0.re[i] = re;
  if (G0.im) G0.im[i] = im;
}

void launch_source_current(const source_points &p, const double *scalars, double dt,
                           cudaStream_t stream) {
  if (p.n) source_current_kernel<<<blocks_for(p.n), BLOCK, 0, stream>>>(p, scalars, dt);
}

void launch_source_dipole(const source_points &p, const double *scalars, cudaStream_t stream) {
  if (p.n) source_dipole_kernel<<<blocks_for(p.n), BLOCK, 0, stream>>>(p, scalars);
}

/***************************************************************************************/
/* boundaries (fields::step_boundaries, fields::process_incoming_chunk_data) */

__global__ void __launch_bounds__(BLOCK) zero_kernel(real *const *p, size_t n) {
  const size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (j < n) *p[j] = 0.0;
}

__global__ void __launch_bounds__(BLOCK) gather_out_kernel(real *const *p, size_t n, real *buf) {
  const size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (j < n) buf[j] = *p[j];
}

__global__ void __launch_bounds__(BLOCK)
    scatter_kernel(const boundary_scatter s, const real *__restrict__ buf) {
  const size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (j >= s.n) return;
  const size_t k = s.src[j];
  switch (s.mode[j]) {
    case WRITE_COPY: *s.dst[j] = buf[k]; break;
    case WRITE_NEGATE: *s.dst[j] = -buf[k]; break;
    case WRITE_PHASE_RE: // std::complex<real> product phase * (buf[k], buf[k + 1])
      *s.dst[j] = s.phase[2 * j] * buf[k] - s.phase[2 * j + 1] * buf[k + 1];
      break;
    default: *s.dst[j] = s.phase[2 * j] * buf[k + 1] + s.phase[2 * j + 1] * buf[k]; break;
  }
}

__global__ void __launch_bounds__(BLOCK)
    copy_segments_kernel(const copy_segment *__restrict__ items,
                         const int *__restrict__ block_item) {
  const copy_segment &S = block_desc(items, block_item);
  const size_t j = ITEM_INDEX(S);
  if (j >= S.n) return;
  real *d = S.dst + S.dst_off[j];
  if (S.mode == WRITE_CONST) {
    *d = S.value;
    return;
  }
  const unsigned o = S.src_off[j];
  const real v = S.src[o];
  switch (S.mode) { // as copy_points_kernel
    case WRITE_COPY: *d = v; break;
    case WRITE_NEGATE: *d = -v; break;
    case WRITE_PHASE_RE: *d = S.phase[2 * j] * v - S.phase[2 * j + 1] * S.src_im[o]; break;
    default: *d = S.phase[2 * j] * S.src_im[o] + S.phase[2 * j + 1] * v; break;
  }
}

void launch_copy_segments(const item_batch &b, cudaStream_t stream) {
  LAUNCH_ITEMS(copy_segments_kernel, b, stream, copy_segment);
}

void launch_boundary_gather(const boundary_gather &g, cudaStream_t stream) {
  if (g.nzero) zero_kernel<<<blocks_for(g.nzero), BLOCK, 0, stream>>>(g.zero, g.nzero);
  if (g.nout) gather_out_kernel<<<blocks_for(g.nout), BLOCK, 0, stream>>>(g.out, g.nout, g.obuf);
}

void launch_boundary_scatter(const boundary_scatter &s, const real *buf, cudaStream_t stream) {
  if (s.n) scatter_kernel<<<blocks_for(s.n), BLOCK, 0, stream>>>(s, buf);
}

/***************************************************************************************/
/* DFT (dft_chunk::update_dft) */

// the value that update_dft multiplies by the phases, at point p of descriptor D
__device__ __forceinline__ void dft_value(const dft_desc &D, size_t p, realnum &fr, realnum &fi) {
  int i1, i2, i3;
  split_flat(D.loop, p, i1, i2, i3);
  const ptrdiff_t idx = loop_index(D.loop, i1, i2, i3);
  const double w = D.w ? D.w[p] : 1.0;
  const ptrdiff_t a1 = D.avg1, a2 = D.avg2;
  // the field values widened to realnum: the DFT is accumulated in the precision of the build
  const real *__restrict__ fr_ = D.f_re;
  const real *__restrict__ fi_ = D.f_im;
  auto FR = [&](ptrdiff_t k) { return realnum(fr_[k]); };
  auto FI = [&](ptrdiff_t k) { return realnum(fi_[k]); };
  fi = 0;
  if (a2) {
    fr = (w * 0.25) * (FR(idx) + FR(idx + a1) + FR(idx + a2) + FR(idx + (a1 + a2)));
    if (fi_) fi = (w * 0.25) * (FI(idx) + FI(idx + a1) + FI(idx + a2) + FI(idx + (a1 + a2)));
  }
  else if (a1) {
    fr = (w * 0.5) * (FR(idx) + FR(idx + a1));
    if (fi_) fi = (w * 0.5) * (FI(idx) + FI(idx + a1));
  }
  else {
    fr = w * FR(idx);
    if (fi_) fi = w * FI(idx);
  }
}

__global__ void __launch_bounds__(BLOCK) dft_kernel(const dft_desc *descs, int n, size_t total) {
  const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (t >= total) return;
  const dft_desc &D = find_desc(descs, n, t);
  const size_t p = t - D.off; // IVEC_LOOP_COUNTER
  realnum fr, fi;
  dft_value(D, p, fr, fi);
  realnum *__restrict__ dft = D.dft + 2 * p;
  const size_t stride = 2 * D.N;
  const realnum *__restrict__ ph = D.phase;
  if (D.f_im)
    for (int i = 0; i < D.Nomega; ++i, dft += stride) {
      const realnum pr = ph[2 * i], pi = ph[2 * i + 1];
      dft[0] += pr * fr - pi * fi;
      dft[1] += pr * fi + pi * fr;
    }
  else
    for (int i = 0; i < D.Nomega; ++i, dft += stride) {
      dft[0] += fr * ph[2 * i];
      dft[1] += fr * ph[2 * i + 1];
    }
}

void launch_dft(const dft_desc *d_descs, int n, size_t total, cudaStream_t stream) {
  if (n && total) dft_kernel<<<blocks_for(total), BLOCK, 0, stream>>>(d_descs, n, total);
}

__global__ void __launch_bounds__(BLOCK)
    dft_sample_kernel(const dft_desc *descs, int n, size_t total, int stride, realnum *samples,
                      const realnum *phases, realnum *phase_copy, size_t nphases) {
  const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (blockIdx.x == 0)
    for (size_t j = threadIdx.x; j < nphases; j += blockDim.x)
      phase_copy[j] = phases[j];
  if (t >= total) return;
  const dft_desc &D = find_desc(descs, n, t);
  realnum fr, fi;
  dft_value(D, t - D.off, fr, fi);
  samples[stride * t] = fr;
  if (stride == 2) samples[2 * t + 1] = fi;
}

void launch_dft_sample(const dft_desc *d_descs, int n, size_t total, int stride, realnum *samples,
                       const realnum *phases, realnum *phase_copy, size_t nphases,
                       cudaStream_t stream) {
  if (n && total)
    dft_sample_kernel<<<blocks_for(total), BLOCK, 0, stream>>>(d_descs, n, total, stride, samples,
                                                               phases, phase_copy, nphases);
}

// the samples of each accumulator stay in registers; each accumulator is read and written once
__global__ void __launch_bounds__(BLOCK)
    dft_accumulate_kernel(const dft_desc *descs, int n, size_t total, int stride,
                          const realnum *__restrict__ samples, int nsamples,
                          const realnum *__restrict__ phase_history, size_t nphases) {
  const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (t >= total) return;
  const dft_desc &D = find_desc(descs, n, t);
  const size_t p = t - D.off;
  realnum fr[DFT_BATCH], fi[DFT_BATCH];
#pragma unroll
  for (int k = 0; k < DFT_BATCH; k++)
    if (k < nsamples) {
      fr[k] = samples[stride * (k * total + t)];
      fi[k] = stride == 2 ? samples[2 * (k * total + t) + 1] : realnum(0);
    }
  realnum *__restrict__ dft = D.dft + 2 * p;
  const size_t s = 2 * D.N;
  const realnum *__restrict__ ph = phase_history + D.phase_off;
  if (D.f_im)
    for (int i = 0; i < D.Nomega; ++i, dft += s) {
      realnum re = dft[0], im = dft[1];
#pragma unroll
      for (int k = 0; k < DFT_BATCH; k++)
        if (k < nsamples) {
          const realnum pr = ph[k * nphases + 2 * i], pi = ph[k * nphases + 2 * i + 1];
          re += pr * fr[k] - pi * fi[k];
          im += pr * fi[k] + pi * fr[k];
        }
      dft[0] = re;
      dft[1] = im;
    }
  else
    for (int i = 0; i < D.Nomega; ++i, dft += s) {
      realnum re = dft[0], im = dft[1];
#pragma unroll
      for (int k = 0; k < DFT_BATCH; k++)
        if (k < nsamples) {
          re += fr[k] * ph[k * nphases + 2 * i];
          im += fr[k] * ph[k * nphases + 2 * i + 1];
        }
      dft[0] = re;
      dft[1] = im;
    }
}

void launch_dft_accumulate(const dft_desc *d_descs, int n, size_t total, int stride,
                           const realnum *samples, int nsamples, const realnum *phase_history,
                           size_t nphases, cudaStream_t stream) {
  if (n && total && nsamples)
    dft_accumulate_kernel<<<blocks_for(total), BLOCK, 0, stream>>>(
        d_descs, n, total, stride, samples, nsamples, phase_history, nphases);
}

__global__ void __launch_bounds__(BLOCK)
    dft_transpose_kernel(const realnum *src, realnum *dst, size_t N, int Nomega,
                         bool to_freq_major) {
  const size_t e = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (e >= N * Nomega) return;
  size_t out;
  if (to_freq_major) {
    const size_t p = e / Nomega, i = e % Nomega;
    out = i * N + p;
  }
  else {
    const size_t i = e / N, p = e % N;
    out = p * Nomega + i;
  }
  dst[2 * out] = src[2 * e];
  dst[2 * out + 1] = src[2 * e + 1];
}

void dft_transpose(const realnum *src, realnum *dst, size_t N, int Nomega, bool to_freq_major,
                   cudaStream_t stream) {
  const size_t total = N * Nomega;
  if (total)
    dft_transpose_kernel<<<blocks_for(total), BLOCK, 0, stream>>>(src, dst, N, Nomega,
                                                                  to_freq_major);
}

#ifdef MEEP_CUDA_SINGLE
template <typename S, typename D>
__global__ void __launch_bounds__(BLOCK) convert_kernel(const S *src, D *dst, size_t n) {
  for (size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x; j < n;
       j += size_t(gridDim.x) * blockDim.x)
    dst[j] = D(src[j]);
}

template <typename S, typename D>
static void convert(const S *src, D *dst, size_t n, cudaStream_t stream) {
  if (!n) return;
  const unsigned nb = blocks_for(n) < 65536 ? blocks_for(n) : 65536;
  convert_kernel<<<nb, BLOCK, 0, stream>>>(src, dst, n);
}

void launch_convert(const realnum *src, real *dst, size_t n, cudaStream_t stream) {
  convert(src, dst, n, stream);
}
void launch_convert(const real *src, realnum *dst, size_t n, cudaStream_t stream) {
  convert(src, dst, n, stream);
}
#endif

/***************************************************************************************/
/* probes and the finite check */

__global__ void __launch_bounds__(BLOCK)
    gather_points_kernel(const real *const *re, const real *const *im, const ptrdiff_t *idx,
                         size_t n, double *out) {
  const size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (j >= n) return;
  out[2 * j] = re[j][idx[j]];
  out[2 * j + 1] = im[j] ? double(im[j][idx[j]]) : 0.0;
}

void launch_gather_points(const real *const *re, const real *const *im, const ptrdiff_t *idx,
                          size_t n, double *out, cudaStream_t stream) {
  if (n) gather_points_kernel<<<blocks_for(n), BLOCK, 0, stream>>>(re, im, idx, n, out);
}

__global__ void __launch_bounds__(BLOCK) probes_kernel(const probe_terms P, double *out) {
  const int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= P.nprobes) return;
  double vr = 0, vi = 0; // std::complex<double> value
  for (size_t t = P.start[p]; t < P.start[p + 1]; t++) {
    double fr = 0, fi = 0;
    if (P.idx[t] >= 0) {
      fr = P.re[t][P.idx[t]];
      if (P.im[t]) fi = P.im[t][P.idx[t]];
    }
    const double pr = P.phase[2 * t], pi = P.phase[2 * t + 1], w = P.w[t];
    // value += w * (phase * field)
    const double xr = pr * fr - pi * fi, xi = pr * fi + pi * fr;
    vr = vr + w * xr;
    vi = vi + w * xi;
  }
  out[2 * p] = vr;
  out[2 * p + 1] = vi;
}

void launch_probes(const probe_terms &p, double *out, cudaStream_t stream) {
  if (p.nprobes) probes_kernel<<<blocks_for(size_t(p.nprobes)), BLOCK, 0, stream>>>(p, out);
}

__global__ void __launch_bounds__(BLOCK)
    finite_kernel(const zero_desc *__restrict__ items, const int *__restrict__ block_item,
                  int *flag) {
  const zero_desc &D = block_desc(items, block_item);
  const size_t j = ITEM_INDEX(D);
  const bool bad = j < D.n && !isfinite(D.p[j]);
  if (__syncthreads_or(bad) && threadIdx.x == 0) *flag = 1;
}

void launch_finite_check(const item_batch &b, int *flag, cudaStream_t stream) {
  LAUNCH_ITEMS(finite_kernel, b, stream, zero_desc, flag);
}

} // namespace MEEP_CUDA_NAMESPACE
} // namespace meep
