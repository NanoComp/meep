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

/* The GPU runtime of the backend.  The backend is written against the CUDA runtime API and
   NCCL.  The HIP build (configure --with-hip, ../hip, MEEP_GPU_HIP) compiles the same sources with
   hipcc for AMD GPUs: the names below map the CUDA runtime API onto HIP's, and RCCL replaces NCCL
   with the same API.  A CUDA name that the backend starts to use must be added here.  (HIP can also
   target NVIDIA GPUs, through CUDA, which tests the HIP build on them.) */

#ifndef MEEP_CUDA_HIP_H
#define MEEP_CUDA_HIP_H

#include "config.h"

#ifdef MEEP_GPU_HIP

#ifdef __HIPCC__
#include <hip/hip_runtime.h>
#else
#include <hip/hip_runtime_api.h> // cuda_transport.cpp, built with the C++ compiler
#endif
#ifdef HAVE_NCCL
#ifdef __HIP_PLATFORM_AMD__
#include <rccl/rccl.h>
#else
#include <nccl.h>
#endif
#endif

#define cudaDeviceProp hipDeviceProp_t
#define cudaError_t hipError_t
#define cudaEvent_t hipEvent_t
#define cudaStream_t hipStream_t
#define cudaSuccess hipSuccess
#define cudaEventCreate hipEventCreate
#define cudaEventCreateWithFlags hipEventCreateWithFlags
#define cudaEventDestroy hipEventDestroy
#define cudaEventRecord hipEventRecord
#define cudaEventSynchronize hipEventSynchronize
#define cudaFree hipFree
#define cudaFreeHost hipHostFree
#define cudaGetDeviceCount hipGetDeviceCount
#undef cudaGetDeviceProperties // a macro in the CUDA headers that HIP's NVIDIA headers include
#define cudaGetDeviceProperties hipGetDeviceProperties
#define cudaGetErrorString hipGetErrorString
#define cudaGetLastError hipGetLastError
#define cudaMalloc hipMalloc
#define cudaMallocHost hipHostMalloc
#define cudaMemcpy hipMemcpy
#define cudaMemcpyAsync hipMemcpyAsync
#define cudaMemsetAsync hipMemsetAsync
#define cudaSetDevice hipSetDevice
#define cudaStreamCreate hipStreamCreate
#define cudaStreamDestroy hipStreamDestroy
#define cudaStreamSynchronize hipStreamSynchronize
#define cudaStreamWaitEvent hipStreamWaitEvent
#ifdef __HIP_PLATFORM_AMD__ // (HIP's NVIDIA headers define these as the CUDA names)
#define cudaEventDisableTiming hipEventDisableTiming
#define cudaMemcpyDeviceToDevice hipMemcpyDeviceToDevice
#define cudaMemcpyDeviceToHost hipMemcpyDeviceToHost
#define cudaMemcpyHostToDevice hipMemcpyHostToDevice
#endif

#else // CUDA

#include <cuda_runtime.h>
#ifdef HAVE_NCCL
#include <nccl.h>
#endif

#endif

#endif // MEEP_CUDA_HIP_H
