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

/* NCCL communicators of the CUDA backend, shared by every backend of a process (configure
   --with-nccl).  This header is plain C++, for cuda_transport.cpp, which is compiled with the
   MPI compiler. */

#ifndef MEEP_CUDA_TRANSPORT_H
#define MEEP_CUDA_TRANSPORT_H

#include "config.h"

#ifdef HAVE_NCCL
#include <cuda_runtime.h>
#include <nccl.h>

namespace meep {
namespace cuda {

// a communicator between the GPUs of a group of processes, owned by the process
struct nccl_link {
  ncclComm_t comm;
  /* Each group of NCCL calls, of any backend, waits for this event and records it again
     (cuda_boundaries.cu), so that the groups run in the order in which they were issued on
     every process, also when two simulations are stepped alternately. */
  cudaEvent_t order;
};

/* Collective over the processes of the current communicator (count_processors()), each with
   the GPU of the given UUID (16 bytes), which must be the current device: the NCCL communicator
   of this group of processes and GPUs, or NULL if processes share a GPU.  It is created at the
   first call and reused by later calls with the same processes and GPUs, for the life of the
   process: creating a communicator takes tens of milliseconds, its first messages set up
   connections, and destroying it takes about half a second, which made a run of many short
   simulations (the chunk balancer, adjoint optimizations) slow.  All processes take the same
   decision to create or reuse.  The communicators are destroyed at the start of MPI_Finalize,
   while every process is still running and before the CUDA runtime shuts down; a process that
   never finalizes MPI releases them when it exits. */
nccl_link *shared_nccl_link(const char uuid[16]);

} // namespace cuda
} // namespace meep

#endif // HAVE_NCCL
#endif // MEEP_CUDA_TRANSPORT_H
