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

/* NCCL communicators of the CUDA backend, created once per process for each group of processes
   and GPUs (see cuda_transport.hpp).  Compiled with the MPI compiler, for the finalization hook. */

#include "cuda_transport.hpp"

#ifdef HAVE_NCCL
#include <mpi.h>
#include <string.h>

#include <vector>

#include "meep.hpp"

namespace meep {
namespace cuda {

namespace {

struct link_entry {
  // for each process of the group, in rank order: the UUID of its GPU and its global rank
  std::vector<char> key;
  nccl_link link;
};

// in the order of creation, which is the same on every process of each communicator
std::vector<link_entry *> &links() {
  static std::vector<link_entry *> v;
  return v;
}

void nccl_ok(ncclResult_t r, const char *what) {
  if (r != ncclSuccess) meep::abort("NCCL error in %s: %s", what, ncclGetErrorString(r));
}

void cuda_ok(cudaError_t r, const char *what) {
  if (r != cudaSuccess) meep::abort("CUDA error in %s: %s", what, cudaGetErrorString(r));
}

/* The delete function of an attribute of MPI_COMM_SELF, which MPI_Finalize calls first: every
   process destroys its communicators in the order of their creation, which matches the order
   on the other processes of each communicator (destroying a communicator waits for its other
   processes). */
int release_links(MPI_Comm, int, void *, void *) {
  for (link_entry *e : links()) {
    ncclCommDestroy(e->link.comm);
    (void)cudaEventDestroy(e->link.order);
    delete e;
  }
  links().clear();
  return MPI_SUCCESS;
}

void release_at_finalize() {
  static bool registered = false;
  if (registered) return;
  registered = true;
  int keyval;
  MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, release_links, &keyval, NULL);
  MPI_Comm_set_attr(MPI_COMM_SELF, keyval, NULL);
}

} // namespace

nccl_link *shared_nccl_link(const char uuid[16]) {
  const int n = count_processors();
  const size_t rec = 16 + sizeof(int);
  std::vector<char> key(rec * size_t(n));
  const int global = my_global_rank();
  memcpy(&key[rec * size_t(my_rank())], uuid, 16);
  memcpy(&key[rec * size_t(my_rank()) + 16], &global, sizeof(int));
  for (int r = 0; r < n; r++)
    broadcast(r, &key[rec * size_t(r)], int(rec));
  // NCCL needs a GPU of its own for each process
  for (int a = 0; a < n; a++)
    for (int b = a + 1; b < n; b++)
      if (!memcmp(&key[rec * size_t(a)], &key[rec * size_t(b)], 16)) return NULL;

  std::vector<link_entry *> &v = links();
  size_t found = v.size();
  for (size_t k = 0; k < v.size(); k++)
    if (v[k]->key == key) found = k;
  // reuse only if every process has the communicator (they always do, unless one failed)
  if (and_to_all(found < v.size())) return &v[found]->link;
  if (found < v.size()) { // this process alone has it: drop it, without waiting for the others
    ncclCommAbort(v[found]->link.comm);
    (void)cudaEventDestroy(v[found]->link.order);
    delete v[found];
    v.erase(v.begin() + found);
  }

  link_entry *e = new link_entry;
  e->key = key;
  ncclUniqueId id;
  if (my_rank() == 0) nccl_ok(ncclGetUniqueId(&id), "ncclGetUniqueId");
  broadcast(0, reinterpret_cast<char *>(&id), int(sizeof(id)));
  nccl_ok(ncclCommInitRank(&e->link.comm, n, id, my_rank()), "ncclCommInitRank");
  cuda_ok(cudaEventCreateWithFlags(&e->link.order, cudaEventDisableTiming), "cudaEventCreate");
  release_at_finalize();
  v.push_back(e);
  if (verbosity > 1) master_printf("cuda backend: an NCCL communicator for %d processes\n", n);
  return &e->link;
}

} // namespace cuda
} // namespace meep

#endif // HAVE_NCCL
