# The GPU backend (configure --with-cuda, or --with-hip): a libtool convenience library linked
# into libmeep.

noinst_LTLIBRARIES = libmeepcuda.la
CXXLD = $(CXX)
libmeepcuda_la_SOURCES = cuda_backend.cu cuda_chunk.cu cuda_sources.cu cuda_boundaries.cu \
	cuda_dft.cu cuda_kernels.cu cuda_pols.cu cuda_transport.cpp cuda_backend.hpp cuda_kernels.hpp \
	cuda_transport.hpp cuda_hip.hpp $(SINGLE_SOURCES)
# cuda_transport.cpp is plain C++, built with the (MPI) C++ compiler
AM_CPPFLAGS = -I$(top_builddir) -I$(top_srcdir)/src -I$(top_builddir)/src $(CUDA_CPPFLAGS)
# the "cuda-single" backend: the same device sources again, with single-precision device storage
# (see cuda_kernels.hpp; the files are empty in a single-precision build)
SINGLE_SOURCES = cuda_single_backend.cu cuda_single_chunk.cu cuda_single_sources.cu \
	cuda_single_boundaries.cu cuda_single_dft.cu cuda_single_kernels.cu cuda_single_pols.cu
libmeepcuda_la_LINK = $(LIBTOOL) $(AM_V_lt) --tag=CXX $(AM_LIBTOOLFLAGS) $(LIBTOOLFLAGS) \
	--mode=link $(CXXLD) $(AM_CXXFLAGS) $(CXXFLAGS) $(AM_LDFLAGS) $(LDFLAGS) -o $@

SUFFIXES = .cu
# NVCC_FMAD=false: no contraction into fused multiply-adds, so that the kernels round like the
# host code they mirror and GPU steps equal CPU steps bitwise.  "make NVCC_FMAD=true" builds
# faster kernels whose results differ from the CPU in the last bits.
NVCC_FMAD = false
# --threads 0: compile the GPU code of the architectures in parallel
NVCCFLAGS = -O3 -std=c++17 $(NVCC_GENCODE) --threads 0 -ccbin $(NVCC_CCBIN) --expt-relaxed-constexpr \
	-fmad=$(NVCC_FMAD) -Xcompiler=-Wall
NVCC_V = $(NVCC_V_@AM_V@)
NVCC_V_ = $(NVCC_V_@AM_DEFAULT_V@)
NVCC_V_0 = @echo "  NVCC    " $@;
if HIP_AMD
# HIP for AMD GPUs: hipcc is clang.  HIP_FP_CONTRACT=off: no fused multiply-adds, as NVCC_FMAD=false.
HIP_FP_CONTRACT = off
GPU_COMPILE = $(HIPCC) -x hip -O3 -std=c++17 $(HIP_OFFLOAD) -ffp-contract=$(HIP_FP_CONTRACT) -Wall
else
GPU_COMPILE = $(srcdir)/nvcc-libtool $(NVCC) $(NVCCFLAGS)
endif

.cu.lo:
	$(NVCC_V)$(LIBTOOL) --silent --tag=CXX --mode=compile $(GPU_COMPILE) \
	  $(DEFS) -I$(top_builddir) -I$(top_srcdir)/src -I$(top_builddir)/src \
	  $(CUDA_CPPFLAGS) $(CPPFLAGS) -c -o $@ $<

# the .cu rule records no header dependencies: rebuild every object when a header changes, or
# when configure changes config.h (for example --with-nccl, which the objects test with #ifdef)
$(libmeepcuda_la_OBJECTS): cuda_backend.hpp cuda_kernels.hpp cuda_transport.hpp cuda_hip.hpp \
	$(top_srcdir)/src/meep.hpp $(top_srcdir)/src/meep/vec.hpp $(top_srcdir)/src/meep/mympi.hpp \
	$(top_srcdir)/src/meep/backend.hpp $(top_srcdir)/src/meep_internals.hpp \
	$(top_builddir)/config.h $(top_builddir)/src/meep/meep-config.h
# each cuda_single_X object includes cuda_X.cu
cuda_single_backend.lo: cuda_backend.cu
cuda_single_chunk.lo: cuda_chunk.cu
cuda_single_sources.lo: cuda_sources.cu
cuda_single_boundaries.lo: cuda_boundaries.cu
cuda_single_dft.lo: cuda_dft.cu
cuda_single_kernels.lo: cuda_kernels.cu
cuda_single_pols.lo: cuda_pols.cu

EXTRA_DIST = nvcc-libtool
