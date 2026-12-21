# The HIP backend (configure --with-hip): the library meep-hip.so, the GPU backend of ../cuda
# compiled with hipcc for AMD GPUs, which libmeep loads the first time a simulation asks for the
# "hip" or "hip-single" backend (see src/backend.cpp).

include $(top_srcdir)/src/cuda/sources.am
vpath %.cu $(top_srcdir)/src/cuda
vpath %.cpp $(top_srcdir)/src/cuda

pkglib_LTLIBRARIES = meep-hip.la
nodist_meep_hip_la_SOURCES = $(GPU_SRCS)
meep_hip_la_LDFLAGS = -module -avoid-version -no-undefined
meep_hip_la_LIBADD = ../libmeep.la $(HIP_LIBS)
CXXLD = $(CXX)
meep_hip_la_LINK = $(LIBTOOL) $(AM_V_lt) --tag=CXX $(AM_LIBTOOLFLAGS) $(LIBTOOLFLAGS) \
	--mode=link $(CXXLD) $(AM_CXXFLAGS) $(CXXFLAGS) $(meep_hip_la_LDFLAGS) $(LDFLAGS) -o $@
AM_CPPFLAGS = -DMEEP_GPU_HIP -I$(top_builddir) -I$(top_srcdir)/src -I$(top_builddir)/src $(HIP_CPPFLAGS)

SUFFIXES = .cu
if HIP_AMD
# hipcc is clang.  HIP_FP_CONTRACT=off: no fused multiply-adds, as NVCC_FMAD=false for nvcc.
HIP_FP_CONTRACT = off
GPU_COMPILE = $(HIPCC) -x hip -O3 -std=c++17 $(HIP_OFFLOAD) -ffp-contract=$(HIP_FP_CONTRACT) -Wall
else
# HIP for NVIDIA GPUs (HIP_PLATFORM=nvidia): hipcc runs nvcc
GPU_COMPILE = $(top_srcdir)/src/cuda/nvcc-libtool $(HIPCC) $(NVCCFLAGS)
endif
.cu.lo:
	$(GPU_V)HIP_PLATFORM=$(HIP_PLATFORM) $(LIBTOOL) --silent --tag=CXX --mode=compile $(GPU_COMPILE) \
	  $(DEFS) $(AM_CPPFLAGS) $(CPPFLAGS) -c -o $@ $<

$(meep_hip_la_OBJECTS): $(GPU_DEPS)
