# The CUDA backend (configure --with-cuda): the library meep-cuda.so, which libmeep loads the first
# time a simulation asks for the "cuda" or "cuda-single" backend (see src/backend.cpp).

include $(srcdir)/sources.am

pkglib_LTLIBRARIES = meep-cuda.la
meep_cuda_la_SOURCES = $(GPU_SRCS) $(GPU_HDRS)
meep_cuda_la_LDFLAGS = -module -avoid-version -no-undefined
meep_cuda_la_LIBADD = ../libmeep.la $(CUDA_LIBS)
CXXLD = $(CXX)
meep_cuda_la_LINK = $(LIBTOOL) $(AM_V_lt) --tag=CXX $(AM_LIBTOOLFLAGS) $(LIBTOOLFLAGS) \
	--mode=link $(CXXLD) $(AM_CXXFLAGS) $(CXXFLAGS) $(meep_cuda_la_LDFLAGS) $(LDFLAGS) -o $@
AM_CPPFLAGS = -I$(top_builddir) -I$(top_srcdir)/src -I$(top_builddir)/src $(CUDA_CPPFLAGS)

SUFFIXES = .cu
.cu.lo:
	$(GPU_V)$(LIBTOOL) --silent --tag=CXX --mode=compile $(srcdir)/nvcc-libtool $(NVCC) $(NVCCFLAGS) \
	  $(DEFS) $(AM_CPPFLAGS) $(CPPFLAGS) -c -o $@ $<

$(meep_cuda_la_OBJECTS): $(GPU_DEPS)

EXTRA_DIST = nvcc-libtool
