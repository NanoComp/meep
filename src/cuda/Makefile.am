# The CUDA backend (configure --with-cuda): the library meep-cuda.so, which libmeep loads the first
# time a simulation asks for the "cuda" backend (see src/backend.cpp).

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

if BOTH_PRECISIONS
# configure --with-precision=both: meep-cuda_single.so, for libmeep_single
pkglib_LTLIBRARIES += meep-cuda_single.la
meep_cuda_single_la_SOURCES =
meep_cuda_single_la_LIBADD = $(GPU_SINGLE_OBJS) ../libmeep_single.la $(CUDA_LIBS)
meep_cuda_single_la_DEPENDENCIES = $(GPU_SINGLE_OBJS) ../libmeep_single.la
meep_cuda_single_la_LDFLAGS = $(meep_cuda_la_LDFLAGS)
meep_cuda_single_la_LINK = $(meep_cuda_la_LINK)
endif
single-%.lo: %.cu
	$(GPU_V)$(LIBTOOL) --silent --tag=CXX --mode=compile $(srcdir)/nvcc-libtool $(NVCC) $(NVCCFLAGS) \
	  $(DEFS) -DMEEP_SINGLE=1 $(AM_CPPFLAGS) $(CPPFLAGS) -c -o $@ $<
single-%.lo: %.cpp
	$(AM_V_CXX)$(LTCXXCOMPILE) -DMEEP_SINGLE=1 -c -o $@ $<
$(GPU_SINGLE_OBJS): $(GPU_DEPS)

EXTRA_DIST = nvcc-libtool
