lib_LTLIBRARIES = libmeep.la
include_HEADERS = meep.hpp
pkginclude_HEADERS = meep/mympi.hpp meep/vec.hpp meep/meep-config.h meepgeom.hpp material_data.hpp adjust_verbosity.hpp

# MEEP_BACKEND_LIBDIR: where backend.cpp looks for the GPU backend libraries (cuda/, hip/)
AM_CPPFLAGS = -I$(top_srcdir)/src -DMEEP_BACKEND_LIBDIR='"$(pkglibdir)"'

BUILT_SOURCES = sphere-quad.h step_generic_stride1.cpp meep/meep-config.h

HDRS = meep.hpp meep_internals.hpp meep/mympi.hpp meep/vec.hpp	\
meep/backend.hpp bicgstab.hpp meepgeom.hpp material_data.hpp adjust_verbosity.hpp

libmeep_la_SOURCES = array_slice.cpp anisotropic_averaging.cpp 		\
backend.cpp backend_mock.cpp bands.cpp boundaries.cpp bicgstab.cpp casimir.cpp 	\
cw_fields.cpp dft.cpp dft_ldos.cpp energy_and_flux.cpp 	\
fields.cpp fields_dump.cpp fix_boundary_sources.cpp loop_in_chunks.cpp h5fields.cpp h5file.cpp 	\
initialize.cpp integrate.cpp integrate2.cpp material_data.cpp monitor.cpp mympi.cpp 	\
multilevel-atom.cpp near2far.cpp output_directory.cpp random.cpp 	\
sources.cpp step.cpp step_db.cpp stress.cpp structure.cpp structure_dump.cpp		\
susceptibility.cpp time.cpp update_eh.cpp mpb.cpp update_pols.cpp 	\
vec.cpp step_generic.cpp meepgeom.cpp GDSIIgeom.cpp $(HDRS) $(BUILT_SOURCES)

# the GPU backend libraries link with libmeep, so they come after it (".")
SUBDIRS = support .
if WITH_CUDA
SUBDIRS += cuda
endif
if WITH_HIP
SUBDIRS += hip
endif
libmeep_la_LIBADD = support/libsupport.la

libmeep_la_LDFLAGS = -no-undefined -version-info @SHARED_VERSION_INFO@

if BOTH_PRECISIONS
# configure --with-precision=both: libmeep_single, the same library in single precision, which the
# Python modules _meep_single and _mpb_single link (see python/_precision.py)
lib_LTLIBRARIES += libmeep_single.la
libmeep_single_la_SOURCES = $(libmeep_la_SOURCES)
libmeep_single_la_CPPFLAGS = $(AM_CPPFLAGS) -DMEEP_SINGLE=1 -DMEEP_LIBRARY_SUFFIX='"_single"'
libmeep_single_la_LIBADD = $(libmeep_la_LIBADD)
libmeep_single_la_LDFLAGS = $(libmeep_la_LDFLAGS)
endif

PRELUDE = "/* This file was automatically generated --- DO NOT EDIT */"

noinst_PROGRAMS = sphere_quad
sphere_quad_SOURCES = sphere-quad.cpp
SPHERE_QUAD = $(top_builddir)/src/sphere_quad$(EXEEXT)
sphere-quad.h:
	$(MAKE) $(AM_MAKEFLAGS) sphere_quad$(EXEEXT)
	(echo $(PRELUDE); echo; $(SPHERE_QUAD)) > $@

step_generic_stride1.cpp: step_generic.cpp
	(echo $(PRELUDE); echo; \
	 sed -e 's/LOOP_OVER/S1LOOP_OVER/g' \
	     -e 's/step_curl/step_curl_stride1/g' \
	     -e 's/step_update_EDHB/step_update_EDHB_stride1/g' \
	     -e 's/step_beta/step_beta_stride1/g' \
	     -e 's/step_bfast/step_bfast_stride1/g' \
	     $(top_srcdir)/src/step_generic.cpp) > $@

MAINTAINERCLEANFILES = $(BUILT_SOURCES)
