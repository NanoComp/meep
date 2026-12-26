LIBMEEP = $(top_builddir)/src/libmeep.la

# -I$(top_builddir)/src finds the generated meep/meep-config.h in a VPATH
# build. It is listed in src/Makefile.am's pkginclude_HEADERS, so a release
# tarball ships a copy next to the sources and $(top_srcdir)/src is enough;
# a Git checkout has no such copy.
AM_CPPFLAGS =                   \
    -Wfatal-errors              \
    -I$(top_srcdir)/src         \
    -I$(top_builddir)/src       \
    -I$(top_builddir)

lib_LTLIBRARIES = libpympb.la
pkginclude_HEADERS = pympb.hpp

libpympb_la_SOURCES = pympb.cpp pympb.hpp
libpympb_la_LIBADD = $(LIBMEEP)
libpympb_la_LDFLAGS = -no-undefined -version-info @SHARED_VERSION_INFO@
libpympb_la_CPPFLAGS = $(AM_CPPFLAGS)

if BOTH_PRECISIONS
# configure --with-precision=both: the same library for libmeep_single
lib_LTLIBRARIES += libpympb_single.la
libpympb_single_la_SOURCES = $(libpympb_la_SOURCES)
libpympb_single_la_LIBADD = $(top_builddir)/src/libmeep_single.la
libpympb_single_la_LDFLAGS = $(libpympb_la_LDFLAGS)
libpympb_single_la_CPPFLAGS = $(AM_CPPFLAGS) -DMEEP_SINGLE=1
endif
