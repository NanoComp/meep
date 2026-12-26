# Process this file with autoconf to produce a configure script.

AC_INIT([meep],[m4_esyscmd(./version.sh 1.37.0-beta)])
AC_CONFIG_SRCDIR(src/step.cpp)
AC_CONFIG_AUX_DIR([build-aux])
AC_CANONICAL_HOST

# Shared-library version number; indicates api compatibility, and is
# not the same as the "public" version number.  (Don't worry about this
# except for public releases.) Note that any change to a C++ class
# definition (in the .hpp file) generally breaks binary compatibility.
SHARED_VERSION_INFO="40:0:0" # CURRENT:REVISION:AGE

AM_INIT_AUTOMAKE([foreign color-tests parallel-tests silent-rules 1.11])
AM_SILENT_RULES(yes)
AC_CONFIG_HEADERS([config.h])
AC_CONFIG_MACRO_DIR([m4])
AM_MAINTAINER_MODE
AC_SUBST(SHARED_VERSION_INFO)
# need shared libraries for python interfaces
AC_ENABLE_SHARED

##############################################################################
# the floating-point precision of the fields

AC_ARG_WITH(precision,
            [AS_HELP_STRING([--with-precision=P],[the precision of the fields: "double" (the default), "single", or "both", one of which the environment variable MEEP_PRECISION selects when Python imports meep])],
            with_precision=$withval, with_precision=default)
AC_ARG_ENABLE(single,
              [AS_HELP_STRING([--enable-single],[the same as --with-precision=single])],
	            enable_single=$enableval, enable_single=no)
if test "x$enable_single" = xyes; then
    case "x$with_precision" in
        xdefault | xsingle) with_precision=single ;;
        *) AC_MSG_ERROR([--enable-single contradicts --with-precision=$with_precision]) ;;
    esac
fi
case "x$with_precision" in
    xdefault | xdouble) with_precision=double; MEEP_SINGLE=0 ;;
    xsingle) MEEP_SINGLE=1 ;;
    xboth) MEEP_SINGLE=0 ;;
    *) AC_MSG_ERROR([--with-precision=$with_precision: use double, single or both]) ;;
esac
AC_SUBST(MEEP_SINGLE)
# --with-precision=both: also libmeep_single, libpympb_single, the Python modules _meep_single and
# _mpb_single, and the GPU backend libraries meep-cuda_single and meep-hip_single
AM_CONDITIONAL(BOTH_PRECISIONS, test "x$with_precision" = xboth)

##############################################################################
# build with SWIG threads for Python

AC_ARG_ENABLE(swig-python-threads,
              [AS_HELP_STRING([--enable-swig-python-threads],[enable SWIG threads for Python bindings])],
	            enable_swig_python_threads=$enableval, enable_swig_python_threads=no)
if test "x$enable_swig_python_threads" = "xyes"; then
    MEEP_SWIG_PYTHON_THREADS=1
else
    MEEP_SWIG_PYTHON_THREADS=0
fi
AC_SUBST(MEEP_SWIG_PYTHON_THREADS)
AM_CONDITIONAL(MEEP_SWIG_PYTHON_THREADS, test "x$enable_swig_python_threads" = "xyes")

##############################################################################
# build with SWIG debugging enabled for Python

AC_ARG_ENABLE(swig-python-debug,
              [AS_HELP_STRING([--enable-swig-python-debug],[enable SWIG debug for Python bindings])],
	            enable_swig_python_debug=$enableval, enable_swig_python_debug=no)
if test "x$enable_swig_python_debug" = "xyes"; then
    MEEP_SWIG_PYTHON_DEBUG=1
else
    MEEP_SWIG_PYTHON_DEBUG=0
fi
AC_SUBST(MEEP_SWIG_PYTHON_DEBUG)

##############################################################################

# Check for mpiCC immediately after getting C++ compiler...
AC_PROG_CC
AC_PROG_CXX
AC_LANG([C++])

# Check for MPI library

AC_ARG_WITH(mpi, [AS_HELP_STRING([--with-mpi],[enable MPI parallelization])],
                  with_mpi=$withval, with_mpi=no)

if test "x$with_mpi" = "xyes"; then
  AX_MPI([],[AC_MSG_ERROR([could not find mpi library for --with-mpi])])
  CXX=$MPICXX
fi

# Require C++11 support
AX_CXX_COMPILE_STDCXX([11], [], [mandatory])

# Optional ccache support (speeds up rebuilds of SWIG-generated C++)
AC_ARG_ENABLE(ccache,
              [AS_HELP_STRING([--enable-ccache],[use ccache to speed up compilation])],
              enable_ccache=$enableval, enable_ccache=no)
if test "x$enable_ccache" != "xno"; then
    AC_CHECK_PROG(CCACHE, ccache, ccache)
    if test "x$CCACHE" != "x"; then
        CC="ccache $CC"
        CXX="ccache $CXX"
        AC_MSG_NOTICE([using ccache for compilation])
    elif test "x$enable_ccache" = "xyes"; then
        AC_MSG_ERROR([ccache requested but not found])
    fi
fi

##############################################################################
# Compiler flags

# Pick "good" compiler flags(?)
AX_CXX_MAXOPT

AC_ARG_ENABLE(debug,
              [AS_HELP_STRING([--enable-debug],[compile for debugging])],
	      enable_debug=$enableval, enable_debug=no)
if test "$enable_debug" = "yes"; then
	CFLAGS="-g"
	CXXFLAGS="-g"
	FFLAGS="-g"
	AC_DEFINE(DEBUG,1,[define to enable debugging code])
fi

# Add lots of compiler warnings in maintainer mode if we are using gcc:
# (The variable $GXX is set to "yes" by AC_PROG_CXX if we are using g++.)
if test "$GXX" = "yes" && test "$USE_MAINTAINER_MODE" = yes; then
        CXXFLAGS="$CXXFLAGS -Wall -W"
fi

# For some annoying reason, g++ requires you to compile
# all code with -march if you compile any code with -march,
# otherwise segfaults can occur (observed in g++ 3.3.5).
# We also need to be careful about -malign-double.
ARCHFLAG=""
for flg in $CXXFLAGS; do
    case $flg in
      -march=*|-mcpu=*|-malign*) ARCHFLAG="$ARCHFLAG $flg" ;;
    esac
done
AC_SUBST(ARCHFLAG)

AC_ARG_WITH(openmp, [AS_HELP_STRING([--with-openmp],[use OpenMP directives for parallelism])],
            [], [with_openmp=no])
if test x"$with_openmp" = "xyes"; then
   AC_DEFINE(HAVE_OPENMP,1,[Define to enable OpenMP])
   AX_OPENMP([CXXFLAGS="$CXXFLAGS $OPENMP_CXXFLAGS"], [AC_MSG_ERROR([don't know how to enable OpenMP])])
fi

# The SWIG-generated Python wrappers are a single huge translation unit;
# with -g, GCC's variable tracking dominates its compile time while adding
# little debugging value for generated code, so disable it if possible.
SWIG_CXXFLAGS=""
AX_CHECK_COMPILE_FLAG([-fno-var-tracking], [SWIG_CXXFLAGS="-fno-var-tracking"], [], [-Werror])
AC_SUBST(SWIG_CXXFLAGS)

###########################################################################
# Optional GPU backends (src/cuda): fields_backends that take the timesteps on a GPU.  Each is a
# library of its own, which libmeep loads the first time a simulation asks for one of its
# backends (src/backend.cpp), so that libmeep itself never depends on a GPU runtime: --with-cuda
# builds meep-cuda.so (backends "cuda" and "cuda-single") with nvcc, and --with-hip builds
# meep-hip.so ("hip" and "hip-single") from the same sources with hipcc (src/hip).  Both can be
# built together.

AC_ARG_WITH(cuda, [AS_HELP_STRING([--with-cuda@<:@=DIR@:>@],[build the CUDA GPU backend (CUDA toolkit in DIR)])],
            [], [with_cuda=no])
AC_ARG_WITH(cuda-architectures, [AS_HELP_STRING([--with-cuda-architectures=LIST],[CUDA compute capabilities to build for, e.g. "80,90"; native for the GPUs of this machine; all-major (the default) for every GPU generation of the CUDA toolkit])],
            [cuda_architectures=$withval], [cuda_architectures=all-major])
# The GPU code of each architecture, and the PTX of the newest one, which the driver compiles for
# newer GPUs when the program loads (-arch=all-major embeds it too).
case "$cuda_architectures" in
   native) NVCC_GENCODE="-arch=native" ;;
   all | all-major) NVCC_GENCODE="-arch=$cuda_architectures -Wno-deprecated-gpu-targets" ;;
   *)
      NVCC_GENCODE=""
      for arch in `echo "$cuda_architectures" | tr ',;' '  '`; do
         NVCC_GENCODE="$NVCC_GENCODE -gencode=arch=compute_$arch,code=sm_$arch"
      done
      newest=`echo "$cuda_architectures" | tr ',;' '\n\n' | sort -n | tail -n 1`
      NVCC_GENCODE="$NVCC_GENCODE -gencode=arch=compute_$newest,code=compute_$newest" ;;
esac
# AS_IF, not a shell if: the header and function checks AC_REQUIRE macros (EGREP, CXXCPP)
# that later checks use even without CUDA, and AS_IF expands those before the condition
AS_IF([test "x$with_cuda" != xno], [
   if test "x$with_cuda" != xyes; then CUDA_HOME="$with_cuda"; fi
   AC_PATH_PROG(NVCC, nvcc, no, [${CUDA_HOME:+$CUDA_HOME/bin:}$PATH:/usr/local/cuda/bin])
   if test "x$NVCC" = xno; then AC_MSG_ERROR([--with-cuda: nvcc not found]); fi
   if test -z "$CUDA_HOME"; then CUDA_HOME=`dirname $NVCC`; CUDA_HOME=`dirname $CUDA_HOME`; fi
   CUDA_CPPFLAGS="-I$CUDA_HOME/include"
   # the static CUDA runtime: the library needs only the NVIDIA driver to run
   CUDA_LIBS="-L$CUDA_HOME/lib64 -lcudart_static -ldl -lrt -lpthread"
   # the host compiler for nvcc: plain C++ even when CXX is an MPI wrapper
   test -z "$NVCC_CCBIN" && NVCC_CCBIN=g++
   save_CPPFLAGS=$CPPFLAGS; save_LIBS=$LIBS
   CPPFLAGS="$CPPFLAGS $CUDA_CPPFLAGS"; LIBS="$CUDA_LIBS $LIBS"
   AC_CHECK_HEADER(cuda_runtime.h, [], [AC_MSG_ERROR([--with-cuda: cuda_runtime.h not found])])
   AC_LANG_PUSH([C++])
   AC_CHECK_FUNC(cudaGetDeviceCount, [], [AC_MSG_ERROR([--with-cuda: cannot link with -lcudart_static])])
   AC_LANG_POP([C++])
   CPPFLAGS=$save_CPPFLAGS; LIBS=$save_LIBS
])

AC_ARG_WITH(hip, [AS_HELP_STRING([--with-hip@<:@=DIR@:>@],[build the GPU backend with HIP, for AMD GPUs (ROCm in DIR)])],
            [], [with_hip=no])
AC_ARG_WITH(hip-architectures, [AS_HELP_STRING([--with-hip-architectures=LIST],[AMD GPU architectures to build for, e.g. "gfx90a,gfx942" (default gfx90a)])],
            [hip_architectures=$withval], [hip_architectures=gfx90a])
AS_IF([test "x$with_hip" != xno], [
   if test "x$with_hip" != xyes; then ROCM_HOME="$with_hip"; fi
   AC_PATH_PROG(HIPCC, hipcc, no, [${ROCM_HOME:+$ROCM_HOME/bin:}$PATH:/opt/rocm/bin])
   if test "x$HIPCC" = xno; then AC_MSG_ERROR([--with-hip: hipcc not found]); fi
   # for AMD GPUs, unless HIP_PLATFORM=nvidia asks for HIP on NVIDIA GPUs (which tests the HIP build)
   test -z "$HIP_PLATFORM" && HIP_PLATFORM=amd
   export HIP_PLATFORM
   HIPCONFIG=`dirname $HIPCC`/hipconfig
   HIP_CPPFLAGS=`$HIPCONFIG --cpp_config`
   if test "x$HIP_PLATFORM" = xamd; then
      ROCM_HOME=`$HIPCONFIG --rocmpath`
      HIP_LIBS="-L$ROCM_HOME/lib -Wl,-rpath,$ROCM_HOME/lib -lamdhip64"
      HIP_OFFLOAD=""
      for arch in `echo "$hip_architectures" | tr ',;' '  '`; do
         HIP_OFFLOAD="$HIP_OFFLOAD --offload-arch=$arch"
      done
   else # nvidia: hipcc runs nvcc as for --with-cuda, which tests the HIP build on NVIDIA GPUs
      if test "x$with_cuda" != xno; then
         AC_MSG_ERROR([--with-hip with HIP_PLATFORM=nvidia tests the HIP build: configure it without --with-cuda])
      fi
      CUDA_HOME=${CUDA_PATH:-/usr/local/cuda}
      HIP_LIBS="-L$CUDA_HOME/lib64 -lcudart_static -ldl -lrt -lpthread"
      test -z "$NVCC_CCBIN" && NVCC_CCBIN=g++
   fi
   save_CPPFLAGS=$CPPFLAGS; save_LIBS=$LIBS
   CPPFLAGS="$CPPFLAGS $HIP_CPPFLAGS"; LIBS="$HIP_LIBS $LIBS"
   AC_CHECK_HEADER(hip/hip_runtime_api.h, [], [AC_MSG_ERROR([--with-hip: hip/hip_runtime_api.h not found])])
   AC_LANG_PUSH([C++])
   AS_IF([test "x$HIP_PLATFORM" = xamd],
         [AC_CHECK_FUNC(hipGetDeviceCount, [], [AC_MSG_ERROR([--with-hip: cannot link with -lamdhip64])])],
         [AC_CHECK_FUNC(cudaGetDeviceCount, [], [AC_MSG_ERROR([--with-hip: cannot link with -lcudart_static])])])
   AC_LANG_POP([C++])
   CPPFLAGS=$save_CPPFLAGS; LIBS=$save_LIBS
])

# Optional NCCL transport for the GPU backends: chunk boundaries between processes go from GPU to
# GPU instead of through host buffers and MPI.  The backend for NVIDIA GPUs uses NCCL
# (--with-nccl), and the HIP backend for AMD GPUs RCCL (--with-rccl), which provides the NCCL API:
# both through the same code (HAVE_NCCL).
AC_ARG_WITH(nccl, [AS_HELP_STRING([--with-nccl@<:@=DIR@:>@],[with --with-cuda and --with-mpi: exchange chunk boundaries between GPUs with NCCL (in DIR)])],
            [], [with_nccl=no])
AC_ARG_WITH(rccl, [AS_HELP_STRING([--with-rccl@<:@=DIR@:>@],[with --with-hip and --with-mpi: exchange chunk boundaries between AMD GPUs with RCCL (in DIR)])],
            [], [with_rccl=no])
if test "x$with_nccl$with_rccl" != xnono && test "x$with_mpi" != xyes; then
   AC_MSG_ERROR([--with-nccl and --with-rccl require --with-mpi])
fi
AS_IF([test "x$with_nccl" != xno], [
   if test "x$with_cuda" = xno && test "x$HIP_PLATFORM" != xnvidia; then
      AC_MSG_ERROR([--with-nccl requires --with-cuda (AMD GPUs use --with-rccl)])
   fi
   NCCL_CPPFLAGS=""; NCCL_LIBS="-lnccl"
   if test "x$with_nccl" != xyes; then
      NCCL_CPPFLAGS="-I$with_nccl/include"
      NCCL_LIBS="-L$with_nccl/lib -Wl,-rpath,$with_nccl/lib -lnccl"
   fi
   save_CPPFLAGS=$CPPFLAGS; save_LIBS=$LIBS
   CPPFLAGS="$CPPFLAGS $CUDA_CPPFLAGS $HIP_CPPFLAGS $NCCL_CPPFLAGS"; LIBS="$NCCL_LIBS $LIBS"
   AC_CHECK_HEADER(nccl.h, [], [AC_MSG_ERROR([--with-nccl: nccl.h not found])])
   AC_CHECK_FUNC(ncclCommInitRank, [], [AC_MSG_ERROR([--with-nccl: cannot link with -lnccl])])
   AS_UNSET([ac_cv_func_ncclCommInitRank])
   CPPFLAGS=$save_CPPFLAGS; LIBS=$save_LIBS
   if test "x$with_cuda" != xno; then
      CUDA_CPPFLAGS="$CUDA_CPPFLAGS $NCCL_CPPFLAGS -DHAVE_NCCL"; CUDA_LIBS="$CUDA_LIBS $NCCL_LIBS"
   else
      HIP_CPPFLAGS="$HIP_CPPFLAGS $NCCL_CPPFLAGS -DHAVE_NCCL"; HIP_LIBS="$HIP_LIBS $NCCL_LIBS"
   fi
])
AS_IF([test "x$with_rccl" != xno], [
   if test "x$HIP_PLATFORM" != xamd; then
      AC_MSG_ERROR([--with-rccl requires --with-hip for AMD GPUs (NVIDIA GPUs use --with-nccl)])
   fi
   RCCL_CPPFLAGS=""; RCCL_LIBS="-lrccl"
   if test "x$with_rccl" != xyes; then
      RCCL_CPPFLAGS="-I$with_rccl/include"
      RCCL_LIBS="-L$with_rccl/lib -Wl,-rpath,$with_rccl/lib -lrccl"
   fi
   save_CPPFLAGS=$CPPFLAGS; save_LIBS=$LIBS
   CPPFLAGS="$CPPFLAGS $HIP_CPPFLAGS $RCCL_CPPFLAGS"; LIBS="$RCCL_LIBS $HIP_LIBS $LIBS"
   AC_CHECK_HEADER(rccl/rccl.h, [], [AC_MSG_ERROR([--with-rccl: rccl/rccl.h not found])])
   AC_CHECK_FUNC(ncclCommInitRank, [], [AC_MSG_ERROR([--with-rccl: cannot link with -lrccl])])
   AS_UNSET([ac_cv_func_ncclCommInitRank])
   CPPFLAGS=$save_CPPFLAGS; LIBS=$save_LIBS
   HIP_CPPFLAGS="$HIP_CPPFLAGS $RCCL_CPPFLAGS -DHAVE_NCCL"; HIP_LIBS="$HIP_LIBS $RCCL_LIBS"
])
# --enable-ccache: the GPU compilers too (the wheels build the same GPU code for every Python)
if test -n "$CCACHE"; then
   if test -n "$NVCC"; then NVCC="$CCACHE $NVCC"; fi
   if test -n "$HIPCC"; then HIPCC="$CCACHE $HIPCC"; fi
fi
AC_SUBST(NVCC)
AC_SUBST(NVCC_CCBIN)
AC_SUBST(NVCC_GENCODE)
AC_SUBST(CUDA_CPPFLAGS)
AC_SUBST(CUDA_LIBS)
AC_SUBST(HIPCC)
AC_SUBST(HIP_PLATFORM)
AC_SUBST(HIP_CPPFLAGS)
AC_SUBST(HIP_LIBS)
AC_SUBST(HIP_OFFLOAD)
AM_CONDITIONAL(WITH_CUDA, test "x$with_cuda" != xno)
AM_CONDITIONAL(WITH_HIP, test "x$with_hip" != xno)
AM_CONDITIONAL(HIP_AMD, test "x$HIP_PLATFORM" = xamd)

# libmeep loads the backend libraries with dlopen, only those built with it (MEEP_BUILD_ID and
# the precision, see src/meep/backend.hpp)
AC_SEARCH_LIBS(dlopen, dl)
AC_DEFINE_UNQUOTED(MEEP_BUILD_ID, ["$PACKAGE_VERSION $with_mpi"],
                   [The libmeep build that a GPU backend library must come from])

##############################################################################
# More checks

LT_INIT

AC_CHECK_LIB(m, sin)

# FFTW3 is preferred; FFTW2 (dfftw/fftw) is also supported by Meep
# (see src/casimir.cpp for FFTW2 code paths).
AC_CHECK_LIB(fftw3, fftw_plan_dft_1d, [],
  [AC_CHECK_LIB(dfftw, fftw_create_plan, [],
    [AC_CHECK_LIB(fftw, fftw_create_plan, [],
       [AC_MSG_WARN([FFTW needed for MPB])])])])

###########################################################################

AC_PROG_F77
AC_F77_WRAPPERS
# $with_blas and $with_lapack are set by AX_BLAS/AX_LAPACK (--with-blas,
# --with-lapack).  When unset (the default), this block runs to detect them.
if test "x$with_lapack" != xno -o "x$with_blas" != xno; then
   AX_BLAS
   AX_LAPACK
   LIBS="$LAPACK_LIBS $BLAS_LIBS $LIBS $FLIBS"
fi

###########################################################################
# Harminv library

# First, try pkg-config, if it is installed.  Note that, annoyingly,
# pkg-config doesn't look in /usr/local by default, so we have to
# add this to the path for that common case.  It also doesn't give
# us a way to print its default path, grr, so we have to assume that this
# is /usr/lib/pkgconfig.
PKG_CONFIG_PATH=$PKG_CONFIG_PATH:/usr/lib/pkgconfig:/usr/local/lib/pkgconfig
export PKG_CONFIG_PATH
PKG_CHECK_MODULES(HARMINV, harminv >= 1.1, [CFLAGS="$CFLAGS $HARMINV_CFLAGS"; LIBS="$HARMINV_LIBS $LIBS"; have_harminv=yes], [have_harminv=no])

# As a fallback, check manually for BLAS/LAPACK and harminv libraries:
if test $have_harminv = no; then
  if test "x$ax_lapack_ok" = x; then
    AX_BLAS
    AX_LAPACK([], [AC_MSG_WARN([BLAS/LAPACK needed for harminv])])
    LIBS="$LAPACK_LIBS $BLAS_LIBS $LIBS $FLIBS"
  elif test "x$ax_lapack_ok" = xno; then
    AC_MSG_WARN([BLAS/LAPACK needed for harminv])
  fi

  save_CC=$CC
  CC=$CXX # harminv test must use $CXX since harminv may be a C++ lib

	# just use lapack/blas in default libs since we always need them
	AC_CHECK_LIB(harminv, harminv_get_freq_error, [have_harminv=yes; LIBS="-lharminv $LAPACK_LIBS $BLAS_LIBS $LIBS $FLIBS"], [AC_MSG_WARN([harminv support is disabled])], [$LAPACK_LIBS $BLAS_LIBS $FLIBS])

	CC=$save_CC
fi

if test $have_harminv = yes; then
	AC_DEFINE([HAVE_HARMINV],[1],[Define if you have libharminv])
fi

###########################################################################
# MPB library

AC_CHECK_HEADER(mpb.h, [have_mpb=maybe], [have_mpb=no])

if test $have_mpb = maybe; then
  if test "x$ax_lapack_ok" = x -a "x$have_harminv" = xno; then
    AX_BLAS
    AX_LAPACK([], [AC_MSG_WARN([BLAS/LAPACK needed for MPB])])
          LIBS="$LAPACK_LIBS $BLAS_LIBS $LIBS $FLIBS"
  elif test "x$ax_lapack_ok" = xno; then
    AC_MSG_WARN([BLAS/LAPACK needed for MPB])
  fi
  AC_CHECK_LIB(mpb, maxwell_target_operator1, [have_mpb=yes; LIBS="-lmpb $LIBS"],
               [AC_CHECK_LIB(mpb, maxwell_target_operator1,
                   [have_mpb=yes; LIBS="-lmpb $LAPACK_LIBS $BLAS_LIBS $LIBS $FLIBS"], [AC_MSG_WARN([MPB support is disabled])], [$LAPACK_LIBS $BLAS_LIBS $FLIBS])])
  if test $have_mpb = yes; then
    AC_DEFINE([HAVE_MPB], [1], [Define if you have libmpb])
  fi
fi

AM_CONDITIONAL(WITH_MPB, test "x$have_mpb" = "xyes")
if test "x$have_mpb" = "xyes"; then
  # check for mpb_printf_callback
  AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <mpb.h>]], [mpb_printf_callback = 0;])],
    AC_DEFINE([HAVE_MPB_PRINTF_CALLBACK], [1], [If we have the mpb_printf_callback variable]))
fi

##############################################################################
# Check for HDF5 library
AC_ARG_WITH(hdf5, [AS_HELP_STRING([--without-hdf5],[do not allow HDF5 output])], ok=$withval, ok=yes)
if test "$ok" = "yes"; then
    AC_CHECK_LIB(z,deflate, [],[AC_MSG_WARN([zlib is required for HDF5!])])

    save_CPPFLAGS="$CPPFLAGS"
    save_LIBS="$LIBS"

    # Check whether linking with "-lhdf5" just works (installation in default
    # location or due to user-provided flags). If not, try to locate HDF5 via
    # pkg-config.  Optimistically update LIBS and CPPFLAGS. Revert if any
    # AC_CHECKs fail.
    AC_CHECK_LIB(hdf5, H5Pcreate, [], [
        PKG_CHECK_MODULES(HDF5, hdf5, [
            CPPFLAGS="$CPPFLAGS $HDF5_CFLAGS"
            LIBS="$HDF5_LIBS $LIBS"
        ], [])
    ])

    AC_CHECK_FUNC(H5Pcreate, [
        AC_CHECK_HEADER(hdf5.h, [
            AC_DEFINE(HAVE_HDF5,1,[Define if we have & link HDF5])
            AC_CHECK_FUNCS(H5Pset_mpi H5Pset_fapl_mpio)
        ])
    ])

    if test "x$ac_cv_header_hdf5_h" != "xyes"; then
        AC_MSG_WARN([Couldn't find the HDF5 header or library!!  Switching to --without-hdf5.])
        CPPFLAGS="$save_CPPFLAGS"
        LIBS="$save_LIBS"
    fi
fi

##############################################################################

RUNCODE=""
if test "x$with_mpi" = "xyes"; then
   AC_CHECK_PROG(MPIRUN, mpirun, mpirun)
   # always use 2 processes for 'make check'
   RUNCODE="$MPIRUN -np 2"
fi
if test x"$with_openmp" = "xyes"; then
   # use 2 openmp threads
   RUNCODE="env OMP_NUM_THREADS=2 $RUNCODE"
fi
AC_SUBST(RUNCODE)
AM_CONDITIONAL(WITH_MPI, test "x$with_mpi" = "xyes")

##############################################################################
# Libraries and flags (other than -lmeep) required to link Meep:

MEEPLIBS="$LDFLAGS $LIBS"
AC_SUBST(MEEPLIBS)

##############################################################################

AC_ARG_WITH(libctl, [AS_HELP_STRING([--with-libctl=<dir>],[specify libctl directory])], with_libctl=$withval, with_libctl=yes)
if test "x$with_libctl" = "xno"; then
        :
elif test "x$with_libctl" != "xyes"; then
	LIBCTL_DIR="$with_libctl"
fi

AM_CONDITIONAL(WITH_LIBCTL, test "x$with_libctl" != xno)

AC_ARG_WITH(scheme, [AS_HELP_STRING([--without-scheme],[compile without Scheme interface])],
            with_scheme=$withval, with_scheme=yes)
AM_CONDITIONAL(WITH_SCHEME, test x"$with_scheme" = "xyes")

##############################################################################
# Check for Guile library and its behavior (for libctl front end):

if test "x$with_libctl" != xno -a "x$with_scheme" = "xyes"; then

save_LIBS=$LIBS
save_CPPFLAGS=$CPPFLAGS

AC_CHECK_PROG(GUILE_CONFIG, guile-config, guile-config, unknown)
if test "x$GUILE_CONFIG" = "xunknown"; then
  AC_CHECK_LIB(readline, readline)
  AC_CHECK_LIB(dl, dlopen)
  AC_CHECK_LIB(guile-ltdl, scm_lt_dlinit, [], [AC_CHECK_LIB(ltdl, dlopen)])
  AC_CHECK_LIB(guile, gh_eval_str, [],
    [AC_CHECK_LIB(guile, scm_eval_string, [],
    [AC_MSG_ERROR([linking to guile failed])])])
  GUILE_LIBS="-lguile -lguile-ltdl -lreadline"
  GUILE_CPPFLAGS=""
else
  GUILE_LIBS=`$GUILE_CONFIG link`
  GUILE_CPPFLAGS=`$GUILE_CONFIG compile`
  CPPFLAGS="$CPPFLAGS $GUILE_CPPFLAGS"
  LIBS="$GUILE_LIBS $LIBS"
  AC_MSG_CHECKING([if linking to guile works])
  AC_TRY_LINK_FUNC(gh_enter, AC_MSG_RESULT(yes),
    [AC_TRY_LINK_FUNC(scm_boot_guile, AC_MSG_RESULT(yes),
    [AC_MSG_RESULT(no)
     AC_MSG_ERROR([guile-config is broken])])])
fi
AC_CHECK_HEADERS([libguile.h guile/gh.h])

# Check how smob types work in this Guile version:

AC_CHECK_FUNCS(scm_make_smob_type)
AC_MSG_CHECKING([for SCM_SMOB_PREDICATE])
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <guile/gh.h>
#include <libguile/smob.h>]], [[int x; SCM_SMOB_PREDICATE(1,x);]])],[ok=yes],[ok=no])
AC_MSG_RESULT($ok)
if test $ok = yes; then
	AC_DEFINE(HAVE_SCM_SMOB_PREDICATE, 1, [define if we have SCM_SMOB_PREDICATE])
fi
AC_MSG_CHECKING([for SCM_SMOB_DATA])
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <guile/gh.h>
#include <libguile/smob.h>]], [[int x; SCM_SMOB_DATA(x);]])],[ok=yes],[ok=no])
AC_MSG_RESULT($ok)
if test $ok = yes; then
	AC_DEFINE(HAVE_SCM_SMOB_DATA, 1, [define if we have SCM_SMOB_DATA])
fi
AC_MSG_CHECKING([for SCM_NEWSMOB])
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <guile/gh.h>
#include <libguile/smob.h>]], [[int x; SCM_NEWSMOB(x,1,0);]])],[ok=yes],[ok=no])
AC_MSG_RESULT($ok)
if test $ok = yes; then
	AC_DEFINE(HAVE_SCM_NEWSMOB, 1, [define if we have SCM_NEWSMOB])
fi

# Check how to activate Guile readline support:

ACTIVATE_READLINE=""
if test "x$cross_compiling" = xno; then
AC_MSG_CHECKING(how to activate readline in Guile)
ractivate="(use-modules (readline-activator)) (activate-readline)"
if guile -c "$ractivate" > /dev/null 2>&1; then
	AC_MSG_RESULT(readline-activator)
	ACTIVATE_READLINE="$ractivate"
else
	ractivate="(use-modules (ice-9 readline)) (activate-readline)"
	if guile -c "$ractivate" >& /dev/null; then
	        AC_MSG_RESULT(ice-9 readline)
	        ACTIVATE_READLINE="$ractivate"
	else
		AC_MSG_RESULT(cannot)
		ACTIVATE_READLINE=""
	fi
fi
fi
AC_SUBST(ACTIVATE_READLINE)

AC_SUBST(GUILE_LIBS)
AC_SUBST(GUILE_CPPFLAGS)
LIBS=$save_LIBS
CPPFLAGS=$save_CPPFLAGS

##############################################################################
# Check for libctl library and files

save_LIBS=$LIBS
save_CPPFLAGS=$CPPFLAGS
LIBS="$GUILE_LIBS $LIBS"
CPPFLAGS="$CPPFLAGS $GUILE_CPPFLAGS"

AC_MSG_CHECKING([for libctl dir])
if test x != x"$LIBCTL_DIR" -a -r "$LIBCTL_DIR/share/libctl/base/ctl.scm"; then
	LIBCTL_DIR="$LIBCTL_DIR/share/libctl"
fi
if test x != x"$LIBCTL_DIR" -a ! -r "$LIBCTL_DIR/base/ctl.scm"; then
	LIBCTL_DIR=""
fi
if test x = x"$LIBCTL_DIR" -a -r /usr/local/share/libctl/base/ctl.scm; then
	LIBCTL_DIR="/usr/local/share/libctl"
fi
if test x = x"$LIBCTL_DIR" -a -r /usr/share/libctl3/base/ctl.scm; then
        LIBCTL_DIR="/usr/share/libctl3"
fi
if test x = x"$LIBCTL_DIR" -a -r /usr/share/libctl/base/ctl.scm; then
        LIBCTL_DIR="/usr/share/libctl"
fi
if test x = x"$LIBCTL_DIR"; then
	AC_MSG_ERROR([could not find libctl files; use --with-libctl=<dir>])
fi
AC_MSG_RESULT($LIBCTL_DIR)
AC_SUBST(LIBCTL_DIR)

AC_CHECK_PROGS(GEN_CTL_IO, gen-ctl-io, echo)
if test x"$GEN_CTL_IO" = xecho; then
	AC_MSG_ERROR([could not find gen-ctl-io program; check your PATH])
fi

# check for -lctl:
AC_CHECK_LIB(ctl, ctl_get_vector3, [], [AC_MSG_ERROR([Couldn't find the required libctl library.])])

# check for ctl.h (Fedora puts it in /usr/include/ctl, grrr)
CTL_H_CPPFLAG=""
AC_CHECK_HEADER(ctl.h, [CTL_H_CPPFLAG=" "], [
  save_CPPFLAGS=$CPPFLAGS
  AC_MSG_CHECKING([for alternate ctl.h location])
  for ctl_h_path in /usr/include/ctl /usr/local/include/ctl; do
     CPPFLAGS="$save_CPPFLAGS -I$ctl_h_path"
     AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <ctl.h>]],[])], [CTL_H_CPPFLAG=-I$ctl_h_path; break])
  done
  AC_MSG_RESULT([$CTL_H_CPPFLAG])
  CPPFLAGS=$save_CPPFLAGS])
if test "x$CTL_H_CPPFLAG" = "x"; then
  AC_MSG_ERROR([Couldn't find the ctl.h header file for libctl.])
fi
AC_SUBST(CTL_H_CPPFLAG)

save_CPPFLAGS=$CPPFLAGS
CPPFLAGS="$CPPFLAGS $CTL_H_CPPFLAG"
# Check libctl version >= LIBCTL_MAJOR.LIBCTL_MINOR.LIBCTL_BUGFIX
LIBCTL_MAJOR=4; LIBCTL_MINOR=2; LIBCTL_BUGFIX=0
AC_MSG_CHECKING([whether libctl version is at least ${LIBCTL_MAJOR}.${LIBCTL_MINOR}.${LIBCTL_BUGFIX}])
AC_EGREP_CPP(yes, [[
#include <ctl.h>
#if LIBCTL_MAJOR_VERSION > $LIBCTL_MAJOR || (LIBCTL_MAJOR_VERSION == $LIBCTL_MAJOR && (LIBCTL_MINOR_VERSION > $LIBCTL_MINOR || (LIBCTL_MINOR_VERSION == $LIBCTL_MINOR && LIBCTL_BUGFIX_VERSION >= $LIBCTL_BUGFIX)))
  yes
#endif
]], [AC_MSG_RESULT(ok)], [AC_MSG_ERROR([libctl version ${LIBCTL_MAJOR}.${LIBCTL_MINOR}.${LIBCTL_BUGFIX} or later is required])])
CPPFLAGS=$save_CPPFLAGS

# Check for libctl_quiet feature (in libctl 3.1.1 or later):
AC_MSG_CHECKING([for libctl_quiet feature])
if grep libctl_quiet "$LIBCTL_DIR/base/main.c" 2>&1 > /dev/null; then
   AC_MSG_RESULT(yes)
   AC_DEFINE([HAVE_LIBCTL_QUIET], [1], [If we have the libctl_quiet variable])
else
   AC_MSG_RESULT(no)
fi

LIBS=$save_LIBS
CPPFLAGS=$save_CPPFLAGS

LIBCTL_LIBS="-lctl $GUILE_LIBS"
LIBCTL_CPPFLAGS="$GUILE_CPPFLAGS"

fi # if with_libctl && with_scheme

##############################################################################

AC_SUBST(LIBCTL_LIBS)
AC_SUBST(LIBCTL_CPPFLAGS)

##############################################################################

# check for -lctlgeom:
AC_CHECK_LIB(ctlgeom, vector3_dot, [have_libctlgeom=yes; LIBS="-lctlgeom $LIBS"], [have_libctlgeom=no])
AM_CONDITIONAL(WITH_LIBCTLGEOM, test x"$have_libctlgeom" = "xyes")
# check for ctl_printf_callback
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <ctlgeom.h>]], [ctl_printf_callback = 0;])],
  AC_DEFINE([HAVE_CTL_PRINTF_CALLBACK], [1], [If we have the ctl_printf_callback variable]))
# check for make_mesh_with_center (mesh geometry support, libctl >= 4.7.0)
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <ctlgeom.h>]], [void *p = (void *) make_mesh_with_center; (void) p;])],
  AC_DEFINE([HAVE_MAKE_MESH_WITH_CENTER], [1], [If we have make_mesh_with_center in libctl (mesh geometry support)]))

##############################################################################
# check for libGDSII
AC_CHECK_HEADER(libGDSII.h, [have_gdsii=maybe], [have_gdsii=no])
if test "x$have_gdsii" = xmaybe; then
  AC_CHECK_LIB(GDSII, libGDSIIExists)
  if test "x$ac_cv_lib_GDSII_libGDSIIExists" = xyes; then
    AC_MSG_CHECKING([for libGDSII::GetLayers])
    have_gdsii_getlayers=no
    AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <libGDSII.h>]], [libGDSII::GetLayers("foo")])],
      [have_gdsii_getlayers=yes
       AC_DEFINE([HAVE_GDSII_GETLAYERS], [1], [If we have libGDSII::GetLayers])])
    AC_MSG_RESULT($have_gdsii_getlayers)
  fi
fi
AM_CONDITIONAL(WITH_LIBGDSII, test "x$ac_cv_lib_GDSII_libGDSIIExists" = "xyes")

##############################################################################
# The following function is used only for debugging.  Note that
# we must test for it *after* setting the compiler flags (which
# affect whether it is declared, as it is a GNU extension).
# We need to #include <stdio.h> because that somehow affects whether
# the function is declared with older gcc versions.  We need
# to use AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[]], [[]])],[],[]) because the test in AC_HAVE_DECL seems
# to be optimized out.

AC_CHECK_FUNCS(feenableexcept) dnl GNU libc fp exception control function
AC_MSG_CHECKING([whether feenableexcept declaration is usable])
feenableexcept_decl_ok=yes
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <stdio.h>
#define _GNU_SOURCE 1
#include <fenv.h>]], [[feenableexcept(0);]])],[AC_DEFINE([HAVE_DECL_FEENABLEEXCEPT],[1],[Define if fenv.h declares this.])],[feenableexcept_decl_ok=no])
AC_MSG_RESULT($feenableexcept_decl_ok)

##############################################################################
# See if we need to catch SIGFPE to avoid crashing on underflow exceptions
# etcetera, since some stupid operating systems (e.g. Alpha/Tru64) crash on
# SIGFPE by default.

AC_MSG_CHECKING([whether to catch and ignore SIGFPE signals])
AC_RUN_IFELSE([AC_LANG_PROGRAM([], [volatile double x=1,y=0; return x/y;])],
              [ignore_sigfpe=no], [ignore_sigfpe=yes], [ignore_sigfpe=no])
AC_MSG_RESULT($ignore_sigfpe)
if test $ignore_sigfpe = yes; then
    AC_DEFINE(IGNORE_SIGFPE, [1], [Define to catch and ignore SIGFPE signals])
fi

##############################################################################
# Miscellaneous function and header checks
AC_CHECK_HEADERS([sys/time.h immintrin.h])
AC_CHECK_FUNCS([BSDgettimeofday gettimeofday cblas_ddot cblas_daxpy jn])

##############################################################################
# check for restrict keyword in C++
AC_C_RESTRICT

##############################################################################

# checks for python
##############################################################################

AC_ARG_WITH(python,
	[AS_HELP_STRING([--without-python],[compile without Python interface])],
        with_python=$withval,with_python=yes)

AC_CHECK_PROG(SWIG, swig, swig, echo)
if test "$USE_MAINTAINER_MODE" = yes && (test "x$with_python" = "xyes" || test "x$with_scheme" = "xyes") && test "x$SWIG" = xecho; then
  AC_MSG_ERROR([SWIG not found; configure --without-python --without-scheme or use a release tarball])
fi

AC_ARG_WITH(coverage, [AS_HELP_STRING([--with-coverage],[enable Python coverage tests])],
            with_coverage=$withval, with_coverage=no)

if test "x$with_python" = xno; then
  have_python=no
else
  if test "x$have_libctlgeom" = xno; then
    AC_MSG_ERROR([libctlgeom was not found, is required for Python interface])
  fi

  if test "$enable_shared" = no; then
     AC_MSG_WARN([Python interface requires --enable-shared; disabling])
     have_python=no
  else

    AM_PATH_PYTHON([],[have_python=yes],[have_python=no])
    if test $have_python = yes; then

      AC_MSG_CHECKING([for Python include directory])
      pinc=`echo "import sysconfig; print(sysconfig.get_path('include'))" | $PYTHON - 2>/dev/null`
      AC_MSG_RESULT([${pinc:-unknown}])
      test -n "$pinc" && PYTHON_INCLUDES="-I$pinc"
      save_CPPFLAGS=$CPPFLAGS
      CPPFLAGS="$CPPFLAGS $PYTHON_INCLUDES"
      AC_CHECK_HEADER([Python.h], [], [AC_MSG_WARN([disabling Python wrappers])
                                       have_python=no])

      if test $have_python = yes; then
        AC_MSG_CHECKING([for Numpy include directory])
        pinc=`echo "import numpy; print (numpy.get_include())" | $PYTHON - 2>/dev/null`
        AC_MSG_RESULT([${pinc:-unknown}])
        test -n "$pinc" && PYTHON_INCLUDES="$PYTHON_INCLUDES -I$pinc"
        CPPFLAGS="$save_CPPFLAGS $PYTHON_INCLUDES"
        AC_CHECK_HEADER([numpy/arrayobject.h],[],[
          AC_MSG_WARN([disabling Python wrappers])
          have_python=no],[#include <Python.h>])

        if test x"$with_coverage" = xyes; then
          AC_MSG_CHECKING([for coverage module])
          $PYTHON -c 'import coverage' 2>/dev/null
          if test $? = 0; then
            AC_MSG_RESULT([yes])
          else
            AC_MSG_RESULT([no])
            with_coverage=no
          fi
        fi
      fi

      CPPFLAGS=$save_CPPFLAGS
    fi # have_python

  fi # enabled_shared
fi # with_python

# Windows needs three adjustments for the Python interface:
#
#  * every symbol in a Windows DLL must resolve at link time, so the extension
#    modules have to link against the Python library and pass -no-undefined.
#    On Unix they must not: the symbols come from the interpreter that
#    dlopen()s them, and on macOS -no-undefined makes libtool drop
#    "-undefined dynamic_lookup", so the link fails.
#  * libtool builds a ".dll" there and a ".so" elsewhere, while Python imports
#    ".pyd" on Windows and ".so" elsewhere.
#  * the interpreter running the test suite is a native Windows one: it cannot
#    read MSYS-style "/c/..." paths, and separates path lists with ";".
PYTHON_LIBS=""
PYMODULE_LDFLAGS=""
PYMODULE_BUILT_EXT=".so"
PYMODULE_EXT=".so"
PYPATH_CONV="echo"
PYPATH_SEP=":"
case $host_os in
  cygwin* | mingw* | msys*)
    PYMODULE_LDFLAGS="-no-undefined"
    PYMODULE_BUILT_EXT=".dll"
    PYMODULE_EXT=".pyd"
    PYPATH_CONV="cygpath -m"
    PYPATH_SEP=";"
    if test x"$have_python" = xyes; then
      AC_MSG_CHECKING([for Python library to link extension modules against])
      pyver=`$PYTHON -c "import sys; print('%d.%d' % sys.version_info[[:2]])" 2>/dev/null`
      pylibdir=`$PYTHON -c "import sysconfig; print(sysconfig.get_config_var('LIBDIR') or '')" 2>/dev/null`
      test -n "$pylibdir" && PYTHON_LIBS="-L$pylibdir"
      test -n "$pyver" && PYTHON_LIBS="$PYTHON_LIBS -lpython$pyver"
      AC_MSG_RESULT([${PYTHON_LIBS:-none}])
    fi
    ;;
esac
AC_SUBST(PYTHON_LIBS)
AC_SUBST(PYMODULE_LDFLAGS)
AC_SUBST(PYMODULE_BUILT_EXT)
AC_SUBST(PYMODULE_EXT)
AC_SUBST(PYPATH_CONV)
AC_SUBST(PYPATH_SEP)

AC_SUBST(PYTHON_INCLUDES)
AM_CONDITIONAL(WITH_PYTHON, test x"$have_python" = "xyes")
AM_CONDITIONAL(WITH_COVERAGE, test x"$with_coverage" = "xyes")

if test "x$with_scheme" = xyes; then
   # Copy/symlink casimir.scm and materials.scm to builddir for out-of-tree builds
   AC_CONFIG_LINKS(scheme/casimir.scm:scheme/casimir.scm)
   AC_CONFIG_LINKS(scheme/materials.scm:scheme/materials.scm)
   AC_CONFIG_FILES([scheme/meep.scm])
fi

# scheme, libpympb and python are only in SUBDIRS when they are enabled, but
# "make distclean" recurses into all of DIST_SUBDIRS, so their Makefiles are
# created even when the directory is not built.
AC_CONFIG_FILES([
	Makefile
	meep-pkgconfig
	src/Makefile
	src/support/Makefile
	src/cuda/Makefile
	src/hip/Makefile
	scheme/Makefile
	libpympb/Makefile
	python/Makefile
	tests/Makefile
  src/meep/meep-config.h
])

AC_OUTPUT
