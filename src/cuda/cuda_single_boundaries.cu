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

// cuda_boundaries.cu for the "cuda-single" backend: single-precision device storage in a
// double-precision build (see cuda_kernels.hpp).  Empty in a single-precision build.
#include "meep/meep-config.h"
#if !MEEP_SINGLE
#define MEEP_CUDA_SINGLE
#include "cuda_boundaries.cu"
#endif
