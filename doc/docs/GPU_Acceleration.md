---
# GPU Acceleration
---

Meep can take its timesteps on an NVIDIA GPU with an optional **CUDA backend**. The backend keeps the fields on the GPU and runs the whole timestep there: the field updates including PML, conductivities, dispersive, gyrotropic and nonlinear materials and multilevel atoms, the sources, the boundary conditions, and the accumulation of the DFT fields of flux, near-to-far and other frequency-domain monitors. Everything else, such as setting up the structure, the sources and the monitors, and the analysis after the run, stays on the CPU, and the fields are copied between the GPU and the CPU only when CPU code reads or changes them. The same script runs on the GPU or on the CPU, and in double precision the GPU computes the same fields as the CPU bit for bit.

[TOC]

Running on the GPU
------------------

The backend is part of Meep when it is configured with `--with-cuda` (see [Build From Source](Build_From_Source.md#cuda)), and of the Linux wheels on PyPI (`pip install pymeep`), which need only an NVIDIA driver to use it. It is a library of its own, which Meep loads when a simulation first asks for it, so Meep itself does not depend on CUDA. To run a simulation on the GPU, pass `backend="cuda"` to the [`Simulation`](Python_User_Interface.md#the-simulation-class) constructor:

```py
sim = mp.Simulation(cell_size=cell, resolution=20, geometry=geometry, sources=sources,
                    boundary_layers=[mp.PML(1.0)], backend="cuda")
sim.run(until=200)
```

or leave the script unchanged and set the `MEEP_BACKEND` environment variable:

```sh
MEEP_BACKEND=cuda python foo.py
```

In C++, call `fields::use_backend("cuda")` on the `fields` object. (The Scheme interface does not select backends.)

The backend is attached when the fields are created (by `init_sim` or by the first `run`). `sim.fields.backend_name()` returns the name of the attached backend (`"cpu"` if there is none), and `sim.fields.backend_stats` counts its work:

```py
stats = sim.fields.backend_stats
print(stats.backend_steps, stats.fallback_steps, stats.downloads, stats.uploads)
```

`backend_steps` is the number of timesteps taken on the GPU, `fallback_steps` the number of timesteps taken on the CPU while the backend was attached (see [below](#what-runs-on-the-gpu)), `downloads` the number of copies of the fields or DFT data from the GPU to the CPU, and `uploads` the number of copies from the CPU to the GPU. The [environment variables](Python_User_Interface.md#accelerator-backends) that control the backend are listed in the Python User Interface.

What Runs on the GPU
--------------------

The GPU takes the timesteps of simulations with:

-   1d, 2d (including an [out-of-plane wavevector](2d_Cell_Special_kz.md)), 3d and [cylindrical](Exploiting_Symmetry.md#cylindrical-symmetry) cells, real or complex fields;
-   isotropic and anisotropic ε and μ, electric and magnetic [conductivities](Materials.md#conductivity-and-complex), Lorentzian and Drude [susceptibilities](Materials.md#material-dispersion), [gyrotropic media](Materials.md#gyrotropic-media) (all three models), [multilevel atoms](Materials.md#saturable-gain-and-absorption) (with up to 16 levels), and Kerr and Pockels [nonlinearities](Materials.md#nonlinearity);
-   [PML](Perfectly_Matched_Layer.md) and absorbers, Bloch-periodic and metallic boundaries, `bfast_scaled_k`, and [symmetries](Exploiting_Symmetry.md);
-   sources of every kind (their time profiles are evaluated on the CPU at each step and passed to the GPU);
-   DFT monitors of every kind: flux and mode monitors, energy, force, near-to-far, and `add_dft_fields`;
-   [MPI](#mpi-one-process-per-gpu), with one process per GPU.

The following features are not supported by the backend:

-   noisy Lorentzian susceptibilities (their noise is drawn on the CPU at each step);
-   gyrotropic susceptibilities in cylindrical coordinates, and multilevel atoms with more than 16 levels;
-   `bfast_scaled_k` in cylindrical coordinates;
-   materials changing during the run with `phase_in_material`;
-   the [frequency-domain solver](Python_User_Interface.md#frequency-domain-solver) `solve_cw`;
-   in C++, the legacy `flux_vol` monitors and timesteps taken while the magnetic fields are synchronized with `fields::synchronize_magnetic_fields` (the Python step-function modifier `synchronized_magnetic` is supported).

When a simulation uses one of these, the backend declines its timesteps, and Meep takes them on the CPU instead. The results are the same, but the run is slower, and the fields are copied between the GPU and the CPU whenever the run switches between them. Meep prints the reason once:

```
GPU backend: taking host steps (unsupported: noisy Lorentzian susceptibilities (their noise is drawn on the host each step))
```

and `sim.fields.backend_stats.fallback_steps` counts these timesteps. With `allow_cpu_fallback=False` in the `Simulation` constructor, or the environment variable `MEEP_ALLOW_CPU_FALLBACK=0`, Meep instead stops with an error naming the reason:

```
meep: the cuda backend cannot run this simulation, and allow_cpu_fallback is false: noisy Lorentzian susceptibilities (their noise is drawn on the host each step)
```

This makes sure that a long run does not fall back to the CPU unnoticed. (The CW solver, `solve_cw`, always runs on the CPU and is not affected.)

The backend also checks the fields for NaN or Inf values every 100 timesteps, and stops with the error `simulation fields are NaN or Inf` when it finds one, which happens for example in a [numerically unstable](Materials.md#numerical-stability) simulation. The environment variable `MEEP_FINITE_CHECK` changes the interval: `interval:N` checks every `N` timesteps, `step` checks every timestep, and `off` disables the check.

MPI: One Process per GPU
------------------------

With [parallel Meep](Parallel_Meep.md), every MPI process takes the timesteps of its chunks on its own GPU, and the processes exchange the fields at the boundaries between their chunks. Run one process per GPU, e.g. on a machine with four GPUs:

```sh
MEEP_BACKEND=cuda mpirun -np 4 python foo.py
```

Each process uses the GPU whose index is the rank of the process on its machine, as reported by the MPI launcher (`MPI_LOCALRANKID` for MPICH and Intel MPI, `OMPI_COMM_WORLD_LOCAL_RANK` for Open MPI, `MV2_COMM_WORLD_LOCAL_RANK` for MVAPICH2, or `SLURM_LOCALID` under Slurm's `srun`), modulo the number of visible GPUs; without any of these, it uses its MPI rank. On a cluster, start as many processes per node as there are GPUs per node, e.g. with Slurm:

```sh
srun --nodes=2 --ntasks-per-node=4 --gpus-per-node=4 python foo.py
```

`CUDA_VISIBLE_DEVICES` restricts the GPUs that Meep sees, as for any CUDA program. `MEEP_GPU_DEVICE=d` puts every process on GPU `d`; processes can share a GPU this way, which is mainly useful for testing (it is slower than one process on that GPU).

Without [NCCL](#nccl), the boundary values travel through the CPU: each process copies them from its GPU into host memory, exchanges them with the other processes using MPI, and copies the values it receives to its GPU. The exchanges overlap with the computation: in each chunk, the points near the faces whose values other processes receive are updated first, then the exchange starts, and the rest of the chunk is updated while the messages travel. When the step has no polarizations and no time-integrated sources, the step is pipelined further: the next update of the interior of each chunk also runs before the received values are written, since it does not read them. The results stay identical bit for bit, and `MEEP_GPU_OVERLAP=0` disables the overlap between communications and computation (for development and debugging). How much several GPUs gain still depends on the speed of their connection.

### NCCL

Meep built with `--with-nccl` (see [Build From Source](Build_From_Source.md#cuda)) exchanges the boundary values with [NCCL](https://developer.nvidia.com/nccl) instead, which copies them from GPU to GPU, through NVLink or PCIe peer-to-peer access where available, overlapped with the computation in the same way. Meep uses NCCL when every process has a GPU of its own (the processes compare the UUIDs of their GPUs), and MPI when processes share a GPU. `MEEP_GPU_TRANSPORT=mpi` makes Meep use MPI even when NCCL is available. The NCCL communicator of a group of processes and GPUs is created by the first simulation that needs it and reused by later simulations in the same processes (creating and destroying one takes about half a second), and it is destroyed when MPI is finalized.

NCCL chooses its own transport between two GPUs. Without peer-to-peer access, it goes through host shared memory, unless its shared-memory transport is disabled (`NCCL_SHM_DISABLE=1`, which some system-wide configurations set in `/etc/nccl.conf`): NCCL then uses network sockets even between GPUs of the same machine, which is much slower than Meep's MPI exchange. In that case set `NCCL_SHM_DISABLE=0` in the environment of the run, or use `MEEP_GPU_TRANSPORT=mpi`. `NCCL_DEBUG=INFO` prints the transport that NCCL chose.

Precision
---------

If Meep is compiled in double precision (the default), the default GPU backend performs the same floating-point operations as the CPU code in the same order, so that the fields after any number of timesteps are identical bit for bit to those of the CPU code run with the same number of MPI processes. For this, the GPU kernels are compiled without fused multiply-add instructions (`nvcc -fmad=false`). Building with `make NVCC_FMAD=true` allows them: the results then differ from the CPU in the last bits, and since a timestep is limited by memory bandwidth rather than by arithmetic, the gain is small (less than 1% in our tests).

With [single-precision fields](Build_From_Source.md#floating-point-precision-of-the-fields-and-materials-arrays) (`--enable-single`), the backend stores and updates the fields in single precision, like the CPU code. It evaluates some terms in single precision that the CPU code evaluates in double precision, so its results agree with those of the CPU to single-precision rounding, but not bit for bit. Single precision halves the memory traffic of a timestep, and it is much faster on GPUs with a low double-precision throughput, which includes most consumer GPUs.

### Single precision on the GPU only

A double-precision build of Meep also has the backend `"cuda-single"`, which stores and updates the fields on the GPU in single precision while everything else stays in double precision:

```py
sim = mp.Simulation(..., backend="cuda-single")
```

or `MEEP_BACKEND=cuda-single`. The choice is made at run time, so the same installation runs a simulation in double precision on the CPU or with `"cuda"`, and in single precision with `"cuda-single"`. In a build with `--enable-single`, `"cuda-single"` is the same as `"cuda"`.

With `"cuda-single"`, the GPU holds in single precision every array that is updated at each timestep (the fields, the PML and conductivity auxiliary fields, the polarizations of dispersive materials and the populations of multilevel atoms) and the material arrays that the timestep reads ($\varepsilon^{-1}$, $\chi^{(2)}$, $\chi^{(3)}$, conductivities, PML profiles, and the coefficients of the polarizations), and it updates them with the arithmetic of a single-precision build. In double precision remain: the CPU and all of its arrays, so that the structure, the sources, the analysis after the run (fluxes, Harminv, mode coefficients, near-to-far projections, the adjoint solver) and everything Meep computes on the CPU run in double precision as usual; the DFT fields on the GPU, which are accumulated in double precision from the single-precision field values; the field values that the GPU returns for `get_field_point`, Harminv and `stop_when_fields_decayed`; and the time dependence of the sources, which the CPU evaluates at each timestep. Copies between the CPU and the GPU convert the values on the GPU, so that after a copy to the CPU the CPU arrays hold the single-precision values of the GPU. With MPI, the processes exchange single-precision values (half the bytes of double precision) through MPI or NCCL; all processes must use the same backend.

The results differ from those of double precision by single-precision rounding, accumulated over the run. For typical simulations this is far below the discretization error, as the following comparisons show: each is a tutorial-style computation run with `"cuda-single"` and, for reference, with the CPU code of an `--enable-single` build, compared with the same computation in double precision (with the same number of timesteps).

| Computation (timesteps) | Result compared with double precision | `"cuda-single"` | CPU, `--enable-single` |
|---|---|---|---|
| Transmission around a waveguide bend, `bend-flux.py` at resolution 20 (2.8×10<sup>4</sup>) | transmittance, 100 frequencies: largest absolute error | 9×10<sup>-6</sup> | 3×10<sup>-6</sup> |
| | reflectance, with the incident fields subtracted (`load_minus_flux_data`) | 6×10<sup>-6</sup> | 1×10<sup>-5</sup> |
| Ring resonator modes with Harminv, `ring.py` with inner radius 2 (10<sup>6</sup>) | frequency of the modes with Q = 3.1×10<sup>4</sup>, 1.7×10<sup>5</sup> and 8.1×10<sup>5</sup>: relative error | ≤ 5×10<sup>-9</sup> | ≤ 5×10<sup>-9</sup> |
| | Q of these modes: relative error | 1×10<sup>-6</sup>, 2×10<sup>-7</sup>, 1×10<sup>-4</sup> | 4×10<sup>-6</sup>, 7×10<sup>-4</sup>, 4×10<sup>-3</sup> |
| The same, run 10× shorter (10<sup>5</sup>) | Q of the Q = 1.4×10<sup>5</sup> mode: relative error | 0.11 | 0.12 |
| Slab of a 3-pole Lorentzian material (8×10<sup>4</sup>) | transmittance, 200 frequencies: largest absolute error | 1.5×10<sup>-5</sup> | 1.8×10<sup>-5</sup> |
| Slab of a 10-pole Lorentzian material (8×10<sup>4</sup>) | transmittance, 200 frequencies: largest absolute error | 2.2×10<sup>-5</sup> | 2.4×10<sup>-5</sup> |
| Reflectance of a waveguide taper, `mode-decomposition.py` (3.7×10<sup>4</sup>) | reflectance from the mode coefficients: relative error | 2×10<sup>-5</sup> | 5×10<sup>-4</sup> |
| | reflected mode coefficient: relative error | 1×10<sup>-4</sup> | 4×10<sup>-4</sup> |
| LDOS of a metal cavity, `metal-cavity-ldos.py` (1.2×10<sup>5</sup>) | LDOS from `dft_ldos`: relative error | 2×10<sup>-7</sup> | 3×10<sup>-7</sup> |
| | Q (Harminv): relative error | 2×10<sup>-7</sup> | 6×10<sup>-7</sup> |
| Adjoint gradient of a mode-overlap objective over a 31×31 material grid (`meep.adjoint`) | gradient: relative error (2-norm) | 5×10<sup>-7</sup> | 5×10<sup>-7</sup> |

In the shorter ring run, the high-Q modes decay by only a few percent over the run, and their Q is not determined by it even in double precision: Harminv's Q changes by 25% between 80% and all of the double-precision samples. In single precision, as in double precision, determining a Q of 10<sup>5</sup> requires a run long enough for the mode to decay noticeably. Some computations are more sensitive: the laser of the test `test_multilevel_atom.py` (10<sup>6</sup> timesteps) settles to a different state in single precision, with either `"cuda-single"` or an `--enable-single` build.

On the same GPU, `"cuda-single"` takes its timesteps as fast as `"cuda"` in a single-precision build, and needs about the same GPU memory:

| Simulation (A100 GPU with 40 GB) | `"cuda"`: ms/step, GPU memory | `"cuda-single"` | `"cuda"`, `--enable-single` build |
|---|---|---|---|
| 3D, 192<sup>3</sup> voxels with PML | 2.15 ms, 1756 MiB | 1.29 ms, 1174 MiB | 1.29 ms, 1174 MiB |
| the same with a 3-pole Lorentzian material | 2.36 ms | 1.44 ms | 1.44 ms |
| the same with a 20-pole Lorentzian material | 2.93 ms, 3194 MiB | 1.92–1.98 ms, 2166 MiB | 1.92 ms, 2166 MiB |
| 3D, 384<sup>3</sup> voxels with PML | 14.9 ms, 8566 MiB | 8.33 ms, 5046 MiB | 8.45 ms, 5046 MiB |
| the same with a 3-pole Lorentzian material | 16.3 ms, 9648 MiB | 9.13 ms, 5794 MiB | 9.30 ms, 5794 MiB |
| the same with a 20-pole Lorentzian material | 20.5 ms, 15084 MiB | 10.6–11.7 ms, 9394 MiB | 11.5–12.5 ms, 9394 MiB |
| cylindrical coordinates, m = 1, 512×1024 voxels | 0.51 ms | 0.37 ms | 0.37 ms |
| 2D, 1024<sup>2</sup> voxels | 0.27 ms | 0.19 ms | 0.19 ms |

Performance Tips
----------------

The GPU pays off most for large simulations. For example, a 3d simulation of 200×200×200 voxels with PML and a flux monitor ran 11 times faster on one data-center GPU than the CPU code with MPI on all 44 cores of the same machine. For small simulations, a timestep takes about as long as launching its GPU kernels, a few tens of microseconds, and anything that the CPU does at each timestep adds to that.

-   **Avoid reading the fields on the CPU during the run.** Any function that reads the fields on the CPU while the GPU holds them needs a copy from the GPU. Functions that read whole arrays, such as the [output functions](Python_User_Interface.md#output-functions), `get_array` and the DFT getters, copy the whole fields or DFT data, which is slow if done at every timestep: call them at the end of the run or at intervals with `at_every`. `get_field_point` and the functions built on it, such as `stop_when_fields_decayed` and `Harminv`, copy only the points they read.

-   **Use step functions and stopping conditions that Meep can batch.** Unless a step function or a stopping condition needs to be evaluated at every timestep, `run` takes the timesteps between the moments when they can act in one call, without returning to Python in between. This applies when every stopping condition is a time (`until=T` or `until_after_sources=T`) or `stop_when_fields_decayed`, and every step function is one of `at_beginning`, `at_end` or `at_every` (with any step functions inside), `after_sources` (with only these step functions inside), or `Harminv`. The field values sampled by `stop_when_fields_decayed` and `Harminv` are recorded on the GPU at every timestep of a batch. The results are exactly the same as with a step-by-step loop, which you can force with the environment variable `MEEP_STEP_BATCHING=0`. With any other step function or stopping condition (e.g. `during_sources`, `to_appended`, `in_volume`, `stop_when_energy_decayed`, `stop_when_dft_decayed`, `dft_ldos`, or your own functions), `run` evaluates all of them at every timestep, which adds the overhead of a Python call at each timestep (of the order of 10–100 μs). The timesteps are still taken on the GPU.

-   **Prefer one long `run` to many short ones.** At the end of each `run`, Meep copies the fields back to the CPU (`MEEP_BACKEND_END_SYNC=0` skips this copy; Meep's own functions copy the data they read anyway).

-   **Mind the GPU memory.** The backend keeps the fields, the materials, the PML auxiliary fields and the DFT fields on the GPU. In our tests, 50 million voxels with PML fit on a GPU with 40 GB in double precision. If a simulation does not fit, use several GPUs with MPI or single precision (`backend="cuda-single"` halves the GPU memory of the fields).

AMD GPUs (HIP)
--------------

The same backend can be built with [HIP](https://rocm.docs.amd.com/projects/HIP/en/latest/) for AMD GPUs, by configuring Meep with `--with-hip`, alone or together with `--with-cuda` (see [Build From Source](Build_From_Source.md#cuda)); the x86_64 Linux wheels on PyPI include it too, and need the ROCm 7 runtime on the library path (e.g. `/opt/rocm/lib`) to use it. The backends are named `"hip"` and `"hip-single"`, and the rest of this page applies to them, with [RCCL](https://github.com/ROCm/rccl) (`--with-rccl`) in place of NCCL (`--with-nccl`), `HIP_VISIBLE_DEVICES` in place of `CUDA_VISIBLE_DEVICES`, and `make HIP_FP_CONTRACT=fast` in place of `make NVCC_FMAD=true`. It has been tested on AMD Instinct MI300X GPUs with ROCm 6.4: if Meep is compiled in double precision (the default), the default HIP backend `"hip"` gives results identical bit for bit to those of the CPU code, as `"cuda"` does.

The Backend Interface
---------------------

The GPU backend implements a general interface for accelerator backends, declared in [src/meep/backend.hpp](https://github.com/NanoComp/meep/blob/master/src/meep/backend.hpp). A backend is a C++ object attached to a `fields` object (`fields::use_backend(name)` or `fields::set_backend`) that keeps a device copy of the time-stepped arrays and of the DFT arrays. It implements `attach`, `advance` (take up to *n* timesteps, or decline them), `download` and `upload`, and optionally `gather` (read a few points without a full copy), `advance_with_probes` (record field values at points while stepping), and `unsupported` (the reason for declining, which is the error message when CPU fallback is disabled). The core of Meep keeps the coherence bookkeeping: before the backend's next timestep it uploads what CPU code changed (`fields::host_write`), it downloads data the first time CPU code reads it (`fields::host_read`), and it counts structural changes such as new sources, monitors or materials in epoch counters, so that a backend rebuilds its device data only when something changed, without communication between processes. A backend that declines a timestep leaves it to the CPU code. Backends are registered by name with `register_backend`, and that name is what `Simulation(backend=...)` and `MEEP_BACKEND` accept. The header `backend.hpp` exposes the internals that a backend may use and is not installed: a backend is built together with Meep.

The reference backends `"mock"` and `"mock-probes"` ([src/backend_mock.cpp](https://github.com/NanoComp/meep/blob/master/src/backend_mock.cpp)) take their timesteps with the CPU code, but fill the CPU arrays with NaN while they hold the fields, so that any code that reads the fields without `fields::host_read` produces NaN results. To run the Python tests with the mock backend, skipping the copy at the end of each `run` so that it does not hide such code:

```sh
MEEP_BACKEND=mock MEEP_BACKEND_END_SYNC=0 make check
```

Other tests of backends:

-   [tests/backend_contract.cpp](https://github.com/NanoComp/meep/blob/master/tests/backend_contract.cpp) checks that every registered backend reproduces CPU runs bit for bit, including attaching and detaching in the middle of a run, probes, copies of the fields and epochs under MPI.
-   `MEEP_BACKEND=cuda make check` runs the Python tests on the GPU, and [python/tests/test_cuda_backend.py](https://github.com/NanoComp/meep/blob/master/python/tests/test_cuda_backend.py) compares GPU and CPU runs directly (with `MEEP_GPU_TEST_BACKEND=cuda-single`, the runs of the `"cuda-single"` backend, to single-precision tolerances).
