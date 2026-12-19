---
title: Installation
---

# Installation

This guide covers everything needed to install dependencies, obtain the `asr` source code, compile the executable and test suite, and configure your runtime environment on a Linux workstation or high-performance computing (HPC) cluster.

---

## 1. System Requirements & Dependencies

`asr` is written in standard-conforming modern Fortran (Fortran 2008/2018) and uses the [Fortran Package Manager (`fpm`)](https://fpm.fortran-lang.org) for dependency resolution, compilation, and testing.

### Required Dependencies

| Component | Minimum / Target Version | Role in `asr` | How it is provided |
|---|---|---|---|
| **Fortran compiler** | Intel `ifx` ≥ 2024.0 *(primary)* | Compiles Fortran 2008/2018 source and OpenMP regions | Intel oneAPI HPC Toolkit |
| **BLAS & LAPACK** | Intel oneMKL *(or OpenBLAS / Netlib)* | Dense linear algebra (`dgesv`, `zheev`, `dsterf`) and threaded kernels | Bundled with Intel oneAPI (`-qmkl=parallel`) |
| **OpenMP** | OpenMP 4.5+ | Parallel complex-energy contour and Brillouin-zone loops | Bundled with compiler (`-qopenmp`) |
| **[fpm](https://fpm.fortran-lang.org)** | ≥ 0.10 | Build system, dependency fetcher, and test runner | Standalone binary, Conda, Pip, or Spack |
| **[libxc](https://libxc.gitlab.io)** | **≥ 7.0** (C library) | LDA (`vbh`, `vwn`, `pw`, `pwmod`) and GGA (`pbe`) exchange–correlation | Installed by the user, see the [libxc installation guide](https://libxc.gitlab.io/installation/) |
| **[toml-f](https://github.com/toml-f/toml-f)** | `v0.5.2` | Validated TOML input parser | **Fetched automatically** by `fpm` on first build (`build/dependencies/toml-f`) |
| **Git** | ≥ 2.0 | Cloning `asr` and fetching `toml-f` | System package manager |

### Optional Dependencies

| Component | Version | Purpose |
|---|---|---|
| **Python 3 + NumPy** | Python ≥ 3.9 | Running the Special Quasirandom Structure generator (`tools/sqs.py`) |
| **[mdBook](https://rust-lang.github.io/mdBook/)** | ≥ 0.4 | Building the HTML user manual (`manual/src/`) via `./tools/build_docs.sh` |
| **[FORD](https://github.com/Fortran-FOSS-Programmers/ford)** | ≥ 7.0 | Building the Fortran API reference (`ford manual/ford.md`) |
| **Graphviz (`dot`)** | any recent | Generating module dependency and call graphs in FORD documentation |

!!! note "Why no Fortran `.mod` files are needed for `libxc`"
    `asr` calls `libxc` exclusively through its stable **C ABI** using Fortran's intrinsic `iso_c_binding` (see [[asr_xc]]). You do **not** need `libxc` Fortran interface modules (`xc_f03_lib_m.mod`), and you do **not** need to recompile `libxc` with `ifx`. Any system or CMake build of `libxc` providing `libxc.so` (or `libxc.a`) is sufficient.

---

## 2. Installing the Dependencies

Choose the installation method below that matches your system (Linux distribution package manager, Conda/Mamba, Spack, or building from source).

### 2.1 Intel oneAPI Compiler (`ifx`) and oneMKL

All development, validation benchmarks, and regression tests target Intel's LLVM-based Fortran compiler (`ifx`) paired with Intel oneMKL.

* **Workstations (Linux installer / repositories)**:
  Install the free **Intel oneAPI Base Toolkit** (for oneMKL) and **Intel oneAPI HPC Toolkit** (for `ifx`) from the [Intel oneAPI downloads page](https://www.intel.com/content/www/us/en/developer/tools/oneapi/toolkits.html) or via your distribution's package manager:

```bash
# Fedora / RHEL / Rocky Linux (after adding the Intel oneAPI yum/dnf repo)
sudo dnf install intel-oneapi-compiler-fortran intel-oneapi-mkl-devel

# Ubuntu / Debian (after adding the Intel oneAPI apt repo)
sudo apt install intel-oneapi-compiler-fortran intel-oneapi-mkl-devel
```

* **HPC Clusters (Environment Modules / Lmod)**:
  Load the compiler and MKL modules provided by your cluster administrator:

```bash
module load intel-oneapi-compilers intel-oneapi-mkl
```

Verify that `ifx` is available after loading the environment:

```bash
source /opt/intel/oneapi/setvars.sh
ifx --version
```

### 2.2 Exchange–Correlation Library (`libxc` ≥ 7)

`libxc` is an external library. Install it as described in the
[libxc installation guide](https://libxc.gitlab.io/installation/); the asr
project does not maintain installation instructions for it. Many distributions
and conda-forge provide packages. Check that the version is at least 7.0, for
example with `pkg-config --modversion libxc`.

What asr needs from the installation:

* `fpm.toml` links against `-lxc` (`link = ["xc"]`). The linker must find
  `libxc.so` or `libxc.a`. For a library outside the system paths, add its
  directory to `LIBRARY_PATH`.
* At run time the loader must find `libxc.so`. For a library outside the system
  paths, add its directory to `LD_LIBRARY_PATH`.
* asr calls only the C interface, so the Fortran interface of libxc is not
  needed and libxc need not be built with `ifx`.

### 2.3 Fortran Package Manager (`fpm`)

Install `fpm` using any of the following methods:

```bash
# Method 1: Single static Linux x86_64 binary (no dependencies required)
mkdir -p "$HOME/.local/bin"
curl -Lo "$HOME/.local/bin/fpm" \
  https://github.com/fortran-lang/fpm/releases/download/v0.12.0/fpm-0.12.0-linux-x86_64-gcc-12
chmod +x "$HOME/.local/bin/fpm"

# Method 2: Conda / Mamba
conda install -c conda-forge fpm

# Method 3: Python pip / pipx
pip install --user fpm

# Method 4: Spack (HPC clusters)
spack install fpm
```

Verify with `fpm --version`. Ensure `$HOME/.local/bin` is on your `PATH`.

---

## 3. Obtaining the Source Code

The official `asr` repository is hosted on GitHub at **<https://github.com/mavensgroup/asr>**.

Clone the repository with Git:

```bash
# Clone via HTTPS
git clone https://github.com/mavensgroup/asr.git
cd asr

# Or clone via SSH (for contributors with SSH keys configured)
git clone git@github.com:mavensgroup/asr.git
cd asr
```

### Repository Layout

| Directory / File | Contents |
|---|---|
| `fpm.toml` | Package manifest (`asr` metadata, `libxc` link target, `toml-f` dependency) |
| `env.sh` | Environment setup script (loads Intel oneAPI, sets compiler/linker flags, defines helper functions) |
| `src/` | Production library modules (`asr_radial`, `asr_xc`, `asr_potpar`, `asr_strconst`, `asr_augspace`, `asr_augcls`, `asr_edc`, `asr_ed3`, `asr_class_scf`, `asr_sro`, `asr_epi`, `asr_spectral`, …) and `src/reference/` (earlier generations and reference numerics) |
| `app/main.f90` | Command-line executable entry point (`asr <input.toml>`) |
| `test/` | Automated fast verification and regression test programs (`test_*.f90`) |
| `test_slow/` | Self-consistent and enumeration tests (`test_*.f90`, run with `asr_test_slow`) |
| `example/` | Ready-to-run TOML input files covering ordered crystals, random alloys, a partially disordered Heusler, short-range order, EPIs, and Bloch spectral functions |
| `data/reference/` | Independent benchmark reference data (Stuttgart LMTO, digitised published DOS) |
| `tools/sqs.py` | Special Quasirandom Structure (SQS) generator script |
| `manual/` | mdBook user manual (`manual/src/`, `manual/book.toml`) and FORD API reference (`manual/ford.md`), built with `./tools/build_docs.sh` into `manual/build/book/` and `manual/ford_api/` |

---

## 4. Building `asr`

### 4.1 Recommended Build Using `env.sh`

From the root of the cloned `asr` repository, source `env.sh` and run `asr_build`:

```bash
source env.sh          # loads Intel oneAPI (ifx, MKL) and defines fpm wrappers
asr_build --tests      # compiles libasr, the asr executable, and all test programs
```

On the first run, `fpm` automatically clones `toml-f` (`v0.5.2`) into `build/dependencies/toml-f` and compiles it alongside `asr`.

#### What `env.sh` configures

`env.sh` sources `/opt/intel/oneapi/setvars.sh` (edit line 2 of `env.sh` if your oneAPI installation lives elsewhere or is loaded via `module load`) and defines `asr_build`, `asr_test`, `asr_test_slow`, `asr_run`, `asr_sync`, and `asr_pull` with the following compiler and linker flags:

```text
FPM_FC      = ifx
ASR_FFLAGS  = -O2 -xHost -g -traceback -qopenmp -qmkl=parallel -free -standard-semantics
              -warn all -fp-model=precise -heap-arrays 1024
ASR_LDFLAGS = -qopenmp -qmkl=parallel
```

| Flag | Why it is used |
|---|---|
| `-O2 -g -traceback` | Full optimization while preserving symbolic line-number tracebacks on runtime errors |
| `-xHost` | Uses the vector instructions of the build machine. The binary may not start on an older processor: build on the machine that runs it, or set `ASR_ARCH` before `source env.sh` (`ASR_ARCH=-xCORE-AVX2`, or `ASR_ARCH=` for any x86-64) |
| `-qopenmp` | Enables OpenMP multi-threading across complex contour points and k-points |
| `-qmkl=parallel` | Links threaded Intel oneMKL for BLAS/LAPACK (`zheev`, `dgesv`, `dsterf`) |
| `-free -standard-semantics` | Free-form Fortran with strict F2018 standard semantics (including value-initialized module variables and reallocation on assignment) |
| `-fp-model=precise` | Prevents unsafe floating-point associative rearrangements that would break reproducibility of Lanczos recursion and SCF mixing |
| `-heap-arrays 1024` | Allocates temporary arrays larger than 1 MB on the heap rather than the thread stack, preventing stack overflows in deep augmented-space recursions |

### 4.2 Installing the `asr` Binary onto Your `PATH`

To run `asr <input.toml>` directly from any working directory without invoking `fpm`, install the compiled executable into `~/.local/bin` (or any prefix on your `PATH`):

```bash
source env.sh
fpm install --compiler ifx \
            --flag "$ASR_FFLAGS" \
            --link-flag "$ASR_LDFLAGS" \
            --prefix "$HOME/.local"
```

This places the binary at `~/.local/bin/asr`. Verify with:

```bash
which asr
```

### 4.3 Building on Air-Gapped HPC Nodes (Offline Build)

Compute or compile nodes without external internet access cannot fetch `toml-f` from GitHub during `fpm build`. On a login node with internet access (or on your workstation before syncing), pre-fetch the dependency once:

```bash
# On a machine/node with internet access:
git clone --depth 1 --branch v0.5.2 https://github.com/toml-f/toml-f.git build/dependencies/toml-f
```

Once `build/dependencies/toml-f` exists, `asr_build` runs completely offline.

!!! warning "Stale build objects after a module signature change"
    `fpm`'s incremental dependency scanner tracks module `.mod` files, but can occasionally retain stale `.o` objects if a procedure interface or derived-type layout changes during development. If you encounter unexplained link or runtime errors after modifying code in `src/`, wipe the build cache and recompile:

        rm -rf build/ifx_*
        asr_build --tests

---

## 5. Verifying the Installation

Always run the automated test suite after building on a new machine to verify the radial solver, `libxc` linkage, structure constants, k-space tetrahedron integration, and augmented-space recursion:

```bash
export OMP_NUM_THREADS=16
asr_test
```

The fast test suite (`test/`, 45 programs) runs in **≈ 1.5 minutes on 18 cores**. You can also run individual test executables by name for a fast check (a few seconds):

```bash
asr_test test_radial       # hydrogenic levels to 1e-10 Ry; He/Ne vs NIST LDA to 3e-7 Ha
asr_test test_augn         # n-component augmented space vs exact configuration average (1e-14)
asr_test test_asa_ag       # self-consistent fcc Ag against Stuttgart LMTO reference
```

For the 15 longer self-consistent and enumeration tests in `test_slow/`, run `asr_test_slow` (or `fpm run --example test_augspace`).

Every test program prints `passed N, failed 0.` and exits with status `0`. Next, run an end-to-end smoke test on an example input (e.g. ordered B2 CuZn, ≈ 30–40 s on a workstation):

```bash
mkdir -p /tmp/asr_smoke && cp example/cuzn_b2.toml /tmp/asr_smoke/
asr_run -- /tmp/asr_smoke/cuzn_b2.toml
```

This writes `asr.out`, `asr.json`, and `cuzn_b2_dos.dat` into `/tmp/asr_smoke/`.

---

## 6. Runtime Environment & Command-Line Usage

### Command-Line Syntax and Exit Codes

```bash
asr <path/to/input.toml>
# or via fpm:
asr_run -- <path/to/input.toml>
```

`asr` accepts **one** positional argument: the path to a TOML input file. All output files (`asr.out`, `asr.json`, `*_dos.dat`, and optionally `epi.toml`, `spectral.dat`, saved potentials, or `params.dat` for `kspace`) are written **in the same directory as the input file**.

| Exit Code | Meaning |
|---|---|
| `0` | Calculation finished normally and (for self-consistent kinds) SCF converged within `tolerance` |
| `1` | Input validation error — diagnostic printed to stdout as `asr: input error: <reason>` |
| `2` | Invalid command-line invocation (not called with exactly one argument) |
| `3` | SCF loop reached `max_iterations` without meeting `tolerance` |

### OpenMP Threading and Stack Size

Energy contour integrations (`[asr] contour_points`), k-space meshes, and energy-dependent Lanczos recursions are parallelized with OpenMP. Before running calculations, set the thread count and give each OpenMP worker thread adequate stack space:

```bash
export OMP_NUM_THREADS=16      # set to physical core count
export OMP_STACKSIZE=256M      # recommended for deep augmented-space recursions
ulimit -s unlimited            # lift primary thread stack limit
```

The active thread count is recorded at the top of `asr.out`.

---

## 7. Building This Documentation

To build the HTML user manual (mdBook) and Fortran API reference (FORD) locally from the source tree:

```bash
pip install --user ford
# Install mdbook (e.g. cargo install mdbook, or download a release binary)
# Optional: install Graphviz ('dot') if you want call/module dependency graphs
# sudo dnf install graphviz   (Fedora)
# sudo apt install graphviz   (Ubuntu/Debian)

./tools/build_docs.sh
xdg-open manual/build/book/index.html
# Or serve locally with live reload:
./tools/build_docs.sh --serve
```

Set `graph: true` in `manual/ford.md` if Graphviz is installed and you wish to generate interactive dependency diagrams across modules and procedures.

---

## 8. Troubleshooting Installation Issues

| Symptom | Cause | Fix |
|---|---|---|
| `ifx: command not found` | Intel oneAPI environment not loaded | Run `source /opt/intel/oneapi/setvars.sh` (or `source env.sh`), or load your cluster's oneAPI module |
| `ld: cannot find -lxc` | Linker cannot find `libxc.so` or `libxc.a` | Install `libxc-devel` (`dnf`) / `libxc-dev` (`apt`), or append the `libxc` library directory to `LIBRARY_PATH` |
| `libxc.so.15: cannot open shared object file` | Runtime loader cannot find `libxc.so` | Append the `libxc` library directory (e.g. `~/.local/lib64`) to `LD_LIBRARY_PATH` |
| `forrtl: severe (174): SIGSEGV` on large runs | Thread stack exhausted in Lanczos recursion | Run `ulimit -s unlimited`, set `export OMP_STACKSIZE=256M`, and keep `-heap-arrays 1024` |
| Link/runtime errors after pulling commits | Stale `.mod` or `.o` files in `build/` | Clean and rebuild: `rm -rf build/ifx_* && asr_build --tests` |

Next step: head to the **[Quick start](quickstart.html)** to run four progressively richer calculations (ordered B2 CuZn, ferromagnetic B2 FeCo, random bcc CuZn, and partially disordered L2\(_1\) Heusler).
