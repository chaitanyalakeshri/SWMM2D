# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

SWMM2D is a 1D-2D flood modelling engine built on top of EPA SWMM 5.2.4. The project extends the standard SWMM 1D drainage network engine with a 2D surface flood modelling module.

**Design intent:** The 1D and 2D engines should be kept as separate as possible. The 2D module is developed in `src/swmm2d/`. The 1D source (`src/swmm5/`) starts as unmodified EPA SWMM 5.2.4, but modifications may be needed as the 1D-2D coupling strategy evolves. Any changes to 1D source should be minimal and well-documented.

## Build Commands

```bash
# Configure (from project root)
mkdir build && cd build
cmake ..

# Build
cmake --build . --config Release

# Windows with Visual Studio (example)
cmake -G "Visual Studio 17 2022" .. -A x64
cmake --build . --config Release

# Run a simulation
./build/runswmm <input.inp> <report.rpt> [output.out]
```

The build produces:
- `swmm5.dll` / `libswmm5.so` — the 1D engine shared library
- `runswmm` / `runswmm.exe` — command line executable

## Architecture

### Directory Structure

- `src/swmm5/` — EPA SWMM 5.2.4 engine source (55 C files + 22 headers). Prefer not to modify; if changes are needed for 1D-2D coupling, keep them minimal.
- `src/swmm2d/` — 2D flood modelling module (to be developed). All new 2D code goes here.
- `docs/` — Reference manuals, API guide, roadmap

### 1D Engine Architecture (src/swmm5/)

The 1D engine follows a pipeline: **input parsing → runoff → routing → output**.

Key entry points:
- `swmm5.c` — Top-level API (`swmm_open`, `swmm_start`, `swmm_step`, `swmm_end`, `swmm_close`). This is the supervisory control module.
- `swmm5.h` — Public API with all exported function prototypes and enum definitions.
- `main.c` — CLI stub that calls `swmm_run()`.

Core simulation loop (called per time step via `swmm_step`):
1. `runoff.c` — Computes subcatchment runoff quantity/quality
2. `routing.c` — Routes flows through the drainage network
3. `massbal.c` — Mass balance accounting
4. `output.c` — Writes results to binary output file

The `headers.h` file includes all shared headers in a specific order (macros.h → objects.h → globals.h → funcs.h → error.h → text.h → keywords.h). Include order matters — do not rearrange.

Flow routing has three methods:
- `kinwave.c` — Kinematic wave routing
- `dynwave.c` / `dwflow.c` — Dynamic wave routing (Saint-Venant equations)
- `flowrout.c` — Top-level routing control that dispatches to the selected method

Network objects are defined in `objects.h` (nodes, links, subcatchments). Global state is in `globals.h`. All cross-module function prototypes live in `funcs.h`.

### 2D Module Architecture (src/swmm2d/)

The 2D module uses **OpenCL** for GPU-accelerated computation, chosen for cross-vendor GPU support (NVIDIA, AMD, Intel, Apple Silicon via deprecated CL 1.2 drivers).

- `src/swmm2d/gpu/gpu.h` — Backend-agnostic GPU abstraction (context, buffers, kernels, memory transfers).
- `src/swmm2d/gpu/gpu_opencl.c` — OpenCL 1.2 implementation of the GPU interface. Compiled only when `SWMM2D_USE_OPENCL` is defined.

CMake options:
- `SWMM2D_GPU_BACKEND=opencl` (default) — enables OpenCL. Falls back gracefully if OpenCL SDK is not found.
- `SWMM2D_GPU_BACKEND=none` — CPU-only build, no GPU dependency.

The GPU layer uses opaque handles (`GPU_Context`, `GPU_Buffer`, `GPU_Kernel`, `GPU_Program`) so solver code is decoupled from the OpenCL API. If a Vulkan or other backend is needed in the future, it can be added behind the same `gpu.h` interface.

### 2D Module Integration Points

The 2D module will couple with the 1D engine primarily through:
- **Node overflow** — When 1D nodes surcharge/flood, excess volume transfers to the 2D surface domain
- **Inlet capture** — Surface water re-entering the 1D network through inlets (`inlet.c` / `inlet.h`)
- The SWMM API (`swmm5.h`) provides `swmm_getValue`/`swmm_setValue` for reading/writing node depths, flows, and volumes at runtime

### Floating-Point Precision

The 2D GPU solver uses **FP32 (single precision)** for all GPU kernels. The 1D engine uses FP64 (double precision). The 2D solver MUST use **depth as the conserved variable** (not water surface elevation) to avoid catastrophic cancellation at high elevations. FP64 is used for volume/mass balance accumulation on CPU and at the 1D-2D coupling boundary. See `docs/floating_point_precision.md` for full rationale and analysis.

## Key Conventions

- All source is C (not C++). The engine compiles as a shared library (DLL/SO).
- The build system uses CMake (minimum 3.10). OpenMP is optional.
- The 1D engine uses global variables extensively (see `globals.h`). The 2D module should minimize reliance on globals and prefer passing state explicitly.
- SWMM uses US customary units internally and converts at I/O boundaries. Flow unit options: CFS, GPM, MGD, CMS, LPS, MLD.

## Agent Team Structure

This project uses Claude Code agent teams for parallel development. All teammates require **plan approval** from the project lead before implementation.

### Teammates (Full Sessions)

| Role | Scope | Responsibility |
|---|---|---|
| **Research** | Literature, web search | Find references for numerical methods, mesh formats, solver techniques. Feeds findings to Architect. |
| **Architect** | Design decisions | Key architectural decisions (solver equations, numerical schemes, mesh format, I/O formats, project structure). Consults Research. Thinks long-term. |
| **Mesh** | `src/swmm2d/mesh/` | Triangular mesh implementation — data structures, connectivity, boundary conditions |
| **Solver** | `src/swmm2d/solver/` | 2D shallow water equations solver, GPU kernels via `gpu.h` |
| **1D-2D Coupling** | `src/swmm2d/coupling/` | Connects 2D surface to 1D drainage — node overflow, inlet capture, volume exchange |
| **I/O** | `src/swmm2d/io/` | Parsers and writers — mesh input, result output, crash recovery |
| **API** | CLI interface | Exposes implemented features via command-line interface |

### Subagents (On-Demand)

Available to all teammates via `@tester` and `@reviewer`:

| Subagent | Defined in | Purpose |
|---|---|---|
| **tester** | `.claude/agents/tester.md` | Creates and runs tests after code is written |
| **reviewer** | `.claude/agents/reviewer.md` | Reviews code quality, safety, and conventions before marking work complete |

### Coordination Rules

- **Crossroads decisions**: Any teammate facing a design choice must consult the Architect teammate
- **Architect consults Research**: The Architect uses the Research teammate for web searches and literature review
- **File ownership**: Each builder teammate owns specific directories — avoid editing files in another teammate's scope
- **Quality gates**: Teammates should invoke `@tester` after implementing and `@reviewer` before marking tasks complete

### Development Phases

- **Phase 1**: Research + Architect (foundational decisions: numerical scheme, mesh format, I/O format)
- **Phase 2**: Mesh (once Architect decides mesh format and data structures)
- **Phase 3A**: Solver + I/O (once Mesh structures and numerical scheme are decided) — **COMPLETE**
- **Phase 3B**: CPU fallback solver (same SWE solver logic running in plain C loops when OpenCL is unavailable, behind the `gpu.h` abstraction with `SWMM2D_GPU_BACKEND=none`)
- **Phase 4**: 1D-2D Coupling + API (once Solver has a working interface)
- **Phase 5**: Unit system, cross-platform refactor, multi-backend GPU, and Python library
  - **5A — Unit system single source of truth**: Move `unit_convert.h/.c` from `coupling/` to `src/swmm2d/` (shared by all submodules). Use SWMM 1D's `FlowUnits` setting as the single source of truth for units across the entire 2D module. Mesh reader converts user units (ft or m) to SI at load time. 2D solver operates in pure SI internally (m, m/s, m³/s). Result writer converts SI back to user units on output. Coupling boundary converts via the same shared `unit_convert` module. No changes to 1D source. — **COMPLETE**
  - **5B — Platform abstraction layer**: Create a portable OS abstraction (`src/swmm2d/platform/` or modify 1D source) to eliminate platform-specific code scattered across both engines. Replace direct Windows API calls (`_mkdir`, `_tempnam`, `GetFullPathName`, `_fpreset`, `_setmaxstdio`, `__try/__except`) and POSIX equivalents with a single abstraction that compiles cleanly on Windows, Linux, and macOS. Ensure shared library export macros (`DLLEXPORT`) work correctly with MSVC, GCC, and Clang (visibility attributes). Goal: `cmake --build .` succeeds on all three OSes with zero platform #ifdefs in solver/business logic code.
  - **5C — CI/CD pipeline**: Set up GitHub Actions CI **before** further refactoring so every subsequent phase is validated automatically. Two tiers of testing:
    - **Tier 1 (automated, every push/PR)**: GitHub Actions matrix build — compile + test on Windows (MSVC), Ubuntu (GCC), macOS (Clang). CPU fallback tests on all 3 OSes. OpenCL kernel tests via PoCL (open-source OpenCL-on-CPU) on Linux to verify kernel compilation and API correctness without GPU hardware.
    - **Tier 2 (manual, local)**: Developer runs `ctest` locally before merging to test real GPU hardware (NVIDIA via CUDA, AMD/Intel via OpenCL). No self-hosted runners (security risk for public repos).
  - **5D — Solver math single-source**: Extract shared 2D solver math into `solver/kernels_core.inc` (single source of truth for HLLC flux, hydrostatic reconstruction, Manning friction, BCs). Each backend wraps it with thin boilerplate: `kernels.cl` (OpenCL), `gpu_cpu.c` (CPU), `kernels_cuda.cu` (CUDA), `kernels.metal` (Metal). Eliminates the current duplicate math in `kernels.cl` and `gpu_cpu.c`.
  - **5E — Smart GPU selection**: Improve `gpu_init()` to enumerate all platforms/devices, score by type (discrete > integrated), memory size, and compute units. Pick the best GPU automatically. Support user override via `SWMM2D_GPU_DEVICE` environment variable.
  - **5F — CUDA backend**: Add `gpu/gpu_cuda.cu` behind `gpu.h` — unlocks all NVIDIA GPUs, Google Colab, and cloud providers (AWS, Azure, GCP).
  - **5G — Metal backend**: Add `gpu/gpu_metal.m` behind `gpu.h` — unlocks Apple Silicon GPUs (only supported GPU compute path on macOS going forward).
- **Phase 6**: Python library
  - Package as `pyswmm2d/` with ctypes bindings to the shared library. Cross-platform wheels built via GitHub Actions + cibuildwheel for Windows (x64), Linux (x64, aarch64 via manylinux), and macOS (x64, arm64). CPU-only default wheel; optional `[cuda]`, `[opencl]`, `[metal]` extras. Publish to PyPI. Automated wheel builds and PyPI publish on tagged releases.

## Reference Documentation

- `docs/Roadmap.txt` — Module-by-module description of the 1D engine source code
- `docs/api_guide/` — SWMM 5.2.4 API guide with C/Python/Pascal bindings
- `docs/reference_manuals/` — EPA SWMM reference manuals (Hydrology, Hydraulics, Water Quality)
- `docs/apps_manual/` — SWMM applications manual
