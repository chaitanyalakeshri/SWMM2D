# gpu/ — GPU Compute Abstraction Layer

This module provides a backend-agnostic GPU interface used by the solver.

## Current State

- `gpu.h` — Complete abstraction interface with opaque handles
- `gpu_opencl.c` — OpenCL 1.2 implementation (compiled when `SWMM2D_USE_OPENCL` is defined)

## Design

The layer uses opaque handles (`GPU_Context`, `GPU_Buffer`, `GPU_Kernel`, `GPU_Program`) so solver code never calls OpenCL directly. If a different backend (e.g., Vulkan compute) is needed later, it can be added behind the same `gpu.h` interface.

## Rules

- Solver code must use `gpu.h` functions only — no direct OpenCL calls outside this directory
- OpenCL 1.2 target (widest cross-vendor support including older drivers)
- All GPU buffer data is FP32 (float)
- New backends are added as separate `gpu_<backend>.c` files implementing the same interface
