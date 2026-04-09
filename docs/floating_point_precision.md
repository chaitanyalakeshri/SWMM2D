# Floating-Point Precision Strategy for SWMM2D

## Decision: Single Precision (FP32) for 2D GPU Solver

The 2D shallow water equation solver uses single-precision (FP32, 32-bit) floating-point arithmetic on the GPU. The 1D engine (EPA SWMM 5.2.4) uses double-precision (FP64, 64-bit) throughout its computations.

## Rationale

### 1. GPU Performance

- Consumer GPUs (AMD, NVIDIA, Intel) deliver FP32 throughput at up to **16x the rate of FP64**. Scientific/datacenter GPUs are needed for reasonable FP64 performance, making FP64 impractical for most end users.
- The 2D solver is memory-bandwidth bound. Halving data size from 8 bytes (FP64) to 4 bytes (FP32) directly improves throughput and reduces GPU memory consumption by ~50%.

### 2. Sufficient Precision for Flood Modelling

FP32 provides ~7 significant decimal digits. Typical 2D flood model quantities:

| Quantity    | Range          | FP32 Precision  |
|-------------|----------------|-----------------|
| Water depth | 0.001 – 10 m   | ~0.000001 m     |
| Velocity    | 0.0 – 20 m/s   | ~0.000002 m/s   |
| Timestep    | 0.01 – 1.0 s   | ~0.0000001 s    |

These precision levels are far below other sources of uncertainty in the model.

### 3. Error Budget Context

| Source of Error               | Typical Magnitude   |
|-------------------------------|---------------------|
| DEM (terrain) accuracy        | +/- 0.1 to 1.0 m   |
| Manning's roughness uncertainty | +/- 20–50%        |
| Rainfall input uncertainty    | +/- 10–30%          |
| Mesh resolution effects       | variable, > 0.01 m  |
| **FP32 rounding (depth-based)** | **~0.000001 m**   |

Floating-point rounding error is **orders of magnitude smaller** than every other source of uncertainty in a typical flood model.

### 4. Research Support

- GPU-accelerated 2D flood solvers widely use FP32 for shallow water equation computations.
- Research (Kloewer et al., 2020) demonstrated that even FP16 (half precision) can work for shallow water equations with appropriate mitigation, and that FP32 errors are *"entirely masked by initial condition, model, or discretization error."*

## High-Elevation Precision Concern

> **IMPORTANT:** The choice of conserved variable directly affects whether FP32 is safe at high elevations.

### Problem: Water Surface Elevation as Conserved Variable

If the solver stores and operates on water surface elevation (WSE), precision is lost at high-elevation sites due to **catastrophic cancellation** when computing depth:

```
depth = WSE - ground_elevation
```

Example at elevation 10,000 m:
- FP32 precision at 10,000 = ~0.001 m (only 3 decimal places)
- A depth of 0.05 m retains only 1–2 significant digits
- This causes mass balance errors and potential numerical instability

| Elevation (m) | FP32 Precision | Usable Depth Digits |
|----------------|----------------|---------------------|
| 1              | ~0.0000001 m   | 6                   |
| 10             | ~0.000001 m    | 5                   |
| 100            | ~0.00001 m     | 4                   |
| 1,000          | ~0.0001 m      | 3                   |
| 10,000         | ~0.001 m       | 2                   |
| 100,000        | ~0.01 m        | 1                   |

### Solution: Use Depth as the Conserved Variable

The 2D solver **MUST** use water depth (not water surface elevation) as its primary conserved variable in the explicit solution scheme.

When depth is stored directly:
- Depths of 0.001 to 10 m always retain ~7 significant digits
- No large-number subtraction occurs
- Precision is independent of terrain elevation
- The solver works correctly at any elevation

Water surface elevation is computed only when needed for output or coupling:
```
WSE = ground_elevation + depth
```
This addition does not lose precision in the same way subtraction does.

## Precision Boundaries in SWMM2D

| Component                        | Precision | Reason                                      |
|----------------------------------|-----------|---------------------------------------------|
| 2D GPU kernels (SWE solver)      | FP32      | Performance; sufficient accuracy             |
| 2D volume/mass balance accumulation | FP64   | Accumulated sums on CPU; prevents long-simulation drift |
| 1D engine (SWMM 5.2.4)          | FP64      | Existing codebase; no change                 |
| 1D-2D coupling interface         | FP64      | Matches 1D engine; cast FP32<->FP64 at boundary |
| Binary output files              | FP32      | Disk space; matches 1D output practice       |

## References

- Kloewer, M., Duben, P.D., Palmer, T.N. (2020). *"Number Formats, Error Mitigation, and Scope for 16-Bit Arithmetics in Weather and Climate Modeling Analyzed With a Shallow Water Model."* Journal of Advances in Modeling Earth Systems, 12(10). doi:10.1029/2020MS002246
