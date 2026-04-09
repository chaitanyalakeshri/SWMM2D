# Phase 4: 1D-2D Coupling Design Decisions

## Overview

Phase 4 connects the 1D SWMM drainage engine to the 2D SWE surface solver,
enabling coupled flood simulation. The design is informed by literature review
of established 1D-2D urban drainage models and experimental calibration studies.

---

## Decision 1: External Orchestrator (Minimal 1D Modification)

**Choice:** An orchestrator in `src/swmm2d/coupling/` drives both engines through their public APIs.

**Rationale:** Keeps the 1D source (`src/swmm5/`) as close to unmodified EPA SWMM 5.2.4 as possible. The orchestrator uses:
- 1D: `swmm_open/start/step/end/close` + `swmm_getValue/setValue`
- 2D: `solver2d_init/step/read_state/set_state/destroy`

**1D modifications (minimal):**
- `swmm5.h/c`: Added `swmm_disableNodePonding()` API function (1 function, ~6 lines)
- `swmm5.def`: Export for the new function
- `main.c`: Added `--coupled` dispatch (~5 lines, following existing `--meshgen` pattern)

---

## Decision 2: Head-Dependent Weir/Orifice Exchange

**Choice:** Four flow regime equations with asymmetric coefficients and smooth cosine transition.

**Rationale:** Simple volume dumping is physically incorrect. Research (Russo/Gomez/Djordjevic 2017, Rubinato et al. 2017) shows that exchange flow is head-dependent:

### Flow Regimes

| Regime | Condition | Equation |
|--------|-----------|----------|
| Free weir surcharge | H_1d > Z_crest, H_2d < Z_crest | Q = +C_w * L * sqrt(2g) * (H_1d - Z_crest)^1.5 |
| Submerged orifice surcharge | Both > Z_crest, H_1d > H_2d | Q = +C_d_s * A * sqrt(2g * (H_1d - H_2d)) |
| Free weir drainage | H_2d > Z_crest, H_1d < Z_crest | Q = -C_w * L * sqrt(2g) * (H_2d - Z_crest)^1.5 |
| Submerged orifice drainage | Both > Z_crest, H_2d > H_1d | Q = -C_d_d * A * sqrt(2g * (H_2d - H_1d)) |

Where: L = pi * D (weir perimeter), A = pi/4 * D^2 (orifice area), positive Q = 1D->2D.

### Asymmetric Coefficients (Rubinato et al. 2017)

| Coefficient | Default | Description |
|-------------|---------|-------------|
| C_w | 0.40 | Weir discharge coefficient |
| C_d_surcharge | 0.60 | Orifice, sewer -> surface |
| C_d_drainage | 0.15 | Orifice, surface -> sewer (4x lower!) |

The drainage coefficient being much lower than surcharge is a key finding from
experimental calibration — commonly used equal coefficients overestimate re-entry flow.

### Smooth Transition

Cosine blend between weir and orifice regimes based on submergence ratio:
```
submergence = (h_down - Z_crest) / (h_up - Z_crest)
w = 0.5 * (1 - cos(pi * submergence))
Q = (1-w) * Q_weir + w * Q_orifice
```

---

## Decision 3: Subcycling with Per-Substep Exchange Recomputation

**Choice:** 1D routing step is the outer loop. 2D subcycles within each 1D step.

**Rationale:** The 2D CFL-limited timestep is typically much smaller than the 1D routing step. Recomputing exchange each 2D substep (using updated 2D depth + fixed 1D head) prevents over-draining naturally — as depth drops, the exchange decreases.

### Stability Measures

| Measure | Implementation |
|---------|---------------|
| Under-relaxation | Q = alpha * Q_new + (1-alpha) * Q_prev, alpha=0.6 |
| Flow capping | Q <= 0.9 * V_available / dt_sub (for drainage only) |
| Per-substep recompute | Prevents over-draining without explicit caps |
| FP64 accumulation | All volume tracking in double precision |

---

## Decision 4: Spatial Mapping via Point-in-Triangle

**Choice:** Grid-accelerated point-in-triangle lookup using barycentric coordinates.

**Rationale:** Node (x,y) from SWMM `.inp` [COORDINATES] must be mapped to 2D mesh cells. A regular grid overlay provides O(1) amortized lookup. Barycentric coordinate test is exact and handles edge cases.

---

## Decision 5: Separate Config File

**Choice:** `runswmm --coupled <config.ini>` with INI-style config.

**Config sections:**
- `[files]`: paths to .inp, .rpt, .out, mesh, results
- `[coupling]`: exchange coefficients, manhole diameter
- `[solver2d]`: CFL, h_dry, max_dt
- `[output]`: report interval

---

## Decision 6: Disable SWMM Internal Ponding at Coupled Nodes

**Choice:** Call `swmm_disableNodePonding(index)` at initialization.

**Rationale:** SWMM's internal ponding mechanism (`pondedArea`) stores excess water
above the node's maximum depth. When coupling with a 2D surface, this would
double-count the ponded volume — both SWMM and the 2D solver would store it.
Setting `pondedArea = 0` at coupled nodes forces all surface storage to be
handled by the 2D domain.

---

## Decision 7: Orchestrator Manages 2D Substep Loop

**Choice:** The coupling orchestrator calls `solver2d_step()` in a loop, injecting exchange source terms between each substep.

**Rationale:** This avoids modifying the solver module. The exchange is applied as depth modifications between 2D steps, maintaining separation of concerns.

---

## Key References

- Russo, Gomez, Djordjevic (2017) — J. Hydrology — Exchange equation calibration
- Rubinato et al. (2017) — J. Hydrology — Drainage C_d = 0.12-0.17
- Bermudez et al. (2024) — IberSWMM+ — Closest analog implementation
- TUFLOW-SWMM — 1D-2D linking theory
- Leandro et al. (2021) — HESS — Comprehensive review of urban flood models
