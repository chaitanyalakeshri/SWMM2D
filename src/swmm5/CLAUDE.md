# src/swmm5/ — EPA SWMM 5.2.4 Engine

This directory contains the unmodified EPA SWMM 5.2.4 source code (55 C files + 22 headers).

## Rules

- **Do not modify files here unless absolutely necessary** for 1D-2D coupling.
- Any modification must be minimal, well-documented with comments, and approved by the Architect teammate.
- Keep a record of every change in the commit message explaining why the 1D source was modified.

## Key Files for 1D-2D Coupling

These are the files most likely to need interaction (read, not necessarily modify):

- `swmm5.c` / `swmm5.h` — Public API: `swmm_open`, `swmm_start`, `swmm_step`, `swmm_end`, `swmm_close`, `swmm_getValue`, `swmm_setValue`
- `routing.c` — Flow routing per time step; the 2D step will be called alongside this
- `node.c` — Node properties and flooding/surcharge behavior
- `inlet.c` / `inlet.h` — Inlet capture from surface to sewer
- `objects.h` — Data structures for nodes, links, subcatchments
- `globals.h` — Global state variables
- `funcs.h` — Cross-module function prototypes

## Include Order

`headers.h` includes shared headers in a specific order: `macros.h` -> `objects.h` -> `globals.h` -> `funcs.h` -> `error.h` -> `text.h` -> `keywords.h`. Do not rearrange.

## Architecture Reference

See `docs/Roadmap.txt` for a module-by-module description of the entire 1D engine.
