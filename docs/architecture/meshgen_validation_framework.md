# Meshgen Validation and Logging Framework

## Problem

The current mesh generator uses scattered `fprintf(stderr, ...)` calls for all reporting. This has several issues:

1. **Not consumer-agnostic** -- stderr output is fine for CLI but unusable for API callers, GUIs, or Python bindings.
2. **No structured error info** -- callers get an integer error code but no details about *what* went wrong (e.g., "AOI extends 50m beyond DEM eastern edge").
3. **No pre-meshing validation** -- the pipeline starts reading the DEM before checking whether the AOI polygon even falls within it.
4. **No warning collection** -- issues like "5 vertices fell on nodata cells" are printed and lost.

## Design Goals

- Pure C, no allocator tricks -- just malloc/realloc/free.
- Consumer-agnostic: a struct of log entries that any consumer can inspect.
- Minimal API surface: one log struct, one init, one add-entry function, one free.
- Non-invasive integration: passes through existing functions via pointer, does not change `meshgen_generate()` return type.
- Fail-fast on errors by default, but all pre-meshing checks run to completion so all issues are reported at once.

## Data Structures

### Severity Enum

```c
typedef enum {
    MESHGEN_LOG_INFO    = 0,   /* Progress, statistics                    */
    MESHGEN_LOG_WARNING = 1,   /* Non-fatal issue (meshing continues)     */
    MESHGEN_LOG_ERROR   = 2    /* Fatal issue (meshing aborts)            */
} MeshGenLogLevel;
```

### Log Entry

```c
typedef struct {
    MeshGenLogLevel level;     /* INFO / WARNING / ERROR                  */
    int             code;      /* Error code (MESHGEN_ERR_* or 0 for info)*/
    char            message[256]; /* Human-readable message               */
} MeshGenLogEntry;
```

Fixed-size message buffer (256 chars) avoids per-entry malloc. Messages are snprintf-truncated if too long -- this is acceptable for diagnostic text.

### Log Container

```c
typedef struct {
    MeshGenLogEntry *entries;  /* Dynamic array of log entries            */
    int              count;    /* Number of entries                       */
    int              capacity; /* Allocated slots                         */
    int              has_error;/* 1 if any ERROR-level entry was added    */
} MeshGenLog;
```

### API Functions

```c
/* Initialize a log (caller provides stack or heap-allocated MeshGenLog) */
void meshgen_log_init(MeshGenLog *log);

/* Add an entry. Uses printf-style formatting. Returns 0 on success. */
int meshgen_log_add(MeshGenLog *log, MeshGenLogLevel level, int code,
                    const char *fmt, ...);

/* Convenience macros */
#define meshgen_log_info(log, fmt, ...) \
    meshgen_log_add((log), MESHGEN_LOG_INFO, 0, (fmt), ##__VA_ARGS__)
#define meshgen_log_warn(log, code, fmt, ...) \
    meshgen_log_add((log), MESHGEN_LOG_WARNING, (code), (fmt), ##__VA_ARGS__)
#define meshgen_log_error(log, code, fmt, ...) \
    meshgen_log_add((log), MESHGEN_LOG_ERROR, (code), (fmt), ##__VA_ARGS__)

/* Free internal allocations (entries array). Does not free the MeshGenLog itself. */
void meshgen_log_free(MeshGenLog *log);

/* Count entries at a given level */
int meshgen_log_count(const MeshGenLog *log, MeshGenLogLevel level);
```

## Integration with Existing API

### MeshGenConfig Changes

Add an optional log output pointer:

```c
typedef struct {
    /* ... existing fields ... */

    /* Validation/logging output (optional, can be NULL) */
    MeshGenLog  *log;          /* Receives structured log entries.
                                  If NULL, messages go to stderr only.
                                  Caller owns this struct and must call
                                  meshgen_log_free() after inspecting. */
} MeshGenConfig;
```

When `config->log` is NULL, the framework falls back to `fprintf(stderr, ...)` -- preserving backward compatibility and keeping CLI usage simple.

### meshgen_generate() Changes

The return value stays the same (int error code). The log is an *additional* output channel, not a replacement. The pipeline becomes:

```
meshgen_generate(config):
    1. meshgen_log_init(log)                    // if log != NULL
    2. Run ALL pre-meshing validations
       - Each check adds entries to log
       - If any ERROR entries, return first error code immediately
    3. Read DEM (log INFO messages for progress)
    4. Run pre-meshing spatial checks (AOI vs DEM extent)
       - If ERROR, cleanup and return
    5. Compute size field (log progress)
    6. Run Delaunay mesher (log progress + warnings)
    7. Post-meshing quality checks (log warnings for degenerate triangles, etc.)
    8. Return MESHGEN_OK
```

### Internal Logging Helper

To avoid changing every existing `fprintf(stderr, ...)` call at once, a bridging macro routes messages to both stderr (if verbosity allows) and the log struct (if non-NULL):

```c
/* Used inside meshgen.c and meshgen_delaunay.c */
static inline void meshgen_report(MeshGenLog *log, int verbosity,
                                   MeshGenLogLevel level, int code,
                                   const char *fmt, ...)
{
    va_list ap;

    /* Always add to structured log if available */
    if (log) {
        va_start(ap, fmt);
        /* meshgen_log_addv() is the va_list variant */
        meshgen_log_addv(log, level, code, fmt, ap);
        va_end(ap);
    }

    /* Also print to stderr based on verbosity */
    int min_verbosity = (level == MESHGEN_LOG_ERROR) ? 0 :
                        (level == MESHGEN_LOG_WARNING) ? 0 : 1;
    if (verbosity >= min_verbosity) {
        const char *prefix = (level == MESHGEN_LOG_ERROR)   ? "ERROR" :
                             (level == MESHGEN_LOG_WARNING) ? "WARNING" :
                                                              "meshgen";
        fprintf(stderr, "%s: ", prefix);
        va_start(ap, fmt);
        vfprintf(stderr, fmt, ap);
        va_end(ap);
        fprintf(stderr, "\n");
    }
}
```

This means:
- Errors/warnings always print to stderr (verbosity >= 0).
- Info messages print when verbosity >= 1.
- All messages are captured in the log struct regardless of verbosity.

## Pre-Meshing Validation Checks

These run before any expensive computation. All checks execute even if earlier ones fail, so the caller sees all problems at once.

| # | Check | Severity | Error Code | Details |
|---|-------|----------|------------|---------|
| 1 | Polygon has >= 3 vertices | ERROR | `MESHGEN_ERR_POLYGON` | Already exists, move to validator |
| 2 | Polygon is not self-intersecting | ERROR | `MESHGEN_ERR_POLYGON` | Already exists in delaunay code |
| 3 | `area_min > 0`, `area_max > 0`, `area_min < area_max` | ERROR | `MESHGEN_ERR_PARAMS` | Already exists |
| 4 | `height_threshold > 0` | ERROR | `MESHGEN_ERR_PARAMS` | Already exists |
| 5 | DEM file exists and is readable | ERROR | `MESHGEN_ERR_DEM_NOT_FOUND` | Already exists |
| 6 | DEM has valid data (not all nodata) | ERROR | `MESHGEN_ERR_DEM_DATA` | Already exists |
| 7 | **AOI polygon fully inside DEM extent** | ERROR | `MESHGEN_ERR_POLYGON` | **NEW** -- first check to implement |
| 8 | Hole polygons have >= 3 vertices each | ERROR | `MESHGEN_ERR_HOLE` | Already exists |
| 9 | Output path or output_mesh is set | ERROR | `MESHGEN_ERR_OUTPUT` | Already exists |

### AOI-in-DEM Check (Check #7) -- Implementation Detail

```c
/**
 * Verify that every vertex of the AOI polygon falls within the DEM extent.
 *
 * DEM extent is defined by:
 *   x_min = origin_x - 0.5 * pixel_size_x
 *   x_max = origin_x + (width - 0.5) * pixel_size_x
 *   y_max = origin_y + 0.5 * pixel_size_y
 *   y_min = origin_y - (height - 0.5) * pixel_size_y
 *
 * If any vertex is outside, log an ERROR with the vertex index and coordinates,
 * plus the DEM extent for context.
 */
```

The check tests all polygon vertices against the DEM bounding box. A vertex outside the DEM means unreliable elevation interpolation and potential nodata artifacts.

## During-Meshing Checks

These are logged as warnings or info during the meshing pipeline:

| Check | Severity | When |
|-------|----------|------|
| Boundary edge count after CDT | INFO | After CDT construction |
| Encroached segment count | INFO | During Ruppert's refinement |
| Vertices on nodata DEM cells | WARNING | During elevation interpolation |
| Degenerate triangles (near-zero area) | WARNING | Post-refinement quality check |
| Minimum angle below threshold | WARNING | Quality report |
| Triangle count and vertex count | INFO | After meshing completes |

## Post-Meshing Quality Summary

The existing quality report (currently printed to stderr) will also be captured as INFO log entries so API consumers can access mesh statistics programmatically.

## File Layout

All new code goes in `src/swmm2d/meshgen/`:

```
src/swmm2d/meshgen/
    meshgen_log.h       # MeshGenLog, MeshGenLogEntry, MeshGenLogLevel,
                        # meshgen_log_init/add/free/count API
    meshgen_log.c       # Implementation of the log API
    meshgen_validate.h  # meshgen_validate_config(), meshgen_validate_aoi_dem()
    meshgen_validate.c  # All pre-meshing validation checks
    meshgen.h           # Add MeshGenLog *log field to MeshGenConfig
    meshgen.c           # Wire validation + log into pipeline
```

The `meshgen_log.h/c` module is self-contained with no dependencies beyond stdlib. The `meshgen_validate.h/c` module depends on `meshgen_log.h`, `meshgen.h`, and `dem_reader.h`.

## Consumer Usage Examples

### CLI (current behavior, no changes needed)

```c
MeshGenConfig cfg;
meshgen_config_defaults(&cfg);
cfg.dem_file = "terrain.tif";
// ... set other fields ...
// cfg.log is NULL (default) -- messages go to stderr as before
int err = meshgen_generate(&cfg);
```

### CLI with structured log inspection

```c
MeshGenLog log;
meshgen_log_init(&log);

MeshGenConfig cfg;
meshgen_config_defaults(&cfg);
cfg.log = &log;
// ... set other fields ...
int err = meshgen_generate(&cfg);

if (err != MESHGEN_OK) {
    for (int i = 0; i < log.count; i++) {
        if (log.entries[i].level == MESHGEN_LOG_ERROR) {
            fprintf(stderr, "FAIL: %s\n", log.entries[i].message);
        }
    }
}
meshgen_log_free(&log);
```

### API / Python bindings (future)

```c
MeshGenLog log;
meshgen_log_init(&log);
cfg.log = &log;
cfg.verbosity = 0;  // suppress stderr output

int err = meshgen_generate(&cfg);

// Return log entries to Python as list of dicts
for (int i = 0; i < log.count; i++) {
    // expose: level, code, message
}
meshgen_log_free(&log);
```

## Migration Strategy

1. **Phase 1**: Add `meshgen_log.h/c` and `meshgen_validate.h/c`. Add `log` field to `MeshGenConfig`. Wire validation into `meshgen_generate()`. Implement AOI-in-DEM check. Existing `fprintf` calls remain unchanged.
2. **Phase 2** (future): Gradually migrate existing `fprintf(stderr, ...)` calls in `meshgen.c` to use `meshgen_report()` so they are captured in the log. This is incremental and non-breaking.
3. **Phase 3** (future): Migrate `meshgen_delaunay.c` logging by passing `MeshGenLog*` through `MeshGenDelaunayConfig`.

## Design Decisions

1. **Fixed-size message buffer (256 chars)**: Avoids per-entry malloc. Diagnostic messages rarely exceed this. If they do, snprintf truncates gracefully.
2. **Log is optional (NULL = stderr fallback)**: Zero-cost for CLI users who don't care about structured output. No API break.
3. **All pre-meshing checks run to completion**: User sees all problems at once instead of fix-one-rerun-fix-another.
4. **Separate validation module**: Keeps validation logic out of the main pipeline code. Easy to add new checks by adding a function and calling it from `meshgen_validate_config()`.
5. **No heap allocation for MeshGenLog itself**: Caller can stack-allocate it. Only the internal entries array is heap-allocated.
