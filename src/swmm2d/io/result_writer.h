/**
 * @file result_writer.h
 * @brief Binary result writer for SWMM2D simulation output (.s2d format).
 *
 * Writes per-cell simulation results (depth, velocity, WSE) to a custom
 * binary format designed for incremental writes, random access by time step,
 * and crash recovery.
 *
 * Binary layout:
 *   [Header]  (version 2)
 *     "S2D\0" magic (4 bytes), version (uint32), header_size (uint32),
 *     num_cells (uint32), num_vars (uint32), var_ids (uint32 * num_vars),
 *     unit_system (uint32), mesh_path (null-terminated string),
 *     zero-padding to 8-byte alignment.
 *
 *   [Frame 0..N-1]  (each at a fixed size: 8 + 4 * num_vars * num_cells)
 *     time (float64), data (float32[num_vars * num_cells]) variable-by-variable.
 *
 *   [Frame Index]  (written by result_writer_close)
 *     num_frames (uint32), offsets (int64 * num_frames), "IDX\0" marker (4 bytes).
 *
 * Crash safety: each frame is flushed after writing. If the process crashes,
 * all completed frames survive. The index is optional -- recovery can scan
 * forward by known frame size.
 */

#ifndef SWMM2D_RESULT_WRITER_H
#define SWMM2D_RESULT_WRITER_H

#include <stdint.h>
#include "../unit_convert.h"

/* ---- Variable IDs ------------------------------------------------------- */

#define RESULT_VAR_DEPTH  0
#define RESULT_VAR_VX     1
#define RESULT_VAR_VY     2
#define RESULT_VAR_WSE    3

/* ---- Error codes -------------------------------------------------------- */

#define RESULT_WRITE_OK          0
#define RESULT_WRITE_ERR_FILE   -20
#define RESULT_WRITE_ERR_ALLOC  -21
#define RESULT_WRITE_ERR_IO     -22
#define RESULT_WRITE_ERR_NULL   -23

/* ---- Limits ------------------------------------------------------------- */

#define RESULT_MAX_VARS   8

/* ---- Opaque writer handle ----------------------------------------------- */

typedef struct ResultWriter_S ResultWriter;

/* ---- Public API --------------------------------------------------------- */

/**
 * Open a result file for writing. Writes the header immediately.
 *
 * @param filepath     Path to the output .s2d file.
 * @param num_cells    Number of mesh cells (must be > 0).
 * @param num_vars     Number of output variables (1..RESULT_MAX_VARS).
 * @param var_ids      Array of variable IDs [num_vars].
 * @param mesh_path    Path to the mesh file (stored in header, can be relative).
 * @param unit_sys     Unit system for output (UNIT_SYS_SI or UNIT_SYS_US).
 *                     If UNIT_SYS_US, frame data is converted from SI to US
 *                     customary units before writing.
 * @param flow_units   SWMM flow unit code (0-5), stored in header for readers.
 * @param out_writer   Receives the writer handle on success.
 * @return RESULT_WRITE_OK on success, or a negative error code.
 */
int result_writer_open(const char *filepath,
                       uint32_t num_cells,
                       uint32_t num_vars,
                       const uint32_t *var_ids,
                       const char *mesh_path,
                       UnitSystem unit_sys,
                       int flow_units,
                       ResultWriter **out_writer);

/**
 * Write one frame of results.
 *
 * @param writer  Writer handle from result_writer_open().
 * @param time    Simulation time in seconds (FP64 for long simulations).
 * @param data    Array of num_vars pointers, each pointing to float[num_cells].
 *                data[0] = first variable array, data[1] = second, etc.
 *                Variables are written in the order specified by var_ids at open.
 * @return RESULT_WRITE_OK on success, or a negative error code.
 */
int result_writer_write_frame(ResultWriter *writer,
                              double time,
                              const float *const *data);

/**
 * Get number of frames written so far.
 *
 * @param writer  Writer handle (may be NULL, returns 0).
 * @return Number of completed frames.
 */
uint32_t result_writer_num_frames(const ResultWriter *writer);

/**
 * Finalize: write the frame index and close the file.
 *
 * If not called (e.g., crash), frames already written are still recoverable
 * by scanning forward from header_size using the known frame size.
 *
 * Sets *writer to NULL on return.
 *
 * @param writer  Pointer to writer handle. Set to NULL after close.
 * @return RESULT_WRITE_OK on success, or a negative error code.
 */
int result_writer_close(ResultWriter **writer);

#endif /* SWMM2D_RESULT_WRITER_H */
