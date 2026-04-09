/**
 * @file result_writer.c
 * @brief Binary result writer implementation for SWMM2D (.s2d format).
 *
 * Writes simulation results in a custom binary format with incremental
 * frame writes, crash recovery support, and an optional frame index
 * appended at close.
 *
 * See result_writer.h for the full binary layout specification.
 */

#include "result_writer.h"
#include "../unit_convert.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

/* ---- Portable 64-bit file offset ---------------------------------------- */

#ifdef _MSC_VER
  #define FTELL64(fp)       _ftelli64(fp)
  #define FSEEK64(fp, o, w) _fseeki64(fp, o, w)
#else
  #define FTELL64(fp)       ftello(fp)
  #define FSEEK64(fp, o, w) fseeko(fp, o, w)
#endif

/* ---- Internal constants ------------------------------------------------- */

#define S2D_MAGIC        "S2D"          /* 3 chars + null = 4 bytes          */
#define S2D_VERSION      2
#define IDX_MARKER       "IDX"          /* 3 chars + null = 4 bytes          */

#define INITIAL_FRAME_CAPACITY  1024

/* ---- Internal struct ---------------------------------------------------- */

struct ResultWriter_S {
    FILE      *fp;
    uint32_t   num_cells;
    uint32_t   num_vars;
    uint32_t   var_ids[RESULT_MAX_VARS];
    UnitSystem unit_sys;                /* unit system for output conversion */
    uint32_t   num_frames;
    int64_t   *frame_offsets;           /* dynamically grown array           */
    uint32_t   frame_capacity;          /* current allocation size           */
    uint32_t   header_size;             /* byte offset to first frame        */
};

/* ---- Internal helpers --------------------------------------------------- */

/**
 * Round up a value to the next multiple of 8.
 */
static uint32_t align8(uint32_t val)
{
    return (val + 7u) & ~7u;
}

/**
 * Grow the frame_offsets array if it is full.
 * Doubles the capacity each time.
 * Returns 0 on success, -1 on allocation failure.
 */
static int ensure_frame_capacity(ResultWriter *w)
{
    if (w->num_frames < w->frame_capacity)
        return 0;

    uint32_t new_cap = w->frame_capacity * 2;
    if (new_cap < INITIAL_FRAME_CAPACITY)
        new_cap = INITIAL_FRAME_CAPACITY;

    int64_t *new_buf = (int64_t *)realloc(
        w->frame_offsets, (size_t)new_cap * sizeof(int64_t));
    if (!new_buf)
        return -1;

    w->frame_offsets = new_buf;
    w->frame_capacity = new_cap;
    return 0;
}

/* ---- Public API --------------------------------------------------------- */

int result_writer_open(const char *filepath,
                       uint32_t num_cells,
                       uint32_t num_vars,
                       const uint32_t *var_ids,
                       const char *mesh_path,
                       UnitSystem unit_sys,
                       int flow_units,
                       ResultWriter **out_writer)
{
    ResultWriter *w = NULL;
    FILE *fp = NULL;
    uint32_t raw_size;
    uint32_t hdr_size;
    uint32_t pad_bytes;
    uint32_t version;
    uint32_t i;
    size_t mesh_path_len;

    /* Validate arguments */
    if (!filepath || !var_ids || !mesh_path || !out_writer)
        return RESULT_WRITE_ERR_NULL;

    if (num_cells == 0 || num_vars == 0 || num_vars > RESULT_MAX_VARS)
        return RESULT_WRITE_ERR_NULL;

    *out_writer = NULL;

    /* Open file for binary write */
    fp = fopen(filepath, "wb");
    if (!fp)
        return RESULT_WRITE_ERR_FILE;

    /* Compute header size (aligned to 8 bytes) */
    mesh_path_len = strlen(mesh_path) + 1;  /* include null terminator */
    raw_size = 4                            /* magic "S2D\0"           */
             + 4                            /* version (uint32)        */
             + 4                            /* header_size (uint32)    */
             + 4                            /* num_cells (uint32)      */
             + 4                            /* num_vars (uint32)       */
             + 4 * num_vars                 /* var_ids[]               */
             + 4                            /* unit_system (uint32)    */
             + (uint32_t)mesh_path_len;     /* mesh_path + null        */
    hdr_size = align8(raw_size);
    pad_bytes = hdr_size - raw_size;

    /* Write header fields */
    /* 1. Magic */
    if (fwrite(S2D_MAGIC, 1, 4, fp) != 4)
        goto write_error;

    /* 2. Version */
    version = S2D_VERSION;
    if (fwrite(&version, sizeof(uint32_t), 1, fp) != 1)
        goto write_error;

    /* 3. Header size */
    if (fwrite(&hdr_size, sizeof(uint32_t), 1, fp) != 1)
        goto write_error;

    /* 4. num_cells */
    if (fwrite(&num_cells, sizeof(uint32_t), 1, fp) != 1)
        goto write_error;

    /* 5. num_vars */
    if (fwrite(&num_vars, sizeof(uint32_t), 1, fp) != 1)
        goto write_error;

    /* 6. var_ids */
    if (fwrite(var_ids, sizeof(uint32_t), num_vars, fp) != num_vars)
        goto write_error;

    /* 7. unit_system */
    {
        uint32_t us = (uint32_t)unit_sys;
        if (fwrite(&us, sizeof(uint32_t), 1, fp) != 1)
            goto write_error;
    }

    /* 8. mesh_path (null-terminated) */
    if (fwrite(mesh_path, 1, mesh_path_len, fp) != mesh_path_len)
        goto write_error;

    /* 9. Padding to reach header_size */
    if (pad_bytes > 0) {
        static const char zeros[8] = {0};
        if (fwrite(zeros, 1, pad_bytes, fp) != pad_bytes)
            goto write_error;
    }

    /* Flush header */
    fflush(fp);

    /* Allocate writer struct */
    w = (ResultWriter *)calloc(1, sizeof(ResultWriter));
    if (!w)
        goto alloc_error;

    w->fp = fp;
    w->num_cells = num_cells;
    w->num_vars = num_vars;
    for (i = 0; i < num_vars; i++)
        w->var_ids[i] = var_ids[i];
    w->unit_sys = unit_sys;
    w->num_frames = 0;
    w->header_size = hdr_size;

    /* Allocate frame offset tracking array */
    w->frame_capacity = INITIAL_FRAME_CAPACITY;
    w->frame_offsets = (int64_t *)malloc(
        (size_t)w->frame_capacity * sizeof(int64_t));
    if (!w->frame_offsets) {
        free(w);
        w = NULL;
        goto alloc_error;
    }

    *out_writer = w;
    return RESULT_WRITE_OK;

write_error:
    fclose(fp);
    return RESULT_WRITE_ERR_IO;

alloc_error:
    fclose(fp);
    return RESULT_WRITE_ERR_ALLOC;
}

/**
 * Check if a variable ID requires length-based unit conversion.
 */
static int var_needs_length_conversion(uint32_t var_id)
{
    return var_id == RESULT_VAR_DEPTH ||
           var_id == RESULT_VAR_WSE   ||
           var_id == RESULT_VAR_VX    ||
           var_id == RESULT_VAR_VY;
}

int result_writer_write_frame(ResultWriter *writer,
                              double time,
                              const float *const *data)
{
    uint32_t i;
    int64_t offset;
    float *conv_buf = NULL;

    if (!writer || !data)
        return RESULT_WRITE_ERR_NULL;

    /* Validate that all data pointers are non-NULL */
    for (i = 0; i < writer->num_vars; i++) {
        if (!data[i])
            return RESULT_WRITE_ERR_NULL;
    }

    /* Ensure we have room to record this frame's offset */
    if (ensure_frame_capacity(writer) != 0)
        return RESULT_WRITE_ERR_ALLOC;

    /* Allocate temporary buffer for unit conversion if needed */
    if (writer->unit_sys == UNIT_SYS_US) {
        conv_buf = (float *)malloc((size_t)writer->num_cells * sizeof(float));
        if (!conv_buf)
            return RESULT_WRITE_ERR_ALLOC;
    }

    /* Record current file position as the frame offset */
    offset = FTELL64(writer->fp);
    if (offset < 0) {
        free(conv_buf);
        return RESULT_WRITE_ERR_IO;
    }

    writer->frame_offsets[writer->num_frames] = offset;

    /* Write time (float64, 8 bytes) */
    if (fwrite(&time, sizeof(double), 1, writer->fp) != 1) {
        FSEEK64(writer->fp, offset, SEEK_SET);
        free(conv_buf);
        return RESULT_WRITE_ERR_IO;
    }

    /* Write each variable's data contiguously: float32[num_cells] */
    for (i = 0; i < writer->num_vars; i++) {
        const float *write_ptr = data[i];

        /* Convert SI -> US if needed */
        if (writer->unit_sys == UNIT_SYS_US &&
            var_needs_length_conversion(writer->var_ids[i])) {
            uint32_t j;
            for (j = 0; j < writer->num_cells; j++) {
                conv_buf[j] = (float)unit_m_to_length(
                    (double)data[i][j], writer->unit_sys);
            }
            write_ptr = conv_buf;
        }

        if (fwrite(write_ptr, sizeof(float), writer->num_cells, writer->fp)
            != writer->num_cells) {
            FSEEK64(writer->fp, offset, SEEK_SET);
            free(conv_buf);
            return RESULT_WRITE_ERR_IO;
        }
    }

    free(conv_buf);

    /* Flush for crash safety */
    fflush(writer->fp);

    writer->num_frames++;
    return RESULT_WRITE_OK;
}

uint32_t result_writer_num_frames(const ResultWriter *writer)
{
    if (!writer)
        return 0;
    return writer->num_frames;
}

int result_writer_close(ResultWriter **writer)
{
    ResultWriter *w;
    int result = RESULT_WRITE_OK;

    if (!writer || !*writer)
        return RESULT_WRITE_ERR_NULL;

    w = *writer;

    /* Write frame index at current file position */
    if (w->fp) {
        /* num_frames (uint32) */
        if (fwrite(&w->num_frames, sizeof(uint32_t), 1, w->fp) != 1)
            result = RESULT_WRITE_ERR_IO;

        /* offsets[0..num_frames-1] (int64 each) */
        if (w->num_frames > 0) {
            if (fwrite(w->frame_offsets, sizeof(int64_t), w->num_frames, w->fp)
                != w->num_frames)
                result = RESULT_WRITE_ERR_IO;
        }

        /* "IDX\0" marker (4 bytes) */
        if (result == RESULT_WRITE_OK) {
            if (fwrite(IDX_MARKER, 1, 4, w->fp) != 4)
                result = RESULT_WRITE_ERR_IO;
        }

        fclose(w->fp);
        w->fp = NULL;
    }

    /* Free resources */
    free(w->frame_offsets);
    free(w);
    *writer = NULL;

    return result;
}
