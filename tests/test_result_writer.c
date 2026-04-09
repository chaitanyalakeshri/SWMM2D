/**
 * @file test_result_writer.c
 * @brief Unit tests for the binary result writer (result_writer.h / result_writer.c).
 *
 * Tests header writing, frame data round-trip, crash recovery (no index),
 * empty file, and frame count lifecycle.
 *
 * Compile:
 *   gcc -std=c99 -Wall -Wextra -I../src/swmm2d/io \
 *       ../src/swmm2d/io/result_writer.c test_result_writer.c -o test_result_writer
 *
 * Returns 0 on success, nonzero on failure.
 */

#include "result_writer.h"
#include "unit_convert.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

/* ---- Portable 64-bit file offset ---------------------------------------- */

#ifdef _MSC_VER
  #define FTELL64(f) _ftelli64(f)
  #define FSEEK64(f, o, w) _fseeki64(f, o, w)
#else
  #define FTELL64(f) ftello(f)
  #define FSEEK64(f, o, w) fseeko(f, o, w)
#endif

/* ---- Test harness ------------------------------------------------------- */

static int tests_passed = 0;
static int tests_failed = 0;

#define ASSERT(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); \
        tests_failed++; \
        return 1; \
    } else { \
        tests_passed++; \
    } \
} while (0)

#define ASSERT_EQ_INT(a, b, msg)      ASSERT((a) == (b), msg)
#define ASSERT_EQ_U32(a, b, msg)      ASSERT((uint32_t)(a) == (uint32_t)(b), msg)
#define ASSERT_NEAR_F(a, b, tol, msg) ASSERT(fabsf((a) - (b)) < (tol), msg)
#define ASSERT_NEAR_D(a, b, tol, msg) ASSERT(fabs((a) - (b)) < (tol), msg)

/* ---- Constants ---------------------------------------------------------- */

static const char *TEST_FILE = "test_output.s2d";

/* ---- Test 1: Write and read back ---------------------------------------- */

static int test_write_and_readback(void)
{
    ResultWriter *writer = NULL;
    int rc;
    uint32_t num_cells = 10;
    uint32_t num_vars = 3;
    uint32_t var_ids[3] = { RESULT_VAR_DEPTH, RESULT_VAR_VX, RESULT_VAR_VY };
    const char *mesh_path = "test.msh";
    int num_frames = 3;

    /* Generate known data for 3 frames */
    float depth_data[3][10];
    float vx_data[3][10];
    float vy_data[3][10];
    double frame_times[3] = { 0.0, 1.5, 3.0 };

    for (int f = 0; f < num_frames; f++) {
        for (uint32_t i = 0; i < num_cells; i++) {
            depth_data[f][i] = (float)(f * 100 + i);
            vx_data[f][i]    = (float)(f * 100 + i) + 0.1f;
            vy_data[f][i]    = (float)(f * 100 + i) + 0.2f;
        }
    }

    /* Open writer */
    rc = result_writer_open(TEST_FILE, num_cells, num_vars, var_ids,
                            mesh_path, UNIT_SYS_SI, 3, &writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "open writer succeeds");
    ASSERT(writer != NULL, "writer is not NULL");

    /* Write 3 frames */
    for (int f = 0; f < num_frames; f++) {
        const float *data_ptrs[3] = { depth_data[f], vx_data[f], vy_data[f] };
        rc = result_writer_write_frame(writer, frame_times[f], data_ptrs);
        ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "write frame succeeds");
    }

    /* Close writer (writes index) */
    rc = result_writer_close(&writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "close writer succeeds");
    ASSERT(writer == NULL, "writer set to NULL after close");

    /* ---- Read back and verify ---- */
    FILE *fp = fopen(TEST_FILE, "rb");
    ASSERT(fp != NULL, "re-open file for reading");

    /* Read magic (4 bytes) */
    {
        char magic[4];
        ASSERT_EQ_INT((int)fread(magic, 1, 4, fp), 4, "read magic");
        ASSERT(magic[0] == 'S' && magic[1] == '2' && magic[2] == 'D'
               && magic[3] == '\0', "magic is S2D\\0");
    }

    /* Read version */
    {
        uint32_t version;
        ASSERT_EQ_INT((int)fread(&version, sizeof(uint32_t), 1, fp), 1, "read version");
        ASSERT_EQ_U32(version, 2, "version == 2");
    }

    /* Read header_size */
    uint32_t header_size;
    {
        ASSERT_EQ_INT((int)fread(&header_size, sizeof(uint32_t), 1, fp), 1, "read header_size");
        /* Header should be 8-byte aligned */
        ASSERT_EQ_U32(header_size % 8, 0, "header_size is 8-byte aligned");
    }

    /* Read num_cells */
    {
        uint32_t nc;
        ASSERT_EQ_INT((int)fread(&nc, sizeof(uint32_t), 1, fp), 1, "read num_cells");
        ASSERT_EQ_U32(nc, num_cells, "num_cells matches");
    }

    /* Read num_vars */
    {
        uint32_t nv;
        ASSERT_EQ_INT((int)fread(&nv, sizeof(uint32_t), 1, fp), 1, "read num_vars");
        ASSERT_EQ_U32(nv, num_vars, "num_vars matches");
    }

    /* Read var_ids */
    {
        uint32_t read_var_ids[3];
        ASSERT_EQ_INT((int)fread(read_var_ids, sizeof(uint32_t), 3, fp), 3, "read var_ids");
        ASSERT_EQ_U32(read_var_ids[0], RESULT_VAR_DEPTH, "var_id[0] = DEPTH");
        ASSERT_EQ_U32(read_var_ids[1], RESULT_VAR_VX,    "var_id[1] = VX");
        ASSERT_EQ_U32(read_var_ids[2], RESULT_VAR_VY,    "var_id[2] = VY");
    }

    /* Read unit_system */
    {
        uint32_t us;
        ASSERT_EQ_INT((int)fread(&us, sizeof(uint32_t), 1, fp), 1, "read unit_system");
        ASSERT_EQ_U32(us, (uint32_t)UNIT_SYS_SI, "unit_system == SI");
    }

    /* Read mesh_path */
    {
        char read_mesh[64];
        size_t mesh_len = strlen(mesh_path) + 1;
        ASSERT_EQ_INT((int)fread(read_mesh, 1, mesh_len, fp), (int)mesh_len,
                       "read mesh_path");
        ASSERT(strcmp(read_mesh, mesh_path) == 0, "mesh_path matches");
    }

    /* Seek to start of frames */
    FSEEK64(fp, (int64_t)header_size, SEEK_SET);

    /* Read each frame and verify */
    for (int f = 0; f < num_frames; f++) {
        /* Read time (float64) */
        double t;
        ASSERT_EQ_INT((int)fread(&t, sizeof(double), 1, fp), 1, "read frame time");
        ASSERT_NEAR_D(t, frame_times[f], 1e-12, "frame time matches");

        /* Read depth data */
        float read_depth[10];
        ASSERT_EQ_INT((int)fread(read_depth, sizeof(float), num_cells, fp),
                       (int)num_cells, "read depth data");
        for (uint32_t i = 0; i < num_cells; i++) {
            ASSERT_NEAR_F(read_depth[i], depth_data[f][i], 1e-6f,
                          "depth data matches");
        }

        /* Read vx data */
        float read_vx[10];
        ASSERT_EQ_INT((int)fread(read_vx, sizeof(float), num_cells, fp),
                       (int)num_cells, "read vx data");
        for (uint32_t i = 0; i < num_cells; i++) {
            ASSERT_NEAR_F(read_vx[i], vx_data[f][i], 1e-6f,
                          "vx data matches");
        }

        /* Read vy data */
        float read_vy[10];
        ASSERT_EQ_INT((int)fread(read_vy, sizeof(float), num_cells, fp),
                       (int)num_cells, "read vy data");
        for (uint32_t i = 0; i < num_cells; i++) {
            ASSERT_NEAR_F(read_vy[i], vy_data[f][i], 1e-6f,
                          "vy data matches");
        }
    }

    /* Read frame index: num_frames (uint32), offsets (int64 * num_frames), "IDX\0" */
    {
        uint32_t idx_num_frames;
        ASSERT_EQ_INT((int)fread(&idx_num_frames, sizeof(uint32_t), 1, fp), 1,
                       "read index num_frames");
        ASSERT_EQ_U32(idx_num_frames, (uint32_t)num_frames,
                       "index num_frames matches");

        int64_t offsets[3];
        for (int f = 0; f < num_frames; f++) {
            ASSERT_EQ_INT((int)fread(&offsets[f], sizeof(int64_t), 1, fp), 1,
                           "read frame offset");
        }
        /* First frame offset should equal header_size */
        ASSERT((int64_t)header_size == offsets[0],
               "first frame offset == header_size");

        /* Verify frame offsets are sequential */
        uint32_t frame_size = 8 + 4 * num_vars * num_cells;
        for (int f = 1; f < num_frames; f++) {
            ASSERT(offsets[f] == offsets[f - 1] + (int64_t)frame_size,
                   "frame offsets are sequential");
        }

        /* Read IDX marker */
        char idx_marker[4];
        ASSERT_EQ_INT((int)fread(idx_marker, 1, 4, fp), 4, "read IDX marker");
        ASSERT(idx_marker[0] == 'I' && idx_marker[1] == 'D'
               && idx_marker[2] == 'X' && idx_marker[3] == '\0',
               "IDX marker matches");
    }

    fclose(fp);
    return 0;
}

/* ---- Test 2: Crash recovery (no index) ---------------------------------- */

/**
 * Simulates a crash by writing frames normally, closing the writer (which
 * writes the index), then truncating the file to remove the index.
 * This produces a file identical to one where the process crashed after
 * flushing 2 frames but before writing the index.
 *
 * Then verifies that frames can be recovered by scanning forward from
 * header_size using the known frame size.
 */
static int test_crash_recovery(void)
{
    ResultWriter *writer = NULL;
    int rc;
    uint32_t num_cells = 10;
    uint32_t num_vars = 3;
    uint32_t var_ids[3] = { RESULT_VAR_DEPTH, RESULT_VAR_VX, RESULT_VAR_VY };
    const char *mesh_path = "test.msh";

    float depth[10], vx[10], vy[10];
    double times[2] = { 0.0, 1.0 };

    for (uint32_t i = 0; i < num_cells; i++) {
        depth[i] = (float)i * 0.5f;
        vx[i]    = (float)i * 0.1f;
        vy[i]    = (float)i * 0.2f;
    }

    /* Open writer */
    rc = result_writer_open(TEST_FILE, num_cells, num_vars, var_ids,
                            mesh_path, UNIT_SYS_SI, 3, &writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "crash: open writer");

    /* Write 2 frames */
    float d_frames[2][10], x_frames[2][10], y_frames[2][10];
    for (int f = 0; f < 2; f++) {
        for (uint32_t i = 0; i < num_cells; i++) {
            d_frames[f][i] = depth[i] + (float)f;
            x_frames[f][i] = vx[i]    + (float)f;
            y_frames[f][i] = vy[i]    + (float)f;
        }
        const float *data_ptrs[3] = { d_frames[f], x_frames[f], y_frames[f] };
        rc = result_writer_write_frame(writer, times[f], data_ptrs);
        ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "crash: write frame");
    }

    /* Close normally (writes index), then truncate to simulate crash */
    rc = result_writer_close(&writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "crash: close for truncation");

    /* Read the header_size from the file */
    uint32_t header_size;
    {
        FILE *tf = fopen(TEST_FILE, "rb");
        ASSERT(tf != NULL, "crash: open for header read");
        FSEEK64(tf, 8, SEEK_SET);  /* skip magic(4) + version(4) */
        ASSERT_EQ_INT((int)fread(&header_size, sizeof(uint32_t), 1, tf), 1,
                       "crash: read header_size");
        fclose(tf);
    }

    /* Truncate file to header + 2 frames (no index) */
    {
        uint32_t frame_size = 8 + 4 * num_vars * num_cells;
        int64_t trunc_size = (int64_t)header_size + 2 * (int64_t)frame_size;

        char *buf = (char *)malloc((size_t)trunc_size);
        ASSERT(buf != NULL, "crash: malloc for truncation");

        FILE *tf = fopen(TEST_FILE, "rb");
        ASSERT(tf != NULL, "crash: open for read");
        ASSERT_EQ_INT((int)fread(buf, 1, (size_t)trunc_size, tf),
                       (int)trunc_size, "crash: read data for truncation");
        fclose(tf);

        tf = fopen(TEST_FILE, "wb");
        ASSERT(tf != NULL, "crash: open for truncated write");
        ASSERT_EQ_INT((int)fwrite(buf, 1, (size_t)trunc_size, tf),
                       (int)trunc_size, "crash: write truncated file");
        fclose(tf);
        free(buf);
    }

    /* ---- Recovery: re-open and scan frames manually ---- */
    FILE *fp = fopen(TEST_FILE, "rb");
    ASSERT(fp != NULL, "crash: re-open file");

    /* Read and verify header */
    {
        char magic[4];
        ASSERT_EQ_INT((int)fread(magic, 1, 4, fp), 4, "crash: read magic");
        ASSERT(magic[0] == 'S' && magic[1] == '2' && magic[2] == 'D'
               && magic[3] == '\0', "crash: magic valid");

        uint32_t version;
        ASSERT_EQ_INT((int)fread(&version, sizeof(uint32_t), 1, fp), 1,
                       "crash: read version");
        ASSERT_EQ_U32(version, 2, "crash: version == 2");

        uint32_t hs;
        ASSERT_EQ_INT((int)fread(&hs, sizeof(uint32_t), 1, fp), 1,
                       "crash: read header_size");

        uint32_t nc;
        ASSERT_EQ_INT((int)fread(&nc, sizeof(uint32_t), 1, fp), 1,
                       "crash: read num_cells");
        ASSERT_EQ_U32(nc, num_cells, "crash: num_cells matches");

        uint32_t nv;
        ASSERT_EQ_INT((int)fread(&nv, sizeof(uint32_t), 1, fp), 1,
                       "crash: read num_vars");
        ASSERT_EQ_U32(nv, num_vars, "crash: num_vars matches");
    }

    /* Compute frame size and determine file size */
    uint32_t frame_size = 8 + 4 * num_vars * num_cells;

    FSEEK64(fp, 0, SEEK_END);
    int64_t file_size = FTELL64(fp);

    /* Number of complete frames in data region */
    int64_t data_region = file_size - (int64_t)header_size;
    ASSERT(data_region >= 0, "crash: data region non-negative");
    int64_t recovered_frames = data_region / (int64_t)frame_size;
    ASSERT(recovered_frames == 2, "crash: recovered 2 frames");

    /* Verify each frame by reading time and data */
    for (int f = 0; f < 2; f++) {
        FSEEK64(fp, (int64_t)header_size + (int64_t)f * (int64_t)frame_size,
                SEEK_SET);

        /* Read time */
        double t;
        ASSERT_EQ_INT((int)fread(&t, sizeof(double), 1, fp), 1,
                       "crash: read frame time");
        ASSERT_NEAR_D(t, times[f], 1e-12, "crash: frame time matches");

        /* Read depth data and verify */
        float read_d[10];
        ASSERT_EQ_INT((int)fread(read_d, sizeof(float), num_cells, fp),
                       (int)num_cells, "crash: read depth data");
        for (uint32_t i = 0; i < num_cells; i++) {
            ASSERT_NEAR_F(read_d[i], d_frames[f][i], 1e-6f,
                          "crash: depth data matches");
        }

        /* Read vx data and verify */
        float read_x[10];
        ASSERT_EQ_INT((int)fread(read_x, sizeof(float), num_cells, fp),
                       (int)num_cells, "crash: read vx data");
        for (uint32_t i = 0; i < num_cells; i++) {
            ASSERT_NEAR_F(read_x[i], x_frames[f][i], 1e-6f,
                          "crash: vx data matches");
        }

        /* Read vy data and verify */
        float read_y[10];
        ASSERT_EQ_INT((int)fread(read_y, sizeof(float), num_cells, fp),
                       (int)num_cells, "crash: read vy data");
        for (uint32_t i = 0; i < num_cells; i++) {
            ASSERT_NEAR_F(read_y[i], y_frames[f][i], 1e-6f,
                          "crash: vy data matches");
        }
    }

    fclose(fp);
    return 0;
}

/* ---- Test 3: Empty file ------------------------------------------------- */

static int test_empty_file(void)
{
    ResultWriter *writer = NULL;
    int rc;
    uint32_t num_cells = 5;
    uint32_t num_vars = 1;
    uint32_t var_ids[1] = { RESULT_VAR_DEPTH };
    const char *mesh_path = "empty.msh";

    /* Open and immediately close */
    rc = result_writer_open(TEST_FILE, num_cells, num_vars, var_ids,
                            mesh_path, UNIT_SYS_SI, 3, &writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "empty: open writer");

    rc = result_writer_close(&writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "empty: close writer");

    /* Read back and verify header + empty index */
    FILE *fp = fopen(TEST_FILE, "rb");
    ASSERT(fp != NULL, "empty: re-open file");

    /* Read magic */
    char magic[4];
    ASSERT_EQ_INT((int)fread(magic, 1, 4, fp), 4, "empty: read magic");
    ASSERT(magic[0] == 'S' && magic[1] == '2' && magic[2] == 'D'
           && magic[3] == '\0', "empty: magic valid");

    /* Read version */
    uint32_t version;
    ASSERT_EQ_INT((int)fread(&version, sizeof(uint32_t), 1, fp), 1,
                   "empty: read version");
    ASSERT_EQ_U32(version, 2, "empty: version == 2");

    /* Read header_size */
    uint32_t header_size;
    ASSERT_EQ_INT((int)fread(&header_size, sizeof(uint32_t), 1, fp), 1,
                   "empty: read header_size");

    /* Seek to after header to read the frame index */
    FSEEK64(fp, (int64_t)header_size, SEEK_SET);

    /* Frame index: num_frames should be 0 */
    uint32_t idx_num_frames;
    ASSERT_EQ_INT((int)fread(&idx_num_frames, sizeof(uint32_t), 1, fp), 1,
                   "empty: read index num_frames");
    ASSERT_EQ_U32(idx_num_frames, 0, "empty: 0 frames in index");

    /* No offsets to read (num_frames == 0), so next is IDX marker */
    char idx_marker[4];
    ASSERT_EQ_INT((int)fread(idx_marker, 1, 4, fp), 4, "empty: read IDX marker");
    ASSERT(idx_marker[0] == 'I' && idx_marker[1] == 'D'
           && idx_marker[2] == 'X' && idx_marker[3] == '\0',
           "empty: IDX marker valid");

    fclose(fp);
    return 0;
}

/* ---- Test 4: Lifecycle (num_frames tracking) ---------------------------- */

static int test_lifecycle(void)
{
    ResultWriter *writer = NULL;
    int rc;
    uint32_t num_cells = 4;
    uint32_t num_vars = 2;
    uint32_t var_ids[2] = { RESULT_VAR_DEPTH, RESULT_VAR_VX };
    const char *mesh_path = "life.msh";

    /* NULL writer returns 0 frames */
    ASSERT_EQ_U32(result_writer_num_frames(NULL), 0, "NULL writer has 0 frames");

    /* Open */
    rc = result_writer_open(TEST_FILE, num_cells, num_vars, var_ids,
                            mesh_path, UNIT_SYS_SI, 3, &writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "lifecycle: open");
    ASSERT_EQ_U32(result_writer_num_frames(writer), 0, "0 frames after open");

    /* Write frames and check count */
    float data_buf[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    const float *data_ptrs[2] = { data_buf, data_buf };

    rc = result_writer_write_frame(writer, 0.0, data_ptrs);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "lifecycle: write frame 1");
    ASSERT_EQ_U32(result_writer_num_frames(writer), 1, "1 frame after write 1");

    rc = result_writer_write_frame(writer, 1.0, data_ptrs);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "lifecycle: write frame 2");
    ASSERT_EQ_U32(result_writer_num_frames(writer), 2, "2 frames after write 2");

    rc = result_writer_write_frame(writer, 2.0, data_ptrs);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "lifecycle: write frame 3");
    ASSERT_EQ_U32(result_writer_num_frames(writer), 3, "3 frames after write 3");

    rc = result_writer_close(&writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "lifecycle: close");

    return 0;
}

/* ---- Test 5: US unit conversion on write -------------------------------- */

/**
 * Write frame data with UNIT_SYS_US and verify that depth/velocity values
 * are converted from SI (metres) to US (feet) in the binary output, and
 * that the unit_system metadata field is stored as UNIT_SYS_US.
 */
static int test_write_us_units(void)
{
    ResultWriter *writer = NULL;
    int rc;
    uint32_t num_cells = 4;
    uint32_t num_vars = 3;
    uint32_t var_ids[3] = { RESULT_VAR_DEPTH, RESULT_VAR_VX, RESULT_VAR_VY };
    const char *mesh_path = "us_test.msh";
    float m_to_ft = (float)(1.0 / 0.3048);

    /* Known SI input data */
    float depth_si[4] = { 1.0f, 2.0f, 0.5f, 3.0f };
    float vx_si[4]    = { 0.1f, 0.2f, 0.3f, 0.4f };
    float vy_si[4]    = { 0.5f, 0.6f, 0.7f, 0.8f };

    /* Open writer with US units, flow_units=0 (CFS) */
    rc = result_writer_open(TEST_FILE, num_cells, num_vars, var_ids,
                            mesh_path, UNIT_SYS_US, 0, &writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "US: open writer");

    /* Write one frame */
    {
        const float *data_ptrs[3] = { depth_si, vx_si, vy_si };
        rc = result_writer_write_frame(writer, 10.0, data_ptrs);
        ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "US: write frame");
    }

    rc = result_writer_close(&writer);
    ASSERT_EQ_INT(rc, RESULT_WRITE_OK, "US: close writer");

    /* ---- Read back and verify ---- */
    FILE *fp = fopen(TEST_FILE, "rb");
    ASSERT(fp != NULL, "US: re-open file");

    /* Skip magic(4) + version(4) */
    FSEEK64(fp, 8, SEEK_SET);

    /* Read header_size */
    uint32_t header_size;
    ASSERT_EQ_INT((int)fread(&header_size, sizeof(uint32_t), 1, fp), 1,
                   "US: read header_size");

    /* Skip num_cells(4) + num_vars(4) */
    FSEEK64(fp, 8, SEEK_CUR);

    /* Skip var_ids (num_vars * 4) */
    FSEEK64(fp, (int64_t)(num_vars * 4), SEEK_CUR);

    /* Read unit_system — should be UNIT_SYS_US */
    {
        uint32_t us;
        ASSERT_EQ_INT((int)fread(&us, sizeof(uint32_t), 1, fp), 1,
                       "US: read unit_system");
        ASSERT_EQ_U32(us, (uint32_t)UNIT_SYS_US, "US: unit_system == US");
    }

    /* Seek to first frame */
    FSEEK64(fp, (int64_t)header_size, SEEK_SET);

    /* Read time */
    {
        double t;
        ASSERT_EQ_INT((int)fread(&t, sizeof(double), 1, fp), 1, "US: read time");
        ASSERT_NEAR_D(t, 10.0, 1e-12, "US: frame time matches");
    }

    /* Read depth data — should be converted from m to ft */
    {
        float read_depth[4];
        ASSERT_EQ_INT((int)fread(read_depth, sizeof(float), num_cells, fp),
                       (int)num_cells, "US: read depth");
        for (uint32_t i = 0; i < num_cells; i++) {
            float expected = depth_si[i] * m_to_ft;
            ASSERT_NEAR_F(read_depth[i], expected, 1e-3f,
                          "US: depth converted m->ft");
        }
    }

    /* Read vx data — should be converted from m/s to ft/s */
    {
        float read_vx[4];
        ASSERT_EQ_INT((int)fread(read_vx, sizeof(float), num_cells, fp),
                       (int)num_cells, "US: read vx");
        for (uint32_t i = 0; i < num_cells; i++) {
            float expected = vx_si[i] * m_to_ft;
            ASSERT_NEAR_F(read_vx[i], expected, 1e-3f,
                          "US: vx converted m->ft");
        }
    }

    /* Read vy data — should be converted from m/s to ft/s */
    {
        float read_vy[4];
        ASSERT_EQ_INT((int)fread(read_vy, sizeof(float), num_cells, fp),
                       (int)num_cells, "US: read vy");
        for (uint32_t i = 0; i < num_cells; i++) {
            float expected = vy_si[i] * m_to_ft;
            ASSERT_NEAR_F(read_vy[i], expected, 1e-3f,
                          "US: vy converted m->ft");
        }
    }

    fclose(fp);
    return 0;
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    int fail = 0;

    printf("Running result writer unit tests...\n\n");

    fail |= test_write_and_readback();
    fail |= test_crash_recovery();
    fail |= test_empty_file();
    fail |= test_lifecycle();
    fail |= test_write_us_units();

    /* Clean up test file */
    remove(TEST_FILE);

    printf("\n--- Results: %d passed, %d failed ---\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
