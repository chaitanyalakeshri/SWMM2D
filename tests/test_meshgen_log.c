/**
 * @file test_meshgen_log.c
 * @brief Unit tests for meshgen_log.h / meshgen_log.c and
 *        meshgen_validate.h / meshgen_validate.c.
 *
 * The log module has no GDAL dependency and can be tested in isolation.
 * The validate module requires SWMM2D_MESH_GENERATION for the spatial check.
 *
 * Build (MSVC, from project root):
 *   cl /nologo /W3 /I src\swmm2d\meshgen /I src\swmm2d\mesh /I src\swmm2d
 *      /D SWMM2D_MESH_GENERATION
 *      src\swmm2d\meshgen\meshgen_log.c
 *      src\swmm2d\meshgen\meshgen_validate.c
 *      tests\test_meshgen_log.c
 *      /Fe tests\test_meshgen_log.exe
 *
 * Returns 0 on success, nonzero if any test fails.
 */

/* SWMM2D_MESH_GENERATION is defined by the build system for this test target */

#include "meshgen_log.h"
#include "meshgen_validate.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- Minimal stubs so we don't depend on meshgen.c or mesh.c ------------ */

void meshgen_config_defaults(MeshGenConfig *config)
{
    if (!config) return;
    memset(config, 0, sizeof(MeshGenConfig));
    config->area_max          = MESHGEN_DEFAULT_AREA_MAX;
    config->area_min          = MESHGEN_DEFAULT_AREA_MIN;
    config->height_threshold  = MESHGEN_DEFAULT_HEIGHT_THRESHOLD;
    config->growth_tight      = MESHGEN_DEFAULT_GROWTH_TIGHT;
    config->growth_relax      = MESHGEN_DEFAULT_GROWTH_RELAX;
    config->default_bc        = MESHGEN_DEFAULT_BC;
    config->verbosity         = MESHGEN_DEFAULT_VERBOSITY;
}

/* ---- Test harness -------------------------------------------------------- */

static int tests_passed = 0;
static int tests_failed = 0;

#define ASSERT(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); \
        tests_failed++; \
    } else { \
        tests_passed++; \
    } \
} while (0)

#define ASSERT_EQ_INT(a, b, msg) ASSERT((a) == (b), msg)
#define ASSERT_STR_CONTAINS(haystack, needle, msg) \
    ASSERT(strstr((haystack), (needle)) != NULL, msg)

/* ---- meshgen_log tests --------------------------------------------------- */

static void test_log_init(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    ASSERT(log.entries   == NULL, "init: entries should be NULL");
    ASSERT_EQ_INT(log.count,     0, "init: count should be 0");
    ASSERT_EQ_INT(log.capacity,  0, "init: capacity should be 0");
    ASSERT_EQ_INT(log.has_error, 0, "init: has_error should be 0");

    meshgen_log_free(&log);
}

static void test_log_add_info(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    int ret = meshgen_log_add(&log, MESHGEN_LOG_INFO, 0, "test info %d", 42);
    ASSERT_EQ_INT(ret,         0,                  "add info: return 0");
    ASSERT_EQ_INT(log.count,   1,                  "add info: count=1");
    ASSERT_EQ_INT(log.has_error, 0,                "add info: has_error still 0");
    ASSERT_EQ_INT(log.entries[0].level, MESHGEN_LOG_INFO, "add info: level=INFO");
    ASSERT_EQ_INT(log.entries[0].code,  0,         "add info: code=0");
    ASSERT_STR_CONTAINS(log.entries[0].message, "test info 42",
                        "add info: formatted message");

    meshgen_log_free(&log);
}

static void test_log_add_warning(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    meshgen_log_add(&log, MESHGEN_LOG_WARNING, -4, "area_min too large");
    ASSERT_EQ_INT(log.count,   1,                       "add warn: count=1");
    ASSERT_EQ_INT(log.has_error, 0,                     "add warn: has_error still 0");
    ASSERT_EQ_INT(log.entries[0].level, MESHGEN_LOG_WARNING, "add warn: level");
    ASSERT_EQ_INT(log.entries[0].code,  -4,             "add warn: code");

    meshgen_log_free(&log);
}

static void test_log_add_error(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    meshgen_log_add(&log, MESHGEN_LOG_ERROR, -3, "bad polygon");
    ASSERT_EQ_INT(log.has_error, 1, "add error: has_error set");
    ASSERT_EQ_INT(log.count,     1, "add error: count=1");
    ASSERT_EQ_INT(log.entries[0].level, MESHGEN_LOG_ERROR, "add error: level");

    meshgen_log_free(&log);
}

static void test_log_macros(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    meshgen_log_info(&log, "info msg");
    meshgen_log_warn(&log, -4, "warn msg");
    meshgen_log_error(&log, -3, "error msg");

    ASSERT_EQ_INT(log.count,     3, "macros: 3 entries");
    ASSERT_EQ_INT(log.has_error, 1, "macros: has_error set by error macro");
    ASSERT_EQ_INT(log.entries[0].level, MESHGEN_LOG_INFO,    "macros: entry0 INFO");
    ASSERT_EQ_INT(log.entries[1].level, MESHGEN_LOG_WARNING, "macros: entry1 WARNING");
    ASSERT_EQ_INT(log.entries[2].level, MESHGEN_LOG_ERROR,   "macros: entry2 ERROR");

    meshgen_log_free(&log);
}

static void test_log_count(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    meshgen_log_info(&log, "a");
    meshgen_log_info(&log, "b");
    meshgen_log_warn(&log, 0, "c");
    meshgen_log_error(&log, -3, "d");

    ASSERT_EQ_INT(meshgen_log_count(&log, MESHGEN_LOG_INFO),    2, "count: 2 info");
    ASSERT_EQ_INT(meshgen_log_count(&log, MESHGEN_LOG_WARNING), 1, "count: 1 warning");
    ASSERT_EQ_INT(meshgen_log_count(&log, MESHGEN_LOG_ERROR),   1, "count: 1 error");

    meshgen_log_free(&log);
}

static void test_log_many_entries(void)
{
    /* Force multiple capacity doublings */
    MeshGenLog log;
    meshgen_log_init(&log);

    for (int i = 0; i < 100; i++) {
        int ret = meshgen_log_info(&log, "entry %d", i);
        ASSERT_EQ_INT(ret, 0, "many: add returns 0");
    }
    ASSERT_EQ_INT(log.count, 100, "many: 100 entries stored");

    /* Spot-check last entry */
    ASSERT_STR_CONTAINS(log.entries[99].message, "entry 99", "many: last entry correct");

    meshgen_log_free(&log);
    ASSERT(log.entries == NULL, "free: entries NULL after free");
    ASSERT_EQ_INT(log.count, 0, "free: count reset to 0");
}

static void test_log_message_truncation(void)
{
    MeshGenLog log;
    meshgen_log_init(&log);

    /* Build a 300-char string */
    char long_msg[301];
    memset(long_msg, 'A', 300);
    long_msg[300] = '\0';

    meshgen_log_info(&log, "%s", long_msg);
    ASSERT_EQ_INT(log.count, 1, "truncate: entry stored");
    /* Message buffer is 256 bytes including null terminator */
    ASSERT_EQ_INT((int)strlen(log.entries[0].message), 255, "truncate: truncated to 255 chars");

    meshgen_log_free(&log);
}

static void test_log_null_safety(void)
{
    /* NULL log pointer: all functions should be safe no-ops */
    meshgen_log_init(NULL);
    meshgen_log_add(NULL, MESHGEN_LOG_INFO, 0, "ignored");
    meshgen_log_free(NULL);
    ASSERT_EQ_INT(meshgen_log_count(NULL, MESHGEN_LOG_INFO), 0, "null: count returns 0");
    /* Just need to reach here without crash */
    tests_passed++;
}

/* ---- meshgen_validate_config tests --------------------------------------- */

static void test_validate_config_null_polygon(void)
{
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);
    cfg.polygon_x       = NULL;  /* NULL — should trigger error */
    cfg.polygon_y       = NULL;
    cfg.num_polygon_pts = 4;
    cfg.dem_file        = "terrain.tif";
    cfg.output_file     = "out.msh";

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_config(&cfg, &log);
    ASSERT(err != 0, "null polygon: returns error");
    ASSERT_EQ_INT(log.has_error, 1, "null polygon: has_error set");

    meshgen_log_free(&log);
}

static void test_validate_config_too_few_verts(void)
{
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);

    double px[] = {0.0, 1.0};
    double py[] = {0.0, 0.0};
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 2;   /* < 3 */
    cfg.dem_file        = "terrain.tif";
    cfg.output_file     = "out.msh";

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_config(&cfg, &log);
    ASSERT(err != 0, "few verts: returns error");
    ASSERT_EQ_INT(log.has_error, 1, "few verts: has_error set");
    ASSERT_STR_CONTAINS(log.entries[0].message, "3", "few verts: message mentions '3'");

    meshgen_log_free(&log);
}

static void test_validate_config_bad_area(void)
{
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);

    double px[] = {0.0, 1.0, 0.0};
    double py[] = {0.0, 0.0, 1.0};
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 3;
    cfg.dem_file        = "terrain.tif";
    cfg.output_file     = "out.msh";
    cfg.area_min        = 100.0;
    cfg.area_max        = 50.0;  /* min >= max */

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_config(&cfg, &log);
    ASSERT(err != 0, "bad area: returns error");
    ASSERT_EQ_INT(log.has_error, 1, "bad area: has_error");

    meshgen_log_free(&log);
}

static void test_validate_config_no_output(void)
{
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);

    double px[] = {0.0, 1.0, 0.0};
    double py[] = {0.0, 0.0, 1.0};
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 3;
    cfg.dem_file        = "terrain.tif";
    cfg.output_file     = NULL;  /* both outputs NULL */
    cfg.output_mesh     = NULL;

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_config(&cfg, &log);
    ASSERT(err != 0, "no output: returns error");
    ASSERT_EQ_INT(log.has_error, 1, "no output: has_error");

    meshgen_log_free(&log);
}

static void test_validate_config_all_errors_collected(void)
{
    /* Multiple errors: null polygon + bad area + no output — all should appear */
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);
    cfg.polygon_x       = NULL;
    cfg.polygon_y       = NULL;
    cfg.num_polygon_pts = 4;
    cfg.dem_file        = "terrain.tif";
    cfg.output_file     = NULL;
    cfg.output_mesh     = NULL;
    cfg.area_min        = 500.0;
    cfg.area_max        = 100.0;  /* inverted */

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_config(&cfg, &log);
    ASSERT(err != 0, "multi-err: returns error");
    /* Should have polygon error, area error, output error — at least 3 */
    ASSERT(log.count >= 3, "multi-err: at least 3 errors collected");

    meshgen_log_free(&log);
}

static void test_validate_config_valid(void)
{
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);

    double px[] = {0.0, 1000.0, 1000.0, 0.0};
    double py[] = {0.0, 0.0,    1000.0, 1000.0};
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 4;
    cfg.dem_file        = "terrain.tif";
    cfg.output_file     = "out.msh";

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_config(&cfg, &log);
    ASSERT_EQ_INT(err, 0, "valid config: returns 0");
    ASSERT_EQ_INT(log.has_error, 0, "valid config: no errors");

    meshgen_log_free(&log);
}

/* ---- meshgen_validate_aoi_dem tests -------------------------------------- */

static void test_validate_aoi_dem_inside(void)
{
    /* DEM: 1000x1000 m extent, origin at (0,0), 1m pixels */
    DEM dem;
    dem.width       = 1000;
    dem.height      = 1000;
    dem.origin_x    = 0.5;   /* pixel centres */
    dem.origin_y    = 999.5;
    dem.pixel_size_x = 1.0;
    dem.pixel_size_y = 1.0;
    dem.has_nodata  = 0;
    dem.data        = NULL;  /* not used by this check */

    /* Polygon completely inside */
    double px[] = {100.0, 900.0, 900.0, 100.0};
    double py[] = {100.0, 100.0, 900.0, 900.0};

    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 4;

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_aoi_dem(&cfg, &dem, &log);
    ASSERT_EQ_INT(err, 0, "inside: returns 0");
    ASSERT_EQ_INT(log.has_error, 0, "inside: no errors");

    meshgen_log_free(&log);
}

static void test_validate_aoi_dem_outside(void)
{
    /* DEM: 1000x1000 m extent */
    DEM dem;
    dem.width       = 1000;
    dem.height      = 1000;
    dem.origin_x    = 0.5;
    dem.origin_y    = 999.5;
    dem.pixel_size_x = 1.0;
    dem.pixel_size_y = 1.0;
    dem.has_nodata  = 0;
    dem.data        = NULL;

    /* Polygon extends beyond eastern edge (x > 1000) */
    double px[] = {100.0, 1100.0, 1100.0, 100.0};
    double py[] = {100.0, 100.0,  900.0,  900.0};

    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 4;

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_aoi_dem(&cfg, &dem, &log);
    ASSERT(err != 0, "outside: returns error");
    ASSERT_EQ_INT(log.has_error, 1, "outside: has_error set");
    /* Vertices 1 and 2 (x=1100) are outside — expect 2 error entries */
    ASSERT_EQ_INT(meshgen_log_count(&log, MESHGEN_LOG_ERROR), 2,
                  "outside: 2 outside vertices logged");
    /* Error message should mention the vertex index */
    ASSERT_STR_CONTAINS(log.entries[0].message, "vertex 1",
                        "outside: mentions vertex index");

    meshgen_log_free(&log);
}

static void test_validate_aoi_dem_on_edge(void)
{
    /* A vertex exactly on the DEM bounding edge should pass */
    DEM dem;
    dem.width       = 1000;
    dem.height      = 1000;
    dem.origin_x    = 0.5;
    dem.origin_y    = 999.5;
    dem.pixel_size_x = 1.0;
    dem.pixel_size_y = 1.0;
    dem.has_nodata  = 0;
    dem.data        = NULL;

    /* DEM x_max = 0.5 + 999.5 = 1000.0 exactly */
    double px[] = {0.0, 1000.0, 500.0};
    double py[] = {0.0, 0.0,    1000.0};

    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);
    cfg.polygon_x       = px;
    cfg.polygon_y       = py;
    cfg.num_polygon_pts = 3;

    MeshGenLog log;
    meshgen_log_init(&log);

    int err = meshgen_validate_aoi_dem(&cfg, &dem, &log);
    ASSERT_EQ_INT(err, 0, "on-edge: vertex exactly on edge passes");
    ASSERT_EQ_INT(log.has_error, 0, "on-edge: no error");

    meshgen_log_free(&log);
}

/* ---- Main ---------------------------------------------------------------- */

int main(void)
{
    printf("--- meshgen_log tests ---\n");
    test_log_init();
    test_log_add_info();
    test_log_add_warning();
    test_log_add_error();
    test_log_macros();
    test_log_count();
    test_log_many_entries();
    test_log_message_truncation();
    test_log_null_safety();

    printf("--- meshgen_validate_config tests ---\n");
    test_validate_config_null_polygon();
    test_validate_config_too_few_verts();
    test_validate_config_bad_area();
    test_validate_config_no_output();
    test_validate_config_all_errors_collected();
    test_validate_config_valid();

    printf("--- meshgen_validate_aoi_dem tests ---\n");
    test_validate_aoi_dem_inside();
    test_validate_aoi_dem_outside();
    test_validate_aoi_dem_on_edge();

    printf("\n%d passed, %d failed\n", tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
