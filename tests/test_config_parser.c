/**
 * @file test_config_parser.c
 * @brief Unit tests for coupling/config_parser module.
 *
 * Tests INI parsing, .inp coordinate extraction, and default values.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "config_parser.h"

static int tests_run = 0;
static int tests_passed = 0;

#define ASSERT_NEAR(a, b, tol, msg) do { \
    tests_run++; \
    if (fabs((a) - (b)) < (tol)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected %.10g, got %.10g\n", msg, (double)(b), (double)(a)); } \
} while(0)

#define ASSERT_EQ(a, b, msg) do { \
    tests_run++; \
    if ((a) == (b)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected %d, got %d\n", msg, (int)(b), (int)(a)); } \
} while(0)

#define ASSERT_STR_EQ(a, b, msg) do { \
    tests_run++; \
    if (strcmp((a), (b)) == 0) { tests_passed++; } \
    else { printf("  FAIL: %s: expected '%s', got '%s'\n", msg, (b), (a)); } \
} while(0)

/* ---- Helper: write temp files ------------------------------------------- */

static const char *TEST_INI = "tests/data/swmm/tmp_test.ini";
static const char *TEST_INP = "tests/data/swmm/tmp_test.inp";

static void create_test_files(void)
{
    FILE *fp;

    /* Create test .inp file with [COORDINATES] and [JUNCTIONS] */
    fp = fopen(TEST_INP, "w");
    if (!fp) { printf("  ERROR: cannot create %s\n", TEST_INP); return; }
    fprintf(fp,
        "[TITLE]\n"
        "Test model\n\n"
        "[JUNCTIONS]\n"
        ";; Name  Elev  MaxDepth  InitDepth  SurDepth  Aponded\n"
        "J1       10.0  5.0       0.0        0.0       0.0\n"
        "J2       12.5  4.0       0.0        0.0       0.0\n"
        "J3       8.0   6.0       0.0        0.0       0.0\n\n"
        "[OUTFALLS]\n"
        "Out1     0.0   FREE\n\n"
        "[COORDINATES]\n"
        ";; Node  X-Coord         Y-Coord\n"
        "J1       527550.0        177850.0\n"
        "J2       528050.0        177400.0\n"
        "J3       528450.0        177000.0\n"
        "Out1     528620.0        176800.0\n\n"
        "[END]\n"
    );
    fclose(fp);

    /* Create test .ini config file */
    fp = fopen(TEST_INI, "w");
    if (!fp) { printf("  ERROR: cannot create %s\n", TEST_INI); return; }
    fprintf(fp,
        "[files]\n"
        "inp = %s\n"
        "rpt = tests/data/swmm/test_2d_sim.rpt\n"
        "out = tests/data/swmm/test_2d_sim.out\n"
        "mesh = tests/data/mesh/test_mesh.msh\n"
        "results = tests/data/swmm/test_results.s2d\n\n"
        "[coupling]\n"
        "C_w = 0.35\n"
        "C_d_surcharge = 0.55\n"
        "C_d_drainage = 0.12\n"
        "relaxation = 0.7\n"
        "manhole_diam = 0.8\n"
        "flow_cap_frac = 0.85\n\n"
        "[solver2d]\n"
        "cfl = 0.45\n"
        "h_dry = 0.0002\n"
        "max_dt = 5.0\n\n"
        "[output]\n"
        "report_interval = 30.0\n",
        TEST_INP
    );
    fclose(fp);
}

/* ---- Test: default initialization --------------------------------------- */

static void test_defaults(void)
{
    CoupledConfig config;

    printf("test_defaults...\n");

    config_init_defaults(&config);

    ASSERT_NEAR(config.exchange.C_w, 0.40, 1e-10, "default C_w");
    ASSERT_NEAR(config.exchange.C_d_surcharge, 0.60, 1e-10, "default C_d_s");
    ASSERT_NEAR(config.exchange.C_d_drainage, 0.15, 1e-10, "default C_d_d");
    ASSERT_NEAR(config.manhole_diam, 1.0, 1e-10, "default manhole_diam");
    ASSERT_NEAR(config.flow_cap_frac, 0.9, 1e-10, "default flow_cap_frac");
    ASSERT_NEAR(config.report_interval, 60.0, 1e-10, "default report_interval");
    ASSERT_NEAR(config.solver2d.cfl, 0.5, 1e-4, "default CFL");
}

/* ---- Test: INI parsing -------------------------------------------------- */

static void test_ini_parsing(void)
{
    CoupledConfig config;
    char err_msg[256] = "";
    int rc;

    printf("test_ini_parsing...\n");

    create_test_files();

    rc = config_parse(TEST_INI, &config, err_msg, sizeof(err_msg));
    ASSERT_EQ(rc, CONFIG_OK, "config_parse succeeds");
    if (rc != CONFIG_OK) {
        printf("  Error: %s\n", err_msg);
        return;
    }

    /* [files] */
    ASSERT_STR_EQ(config.rpt_file, "tests/data/swmm/test_2d_sim.rpt", "rpt file");
    ASSERT_STR_EQ(config.mesh_file, "tests/data/mesh/test_mesh.msh", "mesh file");
    ASSERT_STR_EQ(config.result_file, "tests/data/swmm/test_results.s2d", "result file");

    /* [coupling] */
    ASSERT_NEAR(config.exchange.C_w, 0.35, 1e-10, "parsed C_w");
    ASSERT_NEAR(config.exchange.C_d_surcharge, 0.55, 1e-10, "parsed C_d_s");
    ASSERT_NEAR(config.exchange.C_d_drainage, 0.12, 1e-10, "parsed C_d_d");
    ASSERT_NEAR(config.exchange.relaxation, 0.7, 1e-10, "parsed relaxation");
    ASSERT_NEAR(config.manhole_diam, 0.8, 1e-10, "parsed manhole_diam");
    ASSERT_NEAR(config.flow_cap_frac, 0.85, 1e-10, "parsed flow_cap_frac");

    /* [solver2d] */
    ASSERT_NEAR(config.solver2d.cfl, 0.45, 1e-4, "parsed CFL");
    ASSERT_NEAR(config.solver2d.h_dry, 0.0002, 1e-6, "parsed h_dry");
    ASSERT_NEAR(config.solver2d.max_dt, 5.0, 1e-4, "parsed max_dt");

    /* [output] */
    ASSERT_NEAR(config.report_interval, 30.0, 1e-10, "parsed report_interval");

    /* Coordinates parsed from .inp */
    ASSERT_EQ(config.num_coords, 4, "4 coordinate entries");
    if (config.num_coords >= 3) {
        ASSERT_STR_EQ(config.node_coords[0].name, "J1", "coord 0 name");
        ASSERT_NEAR(config.node_coords[0].x, 527550.0, 1e-1, "J1 x");
        ASSERT_NEAR(config.node_coords[0].y, 177850.0, 1e-1, "J1 y");
        ASSERT_STR_EQ(config.node_coords[2].name, "J3", "coord 2 name");
        ASSERT_NEAR(config.node_coords[2].x, 528450.0, 1e-1, "J3 x");
    }

    /* Junctions parsed from .inp */
    ASSERT_EQ(config.num_junctions, 3, "3 junction entries");
    if (config.num_junctions >= 2) {
        ASSERT_STR_EQ(config.junctions[0].name, "J1", "junction 0 name");
        ASSERT_NEAR(config.junctions[0].invert_elev, 10.0, 1e-6, "J1 elev");
    }

    config_free(&config);
}

/* ---- Test: missing required field --------------------------------------- */

static void test_missing_field(void)
{
    CoupledConfig config;
    char err_msg[256] = "";
    int rc;
    FILE *fp;
    const char *bad_ini = "tests/data/swmm/test_bad.ini";

    printf("test_missing_field...\n");

    /* Config with no [files] inp */
    fp = fopen(bad_ini, "w");
    if (!fp) return;
    fprintf(fp, "[files]\nmesh = foo.msh\n");
    fclose(fp);

    rc = config_parse(bad_ini, &config, err_msg, sizeof(err_msg));
    ASSERT_EQ(rc, CONFIG_ERR_MISSING, "missing inp -> error");

    config_free(&config);
}

/* ---- Test: nonexistent file --------------------------------------------- */

static void test_nonexistent_file(void)
{
    CoupledConfig config;
    char err_msg[256] = "";
    int rc;

    printf("test_nonexistent_file...\n");

    rc = config_parse("nonexistent_file_12345.ini", &config, err_msg, sizeof(err_msg));
    ASSERT_EQ(rc, CONFIG_ERR_FILE, "nonexistent file -> error");
}

/* ---- Test: coordinate parsing standalone -------------------------------- */

static void test_coordinate_parsing(void)
{
    CoupledConfig config;
    int rc;

    printf("test_coordinate_parsing...\n");

    create_test_files();
    memset(&config, 0, sizeof(config));

    rc = config_parse_inp_coordinates(TEST_INP, &config);
    ASSERT_EQ(rc, CONFIG_OK, "coordinate parsing OK");
    ASSERT_EQ(config.num_coords, 4, "4 coords (3 junctions + 1 outfall)");

    if (config.num_coords >= 4) {
        ASSERT_STR_EQ(config.node_coords[3].name, "Out1", "outfall name");
        ASSERT_NEAR(config.node_coords[3].x, 528620.0, 1e-1, "outfall x");
    }

    config_free(&config);
}

/* ---- Helper: remove temp files ------------------------------------------ */

static void cleanup_test_files(void)
{
    remove(TEST_INP);
    remove(TEST_INI);
    remove("tests/data/swmm/test_bad.ini");
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    printf("\n=== test_config_parser ===\n\n");

    test_defaults();
    test_ini_parsing();
    test_missing_field();
    test_nonexistent_file();
    test_coordinate_parsing();

    cleanup_test_files();

    printf("\n%d / %d tests passed.\n\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
