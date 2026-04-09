/**
 * @file test_mesh_reader.c
 * @brief Unit tests for the Gmsh MSH 2.2 mesh reader.
 *
 * Tests parsing of valid and invalid mesh files, verifying that the
 * returned Mesh2D is fully constructed with correct counts, geometry,
 * and boundary conditions.
 *
 * Compile (from project root):
 *   gcc -std=c99 -Wall -Wextra \
 *       -I src/swmm2d/mesh -I src/swmm2d/io \
 *       src/swmm2d/mesh/mesh.c src/swmm2d/io/mesh_reader.c \
 *       tests/test_mesh_reader.c -lm -o test_mesh_reader
 */

#include "mesh_reader.h"
#include "mesh.h"
#include "unit_convert.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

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

#define ASSERT_EQ_INT(a, b, msg) ASSERT((a) == (b), msg)
#define ASSERT_NEAR(a, b, tol, msg) ASSERT(fabsf((a) - (b)) < (tol), msg)

/* ---- Path helper -------------------------------------------------------- */

/* Test data directory relative to the working directory */
#ifndef TEST_DATA_DIR
#define TEST_DATA_DIR "tests/data/mesh"
#endif

static void make_path(char *out, size_t out_size, const char *filename)
{
    snprintf(out, out_size, "%s/%s", TEST_DATA_DIR, filename);
}

/* ---- Tests -------------------------------------------------------------- */

/**
 * Test: Parse the minimal 4-node, 2-triangle mesh with physical groups.
 */
static int test_minimal_mesh(void)
{
    Mesh2D *mesh = NULL;
    char err_msg[256] = {0};
    char path[512];
    int rc;
    float tol = 1.0e-5f;
    int i;
    int wall_count = 0;
    int inflow_count = 0;

    make_path(path, sizeof(path), "minimal_mesh.msh");

    rc = mesh_read_gmsh2(path, &mesh, UNIT_SYS_SI, err_msg, sizeof(err_msg));
    if (rc != MESH_READ_OK) {
        fprintf(stderr, "  Error: %s\n", err_msg);
    }
    ASSERT_EQ_INT(rc, MESH_READ_OK, "minimal_mesh parses successfully");
    ASSERT(mesh != NULL, "mesh pointer is set");

    /* Counts */
    ASSERT_EQ_INT(mesh->num_verts, 4, "4 vertices");
    ASSERT_EQ_INT(mesh->num_cells, 2, "2 triangular cells");
    ASSERT_EQ_INT(mesh->num_edges, 5, "5 edges (2 tris sharing 1 edge)");

    /* Vertex coordinates */
    /* Node 1: (0,0,0), Node 2: (1,0,0), Node 3: (1,1,0.5), Node 4: (0,1,0.5) */
    ASSERT_NEAR(mesh->vert_x[0], 0.0f, tol, "node 0 x=0");
    ASSERT_NEAR(mesh->vert_y[0], 0.0f, tol, "node 0 y=0");
    ASSERT_NEAR(mesh->vert_z[0], 0.0f, tol, "node 0 z=0");
    ASSERT_NEAR(mesh->vert_x[1], 1.0f, tol, "node 1 x=1");
    ASSERT_NEAR(mesh->vert_z[2], 0.5f, tol, "node 2 z=0.5");
    ASSERT_NEAR(mesh->vert_x[3], 0.0f, tol, "node 3 x=0");
    ASSERT_NEAR(mesh->vert_y[3], 1.0f, tol, "node 3 y=1");

    /* Cell areas: each triangle is half the unit square = 0.5 */
    ASSERT_NEAR(mesh->cell_area[0], 0.5f, tol, "cell 0 area = 0.5");
    ASSERT_NEAR(mesh->cell_area[1], 0.5f, tol, "cell 1 area = 0.5");

    /* Areas must be positive (CCW orientation was applied) */
    for (i = 0; i < mesh->num_cells; i++) {
        ASSERT(mesh->cell_area[i] > 0.0f, "cell area positive");
    }

    /* Edge normals should have unit length */
    for (i = 0; i < mesh->num_edges; i++) {
        float mag = sqrtf(mesh->edge_nx[i] * mesh->edge_nx[i] +
                          mesh->edge_ny[i] * mesh->edge_ny[i]);
        ASSERT_NEAR(mag, 1.0f, 1.0e-4f, "edge normal is unit length");
    }

    /* Ghost cells: 4 boundary edges -> 4 ghost cells */
    ASSERT_EQ_INT(mesh->num_ghost_cells, 4, "4 ghost cells");

    /* Check boundary condition tags from physical groups.
     * The file defines:
     *   Physical group 1 (dim=1): "wall"   -> edges 1-2, 2-3, 3-4
     *   Physical group 2 (dim=1): "inflow" -> edge 4-1
     *
     * After parsing, boundary edges should have WALL or INFLOW BC types.
     */
    for (i = 0; i < mesh->num_edges; i++) {
        if (mesh->edge_bc[i] == MESH_BC_WALL)
            wall_count++;
        else if (mesh->edge_bc[i] == MESH_BC_INFLOW)
            inflow_count++;
    }
    ASSERT_EQ_INT(wall_count, 3, "3 wall boundary edges");
    ASSERT_EQ_INT(inflow_count, 1, "1 inflow boundary edge");

    /* No boundary edge should remain INTERIOR after parsing */
    for (i = 0; i < mesh->num_edges; i++) {
        if (mesh->edge_cells[i * 2 + 1] >= mesh->num_cells) {
            /* This is a boundary edge (has ghost cell) */
            ASSERT(mesh->edge_bc[i] != MESH_BC_INTERIOR,
                   "boundary edge should not be INTERIOR");
        }
    }

    /* All right-cell entries should be >= 0 (ghost cells assigned) */
    for (i = 0; i < mesh->num_edges; i++) {
        ASSERT(mesh->edge_cells[i * 2 + 1] >= 0,
               "no -1 right cells after ghost build");
    }

    /* Bed elevation: nodes have z=0 and z=0.5 */
    /* Cell bed elevation = average of 3 vertex z values */
    for (i = 0; i < mesh->num_cells; i++) {
        ASSERT(mesh->cell_z[i] >= 0.0f && mesh->cell_z[i] <= 0.5f,
               "cell z in expected range");
    }

    mesh2d_destroy(&mesh);
    return 0;
}

/**
 * Test: Parse a single triangle (3 nodes, 1 element, no physical groups).
 */
static int test_single_triangle(void)
{
    Mesh2D *mesh = NULL;
    char err_msg[256] = {0};
    char path[512];
    int rc;
    float tol = 1.0e-5f;

    make_path(path, sizeof(path), "single_tri.msh");

    rc = mesh_read_gmsh2(path, &mesh, UNIT_SYS_SI, err_msg, sizeof(err_msg));
    if (rc != MESH_READ_OK) {
        fprintf(stderr, "  Error: %s\n", err_msg);
    }
    ASSERT_EQ_INT(rc, MESH_READ_OK, "single_tri parses successfully");
    ASSERT(mesh != NULL, "mesh pointer is set");

    ASSERT_EQ_INT(mesh->num_verts, 3, "3 vertices");
    ASSERT_EQ_INT(mesh->num_cells, 1, "1 cell");
    ASSERT_EQ_INT(mesh->num_edges, 3, "3 edges");

    /* All 3 edges are boundary edges */
    ASSERT_EQ_INT(mesh->num_ghost_cells, 3, "3 ghost cells (all boundary)");

    /* Area should be 0.5 * base * height = 0.5 * 1.0 * 1.0 = 0.5 */
    ASSERT_NEAR(mesh->cell_area[0], 0.5f, tol, "triangle area = 0.5");

    /* All boundary edges should default to NORMAL since no physical groups */
    {
        int i;
        for (i = 0; i < mesh->num_edges; i++) {
            ASSERT_EQ_INT(mesh->edge_bc[i], MESH_BC_NORMAL,
                          "default BC is NORMAL");
        }
    }

    mesh2d_destroy(&mesh);
    return 0;
}

/**
 * Test: Bad format version (MSH 4.1) should fail with FORMAT error.
 */
static int test_bad_format(void)
{
    Mesh2D *mesh = NULL;
    char err_msg[256] = {0};
    char path[512];
    int rc;

    make_path(path, sizeof(path), "bad_format.msh");

    rc = mesh_read_gmsh2(path, &mesh, UNIT_SYS_SI, err_msg, sizeof(err_msg));
    ASSERT_EQ_INT(rc, MESH_READ_ERR_FORMAT, "bad format returns FORMAT error");
    ASSERT(mesh == NULL, "mesh is NULL on error");
    ASSERT(strlen(err_msg) > 0, "error message is set");

    return 0;
}

/**
 * Test: Missing file should fail with FILE error.
 */
static int test_missing_file(void)
{
    Mesh2D *mesh = NULL;
    char err_msg[256] = {0};
    int rc;

    rc = mesh_read_gmsh2("nonexistent_file.msh", &mesh, UNIT_SYS_SI, err_msg, sizeof(err_msg));
    ASSERT_EQ_INT(rc, MESH_READ_ERR_FILE, "missing file returns FILE error");
    ASSERT(mesh == NULL, "mesh is NULL on error");
    ASSERT(strlen(err_msg) > 0, "error message is set");

    return 0;
}

/**
 * Test: NULL arguments are handled gracefully.
 */
static int test_null_args(void)
{
    Mesh2D *mesh = NULL;
    int rc;

    rc = mesh_read_gmsh2(NULL, &mesh, UNIT_SYS_SI, NULL, 0);
    ASSERT_EQ_INT(rc, MESH_READ_ERR_FILE, "NULL filepath returns error");

    rc = mesh_read_gmsh2("test.msh", NULL, UNIT_SYS_SI, NULL, 0);
    ASSERT_EQ_INT(rc, MESH_READ_ERR_FILE, "NULL out_mesh returns error");

    return 0;
}

/**
 * Test: Verify mesh passes full validation after parsing.
 */
static int test_validation_after_parse(void)
{
    Mesh2D *mesh = NULL;
    char err_msg[256] = {0};
    char path[512];
    int rc;
    int i;

    make_path(path, sizeof(path), "minimal_mesh.msh");

    rc = mesh_read_gmsh2(path, &mesh, UNIT_SYS_SI, err_msg, sizeof(err_msg));
    ASSERT_EQ_INT(rc, MESH_READ_OK, "parse succeeds");

    /* The parser already calls mesh2d_validate internally.
     * Call it again to double-check. */
    rc = mesh2d_validate(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "post-parse validation passes");

    /* Verify all required arrays exist */
    ASSERT(mesh->vert_x != NULL, "vert_x allocated");
    ASSERT(mesh->vert_y != NULL, "vert_y allocated");
    ASSERT(mesh->vert_z != NULL, "vert_z allocated");
    ASSERT(mesh->cell_verts != NULL, "cell_verts allocated");
    ASSERT(mesh->cell_edges != NULL, "cell_edges allocated");
    ASSERT(mesh->cell_neighbors != NULL, "cell_neighbors allocated");
    ASSERT(mesh->cell_area != NULL, "cell_area allocated");
    ASSERT(mesh->cell_cx != NULL, "cell_cx allocated");
    ASSERT(mesh->cell_cy != NULL, "cell_cy allocated");
    ASSERT(mesh->cell_z != NULL, "cell_z allocated");
    ASSERT(mesh->cell_manning != NULL, "cell_manning allocated");
    ASSERT(mesh->edge_cells != NULL, "edge_cells allocated");
    ASSERT(mesh->edge_verts != NULL, "edge_verts allocated");
    ASSERT(mesh->edge_nx != NULL, "edge_nx allocated");
    ASSERT(mesh->edge_ny != NULL, "edge_ny allocated");
    ASSERT(mesh->edge_mx != NULL, "edge_mx allocated");
    ASSERT(mesh->edge_my != NULL, "edge_my allocated");
    ASSERT(mesh->edge_len != NULL, "edge_len allocated");
    ASSERT(mesh->edge_bc != NULL, "edge_bc allocated");
    ASSERT(mesh->ghost_edge != NULL, "ghost_edge allocated");
    ASSERT(mesh->ghost_z != NULL, "ghost_z allocated");

    /* All vertex indices in cell_verts must be valid */
    for (i = 0; i < mesh->num_cells * 3; i++) {
        int v = mesh->cell_verts[i];
        ASSERT(v >= 0 && v < mesh->num_verts,
               "vertex index in valid range");
    }

    mesh2d_destroy(&mesh);
    return 0;
}

/**
 * Test: US customary units — coordinates are converted from ft to m.
 *
 * Loads the same mesh with SI and US unit systems. With US, node coordinates
 * are treated as feet and converted to metres (multiplied by 0.3048).
 */
static int test_us_unit_conversion(void)
{
    Mesh2D *mesh_si = NULL, *mesh_us = NULL;
    char err_msg[256] = {0};
    char path[512];
    int rc;
    float tol = 1.0e-4f;
    float ft_to_m = 0.3048f;
    int i;

    make_path(path, sizeof(path), "minimal_mesh.msh");

    /* Load with SI — coordinates used as-is */
    rc = mesh_read_gmsh2(path, &mesh_si, UNIT_SYS_SI, err_msg, sizeof(err_msg));
    ASSERT_EQ_INT(rc, MESH_READ_OK, "US: SI mesh parses successfully");

    /* Load with US — coordinates converted from ft to m */
    rc = mesh_read_gmsh2(path, &mesh_us, UNIT_SYS_US, err_msg, sizeof(err_msg));
    ASSERT_EQ_INT(rc, MESH_READ_OK, "US: US mesh parses successfully");

    /* Same vertex count */
    ASSERT_EQ_INT(mesh_us->num_verts, mesh_si->num_verts, "US: same vertex count");

    /* US coordinates should be SI coordinates * ft_to_m */
    for (i = 0; i < mesh_si->num_verts; i++) {
        float expected_x = mesh_si->vert_x[i] * ft_to_m;
        float expected_y = mesh_si->vert_y[i] * ft_to_m;
        float expected_z = mesh_si->vert_z[i] * ft_to_m;
        ASSERT_NEAR(mesh_us->vert_x[i], expected_x, tol,
                    "US: vert_x converted ft->m");
        ASSERT_NEAR(mesh_us->vert_y[i], expected_y, tol,
                    "US: vert_y converted ft->m");
        ASSERT_NEAR(mesh_us->vert_z[i], expected_z, tol,
                    "US: vert_z converted ft->m");
    }

    /* Cell areas should scale by ft_to_m^2 */
    for (i = 0; i < mesh_si->num_cells; i++) {
        float expected_area = mesh_si->cell_area[i] * ft_to_m * ft_to_m;
        ASSERT_NEAR(mesh_us->cell_area[i], expected_area, tol,
                    "US: cell area scaled by ft_to_m^2");
    }

    /* Cell bed elevation should also be converted */
    for (i = 0; i < mesh_si->num_cells; i++) {
        float expected_z = mesh_si->cell_z[i] * ft_to_m;
        ASSERT_NEAR(mesh_us->cell_z[i], expected_z, tol,
                    "US: cell_z converted ft->m");
    }

    mesh2d_destroy(&mesh_si);
    mesh2d_destroy(&mesh_us);
    return 0;
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    int fail = 0;

    printf("Running mesh reader unit tests...\n\n");

    fail |= test_minimal_mesh();
    fail |= test_single_triangle();
    fail |= test_bad_format();
    fail |= test_missing_file();
    fail |= test_null_args();
    fail |= test_validation_after_parse();
    fail |= test_us_unit_conversion();

    printf("\n--- Results: %d passed, %d failed ---\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
