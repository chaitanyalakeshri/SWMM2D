/**
 * @file test_mesh.c
 * @brief Unit tests for the mesh module (mesh.h / mesh.c).
 *
 * Builds a simple 2-triangle mesh (unit square split diagonally) and
 * exercises every public function in the mesh API.
 *
 * Compile:
 *   gcc -std=c99 -Wall -Wextra -I../src/swmm2d/mesh \
 *       ../src/swmm2d/mesh/mesh.c test_mesh.c -lm -o test_mesh
 *
 * Returns 0 on success, nonzero on first failure.
 */

#include "mesh.h"
#include <stdio.h>
#include <stdlib.h>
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

/* ---- Helper: build the standard 2-triangle mesh -------------------------
 *
 * Vertices:
 *   0: (0, 0, 0)
 *   1: (1, 0, 0)
 *   2: (1, 1, 0)
 *   3: (0, 1, 0)
 *
 * Cells (CCW):
 *   Cell 0: (0, 1, 2)  -- lower-right triangle
 *   Cell 1: (0, 2, 3)  -- upper-left triangle
 *
 * They share edge (0,2).
 */
static int build_square_mesh(Mesh2D **mesh)
{
    int rc;

    rc = mesh2d_create(4, 2, mesh);
    if (rc != MESH_OK) return rc;

    /* Vertices */
    (*mesh)->vert_x[0] = 0.0f; (*mesh)->vert_y[0] = 0.0f; (*mesh)->vert_z[0] = 0.0f;
    (*mesh)->vert_x[1] = 1.0f; (*mesh)->vert_y[1] = 0.0f; (*mesh)->vert_z[1] = 0.0f;
    (*mesh)->vert_x[2] = 1.0f; (*mesh)->vert_y[2] = 1.0f; (*mesh)->vert_z[2] = 0.0f;
    (*mesh)->vert_x[3] = 0.0f; (*mesh)->vert_y[3] = 1.0f; (*mesh)->vert_z[3] = 0.0f;

    /* Cells (CCW) */
    (*mesh)->cell_verts[0] = 0; (*mesh)->cell_verts[1] = 1; (*mesh)->cell_verts[2] = 2;
    (*mesh)->cell_verts[3] = 0; (*mesh)->cell_verts[4] = 2; (*mesh)->cell_verts[5] = 3;

    return MESH_OK;
}

/* ---- Tests -------------------------------------------------------------- */

static int test_create_destroy(void)
{
    Mesh2D *mesh = NULL;
    int rc;

    /* NULL output pointer */
    rc = mesh2d_create(4, 2, NULL);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "create with NULL out_mesh");

    /* Invalid counts */
    rc = mesh2d_create(2, 1, &mesh);
    ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "create with num_verts < 3");

    rc = mesh2d_create(4, 0, &mesh);
    ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "create with num_cells < 1");

    /* Valid creation */
    rc = mesh2d_create(4, 2, &mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "create succeeds");
    ASSERT(mesh != NULL, "mesh pointer is set");
    ASSERT_EQ_INT(mesh->num_verts, 4, "num_verts");
    ASSERT_EQ_INT(mesh->num_cells, 2, "num_cells");
    ASSERT_EQ_INT(mesh->num_edges, 0, "num_edges initially 0");
    ASSERT(mesh->vert_x != NULL, "vert_x allocated");
    ASSERT(mesh->cell_verts != NULL, "cell_verts allocated");
    ASSERT(mesh->cell_edges == NULL, "cell_edges NULL before build_connectivity");

    /* Destroy */
    mesh2d_destroy(&mesh);
    ASSERT(mesh == NULL, "mesh set to NULL after destroy");

    /* Double destroy is safe */
    mesh2d_destroy(&mesh);
    mesh2d_destroy(NULL);

    return 0;
}

static int test_orient_cells(void)
{
    Mesh2D *mesh = NULL;
    int rc;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build square mesh");

    /* Already CCW -- orient should not change anything */
    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient_cells succeeds");
    ASSERT_EQ_INT(mesh->cell_verts[0], 0, "cell 0 v0 unchanged");
    ASSERT_EQ_INT(mesh->cell_verts[1], 1, "cell 0 v1 unchanged");
    ASSERT_EQ_INT(mesh->cell_verts[2], 2, "cell 0 v2 unchanged");

    /* Make cell 1 clockwise: swap v1 and v2 */
    mesh->cell_verts[4] = 3;  /* was 2 */
    mesh->cell_verts[5] = 2;  /* was 3 */

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient_cells fixes CW");
    /* After fix, cell 1 should be (0, 2, 3) again */
    ASSERT_EQ_INT(mesh->cell_verts[3], 0, "cell 1 v0 after fix");
    ASSERT_EQ_INT(mesh->cell_verts[4], 2, "cell 1 v1 after fix");
    ASSERT_EQ_INT(mesh->cell_verts[5], 3, "cell 1 v2 after fix");

    /* NULL mesh */
    rc = mesh2d_orient_cells(NULL);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "orient_cells with NULL");

    mesh2d_destroy(&mesh);
    return 0;
}

static int test_build_connectivity(void)
{
    Mesh2D *mesh = NULL;
    int rc;
    int found_shared = 0;
    int i;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build square mesh");

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient cells");

    rc = mesh2d_build_connectivity(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build_connectivity succeeds");

    /* 2 triangles sharing 1 edge: 3 + 3 - 1 = 5 unique edges */
    ASSERT_EQ_INT(mesh->num_edges, 5, "5 edges for 2-triangle square");

    /* Check that cell_edges and cell_neighbors are allocated */
    ASSERT(mesh->cell_edges != NULL, "cell_edges allocated");
    ASSERT(mesh->cell_neighbors != NULL, "cell_neighbors allocated");
    ASSERT(mesh->edge_cells != NULL, "edge_cells allocated");
    ASSERT(mesh->edge_verts != NULL, "edge_verts allocated");

    /* Check the shared edge: exactly one edge should have both cells != -1 */
    found_shared = 0;
    for (i = 0; i < mesh->num_edges; i++) {
        int left  = mesh->edge_cells[i * 2 + 0];
        int right = mesh->edge_cells[i * 2 + 1];
        if (left >= 0 && right >= 0)
            found_shared++;
    }
    ASSERT_EQ_INT(found_shared, 1, "exactly 1 shared (interior) edge");

    /* Check that each cell has exactly 1 neighbor (the other cell)
     * and 2 boundary neighbors (-1) */
    {
        int nbr_count_0 = 0, nbr_count_1 = 0;
        for (i = 0; i < 3; i++) {
            if (mesh->cell_neighbors[0 * 3 + i] >= 0) nbr_count_0++;
            if (mesh->cell_neighbors[1 * 3 + i] >= 0) nbr_count_1++;
        }
        ASSERT_EQ_INT(nbr_count_0, 1, "cell 0 has 1 neighbor");
        ASSERT_EQ_INT(nbr_count_1, 1, "cell 1 has 1 neighbor");
    }

    /* NULL mesh */
    rc = mesh2d_build_connectivity(NULL);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "build_connectivity with NULL");

    mesh2d_destroy(&mesh);
    return 0;
}

static int test_compute_geometry(void)
{
    Mesh2D *mesh = NULL;
    int rc;
    float tol = 1.0e-5f;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build square mesh");

    /* Set varying z for bed elevation test */
    mesh->vert_z[0] = 10.0f;
    mesh->vert_z[1] = 20.0f;
    mesh->vert_z[2] = 30.0f;
    mesh->vert_z[3] = 10.0f;

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient cells");

    rc = mesh2d_build_connectivity(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build connectivity");

    rc = mesh2d_compute_geometry(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "compute_geometry succeeds");

    /* Cell areas: each triangle is half of the unit square = 0.5 */
    ASSERT_NEAR(mesh->cell_area[0], 0.5f, tol, "cell 0 area = 0.5");
    ASSERT_NEAR(mesh->cell_area[1], 0.5f, tol, "cell 1 area = 0.5");

    /* Centroids */
    /* Cell 0: (0,0), (1,0), (1,1) -> centroid (2/3, 1/3) */
    ASSERT_NEAR(mesh->cell_cx[0], 2.0f / 3.0f, tol, "cell 0 cx");
    ASSERT_NEAR(mesh->cell_cy[0], 1.0f / 3.0f, tol, "cell 0 cy");
    /* Cell 1: (0,0), (1,1), (0,1) -> centroid (1/3, 2/3) */
    ASSERT_NEAR(mesh->cell_cx[1], 1.0f / 3.0f, tol, "cell 1 cx");
    ASSERT_NEAR(mesh->cell_cy[1], 2.0f / 3.0f, tol, "cell 1 cy");

    /* Cell z = average of 3 vertex z values */
    /* Cell 0: (10 + 20 + 30) / 3 = 20 */
    ASSERT_NEAR(mesh->cell_z[0], 20.0f, tol, "cell 0 z = 20");
    /* Cell 1: (10 + 30 + 10) / 3 = 16.667 */
    ASSERT_NEAR(mesh->cell_z[1], 50.0f / 3.0f, tol, "cell 1 z = 16.67");

    /* Manning's n default */
    ASSERT_NEAR(mesh->cell_manning[0], 0.03f, tol, "cell 0 manning = 0.03");
    ASSERT_NEAR(mesh->cell_manning[1], 0.03f, tol, "cell 1 manning = 0.03");

    /* Edge lengths: check that all are positive */
    {
        int i;
        for (i = 0; i < mesh->num_edges; i++) {
            ASSERT(mesh->edge_len[i] > 0.0f, "edge length > 0");
        }
    }

    /* Edge normals should have unit length */
    {
        int i;
        for (i = 0; i < mesh->num_edges; i++) {
            float mag = sqrtf(mesh->edge_nx[i] * mesh->edge_nx[i]
                            + mesh->edge_ny[i] * mesh->edge_ny[i]);
            ASSERT_NEAR(mag, 1.0f, 1.0e-4f, "edge normal is unit length");
        }
    }

    mesh2d_destroy(&mesh);
    return 0;
}

static int test_ghost_cells(void)
{
    Mesh2D *mesh = NULL;
    int rc;
    int i;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build square mesh");

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient");

    rc = mesh2d_build_connectivity(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "connectivity");

    rc = mesh2d_compute_geometry(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "geometry");

    /* Mark boundary edges as WALL (they all start as INTERIOR,
     * but only edges with right_cell == -1 are boundary edges) */
    for (i = 0; i < mesh->num_edges; i++) {
        if (mesh->edge_cells[i * 2 + 1] == -1)
            mesh->edge_bc[i] = MESH_BC_WALL;
    }

    rc = mesh2d_build_ghost_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build_ghost_cells succeeds");

    /* 5 edges total, 1 interior, 4 boundary -> 4 ghost cells */
    ASSERT_EQ_INT(mesh->num_ghost_cells, 4, "4 ghost cells");
    ASSERT(mesh->ghost_edge != NULL, "ghost_edge allocated");
    ASSERT(mesh->ghost_z != NULL, "ghost_z allocated");

    /* After ghost build, all boundary edges should have right_cell >= num_cells */
    for (i = 0; i < mesh->num_edges; i++) {
        int right = mesh->edge_cells[i * 2 + 1];
        ASSERT(right >= 0, "no -1 right cells after ghost build");
    }

    /* Ghost z should equal the interior cell's z */
    for (i = 0; i < mesh->num_ghost_cells; i++) {
        int edge_id = mesh->ghost_edge[i];
        int interior = mesh->edge_cells[edge_id * 2 + 0];
        ASSERT_NEAR(mesh->ghost_z[i], mesh->cell_z[interior], 1.0e-6f,
                    "ghost z mirrors interior cell z");
    }

    mesh2d_destroy(&mesh);
    return 0;
}

static int test_validate(void)
{
    Mesh2D *mesh = NULL;
    int rc;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build square mesh");

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient");

    rc = mesh2d_build_connectivity(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "connectivity");

    rc = mesh2d_compute_geometry(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "geometry");

    rc = mesh2d_build_ghost_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "ghost cells");

    /* Mesh should pass validation */
    rc = mesh2d_validate(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "validate passes on good mesh");

    /* NULL mesh */
    rc = mesh2d_validate(NULL);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "validate with NULL");

    /* Corrupt an area to make it fail */
    {
        float saved = mesh->cell_area[0];
        mesh->cell_area[0] = -1.0f;
        rc = mesh2d_validate(mesh);
        ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "validate catches negative area");
        mesh->cell_area[0] = saved;
    }

    /* Corrupt a vertex index */
    {
        int saved = mesh->cell_verts[0];
        mesh->cell_verts[0] = 999;
        rc = mesh2d_validate(mesh);
        ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "validate catches out-of-range vertex");
        mesh->cell_verts[0] = saved;
    }

    mesh2d_destroy(&mesh);
    return 0;
}

static int test_accessors(void)
{
    Mesh2D *mesh = NULL;
    int rc, v0, v1, v2, left, right;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build");

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient");

    rc = mesh2d_build_connectivity(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "connectivity");

    /* mesh2d_cell_vertices */
    rc = mesh2d_cell_vertices(mesh, 0, &v0, &v1, &v2);
    ASSERT_EQ_INT(rc, MESH_OK, "cell_vertices succeeds");
    ASSERT_EQ_INT(v0, 0, "cell 0 v0");
    ASSERT_EQ_INT(v1, 1, "cell 0 v1");
    ASSERT_EQ_INT(v2, 2, "cell 0 v2");

    /* Out of range */
    rc = mesh2d_cell_vertices(mesh, -1, &v0, &v1, &v2);
    ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "cell_vertices with negative id");
    rc = mesh2d_cell_vertices(mesh, 2, &v0, &v1, &v2);
    ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "cell_vertices with id >= num_cells");

    /* NULL args */
    rc = mesh2d_cell_vertices(NULL, 0, &v0, &v1, &v2);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "cell_vertices with NULL mesh");
    rc = mesh2d_cell_vertices(mesh, 0, NULL, &v1, &v2);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "cell_vertices with NULL v0");

    /* mesh2d_edge_cells */
    rc = mesh2d_edge_cells(mesh, 0, &left, &right);
    ASSERT_EQ_INT(rc, MESH_OK, "edge_cells succeeds");
    ASSERT(left >= 0, "left cell valid");

    /* Out of range */
    rc = mesh2d_edge_cells(mesh, mesh->num_edges, &left, &right);
    ASSERT_EQ_INT(rc, MESH_ERR_INVALID, "edge_cells with id >= num_edges");

    /* NULL args */
    rc = mesh2d_edge_cells(NULL, 0, &left, &right);
    ASSERT_EQ_INT(rc, MESH_ERR_NULL_PTR, "edge_cells with NULL mesh");

    mesh2d_destroy(&mesh);
    return 0;
}

/* ---- Consistency test: edge normals point outward from left cell -------- */

static int test_normal_direction(void)
{
    Mesh2D *mesh = NULL;
    int rc, i;
    float tol = 1.0e-4f;

    rc = build_square_mesh(&mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "build");

    rc = mesh2d_orient_cells(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "orient");

    rc = mesh2d_build_connectivity(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "connectivity");

    rc = mesh2d_compute_geometry(mesh);
    ASSERT_EQ_INT(rc, MESH_OK, "geometry");

    /*
     * For each interior edge, the normal should point from the left cell
     * centroid toward the right cell centroid (roughly).  Check by computing
     * the dot product of the normal with (right_centroid - left_centroid).
     * It should be positive.
     */
    for (i = 0; i < mesh->num_edges; i++) {
        int left  = mesh->edge_cells[i * 2 + 0];
        int right = mesh->edge_cells[i * 2 + 1];

        if (left >= 0 && left < mesh->num_cells &&
            right >= 0 && right < mesh->num_cells) {
            float dcx = mesh->cell_cx[right] - mesh->cell_cx[left];
            float dcy = mesh->cell_cy[right] - mesh->cell_cy[left];
            float dot = mesh->edge_nx[i] * dcx + mesh->edge_ny[i] * dcy;
            ASSERT(dot > -tol, "normal points from left to right cell");
        }
    }

    mesh2d_destroy(&mesh);
    return 0;
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    int fail = 0;

    printf("Running mesh module unit tests...\n\n");

    fail |= test_create_destroy();
    fail |= test_orient_cells();
    fail |= test_build_connectivity();
    fail |= test_compute_geometry();
    fail |= test_ghost_cells();
    fail |= test_validate();
    fail |= test_accessors();
    fail |= test_normal_direction();

    printf("\n--- Results: %d passed, %d failed ---\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
