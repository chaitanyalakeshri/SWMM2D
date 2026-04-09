/**
 * @file mesh.c
 * @brief Implementation of the triangular mesh module for SWMM2D.
 *
 * Builds edge connectivity from cell-vertex data using a hash table,
 * computes all geometric quantities (areas, centroids, normals, lengths),
 * creates ghost cells for boundary edges, and validates the mesh.
 */

#include "mesh.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ---- Internal constants ------------------------------------------------- */

#define MANNING_N_DEFAULT  0.03f
#define UNIT_NORM_TOL      1.0e-4f

/* ---- Helper: safe calloc wrapper ---------------------------------------- */

static void *mesh_calloc(size_t count, size_t size)
{
    if (count == 0 || size == 0)
        return NULL;
    return calloc(count, size);
}

/* ---- Lifecycle ---------------------------------------------------------- */

int mesh2d_create(int num_verts, int num_cells, Mesh2D **out_mesh)
{
    Mesh2D *m;

    if (!out_mesh)
        return MESH_ERR_NULL_PTR;
    *out_mesh = NULL;

    if (num_verts < 3 || num_cells < 1)
        return MESH_ERR_INVALID;

    m = (Mesh2D *)calloc(1, sizeof(Mesh2D));
    if (!m)
        return MESH_ERR_ALLOC;

    m->num_verts = num_verts;
    m->num_cells = num_cells;
    m->num_edges = 0;
    m->num_ghost_cells = 0;

    /* Allocate vertex arrays */
    m->vert_x = (float *)mesh_calloc((size_t)num_verts, sizeof(float));
    m->vert_y = (float *)mesh_calloc((size_t)num_verts, sizeof(float));
    m->vert_z = (float *)mesh_calloc((size_t)num_verts, sizeof(float));

    /* Allocate cell-vertex array */
    m->cell_verts = (int *)mesh_calloc((size_t)num_cells * 3, sizeof(int));

    /* Allocate per-cell scalar arrays */
    m->cell_area    = (float *)mesh_calloc((size_t)num_cells, sizeof(float));
    m->cell_cx      = (float *)mesh_calloc((size_t)num_cells, sizeof(float));
    m->cell_cy      = (float *)mesh_calloc((size_t)num_cells, sizeof(float));
    m->cell_z       = (float *)mesh_calloc((size_t)num_cells, sizeof(float));
    m->cell_manning = (float *)mesh_calloc((size_t)num_cells, sizeof(float));

    /* Check all vertex/cell allocations succeeded */
    if (!m->vert_x || !m->vert_y || !m->vert_z ||
        !m->cell_verts || !m->cell_area || !m->cell_cx ||
        !m->cell_cy || !m->cell_z || !m->cell_manning) {
        mesh2d_destroy(&m);
        return MESH_ERR_ALLOC;
    }

    /* cell_edges and cell_neighbors are allocated by build_connectivity */
    m->cell_edges     = NULL;
    m->cell_neighbors = NULL;

    /* Edge arrays are allocated by build_connectivity */
    m->edge_cells = NULL;
    m->edge_verts = NULL;
    m->edge_nx    = NULL;
    m->edge_ny    = NULL;
    m->edge_mx    = NULL;
    m->edge_my    = NULL;
    m->edge_len   = NULL;
    m->edge_bc    = NULL;

    /* Ghost arrays are allocated by build_ghost_cells */
    m->ghost_edge = NULL;
    m->ghost_z    = NULL;

    *out_mesh = m;
    return MESH_OK;
}

void mesh2d_destroy(Mesh2D **mesh)
{
    Mesh2D *m;

    if (!mesh || !*mesh)
        return;

    m = *mesh;

    /* Vertex arrays */
    free(m->vert_x);
    free(m->vert_y);
    free(m->vert_z);

    /* Cell arrays */
    free(m->cell_verts);
    free(m->cell_edges);
    free(m->cell_neighbors);
    free(m->cell_area);
    free(m->cell_cx);
    free(m->cell_cy);
    free(m->cell_z);
    free(m->cell_manning);

    /* Edge arrays */
    free(m->edge_cells);
    free(m->edge_verts);
    free(m->edge_nx);
    free(m->edge_ny);
    free(m->edge_mx);
    free(m->edge_my);
    free(m->edge_len);
    free(m->edge_bc);

    /* Ghost arrays */
    free(m->ghost_edge);
    free(m->ghost_z);

    free(m);
    *mesh = NULL;
}

/* ---- Orient cells (CCW winding) ---------------------------------------- */

int mesh2d_orient_cells(Mesh2D *mesh)
{
    int i;

    if (!mesh)
        return MESH_ERR_NULL_PTR;

    for (i = 0; i < mesh->num_cells; i++) {
        int v0 = mesh->cell_verts[i * 3 + 0];
        int v1 = mesh->cell_verts[i * 3 + 1];
        int v2 = mesh->cell_verts[i * 3 + 2];

        /* Signed area (2x) via cross product */
        float ax = mesh->vert_x[v1] - mesh->vert_x[v0];
        float ay = mesh->vert_y[v1] - mesh->vert_y[v0];
        float bx = mesh->vert_x[v2] - mesh->vert_x[v0];
        float by = mesh->vert_y[v2] - mesh->vert_y[v0];
        float cross = ax * by - ay * bx;

        if (cross < 0.0f) {
            /* Clockwise: swap v1 and v2 to make CCW */
            mesh->cell_verts[i * 3 + 1] = v2;
            mesh->cell_verts[i * 3 + 2] = v1;
        }
    }

    return MESH_OK;
}

/* ---- Edge hash table (internal) ----------------------------------------- */

/**
 * Hash table entry for edge enumeration.
 * An edge is uniquely identified by the pair (min_vert, max_vert).
 */
typedef struct EdgeEntry_S {
    int min_vert;           /**< Smaller vertex index  */
    int max_vert;           /**< Larger vertex index   */
    int edge_id;            /**< Assigned edge index   */
    int left_cell;          /**< First cell that registered this edge  */
    int left_local;         /**< Local edge index (0,1,2) in left cell */
    int right_cell;         /**< Second cell (-1 if boundary)          */
    int right_local;        /**< Local edge index in right cell        */
    struct EdgeEntry_S *next; /**< Hash chain pointer  */
} EdgeEntry;

/**
 * Simple hash function for an edge (v_min, v_max).
 * Uses a combination that distributes well for sequential vertex IDs.
 */
static unsigned int edge_hash(int v_min, int v_max, int table_size)
{
    unsigned int h = (unsigned int)v_min * 2654435761u
                   ^ (unsigned int)v_max * 40503u;
    return h % (unsigned int)table_size;
}

int mesh2d_build_connectivity(Mesh2D *mesh)
{
    int table_size;
    EdgeEntry **table = NULL;
    EdgeEntry *pool   = NULL;
    int num_edges = 0;
    int max_edges;
    int i, j;
    int result = MESH_OK;

    if (!mesh)
        return MESH_ERR_NULL_PTR;
    if (!mesh->cell_verts)
        return MESH_ERR_INVALID;

    /*
     * Upper bound on edge count: each cell has 3 edges, each interior edge
     * is shared by 2 cells, so num_edges <= 3 * num_cells (all boundary)
     * and typically ~1.5 * num_cells + boundary edges for a triangulation.
     * Euler: E = (3*F + boundary_edges) / 2 for triangulations.
     * We use 3 * num_cells as a safe upper bound for the pool.
     */
    max_edges = 3 * mesh->num_cells;

    /* Hash table with load factor ~0.5 */
    table_size = 2 * max_edges + 1;
    table = (EdgeEntry **)calloc((size_t)table_size, sizeof(EdgeEntry *));
    pool  = (EdgeEntry *)calloc((size_t)max_edges, sizeof(EdgeEntry));
    if (!table || !pool) {
        result = MESH_ERR_ALLOC;
        goto cleanup;
    }

    /* Allocate cell_edges and cell_neighbors */
    mesh->cell_edges = (int *)mesh_calloc((size_t)mesh->num_cells * 3, sizeof(int));
    mesh->cell_neighbors = (int *)mesh_calloc((size_t)mesh->num_cells * 3, sizeof(int));
    if (!mesh->cell_edges || !mesh->cell_neighbors) {
        result = MESH_ERR_ALLOC;
        goto cleanup;
    }

    /* Initialise cell_neighbors to -1 (no neighbor = boundary) */
    for (i = 0; i < mesh->num_cells * 3; i++)
        mesh->cell_neighbors[i] = -1;

    /* Process each cell's 3 edges */
    for (i = 0; i < mesh->num_cells; i++) {
        for (j = 0; j < 3; j++) {
            int va = mesh->cell_verts[i * 3 + j];
            int vb = mesh->cell_verts[i * 3 + ((j + 1) % 3)];
            int v_min = (va < vb) ? va : vb;
            int v_max = (va < vb) ? vb : va;
            unsigned int h = edge_hash(v_min, v_max, table_size);

            /* Search for existing edge in the hash table */
            EdgeEntry *e = table[h];
            while (e) {
                if (e->min_vert == v_min && e->max_vert == v_max)
                    break;
                e = e->next;
            }

            if (!e) {
                /* New edge */
                if (num_edges >= max_edges) {
                    result = MESH_ERR_TOPOLOGY;
                    goto cleanup;
                }
                e = &pool[num_edges];
                e->min_vert   = v_min;
                e->max_vert   = v_max;
                e->edge_id    = num_edges;
                e->left_cell  = i;
                e->left_local = j;
                e->right_cell = -1;
                e->right_local = -1;
                e->next = table[h];
                table[h] = e;

                mesh->cell_edges[i * 3 + j] = num_edges;
                num_edges++;
            } else {
                /* Existing edge -- this is the second cell */
                if (e->right_cell != -1) {
                    /* Edge shared by more than 2 cells: non-manifold */
                    result = MESH_ERR_TOPOLOGY;
                    goto cleanup;
                }
                e->right_cell  = i;
                e->right_local = j;

                mesh->cell_edges[i * 3 + j] = e->edge_id;

                /* Set neighbor relationships */
                mesh->cell_neighbors[i * 3 + j] = e->left_cell;
                mesh->cell_neighbors[e->left_cell * 3 + e->left_local] = i;
            }
        }
    }

    /* Now allocate and fill edge arrays */
    mesh->num_edges = num_edges;

    mesh->edge_cells = (int *)mesh_calloc((size_t)num_edges * 2, sizeof(int));
    mesh->edge_verts = (int *)mesh_calloc((size_t)num_edges * 2, sizeof(int));
    mesh->edge_nx    = (float *)mesh_calloc((size_t)num_edges, sizeof(float));
    mesh->edge_ny    = (float *)mesh_calloc((size_t)num_edges, sizeof(float));
    mesh->edge_mx    = (float *)mesh_calloc((size_t)num_edges, sizeof(float));
    mesh->edge_my    = (float *)mesh_calloc((size_t)num_edges, sizeof(float));
    mesh->edge_len   = (float *)mesh_calloc((size_t)num_edges, sizeof(float));
    mesh->edge_bc    = (int *)mesh_calloc((size_t)num_edges, sizeof(int));

    if (!mesh->edge_cells || !mesh->edge_verts || !mesh->edge_nx ||
        !mesh->edge_ny || !mesh->edge_mx || !mesh->edge_my ||
        !mesh->edge_len || !mesh->edge_bc) {
        result = MESH_ERR_ALLOC;
        goto cleanup;
    }

    /* Fill edge arrays from the pool */
    for (i = 0; i < num_edges; i++) {
        EdgeEntry *e = &pool[i];

        mesh->edge_cells[i * 2 + 0] = e->left_cell;
        mesh->edge_cells[i * 2 + 1] = e->right_cell;

        /*
         * Store edge vertices.  The edge goes from va to vb where
         * va = cell_verts[left_cell*3 + left_local],
         * vb = cell_verts[left_cell*3 + (left_local+1)%3].
         * This preserves the CCW ordering from the left cell's perspective.
         */
        mesh->edge_verts[i * 2 + 0] = mesh->cell_verts[e->left_cell * 3 + e->left_local];
        mesh->edge_verts[i * 2 + 1] = mesh->cell_verts[e->left_cell * 3 + (e->left_local + 1) % 3];

        /* All edges start as interior; caller sets boundary tags later */
        mesh->edge_bc[i] = MESH_BC_INTERIOR;
    }

cleanup:
    free(table);
    free(pool);

    return result;
}

/* ---- Compute geometry --------------------------------------------------- */

int mesh2d_compute_geometry(Mesh2D *mesh)
{
    int i;

    if (!mesh)
        return MESH_ERR_NULL_PTR;
    if (!mesh->cell_verts || !mesh->edge_verts || !mesh->edge_cells)
        return MESH_ERR_INVALID;

    /* ----- Cell geometry ----- */
    for (i = 0; i < mesh->num_cells; i++) {
        int v0 = mesh->cell_verts[i * 3 + 0];
        int v1 = mesh->cell_verts[i * 3 + 1];
        int v2 = mesh->cell_verts[i * 3 + 2];

        float x0 = mesh->vert_x[v0], y0 = mesh->vert_y[v0];
        float x1 = mesh->vert_x[v1], y1 = mesh->vert_y[v1];
        float x2 = mesh->vert_x[v2], y2 = mesh->vert_y[v2];

        /* Signed area via cross product (should be positive for CCW) */
        float cross = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0);
        mesh->cell_area[i] = 0.5f * cross;  /* positive if CCW */

        /* Centroid */
        mesh->cell_cx[i] = (x0 + x1 + x2) / 3.0f;
        mesh->cell_cy[i] = (y0 + y1 + y2) / 3.0f;

        /* Bed elevation: average of 3 vertex z values */
        mesh->cell_z[i] = (mesh->vert_z[v0] + mesh->vert_z[v1] + mesh->vert_z[v2]) / 3.0f;

        /* Default Manning's n */
        mesh->cell_manning[i] = MANNING_N_DEFAULT;
    }

    /* ----- Edge geometry ----- */
    for (i = 0; i < mesh->num_edges; i++) {
        int va = mesh->edge_verts[i * 2 + 0];
        int vb = mesh->edge_verts[i * 2 + 1];

        float xa = mesh->vert_x[va], ya = mesh->vert_y[va];
        float xb = mesh->vert_x[vb], yb = mesh->vert_y[vb];

        float dx = xb - xa;
        float dy = yb - ya;
        float len = sqrtf(dx * dx + dy * dy);

        mesh->edge_len[i] = len;

        /* Midpoint */
        mesh->edge_mx[i] = 0.5f * (xa + xb);
        mesh->edge_my[i] = 0.5f * (ya + yb);

        /*
         * Outward normal pointing from left cell to right cell.
         *
         * The edge goes from va to vb (in CCW order of the left cell).
         * The outward normal of the left cell at this edge is the
         * right-hand perpendicular of the edge vector: (dy, -dx),
         * normalized.  This points away from the left cell (outward)
         * and toward the right cell.
         */
        if (len > 0.0f) {
            mesh->edge_nx[i] =  dy / len;
            mesh->edge_ny[i] = -dx / len;
        } else {
            mesh->edge_nx[i] = 0.0f;
            mesh->edge_ny[i] = 0.0f;
        }
    }

    return MESH_OK;
}

/* ---- Ghost cells -------------------------------------------------------- */

int mesh2d_build_ghost_cells(Mesh2D *mesh)
{
    int i, count;

    if (!mesh)
        return MESH_ERR_NULL_PTR;
    if (!mesh->edge_cells || !mesh->edge_bc)
        return MESH_ERR_INVALID;

    /* Count boundary edges (edges where right_cell == -1) */
    count = 0;
    for (i = 0; i < mesh->num_edges; i++) {
        if (mesh->edge_cells[i * 2 + 1] == -1)
            count++;
    }

    mesh->num_ghost_cells = count;

    if (count == 0) {
        mesh->ghost_edge = NULL;
        mesh->ghost_z    = NULL;
        return MESH_OK;
    }

    mesh->ghost_edge = (int *)mesh_calloc((size_t)count, sizeof(int));
    mesh->ghost_z    = (float *)mesh_calloc((size_t)count, sizeof(float));
    if (!mesh->ghost_edge || !mesh->ghost_z)
        return MESH_ERR_ALLOC;

    /* Fill ghost cell data */
    count = 0;
    for (i = 0; i < mesh->num_edges; i++) {
        if (mesh->edge_cells[i * 2 + 1] == -1) {
            int interior_cell = mesh->edge_cells[i * 2 + 0];

            mesh->ghost_edge[count] = i;

            /* Mirror the interior cell's bed elevation */
            mesh->ghost_z[count] = mesh->cell_z[interior_cell];

            /* Update edge_cells: right cell becomes the ghost index */
            mesh->edge_cells[i * 2 + 1] = mesh->num_cells + count;

            count++;
        }
    }

    return MESH_OK;
}

/* ---- Validation --------------------------------------------------------- */

int mesh2d_validate(const Mesh2D *mesh)
{
    int i;

    if (!mesh)
        return MESH_ERR_NULL_PTR;

    /* Check that required arrays exist */
    if (!mesh->cell_verts || !mesh->cell_area || !mesh->edge_cells ||
        !mesh->edge_verts || !mesh->edge_nx || !mesh->edge_ny ||
        !mesh->edge_len)
        return MESH_ERR_INVALID;

    /* Check positive cell areas */
    for (i = 0; i < mesh->num_cells; i++) {
        if (mesh->cell_area[i] <= 0.0f)
            return MESH_ERR_INVALID;
    }

    /* Check vertex indices in cell_verts are within range */
    for (i = 0; i < mesh->num_cells * 3; i++) {
        int v = mesh->cell_verts[i];
        if (v < 0 || v >= mesh->num_verts)
            return MESH_ERR_INVALID;
    }

    /* Check edge vertex indices */
    for (i = 0; i < mesh->num_edges * 2; i++) {
        int v = mesh->edge_verts[i];
        if (v < 0 || v >= mesh->num_verts)
            return MESH_ERR_INVALID;
    }

    /* Check edge cell indices */
    for (i = 0; i < mesh->num_edges; i++) {
        int left  = mesh->edge_cells[i * 2 + 0];
        int right = mesh->edge_cells[i * 2 + 1];
        int total_cells = mesh->num_cells + mesh->num_ghost_cells;

        /* Left cell must always be valid (interior cell) */
        if (left < 0 || left >= mesh->num_cells)
            return MESH_ERR_INVALID;

        /* Right cell: either an interior cell, a ghost cell, or -1 (only before ghost build) */
        if (right != -1 && (right < 0 || right >= total_cells))
            return MESH_ERR_INVALID;
    }

    /* Check cell_neighbors indices */
    if (mesh->cell_neighbors) {
        for (i = 0; i < mesh->num_cells * 3; i++) {
            int n = mesh->cell_neighbors[i];
            if (n != -1 && (n < 0 || n >= mesh->num_cells))
                return MESH_ERR_INVALID;
        }
    }

    /* Check cell_edges indices */
    if (mesh->cell_edges) {
        for (i = 0; i < mesh->num_cells * 3; i++) {
            int e = mesh->cell_edges[i];
            if (e < 0 || e >= mesh->num_edges)
                return MESH_ERR_INVALID;
        }
    }

    /* Check edge normals have unit length */
    for (i = 0; i < mesh->num_edges; i++) {
        float nx = mesh->edge_nx[i];
        float ny = mesh->edge_ny[i];
        float mag = sqrtf(nx * nx + ny * ny);

        /* Allow small tolerance for floating-point imprecision */
        if (fabsf(mag - 1.0f) > UNIT_NORM_TOL) {
            /* Skip check for zero-length edges (degenerate) */
            if (mesh->edge_len[i] > 0.0f)
                return MESH_ERR_INVALID;
        }
    }

    /* Manifold check: each edge is shared by at most 2 cells.
     * This is enforced during build_connectivity (non-manifold edges
     * cause MESH_ERR_TOPOLOGY there), so if we reach validation the
     * edge_cells array is already correct. We verify here that no
     * left cell is -1 (every edge must have at least one cell). */
    for (i = 0; i < mesh->num_edges; i++) {
        if (mesh->edge_cells[i * 2 + 0] == -1)
            return MESH_ERR_TOPOLOGY;
    }

    return MESH_OK;
}

/* ---- Accessors ---------------------------------------------------------- */

int mesh2d_cell_vertices(const Mesh2D *mesh, int cell_id,
                         int *v0, int *v1, int *v2)
{
    if (!mesh || !v0 || !v1 || !v2)
        return MESH_ERR_NULL_PTR;
    if (cell_id < 0 || cell_id >= mesh->num_cells)
        return MESH_ERR_INVALID;

    *v0 = mesh->cell_verts[cell_id * 3 + 0];
    *v1 = mesh->cell_verts[cell_id * 3 + 1];
    *v2 = mesh->cell_verts[cell_id * 3 + 2];
    return MESH_OK;
}

int mesh2d_edge_cells(const Mesh2D *mesh, int edge_id,
                      int *left, int *right)
{
    if (!mesh || !left || !right)
        return MESH_ERR_NULL_PTR;
    if (edge_id < 0 || edge_id >= mesh->num_edges)
        return MESH_ERR_INVALID;

    *left  = mesh->edge_cells[edge_id * 2 + 0];
    *right = mesh->edge_cells[edge_id * 2 + 1];
    return MESH_OK;
}
