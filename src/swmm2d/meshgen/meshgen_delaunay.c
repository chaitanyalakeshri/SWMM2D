/**
 * @file meshgen_delaunay.c
 * @brief Custom Delaunay mesh generator: Ruppert's refinement, domain
 *        classification, Mesh2D conversion, MSH debug writer, quality report.
 *
 * This file implements the top-level mesh generation pipeline and Ruppert's
 * refinement algorithm with off-centers (Ungor 2004). It consumes the
 * Core team's Triangulation via delaunay_internal.h.
 *
 * SPDX-License-Identifier: MIT
 */

#ifdef SWMM2D_MESH_GENERATION

#include "meshgen_delaunay.h"
#include "delaunay_internal.h"
#include "predicates.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* sqrt(3)/4 — area of equilateral triangle with unit edge length */
#define SQRT3_OVER_4 0.43301270189221932

/* ========================================================================= */
/* Forward declarations of static helpers                                    */
/* ========================================================================= */

/* --- Input validation --- */
static int  validate_polygon(const double *px, const double *py, int n);
static int  validate_holes(const MeshGenDelaunayConfig *cfg);
static int  validate_params(const MeshGenDelaunayConfig *cfg);
static double signed_polygon_area(const double *px, const double *py, int n);
static void reverse_polygon(double *px, double *py, int n);
static int  polygon_self_intersects(const double *px, const double *py, int n);

/* --- Coordinate shifting --- */
static void compute_bbox(const double *px, const double *py, int n,
                          double *xmin, double *ymin,
                          double *xmax, double *ymax);
static void shift_coords(double *px, double *py, int n,
                          double cx, double cy);
static void unshift_coords(double *px, double *py, int n,
                            double cx, double cy);

/* --- Size field --- */
static float sizefield_sample_internal(const MeshSizeField *sf,
                                        double x, double y);

/* --- Point-in-polygon (ray casting) --- */
static int   point_in_polygon(double px, double py,
                               const double *poly_x, const double *poly_y,
                               int n);
static int   point_in_polygon_bb(double px, double py,
                                  const double *poly_x, const double *poly_y,
                                  int n,
                                  double bb_xmin, double bb_ymin,
                                  double bb_xmax, double bb_ymax);

/* --- Geometry helpers --- */
static void  circumcenter_of(double ax, double ay, double bx, double by,
                              double cx, double cy,
                              double *ccx, double *ccy, double *radius);
static void  off_center_of(double ax, double ay, double bx, double by,
                            double cx, double cy, double alpha_min_rad,
                            double *ocx, double *ocy);
static double triangle_area2(double ax, double ay, double bx, double by,
                              double cx, double cy);
static int   point_encroaches_segment(double px, double py,
                                       double ax, double ay,
                                       double bx, double by);

/* --- Priority queue --- */
typedef struct {
    int    tri_idx;     /* Triangle index in Triangulation */
    int    generation;  /* Generation counter at enqueue time */
    double priority;    /* Radius-edge ratio (higher = worse) */
} PQEntry;

typedef struct {
    PQEntry *entries;
    int      count;
    int      capacity;
} PriorityQueue;

static int   pq_create(PriorityQueue *pq, int initial_cap);
static void  pq_destroy(PriorityQueue *pq);
static int   pq_push(PriorityQueue *pq, PQEntry entry);
static int   pq_pop(PriorityQueue *pq, PQEntry *out);
static int   pq_empty(const PriorityQueue *pq);

/* --- Boundary discretization --- */
static int   discretize_boundary_edges(
                 Triangulation *tri,
                 const int *corner_vids,
                 const double *poly_x, const double *poly_y,
                 int num_corners,
                 const MeshSizeField *sf,
                 double shift_x, double shift_y,
                 double h_max,
                 int **out_all_vids, int *out_count,
                 int verbosity);

/* --- Interior seeding --- */
static int   seed_interior_points(Triangulation *tri,
                                   const MeshGenDelaunayConfig *cfg,
                                   const double *poly_x, const double *poly_y,
                                   int num_poly,
                                   double shift_x, double shift_y);

/* --- Size-field-guided Steiner placement --- */
static void  sizefield_guided_steiner(const Triangulation *tri, int t,
                                       const MeshSizeField *sf,
                                       double alpha_min_rad,
                                       double *sx, double *sy);

/* --- Refinement --- */
static int   ruppert_refine(Triangulation *tri,
                             const MeshGenDelaunayConfig *cfg,
                             double alpha_min_rad, double B_sq,
                             const double *poly_x, const double *poly_y,
                             int num_poly,
                             double poly_bb_xmin, double poly_bb_ymin,
                             double poly_bb_xmax, double poly_bb_ymax,
                             int *steiner_count, int *seg_split_count);
static double compute_ratio_sq(const Triangulation *tri, int t);
static int   triangle_is_bad(const Triangulation *tri, int t,
                              double B_sq, double area_min, double area_max,
                              const MeshSizeField *sf,
                              const MeshSizeField *dem,
                              double height_threshold);
static void  find_shortest_edge(const Triangulation *tri, int t,
                                 int *va, int *vb, int *vc);
static int   find_encroached_segment(Triangulation *tri,
                                      double px, double py,
                                      double min_seg_len_sq,
                                      int *seg_tri, int *seg_edge);
static void  split_segment(Triangulation *tri, int seg_t, int seg_e,
                            int *new_vid,
                            int *out_fan, int *out_fan_count, int fan_cap);

/* --- Laplacian smoothing --- */
static void  laplacian_smooth(Triangulation *tri, int iterations, double omega);

/* --- Mesh2D conversion --- */
static int   convert_to_mesh2d(const Triangulation *tri,
                                const MeshGenDelaunayConfig *cfg,
                                double shift_x, double shift_y,
                                Mesh2D **out_mesh);

/* --- MSH writer --- */
static int   write_msh2(const Mesh2D *mesh, const char *path);
static int   write_msh2_fp64(const Triangulation *tri,
                              double shift_x, double shift_y,
                              const char *path);

/* --- Quality report --- */
static void  print_quality_report(const Mesh2D *mesh,
                                   const MeshGenDelaunayConfig *cfg);


/* ========================================================================= */
/* Public API implementation                                                 */
/* ========================================================================= */

void meshgen_dt_config_defaults(MeshGenDelaunayConfig *cfg)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));

    cfg->area_min   = 1.0;
    cfg->area_max   = 10000.0;
    cfg->min_angle  = 21.0;
    cfg->default_bc = MESH_BC_WALL;
    cfg->verbosity  = 1;
}

/* Internal implementation shared by both public entry points. */
static int meshgen_dt_generate_internal(const MeshGenDelaunayConfig *cfg,
                                         Mesh2D **out_mesh,
                                         const char *msh_path)
{
    Triangulation *tri = NULL;
    double *work_px = NULL, *work_py = NULL;
    double *all_x = NULL, *all_y = NULL;
    int err = MESHGEN_DT_OK;
    double shift_x = 0.0, shift_y = 0.0;
    int i, j, offset;

    /* ---- Step (a): Validate input ---- */

    if (!cfg || !out_mesh) return MESHGEN_DT_ERR_NULL_PTR;
    *out_mesh = NULL;

    err = validate_params(cfg);
    if (err != MESHGEN_DT_OK) return err;

    err = validate_polygon(cfg->polygon_x, cfg->polygon_y,
                            cfg->num_polygon_pts);
    if (err != MESHGEN_DT_OK) return err;

    err = validate_holes(cfg);
    if (err != MESHGEN_DT_OK) return err;

    /* ---- Step (b): Normalize polygon winding to CCW ---- */

    /* Make a working copy of the polygon so we can potentially reverse it. */
    work_px = (double *)malloc((size_t)cfg->num_polygon_pts * sizeof(double));
    work_py = (double *)malloc((size_t)cfg->num_polygon_pts * sizeof(double));
    if (!work_px || !work_py) {
        err = MESHGEN_DT_ERR_ALLOC; goto cleanup;
    }
    memcpy(work_px, cfg->polygon_x,
           (size_t)cfg->num_polygon_pts * sizeof(double));
    memcpy(work_py, cfg->polygon_y,
           (size_t)cfg->num_polygon_pts * sizeof(double));

    {
        double sa = signed_polygon_area(work_px, work_py,
                                         cfg->num_polygon_pts);
        if (sa < 0.0) {
            /* CW winding — reverse to CCW */
            reverse_polygon(work_px, work_py, cfg->num_polygon_pts);
        }
    }

    /* ---- Step (c): Compute bounding box and coordinate shift ---- */
    double bbox_xmin, bbox_ymin, bbox_xmax, bbox_ymax;
    compute_bbox(work_px, work_py, cfg->num_polygon_pts,
                 &bbox_xmin, &bbox_ymin, &bbox_xmax, &bbox_ymax);
    shift_x = 0.5 * (bbox_xmin + bbox_xmax);
    shift_y = 0.5 * (bbox_ymin + bbox_ymax);
    shift_coords(work_px, work_py, cfg->num_polygon_pts, shift_x, shift_y);

    /* Polygon bounding box in shifted coordinates (for PIP early-exit) */
    double poly_bb_xmin = bbox_xmin - shift_x;
    double poly_bb_ymin = bbox_ymin - shift_y;
    double poly_bb_xmax = bbox_xmax - shift_x;
    double poly_bb_ymax = bbox_ymax - shift_y;

    /* Count total input vertices for estimation */
    int total_input = cfg->num_polygon_pts;
    for (i = 0; i < cfg->num_holes; i++)
        total_input += cfg->hole_sizes[i];
    for (i = 0; i < cfg->num_breaklines; i++)
        total_input += cfg->breakline_sizes[i];

    /* ---- Step (d): Create Triangulation ---- */
    {
        int est_verts = total_input * 2;
        int est_tris  = total_input * 4 + 4;
        if (est_verts < 256) est_verts = 256;
        if (est_tris  < 256) est_tris  = 256;

        /* dt_create takes the original (unshifted) bbox, computes the
         * coordinate shift internally, and creates the super-triangle
         * in shifted space.  The shift it computes is the same as ours. */
        tri = dt_create(est_verts, est_tris,
                        bbox_xmin, bbox_ymin, bbox_xmax, bbox_ymax);
        if (!tri) { err = MESHGEN_DT_ERR_ALLOC; goto cleanup; }
    }

    /* ---- Step (e): Insert boundary polygon vertices (corners only) ---- */

    /* Do NOT pre-subdivide boundary edges.  Ruppert's refinement will split
     * boundary segments on demand via encroachment, producing terrain-adaptive
     * boundary spacing instead of uniform dense subdivision. */

    int *poly_vid = (int *)malloc((size_t)cfg->num_polygon_pts * sizeof(int));
    if (!poly_vid) { err = MESHGEN_DT_ERR_ALLOC; goto cleanup; }

    for (i = 0; i < cfg->num_polygon_pts; i++) {
        int vid = dt_insert_vertex(tri, work_px[i], work_py[i]);
        if (vid < 0) {
            free(poly_vid);
            err = MESHGEN_DT_ERR_TOPOLOGY;
            goto cleanup;
        }
        poly_vid[i] = vid;
    }

    if (cfg->verbosity >= 2)
        fprintf(stderr, "[meshgen] Inserted %d boundary corner vertices\n",
                cfg->num_polygon_pts);

    /* ---- Step (e-bis): Discretize boundary edges at size-field spacing ---- */
    int *boundary_vids = NULL;
    int num_boundary_vids = 0;
    {
        double h_max_edge = sqrt(4.0 * cfg->area_max / sqrt(3.0));
        int drc = discretize_boundary_edges(tri, poly_vid,
            work_px, work_py, cfg->num_polygon_pts,
            cfg->size_field, shift_x, shift_y, h_max_edge,
            &boundary_vids, &num_boundary_vids, cfg->verbosity);
        if (drc != 0 || !boundary_vids) {
            /* Fallback: copy corners */
            boundary_vids = (int *)malloc(
                (size_t)cfg->num_polygon_pts * sizeof(int));
            if (boundary_vids) {
                memcpy(boundary_vids, poly_vid,
                       (size_t)cfg->num_polygon_pts * sizeof(int));
                num_boundary_vids = cfg->num_polygon_pts;
            } else {
                free(poly_vid);
                err = MESHGEN_DT_ERR_ALLOC; goto cleanup;
            }
        }
    }

    /* ---- Step (f): Insert breakline vertices ---- */

    int total_bl_verts = 0;
    for (i = 0; i < cfg->num_breaklines; i++)
        total_bl_verts += cfg->breakline_sizes[i];

    int *bl_vid = NULL;
    double *bl_work_x = NULL, *bl_work_y = NULL;
    if (total_bl_verts > 0) {
        bl_vid = (int *)malloc((size_t)total_bl_verts * sizeof(int));
        bl_work_x = (double *)malloc((size_t)total_bl_verts * sizeof(double));
        bl_work_y = (double *)malloc((size_t)total_bl_verts * sizeof(double));
        if (!bl_vid || !bl_work_x || !bl_work_y) {
            free(poly_vid); free(boundary_vids); free(bl_vid);
            free(bl_work_x); free(bl_work_y);
            err = MESHGEN_DT_ERR_ALLOC; goto cleanup;
        }
        memcpy(bl_work_x, cfg->breakline_x,
               (size_t)total_bl_verts * sizeof(double));
        memcpy(bl_work_y, cfg->breakline_y,
               (size_t)total_bl_verts * sizeof(double));
        shift_coords(bl_work_x, bl_work_y, total_bl_verts,
                     shift_x, shift_y);

        for (i = 0; i < total_bl_verts; i++) {
            int vid = dt_insert_vertex(tri, bl_work_x[i], bl_work_y[i]);
            if (vid < 0) {
                free(poly_vid); free(boundary_vids); free(bl_vid);
                free(bl_work_x); free(bl_work_y);
                err = MESHGEN_DT_ERR_TOPOLOGY; goto cleanup;
            }
            bl_vid[i] = vid;
        }
    }

    /* ---- Step (g): Insert hole polygon vertices ---- */

    int total_hole_verts = 0;
    for (i = 0; i < cfg->num_holes; i++)
        total_hole_verts += cfg->hole_sizes[i];

    int *hole_vid = NULL;
    double *hole_work_x = NULL, *hole_work_y = NULL;
    if (total_hole_verts > 0) {
        hole_vid = (int *)malloc((size_t)total_hole_verts * sizeof(int));
        hole_work_x = (double *)malloc(
            (size_t)total_hole_verts * sizeof(double));
        hole_work_y = (double *)malloc(
            (size_t)total_hole_verts * sizeof(double));
        if (!hole_vid || !hole_work_x || !hole_work_y) {
            free(poly_vid); free(boundary_vids); free(bl_vid);
            free(bl_work_x); free(bl_work_y);
            free(hole_vid); free(hole_work_x); free(hole_work_y);
            err = MESHGEN_DT_ERR_ALLOC; goto cleanup;
        }
        memcpy(hole_work_x, cfg->hole_x,
               (size_t)total_hole_verts * sizeof(double));
        memcpy(hole_work_y, cfg->hole_y,
               (size_t)total_hole_verts * sizeof(double));
        shift_coords(hole_work_x, hole_work_y, total_hole_verts,
                     shift_x, shift_y);

        for (i = 0; i < total_hole_verts; i++) {
            int vid = dt_insert_vertex(tri, hole_work_x[i], hole_work_y[i]);
            if (vid < 0) {
                free(poly_vid); free(boundary_vids); free(bl_vid);
                free(bl_work_x); free(bl_work_y);
                free(hole_vid); free(hole_work_x); free(hole_work_y);
                err = MESHGEN_DT_ERR_TOPOLOGY; goto cleanup;
            }
            hole_vid[i] = vid;
        }
    }

    /* ---- Step (h): Recover all constraint edges ---- */

    if (cfg->verbosity >= 2)
        fprintf(stderr, "[meshgen] Recovering constraint edges...\n");

    /* Boundary polygon edges (closed ring, discretized) */
    for (i = 0; i < num_boundary_vids; i++) {
        int next = (i + 1) % num_boundary_vids;
        int rc = dt_recover_constraint(tri, boundary_vids[i],
                                        boundary_vids[next]);
        if (rc != 0) {
            if (cfg->verbosity >= 1)
                fprintf(stderr,
                    "[meshgen] Warning: Failed to recover boundary edge "
                    "%d -> %d (vids %d -> %d)\n",
                    i, next, boundary_vids[i], boundary_vids[next]);
            /* Non-fatal: continue with best effort */
        }
    }

    /* Breakline edges */
    offset = 0;
    for (i = 0; i < cfg->num_breaklines; i++) {
        int bsize = cfg->breakline_sizes[i];
        for (j = 0; j < bsize - 1; j++) {
            int rc = dt_recover_constraint(tri,
                bl_vid[offset + j], bl_vid[offset + j + 1]);
            if (rc != 0 && cfg->verbosity >= 1) {
                fprintf(stderr,
                    "[meshgen] Warning: Failed to recover breakline edge "
                    "bl=%d seg=%d\n", i, j);
            }
        }
        offset += bsize;
    }

    /* Hole polygon edges (each hole is a closed ring) */
    offset = 0;
    for (i = 0; i < cfg->num_holes; i++) {
        int hsize = cfg->hole_sizes[i];
        for (j = 0; j < hsize; j++) {
            int next = (j + 1) % hsize;
            int rc = dt_recover_constraint(tri,
                hole_vid[offset + j], hole_vid[offset + next]);
            if (rc != 0 && cfg->verbosity >= 1) {
                fprintf(stderr,
                    "[meshgen] Warning: Failed to recover hole edge "
                    "hole=%d seg=%d\n", i, j);
            }
        }
        offset += hsize;
    }

    /* ---- Post-CDT constraint audit: verify and retry failed recoveries ---- */
    {
        int audit_ok = 0, audit_retry = 0, audit_fail = 0;
        for (i = 0; i < num_boundary_vids; i++) {
            int next = (i + 1) % num_boundary_vids;
            int va = boundary_vids[i], vb = boundary_vids[next];
            int found_tri, found_edge;

            if (dt_find_edge(tri, va, vb, &found_tri, &found_edge)) {
                /* Edge exists — ensure it's marked constrained */
                if (!tri->tri_constrained[found_tri * 3 + found_edge]) {
                    dt_mark_constrained(tri, found_tri, found_edge);
                    audit_retry++;
                } else {
                    audit_ok++;
                }
            } else {
                /* Edge missing — retry recovery */
                int rc = dt_recover_constraint(tri, va, vb);
                if (rc == 0) {
                    audit_retry++;
                } else {
                    audit_fail++;
                    if (cfg->verbosity >= 1)
                        fprintf(stderr,
                            "[meshgen] Constraint audit: boundary edge "
                            "%d -> %d (vids %d -> %d) unrecoverable\n",
                            i, next, va, vb);
                }
            }
        }
        if (cfg->verbosity >= 2)
            fprintf(stderr,
                "[meshgen] Constraint audit: %d ok, %d fixed, %d failed\n",
                audit_ok, audit_retry, audit_fail);
    }

    /* ---- Step (i): Remove exterior + hole triangles ---- */

    if (cfg->verbosity >= 2)
        fprintf(stderr, "[meshgen] Removing exterior and hole triangles...\n");

    /*
     * dt_remove_exterior handles:
     *   1. Flood fill from super-triangle vertices to mark exterior triangles
     *   2. Flood fill from hole seed points to mark hole interiors
     *   3. Delete all marked triangles
     *
     * Hole seed points: centroid of each hole polygon.
     */
    {
        double *hole_seeds_x = NULL, *hole_seeds_y = NULL;
        if (cfg->num_holes > 0) {
            hole_seeds_x = (double *)malloc(
                (size_t)cfg->num_holes * sizeof(double));
            hole_seeds_y = (double *)malloc(
                (size_t)cfg->num_holes * sizeof(double));
            if (!hole_seeds_x || !hole_seeds_y) {
                free(hole_seeds_x); free(hole_seeds_y);
                free(poly_vid); free(boundary_vids); free(bl_vid);
                free(bl_work_x); free(bl_work_y);
                free(hole_vid); free(hole_work_x); free(hole_work_y);
                err = MESHGEN_DT_ERR_ALLOC; goto cleanup;
            }

            int ho = 0;
            for (i = 0; i < cfg->num_holes; i++) {
                int hsize = cfg->hole_sizes[i];
                double sx = 0.0, sy = 0.0;
                for (j = 0; j < hsize; j++) {
                    sx += hole_work_x[ho + j];
                    sy += hole_work_y[ho + j];
                }
                hole_seeds_x[i] = sx / hsize;
                hole_seeds_y[i] = sy / hsize;
                ho += hsize;
            }
        }

        int rc = dt_remove_exterior(tri,
            cfg->num_holes > 0 ? hole_seeds_x : NULL,
            cfg->num_holes > 0 ? hole_seeds_y : NULL,
            cfg->num_holes);
        free(hole_seeds_x);
        free(hole_seeds_y);
        if (rc != 0) {
            if (cfg->verbosity >= 1)
                fprintf(stderr,
                    "[meshgen] Warning: Exterior removal returned %d\n", rc);
        }
    }

    /* Free working arrays no longer needed */
    free(poly_vid);       poly_vid = NULL;
    free(boundary_vids);  boundary_vids = NULL;
    free(bl_vid);     bl_vid = NULL;
    free(bl_work_x);  bl_work_x = NULL;
    free(bl_work_y);  bl_work_y = NULL;
    free(hole_vid);   hole_vid = NULL;
    free(hole_work_x); hole_work_x = NULL;
    free(hole_work_y); hole_work_y = NULL;

    if (cfg->verbosity >= 2) {
        /* Count live triangles */
        int live = 0;
        for (i = 0; i < tri->num_tris; i++)
            if (tri->tri_alive[i]) live++;
        fprintf(stderr,
            "[meshgen] After CDT: %d vertices, %d live triangles\n",
            tri->num_verts, live);
    }

    /* ---- Step (i-bis): Seed interior points ---- */

    seed_interior_points(tri, cfg, work_px, work_py,
                         cfg->num_polygon_pts, shift_x, shift_y);

    /* ---- Step (j): Ruppert's refinement ---- */

    if (cfg->verbosity >= 2)
        fprintf(stderr, "[meshgen] Running Ruppert's refinement...\n");

    {
        double alpha_min_rad = cfg->min_angle * M_PI / 180.0;
        double sin_a = sin(alpha_min_rad);
        double B_sq = 1.0 / (4.0 * sin_a * sin_a);
        int steiner_count = 0, seg_split_count = 0;

        int rc = ruppert_refine(tri, cfg, alpha_min_rad, B_sq,
                                work_px, work_py, cfg->num_polygon_pts,
                                poly_bb_xmin, poly_bb_ymin,
                                poly_bb_xmax, poly_bb_ymax,
                                &steiner_count, &seg_split_count);
        if (rc == MESHGEN_DT_ERR_QUALITY && cfg->verbosity >= 1) {
            fprintf(stderr,
                "[meshgen] Warning: Refinement did not fully converge "
                "(%d Steiner points, %d segment splits)\n",
                steiner_count, seg_split_count);
            /* Non-fatal: return best-effort mesh */
        } else if (rc != MESHGEN_DT_OK && rc != MESHGEN_DT_ERR_QUALITY) {
            err = rc; goto cleanup;
        }

        if (cfg->verbosity >= 2) {
            fprintf(stderr,
                "[meshgen] Refinement: %d Steiner points, "
                "%d segment splits\n", steiner_count, seg_split_count);
        }
    }

    /* ---- Laplacian smoothing post-pass ---- */

    if (cfg->verbosity >= 2)
        fprintf(stderr, "[meshgen] Running Laplacian smoothing (5 iterations, omega=0.3)...\n");

    laplacian_smooth(tri, 5, 0.3);

    /* ---- PIP safety pass (debug validation only at verbosity >= 2) ---- */
    /* The topology-based dt_remove_exterior (Step 2b) should handle all
     * exterior triangles correctly.  This pass is kept as a validation:
     * if it removes any triangles, that indicates a topology bug upstream
     * and should be investigated.
     *
     * At verbosity < 2 this pass is skipped entirely (zero cost).
     * At verbosity >= 2 it runs as an assertion: finding zero removals
     * confirms the topology pass worked; any removals generate a warning. */
    if (cfg->verbosity >= 2) {
        int pip_removed = 0;
        double edge_tol = tri->merge_tol * 10.0;
        if (edge_tol < 1e-8) edge_tol = 1e-8;
        double edge_tol_sq = edge_tol * edge_tol;

        for (i = 0; i < tri->num_tris; i++) {
            if (!tri->tri_alive[i]) continue;

            int v0 = tri->tri_verts[i * 3 + 0];
            int v1 = tri->tri_verts[i * 3 + 1];
            int v2 = tri->tri_verts[i * 3 + 2];

            /* Test 1: centroid outside → remove */
            double cx = (tri->vx[v0] + tri->vx[v1] + tri->vx[v2]) / 3.0;
            double cy = (tri->vy[v0] + tri->vy[v1] + tri->vy[v2]) / 3.0;

            if (!point_in_polygon_bb(cx, cy, work_px, work_py,
                                     cfg->num_polygon_pts,
                                     poly_bb_xmin, poly_bb_ymin,
                                     poly_bb_xmax, poly_bb_ymax)) {
                for (int k = 0; k < 3; k++) {
                    int nb = tri->tri_adj[i * 3 + k];
                    if (nb >= 0 && nb < tri->num_tris && tri->tri_alive[nb]) {
                        for (int nk = 0; nk < 3; nk++) {
                            if (tri->tri_adj[nb * 3 + nk] == i)
                                tri->tri_adj[nb * 3 + nk] = -1;
                        }
                    }
                }
                dt_delete_tri(tri, i);
                pip_removed++;
                continue;
            }

            /* Test 2: any vertex clearly outside → remove */
            int verts[3] = { v0, v1, v2 };
            int clearly_outside = 0;
            for (int vi = 0; vi < 3; vi++) {
                double vx = tri->vx[verts[vi]];
                double vy = tri->vy[verts[vi]];

                if (point_in_polygon_bb(vx, vy, work_px, work_py,
                                        cfg->num_polygon_pts,
                                        poly_bb_xmin, poly_bb_ymin,
                                        poly_bb_xmax, poly_bb_ymax))
                    continue;

                int near_edge = 0;
                int np = cfg->num_polygon_pts;
                for (int ei = 0, ej = np - 1; ei < np; ej = ei++) {
                    double ex = work_px[ei] - work_px[ej];
                    double ey = work_py[ei] - work_py[ej];
                    double len_sq = ex * ex + ey * ey;
                    if (len_sq < 1e-30) continue;
                    double t_param = ((vx - work_px[ej]) * ex +
                                     (vy - work_py[ej]) * ey) / len_sq;
                    if (t_param < 0.0) t_param = 0.0;
                    if (t_param > 1.0) t_param = 1.0;
                    double dx = vx - (work_px[ej] + t_param * ex);
                    double dy = vy - (work_py[ej] + t_param * ey);
                    if (dx * dx + dy * dy < edge_tol_sq) {
                        near_edge = 1;
                        break;
                    }
                }
                if (!near_edge) { clearly_outside = 1; break; }
            }

            if (clearly_outside) {
                for (int k = 0; k < 3; k++) {
                    int nb = tri->tri_adj[i * 3 + k];
                    if (nb >= 0 && nb < tri->num_tris && tri->tri_alive[nb]) {
                        for (int nk = 0; nk < 3; nk++) {
                            if (tri->tri_adj[nb * 3 + nk] == i)
                                tri->tri_adj[nb * 3 + nk] = -1;
                        }
                    }
                }
                dt_delete_tri(tri, i);
                pip_removed++;
            }
        }

        if (pip_removed == 0) {
            fprintf(stderr,
                "[meshgen] PIP safety pass (debug): 0 exterior triangles "
                "remaining — topology pass correct.\n");
        } else {
            fprintf(stderr,
                "[meshgen] PIP safety pass (debug): WARNING — removed %d "
                "triangles missed by topology pass. Investigate dt_remove_exterior.\n",
                pip_removed);
        }
    }

    /* ---- Diagnostic: count constrained boundary edges in triangulation ---- */
    if (cfg->verbosity >= 2) {
        int n_constrained = 0, n_boundary_adj = 0, n_constrained_boundary = 0;
        for (i = 0; i < tri->num_tris; i++) {
            if (!tri->tri_alive[i]) continue;
            for (int k = 0; k < 3; k++) {
                if (tri->tri_constrained[i * 3 + k]) n_constrained++;
                if (tri->tri_adj[i * 3 + k] < 0) n_boundary_adj++;
                if (tri->tri_constrained[i * 3 + k] && tri->tri_adj[i * 3 + k] < 0)
                    n_constrained_boundary++;
            }
        }
        fprintf(stderr,
            "[meshgen] Triangulation edges: constrained=%d, adj=-1=%d, "
            "constrained+adj=-1=%d\n",
            n_constrained, n_boundary_adj, n_constrained_boundary);
    }

    /* ---- Step (k): Convert to Mesh2D ---- */

    if (cfg->verbosity >= 2)
        fprintf(stderr, "[meshgen] Converting to Mesh2D...\n");

    /* ---- Write MSH from FP64 triangulation (before FP32 conversion) ---- */

    if (msh_path) {
        int wrc = write_msh2_fp64(tri, shift_x, shift_y, msh_path);
        if (wrc != 0 && cfg->verbosity >= 1) {
            fprintf(stderr, "[meshgen] Warning: Failed to write MSH file: %s\n",
                    msh_path);
        } else if (wrc == 0 && cfg->verbosity >= 2) {
            fprintf(stderr, "[meshgen] Wrote MSH 2.2 debug file: %s\n",
                    msh_path);
        }
    }

    err = convert_to_mesh2d(tri, cfg, shift_x, shift_y, out_mesh);
    if (err != MESHGEN_DT_OK) goto cleanup;

    /* ---- Step (m): Quality report ---- */

    if (cfg->verbosity >= 1 && *out_mesh)
        print_quality_report(*out_mesh, cfg);

cleanup:
    dt_destroy(tri); tri = NULL;
    free(work_px);
    free(work_py);
    free(all_x);
    free(all_y);
    return err;
}

int meshgen_dt_generate(const MeshGenDelaunayConfig *cfg, Mesh2D **out_mesh)
{
    return meshgen_dt_generate_internal(cfg, out_mesh, NULL);
}

int meshgen_dt_generate_with_msh(const MeshGenDelaunayConfig *cfg,
                                  Mesh2D **out_mesh,
                                  const char *msh_path)
{
    return meshgen_dt_generate_internal(cfg, out_mesh, msh_path);
}


/* ========================================================================= */
/* Input validation                                                          */
/* ========================================================================= */

static int validate_polygon(const double *px, const double *py, int n)
{
    if (!px || !py) return MESHGEN_DT_ERR_NULL_PTR;
    if (n < 3) return MESHGEN_DT_ERR_POLYGON;

    /* Check for zero-area polygon (all collinear) */
    double area = signed_polygon_area(px, py, n);
    if (fabs(area) < 1e-30) return MESHGEN_DT_ERR_POLYGON;

    /* Check for self-intersection (O(n^2) for boundary, acceptable) */
    if (polygon_self_intersects(px, py, n))
        return MESHGEN_DT_ERR_POLYGON;

    return MESHGEN_DT_OK;
}

static int validate_holes(const MeshGenDelaunayConfig *cfg)
{
    if (cfg->num_holes <= 0) return MESHGEN_DT_OK;

    if (!cfg->hole_x || !cfg->hole_y || !cfg->hole_sizes)
        return MESHGEN_DT_ERR_NULL_PTR;

    int offset = 0;
    for (int i = 0; i < cfg->num_holes; i++) {
        int hsize = cfg->hole_sizes[i];
        if (hsize < 3) return MESHGEN_DT_ERR_HOLE;

        double area = signed_polygon_area(cfg->hole_x + offset,
                                           cfg->hole_y + offset, hsize);
        if (fabs(area) < 1e-30) return MESHGEN_DT_ERR_HOLE;

        offset += hsize;
    }

    return MESHGEN_DT_OK;
}

static int validate_params(const MeshGenDelaunayConfig *cfg)
{
    if (!cfg->polygon_x || !cfg->polygon_y || cfg->num_polygon_pts < 3)
        return MESHGEN_DT_ERR_POLYGON;

    if (cfg->area_min <= 0.0 || cfg->area_max <= 0.0)
        return MESHGEN_DT_ERR_PARAMS;
    if (cfg->area_min > cfg->area_max)
        return MESHGEN_DT_ERR_PARAMS;
    if (cfg->min_angle < 1.0 || cfg->min_angle > 34.0)
        return MESHGEN_DT_ERR_PARAMS;

    /* Breakline validation */
    if (cfg->num_breaklines > 0) {
        if (!cfg->breakline_x || !cfg->breakline_y || !cfg->breakline_sizes)
            return MESHGEN_DT_ERR_BREAKLINE;
        for (int i = 0; i < cfg->num_breaklines; i++) {
            if (cfg->breakline_sizes[i] < 2)
                return MESHGEN_DT_ERR_BREAKLINE;
        }
    }

    return MESHGEN_DT_OK;
}

/**
 * Signed area of a polygon via the shoelace formula.
 * Positive = CCW, Negative = CW.
 */
static double signed_polygon_area(const double *px, const double *py, int n)
{
    double area2 = 0.0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        area2 += px[i] * py[j] - px[j] * py[i];
    }
    return 0.5 * area2;
}

static void reverse_polygon(double *px, double *py, int n)
{
    for (int i = 0, j = n - 1; i < j; i++, j--) {
        double tx = px[i]; px[i] = px[j]; px[j] = tx;
        double ty = py[i]; py[i] = py[j]; py[j] = ty;
    }
}

/**
 * O(n^2) self-intersection test for a closed polygon ring.
 * Two non-adjacent edges (a,b) and (c,d) intersect if orient2d gives
 * opposite signs for both pairs.
 */
static int polygon_self_intersects(const double *px, const double *py, int n)
{
    for (int i = 0; i < n; i++) {
        int i2 = (i + 1) % n;
        double a[2] = { px[i], py[i] };
        double b[2] = { px[i2], py[i2] };

        for (int j = i + 2; j < n; j++) {
            /* Skip adjacent edges */
            if (i == 0 && j == n - 1) continue;

            int j2 = (j + 1) % n;
            double c[2] = { px[j], py[j] };
            double d[2] = { px[j2], py[j2] };

            double o1 = orient2d(a, b, c);
            double o2 = orient2d(a, b, d);
            double o3 = orient2d(c, d, a);
            double o4 = orient2d(c, d, b);

            /* Proper intersection: opposite signs on both pairs */
            if (((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) &&
                ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))) {
                return 1;
            }
        }
    }
    return 0;
}

/**
 * Ray-casting point-in-polygon test.
 *
 * Returns 1 if (px, py) is strictly inside or on the boundary of the
 * closed polygon defined by poly_x[0..n-1], poly_y[0..n-1].
 * Returns 0 if outside.
 *
 * Uses the standard even-odd crossing-number algorithm.
 *
 * bbox_xmin/ymin/xmax/ymax: precomputed polygon bounding box for early-exit.
 * Pass DBL_MAX for bbox_xmin to skip the bbox check.
 */
static int point_in_polygon(double px, double py,
                             const double *poly_x, const double *poly_y,
                             int n)
{
    int inside = 0;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        double xi = poly_x[i], yi = poly_y[i];
        double xj = poly_x[j], yj = poly_y[j];

        /* Does the edge (i,j) straddle the horizontal ray from (px,py)? */
        if (((yi > py) != (yj > py)) &&
            (px < (xj - xi) * (py - yi) / (yj - yi) + xi)) {
            inside = !inside;
        }
    }
    return inside;
}

/**
 * Faster PIP with precomputed bounding-box early exit.
 * Returns 0 immediately if (px,py) is outside [xmin,xmax] x [ymin,ymax].
 */
static int point_in_polygon_bb(double px, double py,
                                const double *poly_x, const double *poly_y,
                                int n,
                                double bb_xmin, double bb_ymin,
                                double bb_xmax, double bb_ymax)
{
    if (px < bb_xmin || px > bb_xmax || py < bb_ymin || py > bb_ymax)
        return 0;
    return point_in_polygon(px, py, poly_x, poly_y, n);
}


/* ========================================================================= */
/* Coordinate shifting                                                       */
/* ========================================================================= */

static void compute_bbox(const double *px, const double *py, int n,
                          double *xmin, double *ymin,
                          double *xmax, double *ymax)
{
    *xmin = *xmax = px[0];
    *ymin = *ymax = py[0];
    for (int i = 1; i < n; i++) {
        if (px[i] < *xmin) *xmin = px[i];
        if (px[i] > *xmax) *xmax = px[i];
        if (py[i] < *ymin) *ymin = py[i];
        if (py[i] > *ymax) *ymax = py[i];
    }
}

static void shift_coords(double *px, double *py, int n,
                          double cx, double cy)
{
    for (int i = 0; i < n; i++) {
        px[i] -= cx;
        py[i] -= cy;
    }
}

static void unshift_coords(double *px, double *py, int n,
                            double cx, double cy)
{
    for (int i = 0; i < n; i++) {
        px[i] += cx;
        py[i] += cy;
    }
}


/* ========================================================================= */
/* Size field bilinear interpolation                                         */
/* ========================================================================= */

/**
 * Bilinear interpolation query on the size field grid.
 * Returns the interpolated target edge length at world coordinates (x, y).
 * Points outside the grid extent are clamped to the nearest edge cell.
 *
 * The grid is row-major, with origin at the top-left pixel center.
 * Y decreases downward in the grid (geographic convention).
 */
static float sizefield_sample_internal(const MeshSizeField *sf,
                                        double x, double y)
{
    if (!sf || !sf->data || sf->width <= 0 || sf->height <= 0)
        return 1.0f; /* Fallback: return 1m target edge length */

    /* Convert world coordinates to fractional grid coordinates */
    double col_f = (x - sf->origin_x) / sf->pixel_size_x;
    double row_f = (sf->origin_y - y) / sf->pixel_size_y;

    /* Clamp to grid bounds */
    if (col_f < 0.0) col_f = 0.0;
    if (row_f < 0.0) row_f = 0.0;
    if (col_f > (double)(sf->width  - 1)) col_f = (double)(sf->width  - 1);
    if (row_f > (double)(sf->height - 1)) row_f = (double)(sf->height - 1);

    /* Four surrounding cells */
    int c0 = (int)col_f;
    int r0 = (int)row_f;
    int c1 = c0 + 1;
    int r1 = r0 + 1;
    if (c1 >= sf->width)  c1 = sf->width  - 1;
    if (r1 >= sf->height) r1 = sf->height - 1;

    /* Fractional offsets */
    float fx = (float)(col_f - c0);
    float fy = (float)(row_f - r0);

    /* Bilinear blend */
    float v00 = sf->data[r0 * sf->width + c0];
    float v10 = sf->data[r0 * sf->width + c1];
    float v01 = sf->data[r1 * sf->width + c0];
    float v11 = sf->data[r1 * sf->width + c1];

    float result = v00 * (1.0f - fx) * (1.0f - fy)
                 + v10 *         fx  * (1.0f - fy)
                 + v01 * (1.0f - fx) *         fy
                 + v11 *         fx  *         fy;

    /* Safety: ensure positive value */
    if (result <= 0.0f) result = 1.0f;

    return result;
}


/* ========================================================================= */
/* Geometry helpers                                                          */
/* ========================================================================= */

/**
 * Numerically stable circumcenter computation.
 * Translates to local origin at vertex A to reduce cancellation.
 * Sets *radius to circumradius if non-NULL.
 * On degenerate triangle, sets *ccx = NAN and *radius = INFINITY.
 */
static void circumcenter_of(double ax, double ay, double bx, double by,
                              double cx, double cy,
                              double *ccx, double *ccy, double *radius)
{
    double dx1 = bx - ax, dy1 = by - ay;
    double dx2 = cx - ax, dy2 = cy - ay;
    double D = 2.0 * (dx1 * dy2 - dx2 * dy1);

    if (fabs(D) < 1e-30) {
        /* Degenerate (collinear) triangle */
        if (ccx) *ccx = ax;  /* Fallback to vertex A */
        if (ccy) *ccy = ay;
        if (radius) *radius = 1e30;
        return;
    }

    double d1sq = dx1 * dx1 + dy1 * dy1;
    double d2sq = dx2 * dx2 + dy2 * dy2;

    double ux = (dy2 * d1sq - dy1 * d2sq) / D;
    double uy = (dx1 * d2sq - dx2 * d1sq) / D;

    if (ccx) *ccx = ax + ux;
    if (ccy) *ccy = ay + uy;
    if (radius) *radius = sqrt(ux * ux + uy * uy);
}

/**
 * Off-center computation (Ungor 2004).
 *
 * Given triangle (a,b,c) where (a,b) is the shortest edge and c is the
 * opposite vertex, compute the off-center on the perpendicular bisector
 * of (a,b) at distance d_target = half_ab / tan(alpha_min) from the
 * midpoint. Falls back to circumcenter if off-center is farther.
 */
static void off_center_of(double ax, double ay, double bx, double by,
                            double cx, double cy, double alpha_min_rad,
                            double *ocx, double *ocy)
{
    /* Midpoint of shortest edge AB */
    double mx = 0.5 * (ax + bx);
    double my = 0.5 * (ay + by);

    /* AB vector and half-length */
    double abx = bx - ax;
    double aby = by - ay;
    double ab_len = sqrt(abx * abx + aby * aby);
    double half_ab = 0.5 * ab_len;

    if (ab_len < 1e-30) {
        /* Degenerate edge — fall back to circumcenter */
        circumcenter_of(ax, ay, bx, by, cx, cy, ocx, ocy, NULL);
        return;
    }

    /* Perpendicular direction (normalized) */
    double nx = -aby / ab_len;
    double ny =  abx / ab_len;

    /* Target distance from midpoint along perpendicular */
    double tan_a = tan(alpha_min_rad);
    if (fabs(tan_a) < 1e-30) {
        circumcenter_of(ax, ay, bx, by, cx, cy, ocx, ocy, NULL);
        return;
    }
    double d_target = half_ab / tan_a;

    /* Determine which side of AB vertex C is on */
    double cross = abx * (cy - ay) - aby * (cx - ax);
    double sign = (cross > 0.0) ? 1.0 : -1.0;

    /* Off-center candidate */
    double cand_x = mx + sign * d_target * nx;
    double cand_y = my + sign * d_target * ny;

    /* Compare with circumcenter distance */
    double cc_x, cc_y;
    circumcenter_of(ax, ay, bx, by, cx, cy, &cc_x, &cc_y, NULL);

    double dcc_x = cc_x - mx, dcc_y = cc_y - my;
    double d_cc_sq = dcc_x * dcc_x + dcc_y * dcc_y;
    double d_target_sq = d_target * d_target;

    if (d_target_sq >= d_cc_sq) {
        /* Off-center is farther than circumcenter — use circumcenter */
        *ocx = cc_x;
        *ocy = cc_y;
    } else {
        *ocx = cand_x;
        *ocy = cand_y;
    }
}

/**
 * Twice the signed area of triangle (a,b,c). Positive if CCW.
 */
static double triangle_area2(double ax, double ay, double bx, double by,
                              double cx, double cy)
{
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
}

/**
 * Encroachment test: does point P lie inside the diametral circle of
 * segment AB? Equivalent to: angle APB >= 90 degrees.
 *
 * Returns 1 if encroaches, 0 otherwise.
 */
static int point_encroaches_segment(double px, double py,
                                     double ax, double ay,
                                     double bx, double by)
{
    double dax = px - ax;
    double day = py - ay;
    double dbx = px - bx;
    double dby = py - by;
    return (dax * dbx + day * dby) <= 0.0;
}


/* ========================================================================= */
/* Priority queue (binary max-heap by ratio)                                 */
/* ========================================================================= */

static int pq_create(PriorityQueue *pq, int initial_cap)
{
    if (initial_cap < 64) initial_cap = 64;
    pq->entries = (PQEntry *)malloc((size_t)initial_cap * sizeof(PQEntry));
    if (!pq->entries) return -1;
    pq->count = 0;
    pq->capacity = initial_cap;
    return 0;
}

static void pq_destroy(PriorityQueue *pq)
{
    free(pq->entries);
    pq->entries = NULL;
    pq->count = pq->capacity = 0;
}

static int pq_push(PriorityQueue *pq, PQEntry entry)
{
    if (pq->count >= pq->capacity) {
        int new_cap = pq->capacity + pq->capacity / 2;
        if (new_cap < pq->capacity + 64) new_cap = pq->capacity + 64;
        PQEntry *tmp = (PQEntry *)realloc(pq->entries,
                                           (size_t)new_cap * sizeof(PQEntry));
        if (!tmp) return -1;
        pq->entries = tmp;
        pq->capacity = new_cap;
    }

    /* Insert at end and sift up */
    int i = pq->count++;
    pq->entries[i] = entry;

    while (i > 0) {
        int parent = (i - 1) / 2;
        if (pq->entries[i].priority > pq->entries[parent].priority) {
            PQEntry swap = pq->entries[i];
            pq->entries[i] = pq->entries[parent];
            pq->entries[parent] = swap;
            i = parent;
        } else {
            break;
        }
    }
    return 0;
}

static int pq_pop(PriorityQueue *pq, PQEntry *out)
{
    if (pq->count <= 0) return -1;

    *out = pq->entries[0];
    pq->count--;
    if (pq->count > 0) {
        pq->entries[0] = pq->entries[pq->count];

        /* Sift down */
        int i = 0;
        for (;;) {
            int left  = 2 * i + 1;
            int right = 2 * i + 2;
            int largest = i;

            if (left < pq->count &&
                pq->entries[left].priority > pq->entries[largest].priority)
                largest = left;
            if (right < pq->count &&
                pq->entries[right].priority > pq->entries[largest].priority)
                largest = right;
            if (largest == i) break;

            PQEntry swap = pq->entries[i];
            pq->entries[i] = pq->entries[largest];
            pq->entries[largest] = swap;
            i = largest;
        }
    }
    return 0;
}

static int pq_empty(const PriorityQueue *pq)
{
    return pq->count <= 0;
}


/* ========================================================================= */
/* Segment list for tracking constrained segments during refinement          */
/* ========================================================================= */

/* ========================================================================= */
/* Interior point seeding                                                    */
/* ========================================================================= */

/**
 * Seed interior with size-field-guided points before Ruppert's refinement.
 *
 * Walks a grid at h_max spacing, inserts points inside the polygon that
 * are not too close to existing vertices.  This gives Ruppert's a much
 * better starting triangulation -- roughly h_max-sized triangles instead
 * of a few enormous ones spanning the domain.
 */
/* ========================================================================= */
/* Boundary discretization with size-field-guided spacing                    */
/* ========================================================================= */

/**
 * Discretize boundary edges with size-field-guided spacing.
 *
 * Walks each polygon edge and inserts intermediate vertices at the local
 * size field spacing.  Returns a flat array of all boundary vertex IDs
 * (corners + intermediate points) in order around the polygon.
 *
 * This replaces both "uniform pre-subdivision" (creates dense bands) and
 * "corners only" (causes cascading encroachment in Ruppert's).
 */
static int discretize_boundary_edges(
    Triangulation *tri,
    const int *corner_vids,
    const double *poly_x, const double *poly_y,
    int num_corners,
    const MeshSizeField *sf,
    double shift_x, double shift_y,
    double h_max,
    int **out_all_vids, int *out_count,
    int verbosity)
{
    int i;
    *out_all_vids = NULL;
    *out_count = 0;

    /* If no size field, just copy corners and return */
    if (!sf) {
        int *vids = (int *)malloc((size_t)num_corners * sizeof(int));
        if (!vids) return -1;
        memcpy(vids, corner_vids, (size_t)num_corners * sizeof(int));
        *out_all_vids = vids;
        *out_count = num_corners;
        return 0;
    }

    /* Estimate total boundary vertices needed.
     * For each edge, count ~edge_len / h_mid intermediate points. */
    int est_total = num_corners;
    for (i = 0; i < num_corners; i++) {
        int next = (i + 1) % num_corners;
        double dx = poly_x[next] - poly_x[i];
        double dy = poly_y[next] - poly_y[i];
        double edge_len = sqrt(dx * dx + dy * dy);

        /* Sample size field at edge midpoint */
        double mx = 0.5 * (poly_x[i] + poly_x[next]) + shift_x;
        double my = 0.5 * (poly_y[i] + poly_y[next]) + shift_y;
        float h_mid = sizefield_sample_internal(sf, mx, my);
        if (h_mid <= 0.0f) h_mid = (float)h_max;

        int n_segs = (int)(edge_len / (double)h_mid);
        est_total += n_segs; /* n_segs intermediate points (approx) */
    }

    /* Allocate with generous margin */
    int capacity = est_total * 2 + 16;
    int *vids = (int *)malloc((size_t)capacity * sizeof(int));
    if (!vids) return -1;

    int count = 0;

    for (i = 0; i < num_corners; i++) {
        int next = (i + 1) % num_corners;

        /* Add the corner vertex */
        if (count >= capacity) {
            capacity *= 2;
            int *tmp = (int *)realloc(vids, (size_t)capacity * sizeof(int));
            if (!tmp) { free(vids); return -1; }
            vids = tmp;
        }
        vids[count++] = corner_vids[i];

        /* Compute edge direction and length */
        double ex = poly_x[next] - poly_x[i];
        double ey = poly_y[next] - poly_y[i];
        double edge_len = sqrt(ex * ex + ey * ey);
        if (edge_len < 1e-12) continue; /* degenerate edge */

        /* Unit direction */
        double ux = ex / edge_len;
        double uy = ey / edge_len;

        /* Walk along edge inserting intermediate vertices.
         * Iteration cap prevents runaway loops from tiny size field values. */
        int max_iters = 10 * (int)(edge_len / h_max) + 100;
        int iters = 0;
        double walked = 0.0;
        while (iters < max_iters) {
            iters++;

            /* Query size field at current position */
            double cur_x = poly_x[i] + walked * ux;
            double cur_y = poly_y[i] + walked * uy;
            float h_local = sizefield_sample_internal(sf,
                cur_x + shift_x, cur_y + shift_y);
            if (h_local <= 0.0f) h_local = (float)h_max;

            /* Advance by local h */
            double step = (double)h_local;
            walked += step;

            /* Remaining distance to end corner */
            double remaining = edge_len - walked;
            if (remaining < 0.3 * step) break; /* too close to end */

            /* Insert intermediate vertex */
            double nx = poly_x[i] + walked * ux;
            double ny = poly_y[i] + walked * uy;

            int vid = dt_insert_vertex(tri, nx, ny);
            if (vid == DT_ERR_ALLOC) {
                free(vids); return -1; /* out of memory — abort */
            }
            if (vid < 0) continue; /* other errors: skip */

            /* Skip duplicate: coincident with previous entry or next corner */
            if (count > 0 && vid == vids[count - 1]) continue;
            if (vid == corner_vids[next]) continue;

            /* Grow array if needed */
            if (count >= capacity) {
                capacity *= 2;
                int *tmp = (int *)realloc(vids,
                    (size_t)capacity * sizeof(int));
                if (!tmp) { free(vids); return -1; }
                vids = tmp;
            }
            vids[count++] = vid;
        }
    }

    if (verbosity >= 2)
        fprintf(stderr,
            "[meshgen] Boundary discretization: %d corners -> %d vertices "
            "(%d intermediate)\n",
            num_corners, count, count - num_corners);

    *out_all_vids = vids;
    *out_count = count;
    return 0;
}


static int seed_interior_points(Triangulation *tri,
                                 const MeshGenDelaunayConfig *cfg,
                                 const double *poly_x, const double *poly_y,
                                 int num_poly,
                                 double shift_x, double shift_y)
{
    /* Target edge length from area_max: edge = sqrt(4 * area / sqrt(3)) */
    double h_max = sqrt(4.0 * cfg->area_max / sqrt(3.0));

    /* Bounding box of polygon (in shifted coords) */
    double bx0 = poly_x[0], by0 = poly_y[0];
    double bx1 = poly_x[0], by1 = poly_y[0];
    int i;
    for (i = 1; i < num_poly; i++) {
        if (poly_x[i] < bx0) bx0 = poly_x[i];
        if (poly_x[i] > bx1) bx1 = poly_x[i];
        if (poly_y[i] < by0) by0 = poly_y[i];
        if (poly_y[i] > by1) by1 = poly_y[i];
    }

    /* Grid spacing: use h_max for the scan grid.
     * Row spacing uses sqrt(3)/2 factor for equilateral hex pattern. */
    double spacing = h_max;
    double row_spacing = spacing * 0.86602540378443864676; /* sqrt(3)/2 */
    int nx = (int)ceil((bx1 - bx0) / spacing) + 2; /* +2 for offset rows */
    int ny = (int)ceil((by1 - by0) / row_spacing) + 1;

    int seeded = 0;
    int iy, ix;
    for (iy = 0; iy < ny; iy++) {
        for (ix = 0; ix < nx; ix++) {
            double x = bx0 + ix * spacing + (iy % 2) * (spacing * 0.5);
            double y = by0 + iy * row_spacing;

            /* Point-in-polygon check */
            if (!point_in_polygon(x, y, poly_x, poly_y, num_poly))
                continue;

            /* Query size field at this location (world coords), or use h_max */
            float h;
            if (cfg->size_field) {
                h = sizefield_sample_internal(cfg->size_field,
                                              x + shift_x, y + shift_y);
                if (h <= 0.0f) h = (float)h_max;
            } else {
                h = (float)h_max;
            }

            /* Minimum clearance: 0.7 * local h from any existing vertex.
             * Using 0.7 (not 0.5) to avoid creating very short edges that
             * Ruppert's would then have to fix.
             *
             * O(1) localized check: find the containing triangle, then
             * check only its vertices and immediate neighbors' vertices
             * instead of scanning all V vertices. */
            double clearance = 0.7 * (double)h;
            double clear_sq = clearance * clearance;
            int too_close = 0;

            int loc_t = dt_locate_triangle(tri, x, y, tri->last_tri, NULL);
            if (loc_t >= 0 && tri->tri_alive[loc_t]) {
                /* Check vertices of the located triangle and its neighbors */
                int checked[32];   /* small set of already-checked vertices */
                int num_checked = 0;

                /* Check the 3 vertices of loc_t */
                for (int k = 0; k < 3; k++) {
                    int v = tri->tri_verts[loc_t * 3 + k];
                    if (v < DT_NUM_SUPER) continue;
                    double ddx = x - tri->vx[v];
                    double ddy = y - tri->vy[v];
                    if (ddx * ddx + ddy * ddy < clear_sq) {
                        too_close = 1;
                        break;
                    }
                    if (num_checked < 32) checked[num_checked++] = v;
                }

                /* Check vertices of neighboring triangles */
                if (!too_close) {
                    for (int k = 0; k < 3 && !too_close; k++) {
                        int adj = tri->tri_adj[loc_t * 3 + k];
                        if (adj < 0 || !tri->tri_alive[adj]) continue;
                        for (int j = 0; j < 3; j++) {
                            int v = tri->tri_verts[adj * 3 + j];
                            if (v < DT_NUM_SUPER) continue;
                            /* Skip if already checked */
                            int dup = 0;
                            for (int c = 0; c < num_checked; c++) {
                                if (checked[c] == v) { dup = 1; break; }
                            }
                            if (dup) continue;
                            double ddx = x - tri->vx[v];
                            double ddy = y - tri->vy[v];
                            if (ddx * ddx + ddy * ddy < clear_sq) {
                                too_close = 1;
                                break;
                            }
                            if (num_checked < 32) checked[num_checked++] = v;
                        }
                    }
                }
            }
            if (too_close) continue;

            int vid = dt_insert_vertex(tri, x, y);
            if (vid >= 0) seeded++;
        }
    }

    if (cfg->verbosity >= 1 && seeded > 0)
        fprintf(stderr, "[meshgen] Seeded %d interior points (grid %.1f)\n",
                seeded, spacing);

    return seeded;
}


/* ========================================================================= */
/* Size-field-guided Steiner placement                                       */
/* ========================================================================= */

/**
 * Compute a Steiner point guided by the size field.
 *
 * For triangles much larger than the local target size, places the point
 * at distance h*sqrt(3)/2 from the longest edge midpoint (frontal-style
 * placement).  For triangles near the target size, uses the standard
 * off-center for angle quality.
 */
static void sizefield_guided_steiner(const Triangulation *tri, int t,
                                      const MeshSizeField *sf,
                                      double alpha_min_rad,
                                      double *sx, double *sy)
{
    int v0 = tri->tri_verts[t * 3 + 0];
    int v1 = tri->tri_verts[t * 3 + 1];
    int v2 = tri->tri_verts[t * 3 + 2];

    double x0 = tri->vx[v0], y0 = tri->vy[v0];
    double x1 = tri->vx[v1], y1 = tri->vy[v1];
    double x2 = tri->vx[v2], y2 = tri->vy[v2];

    /* Compute circumcenter and circumradius */
    double ccx, ccy, R;
    circumcenter_of(x0, y0, x1, y1, x2, y2, &ccx, &ccy, &R);

    /* Query size field (if available) */
    double h = 0.0;
    if (sf) {
        /* Query at centroid (stable for obtuse triangles) */
        double ctx = (x0 + x1 + x2) / 3.0;
        double cty = (y0 + y1 + y2) / 3.0;
        float hf = sizefield_sample_internal(sf,
            ctx + tri->shift_x, cty + tri->shift_y);
        if (hf > 0.0f) h = (double)hf;
    }

    /* If no size field or triangle is already near target size,
     * use standard off-center for angle quality */
    if (h <= 0.0 || R <= 1.5 * h) {
        int va, vb, vc;
        find_shortest_edge(tri, t, &va, &vb, &vc);
        off_center_of(tri->vx[va], tri->vy[va],
                      tri->vx[vb], tri->vy[vb],
                      tri->vx[vc], tri->vy[vc],
                      alpha_min_rad, sx, sy);
        return;
    }

    /* Triangle is much larger than target -- use frontal-style placement.
     * Find the longest edge and place point at h*sqrt(3)/2 from its
     * midpoint, perpendicular to the edge, toward the interior. */
    double dx01 = x1 - x0, dy01 = y1 - y0, l01 = dx01*dx01 + dy01*dy01;
    double dx12 = x2 - x1, dy12 = y2 - y1, l12 = dx12*dx12 + dy12*dy12;
    double dx20 = x0 - x2, dy20 = y0 - y2, l20 = dx20*dx20 + dy20*dy20;

    /* Identify longest edge and its opposite vertex */
    double ex, ey, elen;
    double mx, my;   /* midpoint of longest edge */
    double ox, oy;   /* opposite vertex */

    if (l01 >= l12 && l01 >= l20) {
        mx = 0.5*(x0+x1); my = 0.5*(y0+y1);
        ex = dx01; ey = dy01; elen = sqrt(l01);
        ox = x2; oy = y2;
    } else if (l12 >= l01 && l12 >= l20) {
        mx = 0.5*(x1+x2); my = 0.5*(y1+y2);
        ex = dx12; ey = dy12; elen = sqrt(l12);
        ox = x0; oy = y0;
    } else {
        mx = 0.5*(x2+x0); my = 0.5*(y2+y0);
        ex = dx20; ey = dy20; elen = sqrt(l20);
        ox = x1; oy = y1;
    }

    if (elen < 1e-30) {
        /* Degenerate -- fall back to off-center */
        int va, vb, vc;
        find_shortest_edge(tri, t, &va, &vb, &vc);
        off_center_of(tri->vx[va], tri->vy[va],
                      tri->vx[vb], tri->vy[vb],
                      tri->vx[vc], tri->vy[vc],
                      alpha_min_rad, sx, sy);
        return;
    }

    /* Perpendicular direction (two options: +90 and -90) */
    double nx = -ey / elen;
    double ny =  ex / elen;

    /* Choose direction toward the opposite vertex */
    double dot = (ox - mx) * nx + (oy - my) * ny;
    if (dot < 0.0) { nx = -nx; ny = -ny; }

    /* Small angular perturbation to break grid alignment.
     * Use a deterministic but non-repeating angle based on triangle index
     * and vertex coordinates (no random state needed). */
    {
        /* Hash-based pseudo-random angle in [-15deg, +15deg] */
        unsigned int hash = (unsigned int)(t * 2654435761u);
        double angle = ((double)(hash & 0xFFFF) / 65536.0 - 0.5) * 0.5236; /* +/-15deg in radians */
        double cos_a = cos(angle), sin_a = sin(angle);
        double nx2 = nx * cos_a - ny * sin_a;
        double ny2 = nx * sin_a + ny * cos_a;
        nx = nx2;
        ny = ny2;
    }

    /* Distance = h * sqrt(3)/2  (produces equilateral in metric space) */
    double d = h * 0.86602540378443864676; /* sqrt(3)/2 */

    *sx = mx + d * nx;
    *sy = my + d * ny;

    /* Safety: verify the point is inside the triangle (use orient2d).
     * If outside, fall back to off-center. */
    {
        double pa[2] = {x0, y0}, pb[2] = {x1, y1}, pc[2] = {x2, y2};
        double pp[2] = {*sx, *sy};
        double o1 = orient2d(pa, pb, pp);
        double o2 = orient2d(pb, pc, pp);
        double o3 = orient2d(pc, pa, pp);

        /* All same sign = inside (CCW triangle has all positive) */
        if (!((o1 >= 0 && o2 >= 0 && o3 >= 0) ||
              (o1 <= 0 && o2 <= 0 && o3 <= 0))) {
            /* Outside -- fall back to off-center */
            int va, vb, vc;
            find_shortest_edge(tri, t, &va, &vb, &vc);
            off_center_of(tri->vx[va], tri->vy[va],
                          tri->vx[vb], tri->vy[vb],
                          tri->vx[vc], tri->vy[vc],
                          alpha_min_rad, sx, sy);
        }
    }
}


/* ========================================================================= */
/* Laplacian smoothing post-pass                                             */
/* ========================================================================= */

/**
 * Laplacian smoothing on interior vertices.
 *
 * For each interior vertex (not on a constrained edge, not a super-triangle
 * vertex), move it toward the centroid of its neighbors by a relaxation
 * factor omega.  This improves triangle shape quality without changing
 * the triangulation topology.
 *
 * @param tri         Triangulation (vertices are modified in place).
 * @param iterations  Number of smoothing passes.
 * @param omega       Relaxation factor (0 = no move, 1 = move to centroid).
 */
static void laplacian_smooth(Triangulation *tri, int iterations, double omega)
{
    if (!tri || iterations <= 0 || omega <= 0.0) return;

    int iter, v;
    for (iter = 0; iter < iterations; iter++) {
        for (v = DT_NUM_SUPER; v < tri->num_verts; v++) {
            /* Find a live triangle containing this vertex */
            int start_tri = tri->vert_tri[v];
            if (start_tri < 0 || !tri->tri_alive[start_tri]) continue;

            /* Determine local index of v in start_tri */
            int local = -1;
            if (tri->tri_verts[start_tri * 3 + 0] == v) local = 0;
            else if (tri->tri_verts[start_tri * 3 + 1] == v) local = 1;
            else if (tri->tri_verts[start_tri * 3 + 2] == v) local = 2;
            if (local < 0) continue; /* vert_tri map stale */

            /* Walk the triangle fan around v to collect neighbors
             * and check for constrained edges.
             *
             * For each triangle in the fan, the vertex opposite v is
             * at local index (cur_local).  Wait — v IS at cur_local.
             * The OTHER two vertices are at (cur_local+1)%3 and
             * (cur_local+2)%3.  We collect the vertex opposite the
             * edge we just crossed (the "new" vertex in each step).
             *
             * To get all neighbors: in each triangle, the vertex
             * opposite the edge we're about to cross is the unique
             * neighbor we haven't seen yet.  We collect it via the
             * edge opposite (cur_local) — that's the edge connecting
             * the two non-v vertices.  The vertex at (cur_local+1)%3
             * is the "leading" neighbor as we walk CW. */
            int on_constraint = 0;
            double sum_x = 0.0, sum_y = 0.0;
            int n_neighbors = 0;

            int cur_tri = start_tri;
            int cur_local = local;
            int fan_count = 0;
            int max_fan = tri->num_tris; /* safety limit */

            do {
                /* Check if either edge touching v is constrained */
                int k1 = (cur_local + 1) % 3;
                int k2 = (cur_local + 2) % 3;
                if (tri->tri_constrained[cur_tri * 3 + k1] ||
                    tri->tri_constrained[cur_tri * 3 + k2]) {
                    on_constraint = 1;
                    break;
                }

                /* Collect the vertex opposite v in this triangle.
                 * In a fan around v, each triangle contributes exactly
                 * one unique neighbor: the vertex opposite the edge
                 * shared with the previous triangle.  But more simply,
                 * each triangle has two non-v vertices at k1 and k2.
                 * As we walk CW, vertex k1 is shared with the NEXT
                 * triangle, and vertex k2 is shared with the PREVIOUS.
                 * So k1 is the unique new neighbor for this triangle. */
                int nb_v = tri->tri_verts[cur_tri * 3 + k1];
                if (!dt_is_super(nb_v)) {
                    sum_x += tri->vx[nb_v];
                    sum_y += tri->vy[nb_v];
                    n_neighbors++;
                }

                /* Advance CW around v: cross edge opposite k2 */
                int adj = tri->tri_adj[cur_tri * 3 + k2];
                if (adj < 0 || !tri->tri_alive[adj]) {
                    on_constraint = 1;
                    break;
                }

                /* Find local index of v in adj */
                int adj_local = -1;
                if (tri->tri_verts[adj * 3 + 0] == v) adj_local = 0;
                else if (tri->tri_verts[adj * 3 + 1] == v) adj_local = 1;
                else if (tri->tri_verts[adj * 3 + 2] == v) adj_local = 2;
                if (adj_local < 0) break; /* topology error */

                cur_tri = adj;
                cur_local = adj_local;
                fan_count++;
            } while (cur_tri != start_tri && fan_count < max_fan);

            if (on_constraint || n_neighbors < 3) continue;

            /* Compute centroid of neighbors */
            double cx = sum_x / n_neighbors;
            double cy = sum_y / n_neighbors;

            /* Tentative new position */
            double new_x = tri->vx[v] + omega * (cx - tri->vx[v]);
            double new_y = tri->vy[v] + omega * (cy - tri->vy[v]);

            /* Safety check: verify all adjacent triangles remain
             * positive-area (CCW) after moving v.  If any triangle
             * would become degenerate or inverted, skip this vertex. */
            {
                double old_x = tri->vx[v], old_y = tri->vy[v];
                tri->vx[v] = new_x;
                tri->vy[v] = new_y;

                int valid = 1;
                int ct = start_tri;
                int cl = local;
                int f2 = 1;
                for (;;) {
                    /* Check triangle area is positive */
                    int v0 = tri->tri_verts[ct * 3 + 0];
                    int v1 = tri->tri_verts[ct * 3 + 1];
                    int v2 = tri->tri_verts[ct * 3 + 2];
                    double ax = tri->vx[v1] - tri->vx[v0];
                    double ay = tri->vy[v1] - tri->vy[v0];
                    double bx = tri->vx[v2] - tri->vx[v0];
                    double by = tri->vy[v2] - tri->vy[v0];
                    if (ax * by - ay * bx <= 0.0) {
                        valid = 0;
                        break;
                    }

                    /* Advance CW */
                    int kk2 = (cl + 2) % 3;
                    int a2 = tri->tri_adj[ct * 3 + kk2];
                    if (a2 < 0 || !tri->tri_alive[a2]) break;
                    int al = -1;
                    if (tri->tri_verts[a2 * 3 + 0] == v) al = 0;
                    else if (tri->tri_verts[a2 * 3 + 1] == v) al = 1;
                    else if (tri->tri_verts[a2 * 3 + 2] == v) al = 2;
                    if (al < 0) break;
                    ct = a2;
                    cl = al;
                    if (!f2 && ct == start_tri) break;
                    f2 = 0;
                }

                if (!valid) {
                    /* Revert */
                    tri->vx[v] = old_x;
                    tri->vy[v] = old_y;
                }
            }
        }
    }
}


/* ========================================================================= */
/* Ruppert's refinement                                                      */
/* ========================================================================= */

/**
 * Compute the squared radius-edge ratio for triangle t.
 * ratio = R / l_min, computed as ratio^2 = (la^2 * lb^2 * lc^2) /
 *   (4 * area2^2 * lmin^2).
 *
 * Returns a large value for degenerate triangles.
 */
static double compute_ratio_sq(const Triangulation *tri, int t)
{
    int v0 = tri->tri_verts[t * 3 + 0];
    int v1 = tri->tri_verts[t * 3 + 1];
    int v2 = tri->tri_verts[t * 3 + 2];

    double x0 = tri->vx[v0], y0 = tri->vy[v0];
    double x1 = tri->vx[v1], y1 = tri->vy[v1];
    double x2 = tri->vx[v2], y2 = tri->vy[v2];

    double dx01 = x1 - x0, dy01 = y1 - y0;
    double dx12 = x2 - x1, dy12 = y2 - y1;
    double dx20 = x0 - x2, dy20 = y0 - y2;

    double lab2 = dx01 * dx01 + dy01 * dy01;
    double lbc2 = dx12 * dx12 + dy12 * dy12;
    double lca2 = dx20 * dx20 + dy20 * dy20;

    double lmin2 = lab2;
    if (lbc2 < lmin2) lmin2 = lbc2;
    if (lca2 < lmin2) lmin2 = lca2;

    double area2x = dx01 * (y2 - y0) - dy01 * (x2 - x0);

    if (fabs(area2x) < 1e-30 || lmin2 < 1e-30)
        return 1e30; /* Degenerate — always bad */

    return (lab2 * lbc2 * lca2) / (4.0 * area2x * area2x * lmin2);
}

/**
 * Check if triangle t is "bad" and needs refinement.
 *
 * A triangle is bad if ANY of:
 *   1. Area > area_max (always refine)
 *   2. Radius-edge ratio > B (angle too small), AND area > area_min
 *   3. Terrain height proportional criterion: target_area computed from
 *      DEM height range via t = clamp(range/threshold, 0, 1),
 *      target = area_max - t*(area_max - area_min). Refine if area > target.
 *   4. Size field gradation criterion (longest edge > 1.5 * target),
 *      AND area > area_min
 */
static int triangle_is_bad(const Triangulation *tri, int t,
                            double B_sq, double area_min, double area_max,
                            const MeshSizeField *sf,
                            const MeshSizeField *dem,
                            double height_threshold)
{
    if (!tri->tri_alive[t]) return 0;

    int v0 = tri->tri_verts[t * 3 + 0];
    int v1 = tri->tri_verts[t * 3 + 1];
    int v2 = tri->tri_verts[t * 3 + 2];

    double x0 = tri->vx[v0], y0 = tri->vy[v0];
    double x1 = tri->vx[v1], y1 = tri->vy[v1];
    double x2 = tri->vx[v2], y2 = tri->vy[v2];

    double area2x = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0);
    double area = 0.5 * fabs(area2x);

    /* Hard ceiling: always refine */
    if (area > area_max) return 1;

    /* Hard floor: never refine */
    if (area <= area_min) return 0;

    /* Angle criterion: circumradius-to-shortest-edge ratio */
    double dx01 = x1 - x0, dy01 = y1 - y0;
    double dx12 = x2 - x1, dy12 = y2 - y1;
    double dx20 = x0 - x2, dy20 = y0 - y2;

    double lab2 = dx01 * dx01 + dy01 * dy01;
    double lbc2 = dx12 * dx12 + dy12 * dy12;
    double lca2 = dx20 * dx20 + dy20 * dy20;

    double lmin2 = lab2;
    if (lbc2 < lmin2) lmin2 = lbc2;
    if (lca2 < lmin2) lmin2 = lca2;

    if (fabs(area2x) > 1e-30 && lmin2 > 1e-30) {
        double ratio_sq = (lab2 * lbc2 * lca2) /
                          (4.0 * area2x * area2x * lmin2);
        if (ratio_sq > B_sq) return 1;
    }

    /* Per-triangle terrain height check (proportional).
     * Sample DEM elevation at the 3 vertices.  Map the height range
     * to a target area proportionally: steeper terrain -> smaller target.
     * This replaces the binary "refine if range > threshold" check
     * with smooth gradation. */
    if (dem && height_threshold > 0.0) {
        /* World coords = shifted coords + shift */
        float z0 = sizefield_sample_internal(dem,
            x0 + tri->shift_x, y0 + tri->shift_y);
        float z1 = sizefield_sample_internal(dem,
            x1 + tri->shift_x, y1 + tri->shift_y);
        float z2 = sizefield_sample_internal(dem,
            x2 + tri->shift_x, y2 + tri->shift_y);

        float zmin = z0, zmax = z0;
        if (z1 < zmin) zmin = z1;
        if (z1 > zmax) zmax = z1;
        if (z2 < zmin) zmin = z2;
        if (z2 > zmax) zmax = z2;

        double height_range = (double)(zmax - zmin);
        double t_h = height_range / height_threshold;
        if (t_h > 1.0) t_h = 1.0;
        double target_area = area_max - t_h * (area_max - area_min);
        if (area > target_area)
            return 1;
    }

    return 0;
}

/**
 * Find the shortest edge of triangle t and identify the opposite vertex.
 * On output: (va,vb) is the shortest edge, vc is the opposite vertex.
 */
static void find_shortest_edge(const Triangulation *tri, int t,
                                 int *va, int *vb, int *vc)
{
    int v0 = tri->tri_verts[t * 3 + 0];
    int v1 = tri->tri_verts[t * 3 + 1];
    int v2 = tri->tri_verts[t * 3 + 2];

    double dx01 = tri->vx[v1] - tri->vx[v0];
    double dy01 = tri->vy[v1] - tri->vy[v0];
    double dx12 = tri->vx[v2] - tri->vx[v1];
    double dy12 = tri->vy[v2] - tri->vy[v1];
    double dx20 = tri->vx[v0] - tri->vx[v2];
    double dy20 = tri->vy[v0] - tri->vy[v2];

    double l01 = dx01 * dx01 + dy01 * dy01;
    double l12 = dx12 * dx12 + dy12 * dy12;
    double l20 = dx20 * dx20 + dy20 * dy20;

    if (l01 <= l12 && l01 <= l20) {
        *va = v0; *vb = v1; *vc = v2;
    } else if (l12 <= l01 && l12 <= l20) {
        *va = v1; *vb = v2; *vc = v0;
    } else {
        *va = v2; *vb = v0; *vc = v1;
    }
}

/**
 * Find any constrained segment that is encroached by point (px, py).
 *
 * When the segment spatial index is active (tri->seg_grid_nx > 0), queries
 * only the 3x3 neighborhood of grid cells around (px, py) — O(k) where k
 * is the average segments per cell (~2-4).  Falls back to O(S) linear scan
 * when the grid has not been initialised (e.g., before refinement begins).
 *
 * On success: sets *seg_tri and *seg_edge to identify the encroached
 * constrained edge (edge seg_edge of triangle seg_tri), returns 1.
 * Returns 0 if no segment is encroached.
 */
static int find_encroached_segment(Triangulation *tri,
                                    double px, double py,
                                    double min_seg_len_sq,
                                    int *seg_tri, int *seg_edge)
{
    if (tri->seg_grid_nx > 0) {
        /* --- Grid-accelerated path: 3x3 neighbourhood query --- */
        int cx = (int)((px - tri->seg_grid_x0) / tri->seg_grid_dx);
        int cy = (int)((py - tri->seg_grid_y0) / tri->seg_grid_dy);

        for (int gy = cy - 1; gy <= cy + 1; gy++) {
            if (gy < 0 || gy >= tri->seg_grid_ny) continue;
            for (int gx = cx - 1; gx <= cx + 1; gx++) {
                if (gx < 0 || gx >= tri->seg_grid_nx) continue;
                int cell = gy * tri->seg_grid_nx + gx;
                int idx = tri->seg_grid[cell];
                while (idx != -1) {
                    /* Capture next before any list modification */
                    int next = tri->seg_grid_next[idx];

                    int va = tri->seg_pairs[idx * 2];
                    int vb = tri->seg_pairs[idx * 2 + 1];

                    /* Skip segments at or below minimum resolution */
                    int skip = 0;
                    if (min_seg_len_sq > 0.0) {
                        double sdx = tri->vx[vb] - tri->vx[va];
                        double sdy = tri->vy[vb] - tri->vy[va];
                        if (sdx * sdx + sdy * sdy <= min_seg_len_sq)
                            skip = 1;
                    }

                    if (!skip && point_encroaches_segment(px, py,
                            tri->vx[va], tri->vy[va],
                            tri->vx[vb], tri->vy[vb])) {
                        int et, ek;
                        if (dt_find_edge(tri, va, vb, &et, &ek)) {
                            *seg_tri = et;
                            *seg_edge = ek;
                            return 1;
                        }
                        /* Stale entry: edge no longer in triangulation.
                         * Remove it; this also updates the grid.
                         * After swap-with-last, idx now holds a different
                         * segment — but we already captured next from the
                         * old list so we continue safely. */
                        dt_remove_segment(tri, va, vb);
                    }

                    idx = next;
                }
            }
        }
    } else {
        /* --- Fallback: O(S) linear scan --- */
        for (int i = 0; i < tri->num_segs; i++) {
            int va = tri->seg_pairs[i * 2];
            int vb = tri->seg_pairs[i * 2 + 1];

            if (min_seg_len_sq > 0.0) {
                double sdx = tri->vx[vb] - tri->vx[va];
                double sdy = tri->vy[vb] - tri->vy[va];
                if (sdx * sdx + sdy * sdy <= min_seg_len_sq)
                    continue;
            }

            if (point_encroaches_segment(px, py,
                    tri->vx[va], tri->vy[va],
                    tri->vx[vb], tri->vy[vb])) {
                int et, ek;
                if (dt_find_edge(tri, va, vb, &et, &ek)) {
                    *seg_tri = et;
                    *seg_edge = ek;
                    return 1;
                }
                /* Edge not found in triangulation -- stale entry, remove it */
                if (dt_remove_segment(tri, va, vb) == 0)
                    i--;  /* re-check this slot (swap-with-last in remove) */
            }
        }
    }
    return 0;
}

/**
 * Split a constrained segment at its midpoint with power-of-two rounding.
 *
 * The segment is edge seg_e of triangle seg_t. Inserts the midpoint
 * (with p2 rounding) into the triangulation and marks the two new
 * sub-segments as constrained.
 *
 * Sets *new_vid to the inserted vertex index, or -1 on failure.
 */
static void split_segment(Triangulation *tri, int seg_t, int seg_e,
                            int *new_vid,
                            int *out_fan, int *out_fan_count, int fan_cap)
{
    int va = tri->tri_verts[seg_t * 3 + (seg_e + 1) % 3];
    int vb = tri->tri_verts[seg_t * 3 + (seg_e + 2) % 3];

    double ax = tri->vx[va], ay = tri->vy[va];
    double bx = tri->vx[vb], by = tri->vy[vb];

    double dx = bx - ax;
    double dy = by - ay;
    double L = sqrt(dx * dx + dy * dy);

    /* Power-of-two rounding for concentric shell prevention.
     * Find power of 2 closest to L/2 within [L/3, 2L/3]. */
    double d;
    if (L > 1e-30) {
        double p2 = 1.0;
        while (p2 * 2.0 < L) p2 *= 2.0;
        /* p2 is now the largest power of 2 <= L */
        /* Find a power-of-two distance between L/3 and 2L/3 */
        d = p2;
        while (d > 2.0 * L / 3.0) d *= 0.5;
        if (d < L / 3.0) d *= 2.0; /* safety clamp */
    } else {
        d = 0.5 * L; /* Degenerate: just use midpoint */
    }

    double t_param = d / L;
    double mx = ax + t_param * dx;
    double my = ay + t_param * dy;

    /* Remove the old segment from the segment list before insertion.
     * dt_insert_vertex_at on a constrained edge will re-mark the two
     * sub-edges, which calls dt_mark_constrained -> dt_add_segment. */
    dt_remove_segment(tri, va, vb);

    /* Insert the split point using pre-located insertion.
     * The midpoint lies on edge seg_e of triangle seg_t — no locate needed. */
    int vid = dt_insert_vertex_at(tri, mx, my, seg_t, seg_e,
                                   out_fan, out_fan_count, fan_cap);
    *new_vid = vid;

    if (vid < 0) return;

    /* After insertion, the two new sub-segments (va, vid) and (vid, vb)
     * need to be recovered as constraints. The dt_insert_vertex may have
     * already created edges involving vid. We need to mark them as
     * constrained. Use dt_recover_constraint on both sub-segments.
     * dt_recover_constraint calls dt_mark_constrained which will
     * add the new segments to the segment list. */
    dt_recover_constraint(tri, va, vid);
    dt_recover_constraint(tri, vid, vb);
}

/**
 * Main Ruppert's refinement loop.
 *
 * Iteratively inserts Steiner points to eliminate "bad" triangles:
 *   1. Build priority queue of all bad triangles
 *   2. Pop worst triangle
 *   3. Compute off-center (or circumcenter)
 *   4. If off-center encroaches a constrained segment: split segment instead
 *   5. Otherwise: insert off-center via Bowyer-Watson
 *   6. Add newly created bad triangles to queue
 *   7. Repeat until queue empty or limits reached
 *
 * Termination limits:
 *   - Steiner point limit: 100 * num_input_points
 *   - Iteration limit: 10 * Steiner limit (for safety with lazy deletion)
 *
 * Returns MESHGEN_DT_OK on success, MESHGEN_DT_ERR_QUALITY if limits
 * exceeded, MESHGEN_DT_ERR_ALLOC on memory failure.
 */
static int ruppert_refine(Triangulation *tri,
                           const MeshGenDelaunayConfig *cfg,
                           double alpha_min_rad, double B_sq,
                           const double *poly_x, const double *poly_y,
                           int num_poly,
                           double poly_bb_xmin, double poly_bb_ymin,
                           double poly_bb_xmax, double poly_bb_ymax,
                           int *steiner_count, int *seg_split_count)
{
    PriorityQueue pq;
    int err = MESHGEN_DT_OK;

    /* Generation counters for lazy deletion — one per triangle slot.
     * We allocate for the current capacity and grow as needed. */
    int *tri_gen = NULL;
    int tri_gen_cap = 0;

    *steiner_count = 0;
    *seg_split_count = 0;

    /* Limits */
    int total_input = tri->num_verts; /* current count includes all input */
    int max_steiner = 100 * total_input;
    if (max_steiner < 50000) max_steiner = 50000;
    int max_iterations = 10 * max_steiner;

    /* Minimum segment length squared: segments at or below this length
     * won't block Steiner insertion via encroachment.  Use the edge
     * length of an equilateral triangle with area = area_min as the
     * floor — segments shorter than this are at minimum resolution.
     *
     * For equilateral: area = (sqrt(3)/4) * edge^2
     *   => edge^2 = 4 * area / sqrt(3)
     */
    double min_seg_len_sq = 4.0 * cfg->area_min / sqrt(3.0);

    int consecutive_splits = 0; /* safety: force Steiner after too many */

    /* Fan triangle buffer for targeted bad-triangle scanning */
    int fan_buf_cap = 256;
    int *fan_buf = (int *)malloc((size_t)fan_buf_cap * sizeof(int));
    if (!fan_buf) return MESHGEN_DT_ERR_ALLOC;

    /* Allocate generation counters */
    tri_gen_cap = tri->cap_tris;
    tri_gen = (int *)calloc((size_t)tri_gen_cap, sizeof(int));
    if (!tri_gen) { free(fan_buf); return MESHGEN_DT_ERR_ALLOC; }

    if (pq_create(&pq, total_input * 2) != 0) {
        free(tri_gen);
        free(fan_buf);
        return MESHGEN_DT_ERR_ALLOC;
    }

    /* ---- Build segment spatial index ---- */
    /* Cell size = 2 * h_max where h_max is the edge length of an equilateral
     * triangle with area = area_max.  For equilateral: area = (sqrt(3)/4)*h^2,
     * so h = sqrt(4*area/sqrt(3)).  Use 2*h_max as the cell side so that the
     * diametral circle of any segment fits within a 3x3 cell neighbourhood. */
    {
        double h_max_cell = 2.0 * sqrt(4.0 * cfg->area_max / sqrt(3.0));

        /* Domain bounds from the polygon (already in shifted coords) */
        double gxmin = poly_x[0], gxmax = poly_x[0];
        double gymin = poly_y[0], gymax = poly_y[0];
        for (int pi = 1; pi < num_poly; pi++) {
            if (poly_x[pi] < gxmin) gxmin = poly_x[pi];
            if (poly_x[pi] > gxmax) gxmax = poly_x[pi];
            if (poly_y[pi] < gymin) gymin = poly_y[pi];
            if (poly_y[pi] > gymax) gymax = poly_y[pi];
        }

        /* Non-fatal: if init fails we fall back to linear scan */
        dt_seg_grid_init(tri, gxmin, gymin, gxmax, gymax, h_max_cell);
    }

    /* ---- Initialize queue with all bad triangles ---- */

    {
        int bad_area = 0, bad_angle = 0, bad_sizefield = 0, total_alive = 0;
        for (int t = 0; t < tri->num_tris; t++) {
            if (!tri->tri_alive[t]) continue;
            total_alive++;
            if (triangle_is_bad(tri, t, B_sq, cfg->area_min, cfg->area_max,
                                cfg->size_field, cfg->dem_field,
                                cfg->height_threshold)) {
                double ratio_sq = compute_ratio_sq(tri, t);
                PQEntry entry;
                entry.tri_idx = t;
                entry.generation = tri_gen[t];
                entry.priority = ratio_sq;
                pq_push(&pq, entry);

                /* Diagnostic: categorize why triangle is bad */
                if (cfg->verbosity >= 2) {
                    int v0 = tri->tri_verts[t * 3 + 0];
                    int v1 = tri->tri_verts[t * 3 + 1];
                    int v2 = tri->tri_verts[t * 3 + 2];
                    double x0 = tri->vx[v0], y0 = tri->vy[v0];
                    double x1 = tri->vx[v1], y1 = tri->vy[v1];
                    double x2 = tri->vx[v2], y2 = tri->vy[v2];
                    double area2x = (x1-x0)*(y2-y0) - (y1-y0)*(x2-x0);
                    double area = 0.5 * fabs(area2x);
                    if (area > cfg->area_max) bad_area++;
                    else if (ratio_sq > B_sq) bad_angle++;
                    else bad_sizefield++;
                }
            }
        }
        if (cfg->verbosity >= 2) {
            fprintf(stderr, "[ruppert] initial queue: %d bad of %d alive "
                    "(area=%d, angle=%d, sizefield=%d), sf=%s\n",
                    bad_area + bad_angle + bad_sizefield, total_alive,
                    bad_area, bad_angle, bad_sizefield,
                    cfg->size_field ? "active" : "NULL");
        }
    }

    /* ---- Main refinement loop ---- */

    int iterations = 0;
    while (!pq_empty(&pq) && iterations < max_iterations) {
        iterations++;

        PQEntry entry;
        if (pq_pop(&pq, &entry) != 0) break;

        int t = entry.tri_idx;

        /* Lazy deletion: check if triangle is still valid */
        /* Ensure generation array is large enough */
        if (t >= tri_gen_cap) {
            int new_cap = t + t / 2 + 64;
            int *tmp = (int *)realloc(tri_gen, (size_t)new_cap * sizeof(int));
            if (!tmp) { err = MESHGEN_DT_ERR_ALLOC; goto refine_done; }
            /* Zero-initialize new entries */
            memset(tmp + tri_gen_cap, 0,
                   (size_t)(new_cap - tri_gen_cap) * sizeof(int));
            tri_gen = tmp;
            tri_gen_cap = new_cap;
        }

        if (t < 0 || t >= tri->num_tris) continue;
        if (!tri->tri_alive[t]) continue;
        if (entry.generation != tri_gen[t]) continue; /* Stale entry */

        /* Re-check badness (may have been fixed by earlier insertions) */
        if (!triangle_is_bad(tri, t, B_sq, cfg->area_min, cfg->area_max,
                             cfg->size_field, cfg->dem_field,
                             cfg->height_threshold))
            continue;

        /* ---- Compute Steiner point (size-field-guided or off-center) ---- */

        double sx, sy;
        sizefield_guided_steiner(tri, t, cfg->size_field,
                                  alpha_min_rad, &sx, &sy);

        /* ---- Domain containment check ---- */
        /* Prevent Steiner points outside the polygon (concave regions).
         * Fall back to triangle centroid which is guaranteed inside
         * for a live interior triangle.
         *
         * Optimisation (Phase 4.3): if the bad triangle t has no boundary-
         * adjacent edges (all tri_adj entries >= 0), the Steiner point is
         * provably inside the domain — skip the O(P) PIP call entirely.
         * Only do PIP when t touches the boundary (at most ~5-10% of cases). */
        if (num_poly > 0) {
            int has_boundary_edge = (tri->tri_adj[t * 3 + 0] < 0 ||
                                     tri->tri_adj[t * 3 + 1] < 0 ||
                                     tri->tri_adj[t * 3 + 2] < 0);
            if (has_boundary_edge &&
                !point_in_polygon_bb(sx, sy, poly_x, poly_y, num_poly,
                                     poly_bb_xmin, poly_bb_ymin,
                                     poly_bb_xmax, poly_bb_ymax)) {
                int tv0 = tri->tri_verts[t * 3 + 0];
                int tv1 = tri->tri_verts[t * 3 + 1];
                int tv2 = tri->tri_verts[t * 3 + 2];
                double csx = (tri->vx[tv0] + tri->vx[tv1] + tri->vx[tv2]) / 3.0;
                double csy = (tri->vy[tv0] + tri->vy[tv1] + tri->vy[tv2]) / 3.0;
                if (!point_in_polygon_bb(csx, csy, poly_x, poly_y, num_poly,
                                         poly_bb_xmin, poly_bb_ymin,
                                         poly_bb_xmax, poly_bb_ymax))
                    continue; /* Both outside — skip entirely */
                sx = csx;
                sy = csy;
            }
        }

        /* ---- Check encroachment on constrained segments ---- */
        /* Skip encroachment check if we've been stuck splitting segments
         * without making forward progress (consecutive splits). */

        int enc_tri, enc_edge;
        int do_encroach_check = (consecutive_splits < 20);
        if (do_encroach_check &&
            find_encroached_segment(tri, sx, sy, min_seg_len_sq,
                                    &enc_tri, &enc_edge)) {
            /* Split the encroached segment instead of inserting Steiner */
            int new_vid;
            int fan_count = 0;
            split_segment(tri, enc_tri, enc_edge, &new_vid,
                          fan_buf, &fan_count, fan_buf_cap);

            if (new_vid >= 0) {
                (*seg_split_count)++;
                consecutive_splits++;

                /* Bump generation for all triangles that were affected.
                 * Since we don't know exactly which triangles changed,
                 * invalidate the ones near the split by bumping the
                 * current triangle's generation. */
                if (t < tri_gen_cap) tri_gen[t]++;

                /* Grow generation array if needed */
                if (tri->num_tris > tri_gen_cap) {
                    int new_cap = tri->num_tris + tri->num_tris / 2 + 64;
                    int *tmp = (int *)realloc(tri_gen,
                                              (size_t)new_cap * sizeof(int));
                    if (tmp) {
                        memset(tmp + tri_gen_cap, 0,
                               (size_t)(new_cap - tri_gen_cap) * sizeof(int));
                        tri_gen = tmp;
                        tri_gen_cap = new_cap;
                    }
                }

                /* Grow fan buffer if it was too small */
                if (fan_count > fan_buf_cap) {
                    int new_fc = fan_count + fan_count / 2 + 64;
                    int *nfb = (int *)realloc(fan_buf,
                                              (size_t)new_fc * sizeof(int));
                    if (nfb) {
                        fan_buf = nfb;
                        fan_buf_cap = new_fc;
                    }
                }

                /* Check only fan triangles for badness (O(fan) not O(T)) */
                int check_n = (fan_count <= fan_buf_cap) ? fan_count : fan_buf_cap;
                for (int fi = 0; fi < check_n; fi++) {
                    int tt = fan_buf[fi];
                    if (tt < 0 || tt >= tri->num_tris) continue;
                    if (!tri->tri_alive[tt]) continue;
                    if (triangle_is_bad(tri, tt, B_sq, cfg->area_min,
                                        cfg->area_max, cfg->size_field,
                                        cfg->dem_field, cfg->height_threshold)) {
                        if (tt >= tri_gen_cap) {
                            int nc = tt + tt / 2 + 64;
                            int *tmp = (int *)realloc(tri_gen,
                                                      (size_t)nc * sizeof(int));
                            if (tmp) {
                                memset(tmp + tri_gen_cap, 0,
                                    (size_t)(nc - tri_gen_cap) * sizeof(int));
                                tri_gen = tmp;
                                tri_gen_cap = nc;
                            }
                        }
                        if (tt < tri_gen_cap) {
                            PQEntry e;
                            e.tri_idx = tt;
                            e.generation = tri_gen[tt];
                            e.priority = compute_ratio_sq(tri, tt);
                            pq_push(&pq, e);
                        }
                    }
                }
            }
            continue;
        }

        /* ---- Locate Steiner point starting from the bad triangle ---- */
        /* Walk from the bad triangle t — the circumcenter/off-center is
         * usually 0-3 triangles away, so the walk is very short. */
        int on_edge_flag = -1;
        int loc_tri = dt_locate_triangle(tri, sx, sy, t, &on_edge_flag);
        if (loc_tri < 0 || !tri->tri_alive[loc_tri]) {
            /* Point is outside the domain — skip this triangle.
             * It may be fixed by other nearby insertions. */
            continue;
        }

        /* ---- Check for coincident points ---- */
        {
            /* Quick check against nearby vertices. Since the Steiner point
             * is a circumcenter/off-center, coincidence is extremely rare. */
            double merge_tol = 1e-10;
            int coincident = 0;
            /* Check the three vertices of the bad triangle */
            for (int k = 0; k < 3; k++) {
                int v = tri->tri_verts[t * 3 + k];
                if (v < 0 || v >= tri->num_verts) continue;
                double ddx = sx - tri->vx[v];
                double ddy = sy - tri->vy[v];
                if (ddx * ddx + ddy * ddy < merge_tol * merge_tol) {
                    coincident = 1;
                    break;
                }
            }
            if (coincident) continue;
        }

        /* ---- Insert Steiner point ---- */

        if (*steiner_count >= max_steiner) {
            err = MESHGEN_DT_ERR_QUALITY;
            goto refine_done;
        }

        /* Bump generation for the bad triangle being refined */
        if (t < tri_gen_cap) tri_gen[t]++;

        int fan_count2 = 0;
        int vid = dt_insert_vertex_at(tri, sx, sy, loc_tri, on_edge_flag,
                                       fan_buf, &fan_count2, fan_buf_cap);
        if (vid < 0) {
            /* Insertion failed — skip and continue */
            continue;
        }
        (*steiner_count)++;
        consecutive_splits = 0; /* Reset: we made forward progress */

        /* Grow generation array if triangulation grew */
        if (tri->num_tris > tri_gen_cap) {
            int new_cap = tri->num_tris + tri->num_tris / 2 + 64;
            int *tmp = (int *)realloc(tri_gen,
                                      (size_t)new_cap * sizeof(int));
            if (tmp) {
                memset(tmp + tri_gen_cap, 0,
                       (size_t)(new_cap - tri_gen_cap) * sizeof(int));
                tri_gen = tmp;
                tri_gen_cap = new_cap;
            }
        }

        /* Grow fan buffer if it was too small */
        if (fan_count2 > fan_buf_cap) {
            int new_fc = fan_count2 + fan_count2 / 2 + 64;
            int *nfb = (int *)realloc(fan_buf,
                                      (size_t)new_fc * sizeof(int));
            if (nfb) {
                fan_buf = nfb;
                fan_buf_cap = new_fc;
            }
        }

        /* Check only fan triangles for badness (O(fan) not O(T)) */
        int check_n2 = (fan_count2 <= fan_buf_cap) ? fan_count2 : fan_buf_cap;
        for (int fi = 0; fi < check_n2; fi++) {
            int tt = fan_buf[fi];
            if (tt < 0 || tt >= tri->num_tris) continue;
            if (!tri->tri_alive[tt]) continue;
            if (triangle_is_bad(tri, tt, B_sq, cfg->area_min,
                                cfg->area_max, cfg->size_field,
                                cfg->dem_field, cfg->height_threshold)) {
                if (tt >= tri_gen_cap) {
                    int nc = tt + tt / 2 + 64;
                    int *tmp2 = (int *)realloc(tri_gen,
                                               (size_t)nc * sizeof(int));
                    if (tmp2) {
                        memset(tmp2 + tri_gen_cap, 0,
                            (size_t)(nc - tri_gen_cap) * sizeof(int));
                        tri_gen = tmp2;
                        tri_gen_cap = nc;
                    }
                }
                if (tt < tri_gen_cap) {
                    PQEntry e;
                    e.tri_idx = tt;
                    e.generation = tri_gen[tt];
                    e.priority = compute_ratio_sq(tri, tt);
                    pq_push(&pq, e);
                }
            }
        }
    }

    if (!pq_empty(&pq) && iterations >= max_iterations)
        err = MESHGEN_DT_ERR_QUALITY;

refine_done:
    pq_destroy(&pq);
    free(tri_gen);
    free(fan_buf);
    dt_seg_grid_destroy(tri);
    return err;
}


/* ========================================================================= */
/* Mesh2D conversion                                                         */
/* ========================================================================= */

/**
 * Convert a refined Triangulation to a Mesh2D struct.
 *
 * Steps:
 *   1. Count live triangles and compact vertices/triangles
 *   2. Allocate Mesh2D via mesh2d_create()
 *   3. Fill vert_x/y/z (FP64 -> FP32), cell_verts
 *   4. Unshift coordinates back to original CRS
 *   5. Call mesh2d_orient_cells, mesh2d_build_connectivity,
 *      mesh2d_compute_geometry
 *   6. Set edge_bc for boundary edges
 *   7. Call mesh2d_build_ghost_cells, mesh2d_validate
 */
static int convert_to_mesh2d(const Triangulation *tri,
                              const MeshGenDelaunayConfig *cfg,
                              double shift_x, double shift_y,
                              Mesh2D **out_mesh)
{
    int i, k;

    /* Count live triangles */
    int live_tris = 0;
    for (i = 0; i < tri->num_tris; i++) {
        if (tri->tri_alive[i]) live_tris++;
    }

    if (live_tris == 0) return MESHGEN_DT_ERR_TOPOLOGY;

    /* Build vertex compaction map: old_vid -> new_vid.
     * Only include vertices referenced by live triangles. */
    int *vert_map = (int *)malloc((size_t)tri->num_verts * sizeof(int));
    if (!vert_map) return MESHGEN_DT_ERR_ALLOC;

    for (i = 0; i < tri->num_verts; i++)
        vert_map[i] = -1;

    /* Mark used vertices */
    for (i = 0; i < tri->num_tris; i++) {
        if (!tri->tri_alive[i]) continue;
        for (k = 0; k < 3; k++) {
            int v = tri->tri_verts[i * 3 + k];
            if (v >= 0 && v < tri->num_verts)
                vert_map[v] = 0; /* mark as used */
        }
    }

    /* Assign compact indices */
    int num_verts = 0;
    for (i = 0; i < tri->num_verts; i++) {
        if (vert_map[i] == 0) {
            vert_map[i] = num_verts++;
        }
    }

    /* Create Mesh2D */
    Mesh2D *mesh = NULL;
    int rc = mesh2d_create(num_verts, live_tris, &mesh);
    if (rc != MESH_OK || !mesh) {
        free(vert_map);
        return MESHGEN_DT_ERR_ALLOC;
    }

    /* Fill vertex coordinates (FP64 -> FP32, with unshift) */
    for (i = 0; i < tri->num_verts; i++) {
        if (vert_map[i] < 0) continue;
        int nv = vert_map[i];
        mesh->vert_x[nv] = (float)(tri->vx[i] + shift_x);
        mesh->vert_y[nv] = (float)(tri->vy[i] + shift_y);
        mesh->vert_z[nv] = 0.0f; /* Elevation: set to 0; caller can
                                      interpolate from DEM later */
    }

    /* Fill cell_verts (compact triangle indices) */
    int cell_idx = 0;
    for (i = 0; i < tri->num_tris; i++) {
        if (!tri->tri_alive[i]) continue;
        for (k = 0; k < 3; k++) {
            int old_v = tri->tri_verts[i * 3 + k];
            int new_v = (old_v >= 0 && old_v < tri->num_verts)
                        ? vert_map[old_v] : -1;
            if (new_v < 0) {
                /* Invalid vertex reference — topology error */
                free(vert_map);
                mesh2d_destroy(&mesh);
                return MESHGEN_DT_ERR_TOPOLOGY;
            }
            mesh->cell_verts[cell_idx * 3 + k] = new_v;
        }
        cell_idx++;
    }

    free(vert_map);
    vert_map = NULL;

    /* Ensure CCW winding */
    rc = mesh2d_orient_cells(mesh);
    if (rc != MESH_OK) {
        mesh2d_destroy(&mesh);
        return MESHGEN_DT_ERR_TOPOLOGY;
    }

    /* Build edge connectivity */
    rc = mesh2d_build_connectivity(mesh);
    if (rc != MESH_OK) {
        mesh2d_destroy(&mesh);
        return MESHGEN_DT_ERR_TOPOLOGY;
    }

    /* Compute geometry (areas, normals, centroids, edge lengths) */
    rc = mesh2d_compute_geometry(mesh);
    if (rc != MESH_OK) {
        mesh2d_destroy(&mesh);
        return MESHGEN_DT_ERR_TOPOLOGY;
    }

    /* Set edge_bc for boundary edges */
    for (i = 0; i < mesh->num_edges; i++) {
        int left  = mesh->edge_cells[i * 2 + 0];
        int right = mesh->edge_cells[i * 2 + 1];
        if (left < 0 || right < 0) {
            /* Boundary edge */
            mesh->edge_bc[i] = cfg->default_bc;
        }
        /* Interior edges already initialized to MESH_BC_INTERIOR by
         * mesh2d_build_connectivity */
    }

    /* Build ghost cells for boundary edges */
    rc = mesh2d_build_ghost_cells(mesh);
    if (rc != MESH_OK) {
        mesh2d_destroy(&mesh);
        return MESHGEN_DT_ERR_TOPOLOGY;
    }

    /* Validate */
    rc = mesh2d_validate(mesh);
    if (rc != MESH_OK) {
        if (cfg->verbosity >= 1)
            fprintf(stderr,
                "[meshgen] Warning: mesh2d_validate returned %d\n", rc);
        /* Non-fatal: return the mesh anyway */
    }

    *out_mesh = mesh;
    return MESHGEN_DT_OK;
}


/* ========================================================================= */
/* MSH 2.2 ASCII debug writer                                                */
/* ========================================================================= */

/**
 * Write mesh in Gmsh MSH 2.2 ASCII format.
 *
 * Format:
 *   $MeshFormat
 *   2.2 0 8
 *   $EndMeshFormat
 *   $Nodes
 *   num_nodes
 *   id x y z
 *   ...
 *   $EndNodes
 *   $Elements
 *   num_elements
 *   id type num_tags [tags...] node1 node2 node3
 *   ...
 *   $EndElements
 *
 * Element type 2 = 3-node triangle.
 * Single tag: physical group = 1 (domain).
 */
static int write_msh2(const Mesh2D *mesh, const char *path)
{
    if (!mesh || !path) return -1;

    FILE *fp = fopen(path, "w");
    if (!fp) return -1;

    /* Header */
    fprintf(fp, "$MeshFormat\n");
    fprintf(fp, "2.2 0 8\n");
    fprintf(fp, "$EndMeshFormat\n");

    /* Nodes (1-based indexing for MSH format) */
    fprintf(fp, "$Nodes\n");
    fprintf(fp, "%d\n", mesh->num_verts);
    for (int i = 0; i < mesh->num_verts; i++) {
        fprintf(fp, "%d %.15g %.15g %.15g\n",
                i + 1,
                (double)mesh->vert_x[i],
                (double)mesh->vert_y[i],
                (double)mesh->vert_z[i]);
    }
    fprintf(fp, "$EndNodes\n");

    /* Elements */
    fprintf(fp, "$Elements\n");
    fprintf(fp, "%d\n", mesh->num_cells);
    for (int i = 0; i < mesh->num_cells; i++) {
        int v0 = mesh->cell_verts[i * 3 + 0] + 1; /* to 1-based */
        int v1 = mesh->cell_verts[i * 3 + 1] + 1;
        int v2 = mesh->cell_verts[i * 3 + 2] + 1;
        /* Type 2 = 3-node triangle, 2 tags: physical_group=1, elementary=1 */
        fprintf(fp, "%d 2 2 1 1 %d %d %d\n", i + 1, v0, v1, v2);
    }
    fprintf(fp, "$EndElements\n");

    fclose(fp);
    return 0;
}


/**
 * Write MSH 2.2 ASCII file directly from the FP64 Triangulation.
 *
 * This preserves full double-precision coordinates for boundary vertices,
 * avoiding the FP32 truncation that occurs in Mesh2D (which is designed
 * for GPU compute).  The resulting MSH file matches the input polygon
 * boundary exactly.
 */
static int write_msh2_fp64(const Triangulation *tri,
                            double shift_x, double shift_y,
                            const char *path)
{
    if (!tri || !path) return -1;

    FILE *fp = fopen(path, "w");
    if (!fp) return -1;

    /* Count live triangles and build vertex compaction map */
    int live_tris = 0;
    int i, k;
    for (i = 0; i < tri->num_tris; i++) {
        if (tri->tri_alive[i]) live_tris++;
    }

    int *vert_map = (int *)malloc((size_t)tri->num_verts * sizeof(int));
    if (!vert_map) { fclose(fp); return -1; }

    for (i = 0; i < tri->num_verts; i++)
        vert_map[i] = -1;

    /* Mark used vertices */
    for (i = 0; i < tri->num_tris; i++) {
        if (!tri->tri_alive[i]) continue;
        for (k = 0; k < 3; k++) {
            int v = tri->tri_verts[i * 3 + k];
            if (v >= 0 && v < tri->num_verts)
                vert_map[v] = 0;
        }
    }

    /* Assign compact indices */
    int num_verts = 0;
    for (i = 0; i < tri->num_verts; i++) {
        if (vert_map[i] == 0)
            vert_map[i] = num_verts++;
    }

    /* Header */
    fprintf(fp, "$MeshFormat\n");
    fprintf(fp, "2.2 0 8\n");
    fprintf(fp, "$EndMeshFormat\n");

    /* Nodes (1-based, FP64 precision) */
    fprintf(fp, "$Nodes\n");
    fprintf(fp, "%d\n", num_verts);
    for (i = 0; i < tri->num_verts; i++) {
        if (vert_map[i] < 0) continue;
        fprintf(fp, "%d %.15g %.15g 0\n",
                vert_map[i] + 1,
                tri->vx[i] + shift_x,
                tri->vy[i] + shift_y);
    }
    fprintf(fp, "$EndNodes\n");

    /* Elements */
    fprintf(fp, "$Elements\n");
    fprintf(fp, "%d\n", live_tris);
    int elem_id = 0;
    for (i = 0; i < tri->num_tris; i++) {
        if (!tri->tri_alive[i]) continue;
        int v0 = vert_map[tri->tri_verts[i * 3 + 0]] + 1;
        int v1 = vert_map[tri->tri_verts[i * 3 + 1]] + 1;
        int v2 = vert_map[tri->tri_verts[i * 3 + 2]] + 1;
        fprintf(fp, "%d 2 2 1 1 %d %d %d\n", ++elem_id, v0, v1, v2);
    }
    fprintf(fp, "$EndElements\n");

    free(vert_map);
    fclose(fp);
    return 0;
}


/* ========================================================================= */
/* Quality report                                                            */
/* ========================================================================= */

/**
 * Print a comprehensive mesh quality report.
 *
 * Reports:
 *   - Vertex/triangle/edge counts
 *   - Area distribution (min, max, mean, histogram)
 *   - Angle quality (min, max, mean min angle)
 *   - Edge length vs size field ratio (if size field available)
 *   - CFL-critical elements (smallest edge, estimated min dt)
 *   - Warnings (small triangles, skinny triangles, breakline proximity)
 */
static void print_quality_report(const Mesh2D *mesh,
                                  const MeshGenDelaunayConfig *cfg)
{
    if (!mesh) return;

    int num_cells = mesh->num_cells;
    int num_edges = mesh->num_edges;
    int num_verts = mesh->num_verts;

    /* Count boundary edges */
    int boundary_edges = 0;
    for (int i = 0; i < num_edges; i++) {
        if (mesh->edge_bc[i] != MESH_BC_INTERIOR)
            boundary_edges++;
    }

    /* Compute area statistics */
    double area_min = 1e30, area_max = 0.0, area_sum = 0.0;
    for (int i = 0; i < num_cells; i++) {
        double a = (double)mesh->cell_area[i];
        if (a < area_min) area_min = a;
        if (a > area_max) area_max = a;
        area_sum += a;
    }
    double area_mean = (num_cells > 0) ? area_sum / num_cells : 0.0;

    /* Compute angle statistics */
    double global_min_angle = 180.0;
    double global_max_angle = 0.0;
    double min_angle_sum = 0.0;
    int small_tri_count = 0;      /* area < 2 * area_min */
    int skinny_tri_count = 0;     /* min angle < 15 degrees */

    for (int i = 0; i < num_cells; i++) {
        int v0 = mesh->cell_verts[i * 3 + 0];
        int v1 = mesh->cell_verts[i * 3 + 1];
        int v2 = mesh->cell_verts[i * 3 + 2];

        double x0 = (double)mesh->vert_x[v0], y0 = (double)mesh->vert_y[v0];
        double x1 = (double)mesh->vert_x[v1], y1 = (double)mesh->vert_y[v1];
        double x2 = (double)mesh->vert_x[v2], y2 = (double)mesh->vert_y[v2];

        /* Edge lengths */
        double a = sqrt((x1-x0)*(x1-x0) + (y1-y0)*(y1-y0));
        double b = sqrt((x2-x1)*(x2-x1) + (y2-y1)*(y2-y1));
        double c = sqrt((x0-x2)*(x0-x2) + (y0-y2)*(y0-y2));

        if (a < 1e-30 || b < 1e-30 || c < 1e-30) continue;

        /* Angles via law of cosines */
        double cos_A = (b*b + c*c - a*a) / (2.0*b*c);
        double cos_B = (a*a + c*c - b*b) / (2.0*a*c);
        double cos_C = (a*a + b*b - c*c) / (2.0*a*b);

        /* Clamp to [-1, 1] for numerical safety */
        if (cos_A < -1.0) cos_A = -1.0;
        if (cos_A >  1.0) cos_A =  1.0;
        if (cos_B < -1.0) cos_B = -1.0;
        if (cos_B >  1.0) cos_B =  1.0;
        if (cos_C < -1.0) cos_C = -1.0;
        if (cos_C >  1.0) cos_C =  1.0;

        double angle_A = acos(cos_A) * (180.0 / M_PI);
        double angle_B = acos(cos_B) * (180.0 / M_PI);
        double angle_C = acos(cos_C) * (180.0 / M_PI);

        double tri_min = angle_A;
        if (angle_B < tri_min) tri_min = angle_B;
        if (angle_C < tri_min) tri_min = angle_C;

        double tri_max = angle_A;
        if (angle_B > tri_max) tri_max = angle_B;
        if (angle_C > tri_max) tri_max = angle_C;

        if (tri_min < global_min_angle) global_min_angle = tri_min;
        if (tri_max > global_max_angle) global_max_angle = tri_max;
        min_angle_sum += tri_min;

        /* Warnings */
        if ((double)mesh->cell_area[i] < 2.0 * cfg->area_min)
            small_tri_count++;
        if (tri_min < 15.0)
            skinny_tri_count++;
    }

    double mean_min_angle = (num_cells > 0)
                            ? min_angle_sum / num_cells : 0.0;

    /* Find smallest edge for CFL estimate */
    double smallest_edge = 1e30;
    int smallest_edge_tri = -1;
    for (int i = 0; i < num_edges; i++) {
        double elen = (double)mesh->edge_len[i];
        if (elen < smallest_edge && elen > 0.0) {
            smallest_edge = elen;
            /* Find a cell touching this edge */
            smallest_edge_tri = mesh->edge_cells[i * 2 + 0];
            if (smallest_edge_tri < 0)
                smallest_edge_tri = mesh->edge_cells[i * 2 + 1];
        }
    }

    /* Area histogram bins */
    #define NUM_BINS 4
    double bin_edges[NUM_BINS + 1];
    int bin_counts[NUM_BINS];
    memset(bin_counts, 0, sizeof(bin_counts));

    /* Create log-spaced bins between area_min and area_max */
    if (area_max > area_min && area_min > 0.0) {
        double log_min = log10(area_min);
        double log_max = log10(area_max);
        double log_step = (log_max - log_min) / NUM_BINS;
        for (int b = 0; b <= NUM_BINS; b++)
            bin_edges[b] = pow(10.0, log_min + b * log_step);
    } else {
        /* Fallback: linear bins */
        double step = (area_max - area_min) / NUM_BINS;
        if (step < 1e-6) step = 1.0;
        for (int b = 0; b <= NUM_BINS; b++)
            bin_edges[b] = area_min + b * step;
    }

    for (int i = 0; i < num_cells; i++) {
        double a = (double)mesh->cell_area[i];
        for (int b = 0; b < NUM_BINS; b++) {
            if (a >= bin_edges[b] && (b == NUM_BINS - 1 || a < bin_edges[b + 1])) {
                bin_counts[b]++;
                break;
            }
        }
    }

    /* CFL estimate: dt = CFL * dx / (u + sqrt(g*h)) with h=1m, u=1m/s */
    double cfl_dt = 0.0;
    if (smallest_edge < 1e30) {
        double g = 9.81;
        double h_ref = 1.0; /* 1m reference depth */
        double u_ref = 1.0; /* 1m/s reference velocity */
        double wave_speed = u_ref + sqrt(g * h_ref);
        cfl_dt = 0.9 * smallest_edge / wave_speed;
    }

    /* ---- Print report ---- */

    fprintf(stderr, "\n=== SWMM2D Mesh Quality Report ===\n");
    fprintf(stderr, "Vertices:      %d\n", num_verts);
    fprintf(stderr, "Triangles:     %d\n", num_cells);
    fprintf(stderr, "Edges:         %d  (%d boundary)\n",
            num_edges, boundary_edges);

    fprintf(stderr, "\nElement Area Distribution:\n");
    fprintf(stderr, "  Min area:     %.1f  (target min: %.1f)\n",
            area_min, cfg->area_min);
    fprintf(stderr, "  Max area:     %.1f  (target max: %.1f)\n",
            area_max, cfg->area_max);
    fprintf(stderr, "  Mean area:    %.1f\n", area_mean);

    if (cfg->verbosity >= 2) {
        fprintf(stderr, "  Histogram:\n");
        int max_bar = 36;
        int max_count = 0;
        for (int b = 0; b < NUM_BINS; b++)
            if (bin_counts[b] > max_count) max_count = bin_counts[b];

        for (int b = 0; b < NUM_BINS; b++) {
            int bar_len = (max_count > 0)
                          ? (int)((double)bin_counts[b] / max_count * max_bar)
                          : 0;
            double pct = (num_cells > 0)
                         ? 100.0 * bin_counts[b] / num_cells : 0.0;

            fprintf(stderr, "    %7.0f-%7.0f:  ",
                    bin_edges[b], bin_edges[b + 1]);
            for (int j = 0; j < bar_len; j++) fputc('#', stderr);
            fprintf(stderr, "  %d  (%.1f%%)\n", bin_counts[b], pct);
        }
    }

    fprintf(stderr, "\nAngle Quality:\n");
    fprintf(stderr, "  Min angle:    %.1f deg  (target min: %.1f deg)  %s\n",
            global_min_angle, cfg->min_angle,
            (global_min_angle >= cfg->min_angle - 1.0) ? "OK" : "WARN");
    fprintf(stderr, "  Max angle:    %.1f deg  (< 140 deg)            %s\n",
            global_max_angle,
            (global_max_angle <= 140.0) ? "OK" : "WARN");
    fprintf(stderr, "  Mean min angle: %.1f deg\n", mean_min_angle);

    if (smallest_edge < 1e30) {
        fprintf(stderr, "\nCFL-Critical Elements:\n");
        fprintf(stderr, "  Smallest edge: %.2f  (in triangle #%d)\n",
                smallest_edge, smallest_edge_tri);
        fprintf(stderr, "  Est. min dt:   ~%.2f s  "
                "(at h=1m, u=1m/s, CFL=0.9)\n", cfl_dt);
    }

    fprintf(stderr, "\nWarnings:\n");
    fprintf(stderr, "  %d triangles with area < 2x area_min "
            "(potential CFL bottleneck)\n", small_tri_count);
    fprintf(stderr, "  %d triangles with min angle < 15 deg "
            "(severe quality issue)\n", skinny_tri_count);

    fprintf(stderr, "\n");

    #undef NUM_BINS
}


#endif /* SWMM2D_MESH_GENERATION */
