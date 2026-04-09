/**
 * @file solver.c
 * @brief 2D shallow water equations solver -- orchestration layer.
 *
 * Manages GPU buffers, kernel compilation, time stepping, CFL computation,
 * and state readback. All GPU interaction goes through the gpu.h abstraction.
 */

#include "solver.h"
#include "kernels_source.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdio.h>

/* ---- Constants ---------------------------------------------------------- */

#define GRAVITY_F64   9.81
#define LOCAL_SIZE    64    /* OpenCL work-group size (0 = driver chooses) */

/* ---- Internal solver structure ------------------------------------------ */

struct Solver2D_S {
    /* References (not owned) */
    const Mesh2D  *mesh;
    GPU_Context   *gpu;

    /* Parameters */
    Solver2D_Params params;

    /* Simulation state */
    double sim_time;        /* FP64 for accumulation accuracy */
    int    step_count;

    /* Mesh dimensions (cached for convenience) */
    int num_cells;
    int num_edges;
    int num_ghost;
    int num_total;          /* num_cells + num_ghost */

    /* Precomputed per-cell CFL characteristic length */
    float *cell_dx;         /* [num_cells] inscribed circle diameter */

    /* Host staging buffers (owned) */
    float *host_h;          /* [num_total] */
    float *host_hu;         /* [num_total] */
    float *host_hv;         /* [num_total] */
    float *host_bc_values;  /* [num_ghost * 2] */
    int    host_state_valid; /* 1 if host buffers reflect current GPU state */
    int    bc_dirty;         /* 1 if host_bc_values need upload */

    /* GPU program and kernels (owned) */
    GPU_Program *program;
    GPU_Kernel  *kern_ghost;
    GPU_Kernel  *kern_flux;
    GPU_Kernel  *kern_update;

    /* GPU state buffers (owned) -- extended size [num_total] */
    GPU_Buffer *buf_h;
    GPU_Buffer *buf_hu;
    GPU_Buffer *buf_hv;

    /* GPU geometry buffers (owned) */
    GPU_Buffer *buf_cell_z;         /* [num_total] */
    GPU_Buffer *buf_cell_area;      /* [num_cells] */
    GPU_Buffer *buf_cell_edges;     /* [num_cells * 3] */
    GPU_Buffer *buf_cell_manning;   /* [num_cells] */
    GPU_Buffer *buf_cell_dx;        /* [num_cells] */
    GPU_Buffer *buf_edge_cells;     /* [num_edges * 2] */
    GPU_Buffer *buf_edge_nx;        /* [num_edges] */
    GPU_Buffer *buf_edge_ny;        /* [num_edges] */
    GPU_Buffer *buf_edge_len;       /* [num_edges] */
    GPU_Buffer *buf_edge_bc;        /* [num_edges] */
    GPU_Buffer *buf_ghost_edge;     /* [num_ghost] */
    GPU_Buffer *buf_bc_values;      /* [num_ghost * 2] */

    /* GPU flux buffer (owned) */
    GPU_Buffer *buf_edge_flux;      /* [num_edges * 3] */
};

/* ---- Helper: round up to multiple of local_size ---- */

static size_t round_up(size_t n, size_t multiple)
{
    if (multiple == 0) return n;
    size_t rem = n % multiple;
    return (rem == 0) ? n : n + multiple - rem;
}

/* ---- Helper: compute inscribed circle diameter per cell ---- */

static void compute_cell_dx(const Mesh2D *mesh, float *cell_dx)
{
    for (int i = 0; i < mesh->num_cells; i++) {
        int e0 = mesh->cell_edges[i * 3 + 0];
        int e1 = mesh->cell_edges[i * 3 + 1];
        int e2 = mesh->cell_edges[i * 3 + 2];
        float perimeter = mesh->edge_len[e0] + mesh->edge_len[e1]
                        + mesh->edge_len[e2];
        /* Inscribed circle diameter = 4 * area / perimeter */
        cell_dx[i] = 4.0f * mesh->cell_area[i] / perimeter;
    }
}

/* ---- Helper: create and upload a GPU buffer ---- */

static int upload_float_buffer(GPU_Context *ctx, const float *data,
                               size_t count, GPU_MemFlags flags,
                               GPU_Buffer **out)
{
    GPU_Error err;
    size_t sz = count * sizeof(float);
    err = gpu_buffer_create(ctx, flags, sz, out);
    if (err != GPU_OK) return SOLVER_ERR_GPU;
    err = gpu_buffer_write(ctx, *out, 0, sz, data);
    if (err != GPU_OK) return SOLVER_ERR_GPU;
    return SOLVER_OK;
}

static int upload_int_buffer(GPU_Context *ctx, const int *data,
                             size_t count, GPU_MemFlags flags,
                             GPU_Buffer **out)
{
    GPU_Error err;
    size_t sz = count * sizeof(int);
    err = gpu_buffer_create(ctx, flags, sz, out);
    if (err != GPU_OK) return SOLVER_ERR_GPU;
    err = gpu_buffer_write(ctx, *out, 0, sz, data);
    if (err != GPU_OK) return SOLVER_ERR_GPU;
    return SOLVER_OK;
}

/* ---- Helper: set kernel arg shorthand macros ---- */

#define SET_ARG_BUF(kern, idx, buf) \
    do { \
        GPU_Error _e = gpu_kernel_set_arg((kern), (idx), sizeof(GPU_Buffer*), &(buf)); \
        if (_e != GPU_OK) return SOLVER_ERR_GPU; \
    } while(0)

#define SET_ARG_INT(kern, idx, val) \
    do { \
        int _v = (val); \
        GPU_Error _e = gpu_kernel_set_arg((kern), (idx), sizeof(int), &_v); \
        if (_e != GPU_OK) return SOLVER_ERR_GPU; \
    } while(0)

#define SET_ARG_FLOAT(kern, idx, val) \
    do { \
        float _v = (val); \
        GPU_Error _e = gpu_kernel_set_arg((kern), (idx), sizeof(float), &_v); \
        if (_e != GPU_OK) return SOLVER_ERR_GPU; \
    } while(0)

/* ---- Helper: set all static kernel arguments ---- */

static int set_ghost_kernel_args(Solver2D *s)
{
    /* ghost_cells(h, hu, hv, cell_z, ghost_edge, edge_cells, edge_bc,
                   edge_nx, edge_ny, bc_values, num_cells, num_ghost_cells) */
    SET_ARG_BUF(s->kern_ghost, 0,  s->buf_h);
    SET_ARG_BUF(s->kern_ghost, 1,  s->buf_hu);
    SET_ARG_BUF(s->kern_ghost, 2,  s->buf_hv);
    SET_ARG_BUF(s->kern_ghost, 3,  s->buf_cell_z);
    SET_ARG_BUF(s->kern_ghost, 4,  s->buf_ghost_edge);
    SET_ARG_BUF(s->kern_ghost, 5,  s->buf_edge_cells);
    SET_ARG_BUF(s->kern_ghost, 6,  s->buf_edge_bc);
    SET_ARG_BUF(s->kern_ghost, 7,  s->buf_edge_nx);
    SET_ARG_BUF(s->kern_ghost, 8,  s->buf_edge_ny);
    SET_ARG_BUF(s->kern_ghost, 9,  s->buf_bc_values);
    SET_ARG_INT(s->kern_ghost, 10, s->num_cells);
    SET_ARG_INT(s->kern_ghost, 11, s->num_ghost);
    return SOLVER_OK;
}

static int set_flux_kernel_args(Solver2D *s)
{
    /* edge_flux(h, hu, hv, cell_z, edge_cells, edge_nx, edge_ny,
                 edge_len, edge_flux, num_edges) */
    SET_ARG_BUF(s->kern_flux, 0, s->buf_h);
    SET_ARG_BUF(s->kern_flux, 1, s->buf_hu);
    SET_ARG_BUF(s->kern_flux, 2, s->buf_hv);
    SET_ARG_BUF(s->kern_flux, 3, s->buf_cell_z);
    SET_ARG_BUF(s->kern_flux, 4, s->buf_edge_cells);
    SET_ARG_BUF(s->kern_flux, 5, s->buf_edge_nx);
    SET_ARG_BUF(s->kern_flux, 6, s->buf_edge_ny);
    SET_ARG_BUF(s->kern_flux, 7, s->buf_edge_len);
    SET_ARG_BUF(s->kern_flux, 8, s->buf_edge_flux);
    SET_ARG_INT(s->kern_flux, 9, s->num_edges);
    return SOLVER_OK;
}

static int set_update_kernel_args(Solver2D *s)
{
    /* cell_update(h, hu, hv, cell_z, cell_area, cell_edges, cell_manning,
                   cell_dx, edge_cells, edge_nx, edge_ny, edge_len,
                   edge_flux, dt, num_cells)
       dt (arg 13) is set per step, not here. */
    SET_ARG_BUF(s->kern_update, 0,  s->buf_h);
    SET_ARG_BUF(s->kern_update, 1,  s->buf_hu);
    SET_ARG_BUF(s->kern_update, 2,  s->buf_hv);
    SET_ARG_BUF(s->kern_update, 3,  s->buf_cell_z);
    SET_ARG_BUF(s->kern_update, 4,  s->buf_cell_area);
    SET_ARG_BUF(s->kern_update, 5,  s->buf_cell_edges);
    SET_ARG_BUF(s->kern_update, 6,  s->buf_cell_manning);
    SET_ARG_BUF(s->kern_update, 7,  s->buf_cell_dx);
    SET_ARG_BUF(s->kern_update, 8,  s->buf_edge_cells);
    SET_ARG_BUF(s->kern_update, 9,  s->buf_edge_nx);
    SET_ARG_BUF(s->kern_update, 10, s->buf_edge_ny);
    SET_ARG_BUF(s->kern_update, 11, s->buf_edge_len);
    SET_ARG_BUF(s->kern_update, 12, s->buf_edge_flux);
    /* arg 13 = dt : set per step */
    SET_ARG_INT(s->kern_update, 14, s->num_cells);
    return SOLVER_OK;
}

/* ---- Helper: CFL time step computation on CPU ---- */

static float compute_cfl_dt(const Solver2D *s)
{
    float dt_min = s->params.max_dt;
    float g = s->params.gravity;
    float h_dry = s->params.h_dry;

    for (int i = 0; i < s->num_cells; i++) {
        float hi = s->host_h[i];
        if (hi < h_dry) continue;

        float u = s->host_hu[i] / hi;
        float v = s->host_hv[i] / hi;
        float speed = sqrtf(u * u + v * v);
        float wave  = speed + sqrtf(g * hi);

        if (wave > 1e-10f) {
            float dt_i = s->cell_dx[i] / wave;
            if (dt_i < dt_min) dt_min = dt_i;
        }
    }

    float dt = s->params.cfl * dt_min;

    /* Clamp */
    if (dt < s->params.min_dt) dt = s->params.min_dt;
    if (dt > s->params.max_dt) dt = s->params.max_dt;

    return dt;
}

/* ---- Public API --------------------------------------------------------- */

Solver2D_Params solver2d_default_params(void)
{
    Solver2D_Params p;
    p.cfl     = 0.5f;
    p.h_dry   = 1e-4f;
    p.max_dt  = 10.0f;
    p.min_dt  = 1e-8f;
    p.gravity = 9.81f;
    return p;
}

int solver2d_init(const Mesh2D *mesh, GPU_Context *gpu,
                  const Solver2D_Params *params, Solver2D **out)
{
    if (!mesh || !gpu || !out) return SOLVER_ERR_NULL_PTR;

    Solver2D *s = (Solver2D *)calloc(1, sizeof(Solver2D));
    if (!s) return SOLVER_ERR_ALLOC;

    s->mesh = mesh;
    s->gpu  = gpu;
    s->params = params ? *params : solver2d_default_params();
    s->sim_time   = 0.0;
    s->step_count = 0;

    s->num_cells = mesh->num_cells;
    s->num_edges = mesh->num_edges;
    s->num_ghost = mesh->num_ghost_cells;
    s->num_total = mesh->num_cells + mesh->num_ghost_cells;

    int rc;

    /* ---- Precompute cell_dx (inscribed circle diameter) ---- */
    s->cell_dx = (float *)malloc(s->num_cells * sizeof(float));
    if (!s->cell_dx) { free(s); return SOLVER_ERR_ALLOC; }
    compute_cell_dx(mesh, s->cell_dx);

    /* ---- Allocate host staging buffers ---- */
    s->host_h  = (float *)calloc(s->num_total, sizeof(float));
    s->host_hu = (float *)calloc(s->num_total, sizeof(float));
    s->host_hv = (float *)calloc(s->num_total, sizeof(float));
    s->host_bc_values = (float *)calloc(s->num_ghost > 0 ? s->num_ghost * 2 : 1,
                                        sizeof(float));
    if (!s->host_h || !s->host_hu || !s->host_hv || !s->host_bc_values) {
        solver2d_destroy(&s);
        return SOLVER_ERR_ALLOC;
    }
    s->host_state_valid = 0;
    s->bc_dirty = 0;

    /* ---- Compile GPU kernels ---- */
    /* Inject GRAVITY and H_DRY as build-time defines so kernels match host params */
    char build_opts[256];
    snprintf(build_opts, sizeof(build_opts),
             "-cl-fast-relaxed-math -DGRAVITY=%.8ff -DH_DRY=%.8ef",
             (double)s->params.gravity, (double)s->params.h_dry);

    char *build_log = NULL;
    GPU_Error gerr = gpu_program_build(gpu, KERNELS_CL_SOURCE,
                                       build_opts,
                                       &s->program, &build_log);
    if (gerr != GPU_OK) {
        if (build_log) {
            fprintf(stderr, "SWMM2D solver kernel build failed:\n%s\n",
                    build_log);
            free(build_log);
        }
        solver2d_destroy(&s);
        return SOLVER_ERR_BUILD;
    }
    if (build_log) free(build_log);

    gerr = gpu_kernel_create(s->program, "ghost_cells", &s->kern_ghost);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }

    gerr = gpu_kernel_create(s->program, "edge_flux", &s->kern_flux);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }

    gerr = gpu_kernel_create(s->program, "cell_update", &s->kern_update);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }

    /* ---- Allocate GPU state buffers (extended size) ---- */
    size_t total_f = (size_t)s->num_total * sizeof(float);
    gerr = gpu_buffer_create(gpu, GPU_MEM_READ_WRITE, total_f, &s->buf_h);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }
    gerr = gpu_buffer_create(gpu, GPU_MEM_READ_WRITE, total_f, &s->buf_hu);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }
    gerr = gpu_buffer_create(gpu, GPU_MEM_READ_WRITE, total_f, &s->buf_hv);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }

    /* ---- Upload mesh geometry to GPU ---- */

    /* cell_z: extended buffer [num_total]. Real cells from mesh->cell_z,
       ghost cells from mesh->ghost_z. */
    {
        float *ext_z = (float *)malloc(s->num_total * sizeof(float));
        if (!ext_z) { solver2d_destroy(&s); return SOLVER_ERR_ALLOC; }
        memcpy(ext_z, mesh->cell_z, s->num_cells * sizeof(float));
        if (s->num_ghost > 0) {
            memcpy(ext_z + s->num_cells, mesh->ghost_z,
                   s->num_ghost * sizeof(float));
        }
        rc = upload_float_buffer(gpu, ext_z, s->num_total,
                                 GPU_MEM_READ_ONLY, &s->buf_cell_z);
        free(ext_z);
        if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }
    }

    rc = upload_float_buffer(gpu, mesh->cell_area, s->num_cells,
                             GPU_MEM_READ_ONLY, &s->buf_cell_area);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_int_buffer(gpu, mesh->cell_edges, s->num_cells * 3,
                           GPU_MEM_READ_ONLY, &s->buf_cell_edges);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_float_buffer(gpu, mesh->cell_manning, s->num_cells,
                             GPU_MEM_READ_ONLY, &s->buf_cell_manning);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_float_buffer(gpu, s->cell_dx, s->num_cells,
                             GPU_MEM_READ_ONLY, &s->buf_cell_dx);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_int_buffer(gpu, mesh->edge_cells, s->num_edges * 2,
                           GPU_MEM_READ_ONLY, &s->buf_edge_cells);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_float_buffer(gpu, mesh->edge_nx, s->num_edges,
                             GPU_MEM_READ_ONLY, &s->buf_edge_nx);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_float_buffer(gpu, mesh->edge_ny, s->num_edges,
                             GPU_MEM_READ_ONLY, &s->buf_edge_ny);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_float_buffer(gpu, mesh->edge_len, s->num_edges,
                             GPU_MEM_READ_ONLY, &s->buf_edge_len);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = upload_int_buffer(gpu, mesh->edge_bc, s->num_edges,
                           GPU_MEM_READ_ONLY, &s->buf_edge_bc);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    /* Ghost edge mapping */
    if (s->num_ghost > 0) {
        rc = upload_int_buffer(gpu, mesh->ghost_edge, s->num_ghost,
                               GPU_MEM_READ_ONLY, &s->buf_ghost_edge);
        if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }
    } else {
        /* Create a minimal 1-element buffer to avoid NULL kernel args */
        int dummy = 0;
        rc = upload_int_buffer(gpu, &dummy, 1,
                               GPU_MEM_READ_ONLY, &s->buf_ghost_edge);
        if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }
    }

    /* BC values buffer */
    {
        size_t bc_count = s->num_ghost > 0 ? (size_t)s->num_ghost * 2 : 1;
        gerr = gpu_buffer_create(gpu, GPU_MEM_READ_ONLY,
                                 bc_count * sizeof(float), &s->buf_bc_values);
        if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }
        /* Upload initial zeros */
        gerr = gpu_buffer_write(gpu, s->buf_bc_values, 0,
                                bc_count * sizeof(float), s->host_bc_values);
        if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }
    }

    /* Edge flux buffer */
    gerr = gpu_buffer_create(gpu, GPU_MEM_READ_WRITE,
                             (size_t)s->num_edges * 3 * sizeof(float),
                             &s->buf_edge_flux);
    if (gerr != GPU_OK) { solver2d_destroy(&s); return SOLVER_ERR_GPU; }

    /* ---- Set static kernel arguments ---- */
    rc = set_ghost_kernel_args(s);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = set_flux_kernel_args(s);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    rc = set_update_kernel_args(s);
    if (rc != SOLVER_OK) { solver2d_destroy(&s); return rc; }

    *out = s;
    return SOLVER_OK;
}

void solver2d_destroy(Solver2D **solver)
{
    if (!solver || !*solver) return;
    Solver2D *s = *solver;

    /* Free GPU kernels */
    if (s->kern_ghost)  gpu_kernel_free(s->kern_ghost);
    if (s->kern_flux)   gpu_kernel_free(s->kern_flux);
    if (s->kern_update) gpu_kernel_free(s->kern_update);

    /* Free GPU program */
    if (s->program) gpu_program_free(s->program);

    /* Free GPU state buffers */
    if (s->buf_h)  gpu_buffer_free(s->buf_h);
    if (s->buf_hu) gpu_buffer_free(s->buf_hu);
    if (s->buf_hv) gpu_buffer_free(s->buf_hv);

    /* Free GPU geometry buffers */
    if (s->buf_cell_z)       gpu_buffer_free(s->buf_cell_z);
    if (s->buf_cell_area)    gpu_buffer_free(s->buf_cell_area);
    if (s->buf_cell_edges)   gpu_buffer_free(s->buf_cell_edges);
    if (s->buf_cell_manning) gpu_buffer_free(s->buf_cell_manning);
    if (s->buf_cell_dx)      gpu_buffer_free(s->buf_cell_dx);
    if (s->buf_edge_cells)   gpu_buffer_free(s->buf_edge_cells);
    if (s->buf_edge_nx)      gpu_buffer_free(s->buf_edge_nx);
    if (s->buf_edge_ny)      gpu_buffer_free(s->buf_edge_ny);
    if (s->buf_edge_len)     gpu_buffer_free(s->buf_edge_len);
    if (s->buf_edge_bc)      gpu_buffer_free(s->buf_edge_bc);
    if (s->buf_ghost_edge)   gpu_buffer_free(s->buf_ghost_edge);
    if (s->buf_bc_values)    gpu_buffer_free(s->buf_bc_values);
    if (s->buf_edge_flux)    gpu_buffer_free(s->buf_edge_flux);

    /* Free host buffers */
    free(s->cell_dx);
    free(s->host_h);
    free(s->host_hu);
    free(s->host_hv);
    free(s->host_bc_values);

    free(s);
    *solver = NULL;
}

int solver2d_set_state(Solver2D *solver,
                       const float *h, const float *hu, const float *hv)
{
    if (!solver) return SOLVER_ERR_NULL_PTR;
    if (!h) return SOLVER_ERR_NULL_PTR;

    /* Copy into host staging (real cells only; ghost cells are zero-filled) */
    memcpy(solver->host_h, h, solver->num_cells * sizeof(float));
    memset(solver->host_h + solver->num_cells, 0,
           solver->num_ghost * sizeof(float));

    if (hu) {
        memcpy(solver->host_hu, hu, solver->num_cells * sizeof(float));
    } else {
        memset(solver->host_hu, 0, solver->num_cells * sizeof(float));
    }
    memset(solver->host_hu + solver->num_cells, 0,
           solver->num_ghost * sizeof(float));

    if (hv) {
        memcpy(solver->host_hv, hv, solver->num_cells * sizeof(float));
    } else {
        memset(solver->host_hv, 0, solver->num_cells * sizeof(float));
    }
    memset(solver->host_hv + solver->num_cells, 0,
           solver->num_ghost * sizeof(float));

    /* Upload to GPU */
    size_t total_bytes = (size_t)solver->num_total * sizeof(float);
    GPU_Error err;

    err = gpu_buffer_write(solver->gpu, solver->buf_h, 0,
                           total_bytes, solver->host_h);
    if (err != GPU_OK) return SOLVER_ERR_GPU;

    err = gpu_buffer_write(solver->gpu, solver->buf_hu, 0,
                           total_bytes, solver->host_hu);
    if (err != GPU_OK) return SOLVER_ERR_GPU;

    err = gpu_buffer_write(solver->gpu, solver->buf_hv, 0,
                           total_bytes, solver->host_hv);
    if (err != GPU_OK) return SOLVER_ERR_GPU;

    solver->host_state_valid = 1;
    solver->sim_time = 0.0;
    solver->step_count = 0;

    return SOLVER_OK;
}

int solver2d_set_bc_values(Solver2D *solver, const float *values)
{
    if (!solver) return SOLVER_ERR_NULL_PTR;
    if (!values) return SOLVER_ERR_NULL_PTR;
    if (solver->num_ghost <= 0) return SOLVER_OK;

    memcpy(solver->host_bc_values, values,
           solver->num_ghost * 2 * sizeof(float));
    solver->bc_dirty = 1;
    return SOLVER_OK;
}

int solver2d_step(Solver2D *solver, float *out_dt)
{
    if (!solver) return SOLVER_ERR_NULL_PTR;

    GPU_Error gerr;

    /* ---- Read state back for CFL computation if needed ---- */
    if (!solver->host_state_valid) {
        size_t total_bytes = (size_t)solver->num_total * sizeof(float);
        gerr = gpu_buffer_read(solver->gpu, solver->buf_h, 0,
                               total_bytes, solver->host_h);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
        gerr = gpu_buffer_read(solver->gpu, solver->buf_hu, 0,
                               total_bytes, solver->host_hu);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
        gerr = gpu_buffer_read(solver->gpu, solver->buf_hv, 0,
                               total_bytes, solver->host_hv);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
        gerr = gpu_finish(solver->gpu);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
        solver->host_state_valid = 1;
    }

    /* ---- Compute CFL-limited time step ---- */
    float dt = compute_cfl_dt(solver);
    if (out_dt) *out_dt = dt;

    /* ---- Upload BC values if dirty ---- */
    if (solver->bc_dirty && solver->num_ghost > 0) {
        gerr = gpu_buffer_write(solver->gpu, solver->buf_bc_values, 0,
                                solver->num_ghost * 2 * sizeof(float),
                                solver->host_bc_values);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
        solver->bc_dirty = 0;
    }

    /* ---- Kernel 1: Ghost cells ---- */
    if (solver->num_ghost > 0) {
        size_t ghost_global = round_up(solver->num_ghost, LOCAL_SIZE);
        gerr = gpu_kernel_launch(solver->gpu, solver->kern_ghost,
                                 ghost_global, LOCAL_SIZE);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
    }

    /* ---- Kernel 2: Edge flux ---- */
    {
        size_t flux_global = round_up(solver->num_edges, LOCAL_SIZE);
        gerr = gpu_kernel_launch(solver->gpu, solver->kern_flux,
                                 flux_global, LOCAL_SIZE);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
    }

    /* ---- Kernel 3: Cell update ---- */
    {
        /* Set the per-step dt argument (arg index 13) */
        SET_ARG_FLOAT(solver->kern_update, 13, dt);

        size_t update_global = round_up(solver->num_cells, LOCAL_SIZE);
        gerr = gpu_kernel_launch(solver->gpu, solver->kern_update,
                                 update_global, LOCAL_SIZE);
        if (gerr != GPU_OK) return SOLVER_ERR_GPU;
    }

    /* ---- Finish GPU work ---- */
    gerr = gpu_finish(solver->gpu);
    if (gerr != GPU_OK) return SOLVER_ERR_GPU;

    /* ---- Advance simulation time ---- */
    solver->sim_time += (double)dt;
    solver->step_count++;
    solver->host_state_valid = 0;  /* GPU state has changed */

    return SOLVER_OK;
}

int solver2d_advance(Solver2D *solver, double target_time, int *out_steps)
{
    if (!solver) return SOLVER_ERR_NULL_PTR;

    int steps = 0;
    int rc;
    float saved_max_dt = solver->params.max_dt;

    while (solver->sim_time < target_time) {
        double remaining = target_time - solver->sim_time;

        /* If remaining time is negligible, stop */
        if (remaining < (double)solver->params.min_dt) break;

        /* Clamp max_dt so the step does not overshoot the target time */
        if (remaining < (double)saved_max_dt) {
            solver->params.max_dt = (float)remaining;
        } else {
            solver->params.max_dt = saved_max_dt;
        }

        float dt;
        rc = solver2d_step(solver, &dt);
        if (rc != SOLVER_OK) {
            solver->params.max_dt = saved_max_dt;
            return rc;
        }
        steps++;
    }

    solver->params.max_dt = saved_max_dt;
    if (out_steps) *out_steps = steps;
    return SOLVER_OK;
}

int solver2d_read_state(Solver2D *solver)
{
    if (!solver) return SOLVER_ERR_NULL_PTR;

    if (solver->host_state_valid) return SOLVER_OK;

    size_t total_bytes = (size_t)solver->num_total * sizeof(float);
    GPU_Error gerr;

    gerr = gpu_buffer_read(solver->gpu, solver->buf_h, 0,
                           total_bytes, solver->host_h);
    if (gerr != GPU_OK) return SOLVER_ERR_GPU;

    gerr = gpu_buffer_read(solver->gpu, solver->buf_hu, 0,
                           total_bytes, solver->host_hu);
    if (gerr != GPU_OK) return SOLVER_ERR_GPU;

    gerr = gpu_buffer_read(solver->gpu, solver->buf_hv, 0,
                           total_bytes, solver->host_hv);
    if (gerr != GPU_OK) return SOLVER_ERR_GPU;

    gerr = gpu_finish(solver->gpu);
    if (gerr != GPU_OK) return SOLVER_ERR_GPU;

    solver->host_state_valid = 1;
    return SOLVER_OK;
}

const float *solver2d_get_depth(const Solver2D *solver)
{
    if (!solver || !solver->host_state_valid) return NULL;
    return solver->host_h;
}

const float *solver2d_get_hu(const Solver2D *solver)
{
    if (!solver || !solver->host_state_valid) return NULL;
    return solver->host_hu;
}

const float *solver2d_get_hv(const Solver2D *solver)
{
    if (!solver || !solver->host_state_valid) return NULL;
    return solver->host_hv;
}

int solver2d_compute_variable(const Solver2D *solver, int var_id, float *out)
{
    if (!solver || !out) return SOLVER_ERR_NULL_PTR;
    if (!solver->host_state_valid) return SOLVER_ERR_STATE;

    const float *h  = solver->host_h;
    const float *hu = solver->host_hu;
    const float *hv = solver->host_hv;
    float h_dry = solver->params.h_dry;
    float g     = solver->params.gravity;
    int nc      = solver->num_cells;

    switch (var_id) {
    case SOLVER_VAR_VELOCITY_X:
        for (int i = 0; i < nc; i++)
            out[i] = (h[i] > h_dry) ? hu[i] / h[i] : 0.0f;
        break;

    case SOLVER_VAR_VELOCITY_Y:
        for (int i = 0; i < nc; i++)
            out[i] = (h[i] > h_dry) ? hv[i] / h[i] : 0.0f;
        break;

    case SOLVER_VAR_SPEED:
        for (int i = 0; i < nc; i++) {
            if (h[i] > h_dry) {
                float u = hu[i] / h[i];
                float v = hv[i] / h[i];
                out[i] = sqrtf(u * u + v * v);
            } else {
                out[i] = 0.0f;
            }
        }
        break;

    case SOLVER_VAR_FROUDE:
        for (int i = 0; i < nc; i++) {
            if (h[i] > h_dry) {
                float u = hu[i] / h[i];
                float v = hv[i] / h[i];
                float spd = sqrtf(u * u + v * v);
                float c   = sqrtf(g * h[i]);
                out[i] = spd / c;
            } else {
                out[i] = 0.0f;
            }
        }
        break;

    case SOLVER_VAR_WSE:
        for (int i = 0; i < nc; i++) {
            out[i] = h[i] + solver->mesh->cell_z[i];
        }
        break;

    default:
        return SOLVER_ERR_INVALID;
    }

    return SOLVER_OK;
}

double solver2d_get_time(const Solver2D *solver)
{
    if (!solver) return 0.0;
    return solver->sim_time;
}
