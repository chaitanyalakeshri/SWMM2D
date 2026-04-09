/**
 * @file gpu_cpu.c
 * @brief CPU fallback backend for the SWMM2D GPU abstraction layer.
 *
 * Implements all functions declared in gpu.h using plain C loops.
 * Active when SWMM2D_USE_OPENCL is NOT defined (i.e. the CPU-only build).
 * Both gpu_opencl.c and gpu_cpu.c are picked up by CMake glob on
 * src/swmm2d/gpu/*.c — compilation guards ensure only one is active.
 */

#ifndef SWMM2D_USE_OPENCL

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "gpu.h"

/* ---- Internal types ----------------------------------------------------- */

typedef enum { CPU_ARG_BUFFER, CPU_ARG_SCALAR } CPU_ArgType;

/* ---- Internal structures ------------------------------------------------ */

struct GPU_Context_S {
    char device_name[256];  /* "CPU (fallback)" */
};

struct GPU_Program_S {
    float gravity;  /* parsed from build options */
    float h_dry;    /* parsed from build options */
};

struct GPU_Buffer_S {
    void  *data;
    size_t size;
};

struct GPU_Kernel_S {
    void (*exec)(void **args, size_t global_size, float gravity, float h_dry);
    void       *args[16];
    CPU_ArgType arg_type[16];
    size_t      arg_sizes[16];
    int         num_args_set;
    float       gravity;
    float       h_dry;
    unsigned    buffer_mask;  /* bitmask: bit i set => arg i is a buffer */
};

/* ---- CPU kernel function prototypes ------------------------------------- */

static void cpu_ghost_cells(void **args, size_t global_size, float GRAVITY, float H_DRY);
static void cpu_edge_flux(void **args, size_t global_size, float GRAVITY, float H_DRY);
static void cpu_cell_update(void **args, size_t global_size, float GRAVITY, float H_DRY);

/* ---- Kernel lookup table ------------------------------------------------ */

typedef struct {
    const char *name;
    void (*exec)(void **args, size_t global_size, float gravity, float h_dry);
    unsigned buffer_mask;
} CPU_KernelEntry;

/*
 * Buffer masks (bit i set => arg i is a buffer):
 *   ghost_cells: args 0-9 buffers, 10-11 scalars  => 0x3FF
 *   edge_flux:   args 0-8 buffers, 9 scalar        => 0x1FF
 *   cell_update: args 0-12 buffers, 13-14 scalars   => 0x1FFF
 */
static const CPU_KernelEntry cpu_kernel_table[] = {
    { "ghost_cells", cpu_ghost_cells, 0x3FFu  },
    { "edge_flux",   cpu_edge_flux,   0x1FFu  },
    { "cell_update", cpu_cell_update, 0x1FFFu },
    { NULL, NULL, 0 }
};

/* ---- Context lifecycle -------------------------------------------------- */

GPU_Error gpu_init(GPU_Context **out)
{
    *out = NULL;
    GPU_Context *ctx = (GPU_Context *)calloc(1, sizeof(GPU_Context));
    if (!ctx) return GPU_ERR_MEMORY;

    strncpy(ctx->device_name, "CPU (fallback)", sizeof(ctx->device_name) - 1);
    ctx->device_name[sizeof(ctx->device_name) - 1] = '\0';

    *out = ctx;
    return GPU_OK;
}

void gpu_shutdown(GPU_Context *ctx)
{
    if (!ctx) return;
    free(ctx);
}

const char *gpu_device_name(const GPU_Context *ctx)
{
    return ctx ? ctx->device_name : "(no device)";
}

/* ---- Program / kernel management ---------------------------------------- */

GPU_Error gpu_program_build(GPU_Context  *ctx,
                            const char   *source,
                            const char   *options,
                            GPU_Program **out,
                            char        **build_log)
{
    if (build_log) *build_log = NULL;
    *out = NULL;

    if (!ctx) return GPU_ERR_NOT_INIT;

    (void)source;  /* CPU backend ignores kernel source */

    GPU_Program *p = (GPU_Program *)calloc(1, sizeof(GPU_Program));
    if (!p) return GPU_ERR_MEMORY;

    /* Defaults */
    p->gravity = 9.81f;
    p->h_dry   = 1.0e-4f;

    /* Parse build options for -DGRAVITY=... and -DH_DRY=... */
    if (options) {
        const char *pos;
        pos = strstr(options, "-DGRAVITY=");
        if (pos) {
            float val;
            if (sscanf(pos, "-DGRAVITY=%f", &val) == 1)
                p->gravity = val;
        }
        pos = strstr(options, "-DH_DRY=");
        if (pos) {
            float val;
            if (sscanf(pos, "-DH_DRY=%f", &val) == 1)
                p->h_dry = val;
        }
    }

    *out = p;
    return GPU_OK;
}

void gpu_program_free(GPU_Program *program)
{
    if (!program) return;
    free(program);
}

GPU_Error gpu_kernel_create(GPU_Program  *program,
                            const char   *name,
                            GPU_Kernel  **out)
{
    *out = NULL;

    /* Look up kernel name in static table */
    const CPU_KernelEntry *entry = NULL;
    for (int i = 0; cpu_kernel_table[i].name != NULL; i++) {
        if (strcmp(cpu_kernel_table[i].name, name) == 0) {
            entry = &cpu_kernel_table[i];
            break;
        }
    }
    if (!entry) return GPU_ERR_KERNEL;

    GPU_Kernel *kernel = (GPU_Kernel *)calloc(1, sizeof(GPU_Kernel));
    if (!kernel) return GPU_ERR_MEMORY;

    kernel->exec         = entry->exec;
    kernel->buffer_mask  = entry->buffer_mask;
    kernel->gravity      = program->gravity;
    kernel->h_dry        = program->h_dry;
    kernel->num_args_set = 0;

    *out = kernel;
    return GPU_OK;
}

void gpu_kernel_free(GPU_Kernel *kernel)
{
    if (!kernel) return;
    /* Free any malloc'd scalar arg storage */
    for (int i = 0; i < 16; i++) {
        if (kernel->arg_type[i] == CPU_ARG_SCALAR && kernel->args[i] != NULL) {
            free(kernel->args[i]);
        }
    }
    free(kernel);
}

GPU_Error gpu_kernel_set_arg(GPU_Kernel *kernel,
                             unsigned    index,
                             size_t      size,
                             const void *value)
{
    if (index >= 16) return GPU_ERR_KERNEL;

    /* Free any previous scalar allocation at this index */
    if (kernel->arg_type[index] == CPU_ARG_SCALAR && kernel->args[index] != NULL) {
        free(kernel->args[index]);
        kernel->args[index] = NULL;
    }

    if (kernel->buffer_mask & (1u << index)) {
        /* Buffer argument: value points to a GPU_Buffer* */
        GPU_Buffer *buf = *(GPU_Buffer **)value;
        kernel->args[index]     = buf->data;
        kernel->arg_type[index] = CPU_ARG_BUFFER;
        kernel->arg_sizes[index] = size;
    } else {
        /* Scalar argument: malloc and copy */
        void *copy = malloc(size);
        if (!copy) return GPU_ERR_MEMORY;
        memcpy(copy, value, size);
        kernel->args[index]     = copy;
        kernel->arg_type[index] = CPU_ARG_SCALAR;
        kernel->arg_sizes[index] = size;
    }

    if ((int)index >= kernel->num_args_set)
        kernel->num_args_set = (int)index + 1;

    return GPU_OK;
}

GPU_Error gpu_kernel_launch(GPU_Context *ctx,
                            GPU_Kernel  *kernel,
                            size_t       global_size,
                            size_t       local_size)
{
    (void)ctx;
    (void)local_size;

    if (!kernel || !kernel->exec) return GPU_ERR_KERNEL;

    kernel->exec(kernel->args, global_size, kernel->gravity, kernel->h_dry);
    return GPU_OK;
}

/* ---- Device memory (CPU heap) ------------------------------------------- */

GPU_Error gpu_buffer_create(GPU_Context  *ctx,
                            GPU_MemFlags  flags,
                            size_t        size,
                            GPU_Buffer  **out)
{
    (void)ctx;
    (void)flags;

    *out = NULL;

    GPU_Buffer *buf = (GPU_Buffer *)calloc(1, sizeof(GPU_Buffer));
    if (!buf) return GPU_ERR_MEMORY;

    buf->data = calloc(1, size);
    if (!buf->data) {
        free(buf);
        return GPU_ERR_MEMORY;
    }
    buf->size = size;

    *out = buf;
    return GPU_OK;
}

void gpu_buffer_free(GPU_Buffer *buffer)
{
    if (!buffer) return;
    free(buffer->data);
    free(buffer);
}

GPU_Error gpu_buffer_write(GPU_Context *ctx,
                           GPU_Buffer  *buffer,
                           size_t       offset,
                           size_t       size,
                           const void  *host_ptr)
{
    (void)ctx;
    if (offset + size > buffer->size) return GPU_ERR_MEMORY;
    memcpy((char *)buffer->data + offset, host_ptr, size);
    return GPU_OK;
}

GPU_Error gpu_buffer_read(GPU_Context *ctx,
                          GPU_Buffer  *buffer,
                          size_t       offset,
                          size_t       size,
                          void        *host_ptr)
{
    (void)ctx;
    if (offset + size > buffer->size) return GPU_ERR_MEMORY;
    memcpy(host_ptr, (char *)buffer->data + offset, size);
    return GPU_OK;
}

/* ---- Synchronisation ---------------------------------------------------- */

GPU_Error gpu_finish(GPU_Context *ctx)
{
    (void)ctx;
    return GPU_OK;
}

/* ========================================================================= */
/* CPU kernel implementations                                                */
/* ========================================================================= */

static const float DENOM_EPS = 1.0e-12f;

/* ---- Ghost cell kernel -------------------------------------------------- */

static void cpu_ghost_cells(void **args, size_t global_size, float GRAVITY, float H_DRY)
{
    float       *h          = (float *)args[0];
    float       *hu         = (float *)args[1];
    float       *hv         = (float *)args[2];
    const float *cell_z     = (const float *)args[3];
    const int   *ghost_edge = (const int *)args[4];
    const int   *edge_cells = (const int *)args[5];
    const int   *edge_bc    = (const int *)args[6];
    const float *edge_nx    = (const float *)args[7];
    const float *edge_ny    = (const float *)args[8];
    const float *bc_values  = (const float *)args[9];
    int num_cells       = *(const int *)args[10];
    int num_ghost_cells = *(const int *)args[11];

    (void)GRAVITY;

    for (int k = 0; k < (int)global_size; k++) {
        if (k >= num_ghost_cells) continue;

        int ghost_idx = num_cells + k;
        int eid       = ghost_edge[k];
        int bc_type   = edge_bc[eid];

        /* Find interior cell */
        int cL = edge_cells[eid * 2 + 0];
        int cR = edge_cells[eid * 2 + 1];
        int interior = (cL >= 0 && cL < num_cells) ? cL : cR;

        float h_int  = h[interior];
        float hu_int = hu[interior];
        float hv_int = hv[interior];

        float nx = edge_nx[eid];
        float ny = edge_ny[eid];

        /* Ensure normal points from interior toward ghost */
        if (cL == ghost_idx) {
            nx = -nx;
            ny = -ny;
        }

        float h_g, hu_g, hv_g;

        if (bc_type == 1) {
            /* WALL: reflect normal velocity, keep tangential */
            float un = hu_int * nx + hv_int * ny;
            h_g  = h_int;
            hu_g = hu_int - 2.0f * un * nx;
            hv_g = hv_int - 2.0f * un * ny;
        }
        else if (bc_type == 2) {
            /* NORMAL (free outflow): zero-gradient, copy interior */
            h_g  = h_int;
            hu_g = hu_int;
            hv_g = hv_int;
        }
        else if (bc_type == 3) {
            /* INFLOW: prescribed depth and unit discharge */
            float h_prescribed = bc_values[k * 2 + 0];
            float q_prescribed = bc_values[k * 2 + 1];
            h_g  = h_prescribed;
            hu_g = q_prescribed * nx;
            hv_g = q_prescribed * ny;
        }
        else if (bc_type == 4) {
            /* WLEVEL: prescribed water surface elevation */
            float eta_prescribed = bc_values[k * 2 + 0];
            float z_ghost = cell_z[ghost_idx];
            h_g = fmaxf(0.0f, eta_prescribed - z_ghost);
            /* Extrapolate velocity from interior */
            hu_g = hu_int;
            hv_g = hv_int;
        }
        else {
            /* Unknown BC -- treat as wall */
            float un = hu_int * nx + hv_int * ny;
            h_g  = h_int;
            hu_g = hu_int - 2.0f * un * nx;
            hv_g = hv_int - 2.0f * un * ny;
        }

        h[ghost_idx]  = h_g;
        hu[ghost_idx] = hu_g;
        hv[ghost_idx] = hv_g;
    }
}

/* ---- Edge flux kernel (HLLC with hydrostatic reconstruction) ------------ */

static void cpu_edge_flux(void **args, size_t global_size, float GRAVITY, float H_DRY)
{
    const float *h          = (const float *)args[0];
    const float *hu         = (const float *)args[1];
    const float *hv         = (const float *)args[2];
    const float *cell_z     = (const float *)args[3];
    const int   *edge_cells = (const int *)args[4];
    const float *edge_nx    = (const float *)args[5];
    const float *edge_ny    = (const float *)args[6];
    const float *edge_len   = (const float *)args[7];
    float       *edge_flux_buf = (float *)args[8];
    int num_edges = *(const int *)args[9];

    for (int eid = 0; eid < (int)global_size; eid++) {
        if (eid >= num_edges) continue;

        int cL = edge_cells[eid * 2 + 0];
        int cR = edge_cells[eid * 2 + 1];

        float nx = edge_nx[eid];
        float ny = edge_ny[eid];
        float len = edge_len[eid];

        /* Raw left/right states */
        float h_L  = h[cL];
        float hu_L = hu[cL];
        float hv_L = hv[cL];
        float z_L  = cell_z[cL];

        float h_R  = h[cR];
        float hu_R = hu[cR];
        float hv_R = hv[cR];
        float z_R  = cell_z[cR];

        /* Hydrostatic reconstruction */
        float eta_L = z_L + h_L;
        float eta_R = z_R + h_R;
        float z_edge = fmaxf(z_L, z_R);

        float hL_star = fmaxf(0.0f, eta_L - z_edge);
        float hR_star = fmaxf(0.0f, eta_R - z_edge);

        /* Reconstruct velocities */
        float uL, vL, uR, vR;
        if (hL_star > H_DRY && h_L > H_DRY) {
            uL = hu_L / h_L;
            vL = hv_L / h_L;
        } else {
            uL = 0.0f;
            vL = 0.0f;
            hL_star = 0.0f;
        }

        if (hR_star > H_DRY && h_R > H_DRY) {
            uR = hu_R / h_R;
            vR = hv_R / h_R;
        } else {
            uR = 0.0f;
            vR = 0.0f;
            hR_star = 0.0f;
        }

        /* Both sides dry -- zero flux */
        if (hL_star < H_DRY && hR_star < H_DRY) {
            edge_flux_buf[eid * 3 + 0] = 0.0f;
            edge_flux_buf[eid * 3 + 1] = 0.0f;
            edge_flux_buf[eid * 3 + 2] = 0.0f;
            continue;
        }

        /* Rotate to edge-normal frame */
        float unL = uL * nx + vL * ny;
        float utL = -uL * ny + vL * nx;
        float unR = uR * nx + vR * ny;
        float utR = -uR * ny + vR * nx;

        /* Wave speed estimates (Davis bounds) */
        float aL = sqrtf(GRAVITY * hL_star);
        float aR = sqrtf(GRAVITY * hR_star);
        float SL = fminf(unL - aL, unR - aR);
        float SR = fmaxf(unL + aL, unR + aR);

        /* Contact wave speed */
        float denom = hR_star * (unR - SR) - hL_star * (unL - SL);
        float SM;
        if (fabsf(denom) < DENOM_EPS) {
            SM = 0.5f * (SL + SR);
        } else {
            SM = (SL * hR_star * (unR - SR) - SR * hL_star * (unL - SL)) / denom;
        }

        /* Physical fluxes in normal frame */
        float fhL   = hL_star * unL;
        float fhunL = hL_star * unL * unL + 0.5f * GRAVITY * hL_star * hL_star;
        float fhutL = hL_star * unL * utL;

        float fhR   = hR_star * unR;
        float fhunR = hR_star * unR * unR + 0.5f * GRAVITY * hR_star * hR_star;
        float fhutR = hR_star * unR * utR;

        /* Conserved vectors in normal frame */
        float UhL   = hL_star;
        float UhunL = hL_star * unL;
        float UhutL = hL_star * utL;

        float UhR   = hR_star;
        float UhunR = hR_star * unR;
        float UhutR = hR_star * utR;

        /* Star-region states */
        float dSL = SL - SM;
        float dSR = SR - SM;
        float hstarL = (fabsf(dSL) > DENOM_EPS) ? hL_star * (SL - unL) / dSL : hL_star;
        float hstarR = (fabsf(dSR) > DENOM_EPS) ? hR_star * (SR - unR) / dSR : hR_star;

        float UstarL_h   = hstarL;
        float UstarL_hun = hstarL * SM;
        float UstarL_hut = hstarL * utL;

        float UstarR_h   = hstarR;
        float UstarR_hun = hstarR * SM;
        float UstarR_hut = hstarR * utR;

        /* HLLC flux selection */
        float Fh, Fhun, Fhut;

        if (SL >= 0.0f) {
            Fh   = fhL;
            Fhun = fhunL;
            Fhut = fhutL;
        } else if (SM >= 0.0f) {
            Fh   = fhL   + SL * (UstarL_h   - UhL);
            Fhun = fhunL + SL * (UstarL_hun - UhunL);
            Fhut = fhutL + SL * (UstarL_hut - UhutL);
        } else if (SR > 0.0f) {
            Fh   = fhR   + SR * (UstarR_h   - UhR);
            Fhun = fhunR + SR * (UstarR_hun - UhunR);
            Fhut = fhutR + SR * (UstarR_hut - UhutR);
        } else {
            Fh   = fhR;
            Fhun = fhunR;
            Fhut = fhutR;
        }

        /* Rotate flux back to Cartesian frame */
        float Fhu = Fhun * nx - Fhut * ny;
        float Fhv = Fhun * ny + Fhut * nx;

        /* Multiply by edge length */
        edge_flux_buf[eid * 3 + 0] = Fh  * len;
        edge_flux_buf[eid * 3 + 1] = Fhu * len;
        edge_flux_buf[eid * 3 + 2] = Fhv * len;
    }
}

/* ---- Cell update kernel ------------------------------------------------- */

static void cpu_cell_update(void **args, size_t global_size, float GRAVITY, float H_DRY)
{
    float       *h              = (float *)args[0];
    float       *hu_arr         = (float *)args[1];
    float       *hv_arr         = (float *)args[2];
    const float *cell_z         = (const float *)args[3];
    const float *cell_area      = (const float *)args[4];
    const int   *cell_edges     = (const int *)args[5];
    const float *cell_manning   = (const float *)args[6];
    const float *cell_dx        = (const float *)args[7];
    const int   *edge_cells     = (const int *)args[8];
    const float *edge_nx        = (const float *)args[9];
    const float *edge_ny        = (const float *)args[10];
    const float *edge_len       = (const float *)args[11];
    const float *edge_flux_buf  = (const float *)args[12];
    float dt          = *(const float *)args[13];
    int   num_cells   = *(const int *)args[14];

    for (int cid = 0; cid < (int)global_size; cid++) {
        if (cid >= num_cells) continue;

        float h_old  = h[cid];
        float hu_old = hu_arr[cid];
        float hv_old = hv_arr[cid];
        float z_c    = cell_z[cid];
        float area   = cell_area[cid];
        float inv_area = 1.0f / area;

        float sum_fh  = 0.0f;
        float sum_fhu = 0.0f;
        float sum_fhv = 0.0f;

        /* Accumulate fluxes and bed-slope corrections from the 3 edges */
        for (int j = 0; j < 3; j++) {
            int eid = cell_edges[cid * 3 + j];

            float fh  = edge_flux_buf[eid * 3 + 0];
            float fhu = edge_flux_buf[eid * 3 + 1];
            float fhv = edge_flux_buf[eid * 3 + 2];

            /* Determine sign: flux is defined left->right */
            int cL = edge_cells[eid * 2 + 0];
            float sign = (cL == cid) ? -1.0f : 1.0f;

            sum_fh  += sign * fh;
            sum_fhu += sign * fhu;
            sum_fhv += sign * fhv;

            /* Hydrostatic bed-slope correction */
            int cOther = (cL == cid) ? edge_cells[eid * 2 + 1] : cL;
            float z_other = cell_z[cOther];
            float z_e = fmaxf(z_c, z_other);
            float eta_c = z_c + h_old;
            float h_star_c = fmaxf(0.0f, eta_c - z_e);

            float Sp = 0.5f * GRAVITY * (h_old * h_old - h_star_c * h_star_c);
            float elen = edge_len[eid];

            /* Outward normal from this cell at this edge */
            float nx = edge_nx[eid];
            float ny = edge_ny[eid];
            float out_nx = (cL == cid) ? nx : -nx;
            float out_ny = (cL == cid) ? ny : -ny;

            sum_fhu += Sp * elen * out_nx;
            sum_fhv += Sp * elen * out_ny;
        }

        /* Forward Euler update */
        float h_new  = h_old  + dt * inv_area * sum_fh;
        float hu_new = hu_old + dt * inv_area * sum_fhu;
        float hv_new = hv_old + dt * inv_area * sum_fhv;

        /* Enforce non-negative depth */
        if (h_new < 0.0f) h_new = 0.0f;

        /* Zero momentum if dry */
        if (h_new < H_DRY) {
            hu_new = 0.0f;
            hv_new = 0.0f;
        } else {
            /* Semi-implicit Manning friction */
            float manning_n = cell_manning[cid];
            if (manning_n > 0.0f && h_old > H_DRY) {
                float u_old = hu_old / h_old;
                float v_old = hv_old / h_old;
                float speed = sqrtf(u_old * u_old + v_old * v_old);
                float h43 = powf(h_new, 4.0f / 3.0f);
                if (h43 > DENOM_EPS) {
                    float Cf = dt * GRAVITY * manning_n * manning_n * speed / h43;
                    float denom = 1.0f + Cf;
                    hu_new = hu_new / denom;
                    hv_new = hv_new / denom;
                }
            }
        }

        /* Write updated state */
        h[cid]      = h_new;
        hu_arr[cid] = hu_new;
        hv_arr[cid] = hv_new;
    }
}

#endif /* !SWMM2D_USE_OPENCL */
