/**
 * @file gpu_opencl.c
 * @brief OpenCL backend for the SWMM2D GPU abstraction layer.
 *
 * Implements all functions declared in gpu.h using the OpenCL 1.2 API,
 * which is the widest-supported version across NVIDIA, AMD, Intel, and
 * Apple Silicon (via deprecated but functional drivers).
 *
 * OpenCL is loaded dynamically at runtime via opencl_loader so that the
 * application has no hard link-time dependency on any OpenCL SDK.  If the
 * OpenCL library is not present on the user's system, gpu_init() returns
 * GPU_ERR_NO_PLATFORM and the caller can fall back to a CPU solver.
 */

#ifdef SWMM2D_USE_OPENCL

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "gpu.h"
#include "opencl_loader.h"

/* ---- Dynamically-loaded function table ---------------------------------- */

/* Not thread-safe: gpu_init() / gpu_shutdown() must be called from a single
 * thread.  Only one GPU_Context is supported at a time. */
static OCL_Functions ocl;
static int           ocl_loaded = 0;

/* ---- Internal structures ------------------------------------------------ */

struct GPU_Context_S {
    cl_platform_id   platform;
    cl_device_id     device;
    cl_context       context;
    cl_command_queue  queue;
    char             device_name[256];
};

struct GPU_Program_S {
    cl_program   program;
    GPU_Context *ctx;
};

struct GPU_Kernel_S {
    cl_kernel    kernel;
    GPU_Context *ctx;
};

struct GPU_Buffer_S {
    cl_mem       mem;
    GPU_Context *ctx;
};

/* ---- Helpers ------------------------------------------------------------ */

static cl_mem_flags mem_flags_to_cl(GPU_MemFlags flags)
{
    switch (flags) {
        case GPU_MEM_READ_ONLY:  return CL_MEM_READ_ONLY;
        case GPU_MEM_WRITE_ONLY: return CL_MEM_WRITE_ONLY;
        default:                 return CL_MEM_READ_WRITE;
    }
}

/* ---- Context lifecycle -------------------------------------------------- */

GPU_Error gpu_init(GPU_Context **out)
{
    cl_int         err;
    cl_platform_id platform;
    cl_device_id   device;
    cl_uint        num;

    *out = NULL;

    /* Load OpenCL dynamically on first call */
    if (!ocl_loaded) {
        if (ocl_load(&ocl) != 0)
            return GPU_ERR_NO_PLATFORM;
        ocl_loaded = 1;
    }

    /* Pick the first available platform */
    err = ocl.GetPlatformIDs(1, &platform, &num);
    if (err != CL_SUCCESS || num == 0)
        return GPU_ERR_NO_PLATFORM;

    /* Prefer a GPU device; fall back to CPU if none found */
    err = ocl.GetDeviceIDs(platform, CL_DEVICE_TYPE_GPU, 1, &device, &num);
    if (err != CL_SUCCESS || num == 0) {
        err = ocl.GetDeviceIDs(platform, CL_DEVICE_TYPE_CPU, 1, &device, &num);
        if (err != CL_SUCCESS || num == 0)
            return GPU_ERR_NO_DEVICE;
    }

    GPU_Context *ctx = (GPU_Context *)calloc(1, sizeof(GPU_Context));
    if (!ctx)
        return GPU_ERR_MEMORY;

    ctx->platform = platform;
    ctx->device   = device;

    ocl.GetDeviceInfo(device, CL_DEVICE_NAME,
                      sizeof(ctx->device_name), ctx->device_name, NULL);

    ctx->context = ocl.CreateContext(NULL, 1, &device, NULL, NULL, &err);
    if (err != CL_SUCCESS) {
        free(ctx);
        return GPU_ERR_CONTEXT;
    }

    /* Use OpenCL 1.2 compatible queue creation */
    ctx->queue = ocl.CreateCommandQueue(ctx->context, device, 0, &err);
    if (err != CL_SUCCESS) {
        ocl.ReleaseContext(ctx->context);
        free(ctx);
        return GPU_ERR_QUEUE;
    }

    *out = ctx;
    return GPU_OK;
}

void gpu_shutdown(GPU_Context *ctx)
{
    if (!ctx) return;
    ocl.Finish(ctx->queue);
    ocl.ReleaseCommandQueue(ctx->queue);
    ocl.ReleaseContext(ctx->context);
    free(ctx);

    /* Unload the OpenCL library and reset state so gpu_init() can reload.
     * NOTE: only one GPU_Context is supported at a time. */
    ocl_unload();
    memset(&ocl, 0, sizeof(ocl));
    ocl_loaded = 0;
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
    cl_int err;

    if (build_log) *build_log = NULL;
    *out = NULL;

    if (!ctx) return GPU_ERR_NOT_INIT;

    size_t len = strlen(source);
    cl_program prog = ocl.CreateProgramWithSource(
        ctx->context, 1, &source, &len, &err);
    if (err != CL_SUCCESS)
        return GPU_ERR_BUILD;

    err = ocl.BuildProgram(prog, 1, &ctx->device, options, NULL, NULL);
    if (err != CL_SUCCESS) {
        if (build_log) {
            size_t log_size;
            ocl.GetProgramBuildInfo(prog, ctx->device,
                                    CL_PROGRAM_BUILD_LOG, 0, NULL, &log_size);
            *build_log = (char *)malloc(log_size + 1);
            if (*build_log) {
                ocl.GetProgramBuildInfo(prog, ctx->device,
                                        CL_PROGRAM_BUILD_LOG,
                                        log_size, *build_log, NULL);
                (*build_log)[log_size] = '\0';
            }
        }
        ocl.ReleaseProgram(prog);
        return GPU_ERR_BUILD;
    }

    GPU_Program *p = (GPU_Program *)calloc(1, sizeof(GPU_Program));
    if (!p) {
        ocl.ReleaseProgram(prog);
        return GPU_ERR_MEMORY;
    }
    p->program = prog;
    p->ctx     = ctx;

    *out = p;
    return GPU_OK;
}

void gpu_program_free(GPU_Program *program)
{
    if (!program) return;
    ocl.ReleaseProgram(program->program);
    free(program);
}

GPU_Error gpu_kernel_create(GPU_Program *program,
                            const char  *name,
                            GPU_Kernel **out)
{
    cl_int err;
    *out = NULL;

    cl_kernel k = ocl.CreateKernel(program->program, name, &err);
    if (err != CL_SUCCESS)
        return GPU_ERR_KERNEL;

    GPU_Kernel *kernel = (GPU_Kernel *)calloc(1, sizeof(GPU_Kernel));
    if (!kernel) {
        ocl.ReleaseKernel(k);
        return GPU_ERR_MEMORY;
    }
    kernel->kernel = k;
    kernel->ctx    = program->ctx;

    *out = kernel;
    return GPU_OK;
}

void gpu_kernel_free(GPU_Kernel *kernel)
{
    if (!kernel) return;
    ocl.ReleaseKernel(kernel->kernel);
    free(kernel);
}

GPU_Error gpu_kernel_set_arg(GPU_Kernel *kernel,
                             unsigned    index,
                             size_t      size,
                             const void *value)
{
    cl_int err = ocl.SetKernelArg(kernel->kernel, index, size, value);
    return (err == CL_SUCCESS) ? GPU_OK : GPU_ERR_KERNEL;
}

GPU_Error gpu_kernel_launch(GPU_Context *ctx,
                            GPU_Kernel  *kernel,
                            size_t       global_size,
                            size_t       local_size)
{
    size_t *local_ptr = (local_size > 0) ? &local_size : NULL;
    cl_int err = ocl.EnqueueNDRangeKernel(
        ctx->queue, kernel->kernel, 1, NULL,
        &global_size, local_ptr, 0, NULL, NULL);
    return (err == CL_SUCCESS) ? GPU_OK : GPU_ERR_LAUNCH;
}

/* ---- Device memory ------------------------------------------------------ */

GPU_Error gpu_buffer_create(GPU_Context  *ctx,
                            GPU_MemFlags  flags,
                            size_t        size,
                            GPU_Buffer  **out)
{
    cl_int err;
    *out = NULL;

    cl_mem mem = ocl.CreateBuffer(ctx->context, mem_flags_to_cl(flags),
                                  size, NULL, &err);
    if (err != CL_SUCCESS)
        return GPU_ERR_MEMORY;

    GPU_Buffer *buf = (GPU_Buffer *)calloc(1, sizeof(GPU_Buffer));
    if (!buf) {
        ocl.ReleaseMemObject(mem);
        return GPU_ERR_MEMORY;
    }
    buf->mem = mem;
    buf->ctx = ctx;

    *out = buf;
    return GPU_OK;
}

void gpu_buffer_free(GPU_Buffer *buffer)
{
    if (!buffer) return;
    ocl.ReleaseMemObject(buffer->mem);
    free(buffer);
}

GPU_Error gpu_buffer_write(GPU_Context *ctx,
                           GPU_Buffer  *buffer,
                           size_t       offset,
                           size_t       size,
                           const void  *host_ptr)
{
    cl_int err = ocl.EnqueueWriteBuffer(
        ctx->queue, buffer->mem, CL_TRUE,
        offset, size, host_ptr, 0, NULL, NULL);
    return (err == CL_SUCCESS) ? GPU_OK : GPU_ERR_MEMORY;
}

GPU_Error gpu_buffer_read(GPU_Context *ctx,
                          GPU_Buffer  *buffer,
                          size_t       offset,
                          size_t       size,
                          void        *host_ptr)
{
    cl_int err = ocl.EnqueueReadBuffer(
        ctx->queue, buffer->mem, CL_TRUE,
        offset, size, host_ptr, 0, NULL, NULL);
    return (err == CL_SUCCESS) ? GPU_OK : GPU_ERR_MEMORY;
}

/* ---- Synchronisation ---------------------------------------------------- */

GPU_Error gpu_finish(GPU_Context *ctx)
{
    if (!ctx) return GPU_ERR_NOT_INIT;
    cl_int err = ocl.Finish(ctx->queue);
    return (err == CL_SUCCESS) ? GPU_OK : GPU_ERR_LAUNCH;
}

#endif /* SWMM2D_USE_OPENCL */
