/**
 * @file gpu.h
 * @brief GPU compute abstraction layer for SWMM2D.
 *
 * Provides a backend-agnostic interface for GPU operations.
 * The active backend (OpenCL or CPU fallback) is selected at build time
 * via the SWMM2D_GPU_BACKEND CMake option.
 *
 * PRECISION RULES (see docs/floating_point_precision.md):
 *   - All GPU kernel data MUST use float (FP32), NOT double (FP64).
 *   - The 2D solver MUST use water depth as the conserved variable,
 *     NOT water surface elevation. Using elevation causes precision
 *     loss at high-elevation sites due to catastrophic cancellation.
 *   - Use FP64 (double) ONLY for volume/mass balance accumulation on
 *     the CPU side and at the 1D-2D coupling boundary.
 *
 * Usage:
 *   GPU_Context ctx;
 *   if (gpu_init(&ctx) == GPU_OK) {
 *       // ... create buffers, enqueue kernels, etc.
 *       gpu_shutdown(&ctx);
 *   }
 */

#ifndef SWMM2D_GPU_H
#define SWMM2D_GPU_H

#include <stddef.h>

/* ---- Error codes -------------------------------------------------------- */

typedef enum {
    GPU_OK              =  0,
    GPU_ERR_NO_PLATFORM = -1,
    GPU_ERR_NO_DEVICE   = -2,
    GPU_ERR_CONTEXT     = -3,
    GPU_ERR_QUEUE       = -4,
    GPU_ERR_BUILD       = -5,
    GPU_ERR_KERNEL      = -6,
    GPU_ERR_MEMORY      = -7,
    GPU_ERR_LAUNCH      = -8,
    GPU_ERR_NOT_INIT    = -9
} GPU_Error;

/* ---- Memory flags ------------------------------------------------------- */

typedef enum {
    GPU_MEM_READ_ONLY  = 1,
    GPU_MEM_WRITE_ONLY = 2,
    GPU_MEM_READ_WRITE = 3
} GPU_MemFlags;

/* ---- Opaque handles ----------------------------------------------------- */

/** Opaque GPU context — holds platform, device, command queue, etc. */
typedef struct GPU_Context_S GPU_Context;

/** Opaque handle to a compiled GPU program (one or more kernels). */
typedef struct GPU_Program_S GPU_Program;

/** Opaque handle to a single kernel entry point. */
typedef struct GPU_Kernel_S GPU_Kernel;

/** Opaque handle to a device memory buffer. */
typedef struct GPU_Buffer_S GPU_Buffer;

/* ---- Context lifecycle -------------------------------------------------- */

/**
 * Initialise the GPU backend and select a compute device.
 * Returns GPU_OK on success. On failure the context is not usable.
 */
GPU_Error gpu_init(GPU_Context **ctx);

/**
 * Release all GPU resources and free the context.
 */
void gpu_shutdown(GPU_Context *ctx);

/**
 * Return a human-readable name for the selected device.
 * The pointer is valid until gpu_shutdown().
 */
const char *gpu_device_name(const GPU_Context *ctx);

/* ---- Program / kernel management ---------------------------------------- */

/**
 * Compile a program from OpenCL C source code.
 * @param ctx       Initialised GPU context.
 * @param source    Null-terminated kernel source string.
 * @param options   Compiler options (e.g. "-cl-fast-relaxed-math") or NULL.
 * @param program   Receives the compiled program handle on success.
 * @param build_log If non-NULL and compilation fails, receives a malloc'd
 *                  build log string. Caller must free() it.
 */
GPU_Error gpu_program_build(GPU_Context   *ctx,
                            const char    *source,
                            const char    *options,
                            GPU_Program  **program,
                            char         **build_log);

/**
 * Free a compiled program.
 */
void gpu_program_free(GPU_Program *program);

/**
 * Extract a named kernel from a compiled program.
 */
GPU_Error gpu_kernel_create(GPU_Program  *program,
                            const char   *name,
                            GPU_Kernel  **kernel);

/**
 * Free a kernel handle.
 */
void gpu_kernel_free(GPU_Kernel *kernel);

/**
 * Set a kernel argument.
 * @param index  Argument index (0-based).
 * @param size   Size of the argument in bytes.
 * @param value  Pointer to the argument value. For GPU_Buffer args pass
 *               the address of the GPU_Buffer pointer.
 */
GPU_Error gpu_kernel_set_arg(GPU_Kernel *kernel,
                             unsigned    index,
                             size_t      size,
                             const void *value);

/**
 * Enqueue a 1-D kernel launch.
 * @param global_size  Total number of work items.
 * @param local_size   Work-group size (0 = let the driver choose).
 */
GPU_Error gpu_kernel_launch(GPU_Context *ctx,
                            GPU_Kernel  *kernel,
                            size_t       global_size,
                            size_t       local_size);

/* ---- Device memory ------------------------------------------------------ */

/**
 * Allocate a device buffer.
 * @param flags  GPU_MEM_READ_ONLY, GPU_MEM_WRITE_ONLY, or GPU_MEM_READ_WRITE.
 * @param size   Size in bytes.
 */
GPU_Error gpu_buffer_create(GPU_Context  *ctx,
                            GPU_MemFlags  flags,
                            size_t        size,
                            GPU_Buffer  **buffer);

/**
 * Free a device buffer.
 */
void gpu_buffer_free(GPU_Buffer *buffer);

/**
 * Copy data from host memory to a device buffer (blocking).
 */
GPU_Error gpu_buffer_write(GPU_Context *ctx,
                           GPU_Buffer  *buffer,
                           size_t       offset,
                           size_t       size,
                           const void  *host_ptr);

/**
 * Copy data from a device buffer to host memory (blocking).
 */
GPU_Error gpu_buffer_read(GPU_Context *ctx,
                          GPU_Buffer  *buffer,
                          size_t       offset,
                          size_t       size,
                          void        *host_ptr);

/* ---- Synchronisation ---------------------------------------------------- */

/**
 * Block until all enqueued commands on the context's queue have completed.
 */
GPU_Error gpu_finish(GPU_Context *ctx);

#endif /* SWMM2D_GPU_H */
