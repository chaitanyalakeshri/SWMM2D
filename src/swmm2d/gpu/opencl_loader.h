/**
 * @file opencl_loader.h
 * @brief Dynamic OpenCL function loader.
 *
 * Loads OpenCL functions at runtime via LoadLibrary/dlopen so that the
 * application does not require a hard link-time dependency on OpenCL.
 * If the OpenCL library is not present on the user's system, the load
 * fails gracefully and the caller can fall back to a CPU solver.
 */

#ifndef SWMM2D_OPENCL_LOADER_H
#define SWMM2D_OPENCL_LOADER_H

#ifdef SWMM2D_USE_OPENCL

/* --- Bring in OpenCL type definitions ------------------------------------ */

#ifdef __APPLE__
#include <OpenCL/opencl.h>
#else
#include <CL/cl.h>
#endif

/* --- Function pointer types ---------------------------------------------- */

typedef cl_int (CL_API_CALL *pfn_clGetPlatformIDs)(
    cl_uint, cl_platform_id *, cl_uint *);

typedef cl_int (CL_API_CALL *pfn_clGetDeviceIDs)(
    cl_platform_id, cl_device_type, cl_uint, cl_device_id *, cl_uint *);

typedef cl_int (CL_API_CALL *pfn_clGetDeviceInfo)(
    cl_device_id, cl_device_info, size_t, void *, size_t *);

typedef cl_context (CL_API_CALL *pfn_clCreateContext)(
    const cl_context_properties *, cl_uint, const cl_device_id *,
    void (CL_CALLBACK *)(const char *, const void *, size_t, void *),
    void *, cl_int *);

typedef cl_command_queue (CL_API_CALL *pfn_clCreateCommandQueue)(
    cl_context, cl_device_id, cl_command_queue_properties, cl_int *);

typedef cl_int (CL_API_CALL *pfn_clReleaseContext)(cl_context);

typedef cl_int (CL_API_CALL *pfn_clReleaseCommandQueue)(cl_command_queue);

typedef cl_int (CL_API_CALL *pfn_clFinish)(cl_command_queue);

typedef cl_program (CL_API_CALL *pfn_clCreateProgramWithSource)(
    cl_context, cl_uint, const char **, const size_t *, cl_int *);

typedef cl_int (CL_API_CALL *pfn_clBuildProgram)(
    cl_program, cl_uint, const cl_device_id *, const char *,
    void (CL_CALLBACK *)(cl_program, void *), void *);

typedef cl_int (CL_API_CALL *pfn_clGetProgramBuildInfo)(
    cl_program, cl_device_id, cl_program_build_info, size_t, void *, size_t *);

typedef cl_int (CL_API_CALL *pfn_clReleaseProgram)(cl_program);

typedef cl_kernel (CL_API_CALL *pfn_clCreateKernel)(
    cl_program, const char *, cl_int *);

typedef cl_int (CL_API_CALL *pfn_clReleaseKernel)(cl_kernel);

typedef cl_int (CL_API_CALL *pfn_clSetKernelArg)(
    cl_kernel, cl_uint, size_t, const void *);

typedef cl_int (CL_API_CALL *pfn_clEnqueueNDRangeKernel)(
    cl_command_queue, cl_kernel, cl_uint, const size_t *,
    const size_t *, const size_t *, cl_uint, const cl_event *, cl_event *);

typedef cl_mem (CL_API_CALL *pfn_clCreateBuffer)(
    cl_context, cl_mem_flags, size_t, void *, cl_int *);

typedef cl_int (CL_API_CALL *pfn_clReleaseMemObject)(cl_mem);

typedef cl_int (CL_API_CALL *pfn_clEnqueueWriteBuffer)(
    cl_command_queue, cl_mem, cl_bool, size_t, size_t,
    const void *, cl_uint, const cl_event *, cl_event *);

typedef cl_int (CL_API_CALL *pfn_clEnqueueReadBuffer)(
    cl_command_queue, cl_mem, cl_bool, size_t, size_t,
    void *, cl_uint, const cl_event *, cl_event *);

/* --- Function pointer table ---------------------------------------------- */

typedef struct OCL_Functions {
    pfn_clGetPlatformIDs          GetPlatformIDs;
    pfn_clGetDeviceIDs            GetDeviceIDs;
    pfn_clGetDeviceInfo           GetDeviceInfo;
    pfn_clCreateContext           CreateContext;
    pfn_clCreateCommandQueue      CreateCommandQueue;
    pfn_clReleaseContext          ReleaseContext;
    pfn_clReleaseCommandQueue     ReleaseCommandQueue;
    pfn_clFinish                  Finish;
    pfn_clCreateProgramWithSource CreateProgramWithSource;
    pfn_clBuildProgram            BuildProgram;
    pfn_clGetProgramBuildInfo     GetProgramBuildInfo;
    pfn_clReleaseProgram          ReleaseProgram;
    pfn_clCreateKernel            CreateKernel;
    pfn_clReleaseKernel           ReleaseKernel;
    pfn_clSetKernelArg            SetKernelArg;
    pfn_clEnqueueNDRangeKernel    EnqueueNDRangeKernel;
    pfn_clCreateBuffer            CreateBuffer;
    pfn_clReleaseMemObject        ReleaseMemObject;
    pfn_clEnqueueWriteBuffer      EnqueueWriteBuffer;
    pfn_clEnqueueReadBuffer       EnqueueReadBuffer;
} OCL_Functions;

/**
 * Attempt to load the OpenCL shared library and resolve all function pointers.
 * @param funcs  Pointer to an OCL_Functions struct to populate.
 * @return 0 on success, -1 if the library cannot be loaded or a function is
 *         missing.  On failure, all pointers in @p funcs are set to NULL.
 */
int ocl_load(OCL_Functions *funcs);

/**
 * Unload the OpenCL shared library loaded by ocl_load().
 * Safe to call even if ocl_load() was never called or failed.
 */
void ocl_unload(void);

#endif /* SWMM2D_USE_OPENCL */
#endif /* SWMM2D_OPENCL_LOADER_H */
