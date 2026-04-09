/**
 * @file opencl_loader.c
 * @brief Runtime loader for the OpenCL shared library.
 *
 * Uses LoadLibrary on Windows, dlopen on POSIX (Linux/macOS) to load
 * the OpenCL library at runtime. This eliminates the need to link against
 * OpenCL.lib at build time — if the library is absent the application
 * can fall back to a CPU solver instead of failing to start.
 */

#ifdef SWMM2D_USE_OPENCL

#include "opencl_loader.h"
#include <string.h>

/* ---- Platform-specific library handle ----------------------------------- */

#ifdef _WIN32
#  define WIN32_LEAN_AND_MEAN
#  include <windows.h>
   typedef HMODULE lib_handle_t;
#  define LIB_OPEN(name)       LoadLibraryA(name)
#  define LIB_SYM(handle, sym) ((void *)GetProcAddress(handle, sym))
#  define LIB_CLOSE(handle)    FreeLibrary(handle)
#elif defined(__APPLE__)
#  include <dlfcn.h>
   typedef void *lib_handle_t;
#  define LIB_OPEN(name)       dlopen(name, RTLD_NOW | RTLD_LOCAL)
#  define LIB_SYM(handle, sym) dlsym(handle, sym)
#  define LIB_CLOSE(handle)    dlclose(handle)
#else /* Linux / other POSIX */
#  include <dlfcn.h>
   typedef void *lib_handle_t;
#  define LIB_OPEN(name)       dlopen(name, RTLD_NOW | RTLD_LOCAL)
#  define LIB_SYM(handle, sym) dlsym(handle, sym)
#  define LIB_CLOSE(handle)    dlclose(handle)
#endif

static lib_handle_t g_ocl_lib = NULL;

/* ---- Load / unload ------------------------------------------------------ */

int ocl_load(OCL_Functions *funcs)
{
    memset(funcs, 0, sizeof(*funcs));

    /* Try to open the OpenCL shared library */
    if (!g_ocl_lib) {
#ifdef _WIN32
        g_ocl_lib = LIB_OPEN("OpenCL.dll");
#elif defined(__APPLE__)
        /* Try the framework path first, then the dylib name */
        /* dyld resolves the framework name from the shared cache on macOS 11+ */
        g_ocl_lib = LIB_OPEN("/System/Library/Frameworks/OpenCL.framework/OpenCL");
        if (!g_ocl_lib)
            g_ocl_lib = LIB_OPEN("OpenCL");
#else
        g_ocl_lib = LIB_OPEN("libOpenCL.so.1");
        if (!g_ocl_lib)
            g_ocl_lib = LIB_OPEN("libOpenCL.so");
#endif
    }

    if (!g_ocl_lib)
        return -1;

    /* Resolve every function pointer.  Bail on the first failure. */
#define LOAD(field, name) \
    funcs->field = (pfn_##name)LIB_SYM(g_ocl_lib, #name); \
    if (!funcs->field) { memset(funcs, 0, sizeof(*funcs)); \
        LIB_CLOSE(g_ocl_lib); g_ocl_lib = NULL; return -1; }

    LOAD(GetPlatformIDs,          clGetPlatformIDs)
    LOAD(GetDeviceIDs,            clGetDeviceIDs)
    LOAD(GetDeviceInfo,           clGetDeviceInfo)
    LOAD(CreateContext,           clCreateContext)
    LOAD(CreateCommandQueue,      clCreateCommandQueue)
    LOAD(ReleaseContext,          clReleaseContext)
    LOAD(ReleaseCommandQueue,     clReleaseCommandQueue)
    LOAD(Finish,                  clFinish)
    LOAD(CreateProgramWithSource, clCreateProgramWithSource)
    LOAD(BuildProgram,            clBuildProgram)
    LOAD(GetProgramBuildInfo,     clGetProgramBuildInfo)
    LOAD(ReleaseProgram,          clReleaseProgram)
    LOAD(CreateKernel,            clCreateKernel)
    LOAD(ReleaseKernel,           clReleaseKernel)
    LOAD(SetKernelArg,            clSetKernelArg)
    LOAD(EnqueueNDRangeKernel,    clEnqueueNDRangeKernel)
    LOAD(CreateBuffer,            clCreateBuffer)
    LOAD(ReleaseMemObject,        clReleaseMemObject)
    LOAD(EnqueueWriteBuffer,      clEnqueueWriteBuffer)
    LOAD(EnqueueReadBuffer,       clEnqueueReadBuffer)

#undef LOAD

    return 0;
}

void ocl_unload(void)
{
    if (g_ocl_lib) {
        LIB_CLOSE(g_ocl_lib);
        g_ocl_lib = NULL;
    }
}

#endif /* SWMM2D_USE_OPENCL */
