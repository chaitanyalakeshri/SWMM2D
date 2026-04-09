/**
 * @file meshgen.c
 * @brief Orchestration module for terrain-adaptive mesh generation.
 *
 * Implements the meshgen_generate() pipeline:
 *   1. Validate configuration
 *   2. Read DEM via dem_reader
 *   3. Compute height-deviation size field with gradient limiting
 *   4. Downsample and build MeshSizeField query struct
 *   5. Run custom Delaunay mesher (CDT + Ruppert's refinement)
 *   6. Interpolate DEM elevations onto mesh vertices
 *   7. Return Mesh2D and/or write MSH file
 *
 * Also implements meshgen_config_defaults() and the polygon reader wrapper.
 */

#ifdef SWMM2D_MESH_GENERATION

#include "meshgen.h"
#include "meshgen_log.h"
#include "meshgen_validate.h"
#include "polygon_reader.h"
#include "dem_reader.h"
#include "sizefield.h"
#include "meshgen_delaunay.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Platform-specific includes for setup_proj_data() */
#ifdef _WIN32
  #include <windows.h>
  #define PATH_SEP '\\'
#else
  #include <unistd.h>
  #define PATH_SEP '/'
#endif

/* ---- PROJ_DATA auto-detection ------------------------------------------- */

#include <cpl_conv.h>

/**
 * Set PROJ_DATA to a "proj" subdirectory next to the executable,
 * if not already set and the directory exists.
 */
void setup_proj_data(void)
{
    /* Skip if already set */
    if (getenv("PROJ_DATA") || getenv("PROJ_LIB")) return;

#ifdef _WIN32
    char exe_path[1024];
    DWORD len = GetModuleFileNameA(NULL, exe_path, sizeof(exe_path));
    if (len == 0 || len >= sizeof(exe_path)) return;

    /* Strip executable name to get directory */
    char *last_sep = strrchr(exe_path, '\\');
    if (!last_sep) last_sep = strrchr(exe_path, '/');
    if (last_sep) *(last_sep + 1) = '\0';
    else return;

    /* Build path: <exe_dir>/proj */
    char proj_path[1024];
    snprintf(proj_path, sizeof(proj_path), "%sproj", exe_path);

    /* Check if the directory exists by looking for proj.db */
    char db_path[1024];
    snprintf(db_path, sizeof(db_path), "%s\\proj.db", proj_path);
    FILE *f = fopen(db_path, "r");
    if (f) {
        fclose(f);
        CPLSetConfigOption("PROJ_DATA", proj_path);
    }
#else
    /* On Linux/macOS, try relative to executable via /proc/self/exe */
    char exe_path[1024];
    ssize_t len = readlink("/proc/self/exe", exe_path, sizeof(exe_path) - 1);
    if (len <= 0) return;
    exe_path[len] = '\0';

    char *last_sep = strrchr(exe_path, '/');
    if (last_sep) *(last_sep + 1) = '\0';
    else return;

    char proj_path[1024];
    snprintf(proj_path, sizeof(proj_path), "%sproj", exe_path);

    char db_path[1024];
    snprintf(db_path, sizeof(db_path), "%s/proj.db", proj_path);
    FILE *f = fopen(db_path, "r");
    if (f) {
        fclose(f);
        CPLSetConfigOption("PROJ_DATA", proj_path);
    }
#endif
}

/* ---- Internal helpers --------------------------------------------------- */

/**
 * Build a temp file path derived from the output filename.
 * Strips the extension from output_file and appends suffix.
 * Example: output_file="mesh.msh", suffix="_sizefield.dat" -> "mesh_sizefield.dat"
 * Returns a malloc'd string (caller must free).
 */
static char *make_temp_path(const char *output_file, const char *suffix)
{
    /* Find the extension dot (only after the last path separator) */
    const char *dot = strrchr(output_file, '.');
    const char *sep = strrchr(output_file, '/');
    const char *sep2 = strrchr(output_file, '\\');
    if (sep2 && (!sep || sep2 > sep)) sep = sep2;

    /* Only strip the extension if the dot is after the last separator */
    size_t base_len;
    if (dot && (!sep || dot > sep)) {
        base_len = (size_t)(dot - output_file);
    } else {
        base_len = strlen(output_file);
    }

    size_t suffix_len = strlen(suffix);
    char *path = (char *)malloc(base_len + suffix_len + 1);
    if (!path) return NULL;

    memcpy(path, output_file, base_len);
    memcpy(path + base_len, suffix, suffix_len);
    path[base_len + suffix_len] = '\0';

    return path;
}

/* ---- Polygon reader ----------------------------------------------------- */

int meshgen_read_polygon(const char *filepath,
                          double **polygon_x, double **polygon_y,
                          int *num_pts)
{
    return polygon_read(filepath, polygon_x, polygon_y, num_pts);
}

int meshgen_read_polygon_crs(const char *filepath, char **crs_wkt)
{
    return polygon_read_crs(filepath, crs_wkt);
}

/* ---- Public API --------------------------------------------------------- */

void meshgen_config_defaults(MeshGenConfig *config)
{
    if (!config) return;

    memset(config, 0, sizeof(MeshGenConfig));

    config->area_max          = MESHGEN_DEFAULT_AREA_MAX;
    config->area_min          = MESHGEN_DEFAULT_AREA_MIN;
    config->height_threshold  = MESHGEN_DEFAULT_HEIGHT_THRESHOLD;
    config->growth_tight      = MESHGEN_DEFAULT_GROWTH_TIGHT;
    config->growth_relax      = MESHGEN_DEFAULT_GROWTH_RELAX;
    config->default_bc        = MESHGEN_DEFAULT_BC;
    config->verbosity         = MESHGEN_DEFAULT_VERBOSITY;
}

int meshgen_generate(const MeshGenConfig *config)
{
    if (!config) return MESHGEN_ERR_PARAMS;

    /* Set PROJ_DATA so GDAL can find proj.db next to the executable */
    setup_proj_data();

    /* --- Step 0: Validate configuration --- */

    {
        int cfg_err = meshgen_validate_config(config, config->log);
        if (cfg_err != 0) return cfg_err;
    }

    /* --- Step 1: Read DEM --- */

    if (config->verbosity >= 1) {
        fprintf(stderr, "meshgen: reading DEM: %s\n", config->dem_file);
    }

    DEM dem;
    int err = dem_read(config->dem_file, &dem);
    if (err != 0) {
        return (err == -1) ? MESHGEN_ERR_DEM_NOT_FOUND : MESHGEN_ERR_DEM_DATA;
    }

    if (config->verbosity >= 1) {
        fprintf(stderr, "meshgen: DEM size: %d x %d, pixel: %.4g x %.4g\n",
                dem.width, dem.height, dem.pixel_size_x, dem.pixel_size_y);
    }

    /* Check if entire DEM is nodata */
    if (dem.has_nodata) {
        int valid_count = 0;
        for (int i = 0; i < dem.width * dem.height; i++) {
            if (dem.data[i] != dem.nodata) { valid_count++; break; }
        }
        if (valid_count == 0) {
            fprintf(stderr, "meshgen: DEM contains only nodata values\n");
            dem_free(&dem);
            return MESHGEN_ERR_DEM_DATA;
        }
    }

    /* --- Step 1b: Validate AOI polygon against DEM extent --- */

    {
        int aoi_err = meshgen_validate_aoi_dem(config, &dem, config->log);
        if (aoi_err != 0) {
            dem_free(&dem);
            return aoi_err;
        }
    }

    /* --- Step 2: Log mesh parameters --- */

    /* Convert area to edge length (for logging) */
    double K = sqrt(4.0 / sqrt(3.0));  /* ~1.5197 */
    double h_min = K * sqrt(config->area_min);
    double h_max = K * sqrt(config->area_max);

    if (config->verbosity >= 1) {
        fprintf(stderr, "meshgen: triangle area: %.3g - %.3g m^2 (edge: %.3g - %.3g m)\n",
                config->area_min, config->area_max, h_min, h_max);
        fprintf(stderr, "meshgen: height threshold: %.3g m\n", config->height_threshold);
    }

    /* --- Step 2b: Compute height-deviation size field --- */

    float *size_grid = NULL;
    float *ds_grid = NULL;
    int sf_width = 0, sf_height = 0;
    double sf_origin_x = 0, sf_origin_y = 0;
    double sf_pixel_x = 0, sf_pixel_y = 0;

    {
        if (config->verbosity >= 1) {
            fprintf(stderr, "meshgen: computing size field (h_min=%.3g, h_max=%.3g)...\n",
                    h_min, h_max);
        }

        int sf_err = sizefield_from_heightdev(&dem, h_min, h_max,
                                               config->height_threshold,
                                               config->growth_tight,
                                               config->growth_relax,
                                               &size_grid);
        if (sf_err != 0) {
            fprintf(stderr, "meshgen: size field computation failed\n");
            dem_free(&dem);
            return MESHGEN_ERR_SIZEFIELD;
        }

        sf_width    = dem.width;
        sf_height   = dem.height;
        sf_origin_x = dem.origin_x;
        sf_origin_y = dem.origin_y;
        sf_pixel_x  = dem.pixel_size_x;
        sf_pixel_y  = dem.pixel_size_y;

        /* Downsample if the grid is very large (>4M pixels) */
        long long npix = (long long)sf_width * sf_height;
        if (npix > 4000000) {
            int max_dim = sf_width > sf_height ? sf_width : sf_height;
            int factor = (max_dim + 1999) / 2000;  /* ceil(max_dim / 2000) */
            if (factor > 1) {
                int ds_w, ds_h;
                int ds_err = sizefield_downsample(size_grid, sf_width, sf_height,
                                                   factor, &ds_grid, &ds_w, &ds_h);
                if (ds_err == 0) {
                    if (config->verbosity >= 1) {
                        fprintf(stderr, "meshgen: downsampled size field %dx%d -> %dx%d (factor %d)\n",
                                sf_width, sf_height, ds_w, ds_h, factor);
                    }
                    free(size_grid);
                    size_grid   = ds_grid;
                    ds_grid     = NULL;
                    sf_pixel_x *= factor;
                    sf_pixel_y *= factor;
                    sf_width    = ds_w;
                    sf_height   = ds_h;
                }
            }
        }

        if (config->verbosity >= 1) {
            fprintf(stderr, "meshgen: size field ready (%d x %d)\n",
                    sf_width, sf_height);
        }
    }

    /* --- Step 3: Configure and run the custom Delaunay mesher --- */

    if (config->verbosity >= 1) {
        fprintf(stderr, "meshgen: running Delaunay mesher (CDT + Ruppert)...\n");
    }

    MeshGenDelaunayConfig dt_cfg;
    meshgen_dt_config_defaults(&dt_cfg);
    dt_cfg.polygon_x       = config->polygon_x;
    dt_cfg.polygon_y       = config->polygon_y;
    dt_cfg.num_polygon_pts = config->num_polygon_pts;
    dt_cfg.hole_x          = config->hole_x;
    dt_cfg.hole_y          = config->hole_y;
    dt_cfg.hole_sizes      = config->hole_sizes;
    dt_cfg.num_holes       = config->num_holes;
    dt_cfg.breakline_x     = config->breakline_x;
    dt_cfg.breakline_y     = config->breakline_y;
    dt_cfg.breakline_sizes = config->breakline_sizes;
    dt_cfg.num_breaklines  = config->num_breaklines;
    dt_cfg.area_min        = config->area_min;
    dt_cfg.area_max        = config->area_max;
    dt_cfg.min_angle       = 21.0;

    /* Build MeshSizeField from the computed size grid */
    MeshSizeField sf;
    sf.data         = size_grid;
    sf.width        = sf_width;
    sf.height       = sf_height;
    sf.origin_x     = sf_origin_x;
    sf.origin_y     = sf_origin_y;
    sf.pixel_size_x = sf_pixel_x;
    sf.pixel_size_y = sf_pixel_y;
    dt_cfg.size_field      = &sf;

    dt_cfg.default_bc      = config->default_bc;
    dt_cfg.verbosity       = config->verbosity;

    /* Build a DEM elevation query grid for per-triangle height checks.
     * Reuses MeshSizeField struct — stores elevations instead of sizes. */
    MeshSizeField dem_sf;
    dem_sf.data         = dem.data;
    dem_sf.width        = dem.width;
    dem_sf.height       = dem.height;
    dem_sf.origin_x     = dem.origin_x;
    dem_sf.origin_y     = dem.origin_y;
    dem_sf.pixel_size_x = dem.pixel_size_x;
    dem_sf.pixel_size_y = dem.pixel_size_y;
    dt_cfg.dem_field         = &dem_sf;
    dt_cfg.height_threshold  = config->height_threshold;

    Mesh2D *mesh = NULL;

    if (config->output_file) {
        /* Generate mesh and write MSH file */
        err = meshgen_dt_generate_with_msh(&dt_cfg, &mesh, config->output_file);
    } else {
        /* Generate mesh only (no file output) */
        err = meshgen_dt_generate(&dt_cfg, &mesh);
    }

    /* Size field no longer needed after meshing */
    free(size_grid);
    size_grid = NULL;

    if (err != MESHGEN_DT_OK) {
        fprintf(stderr, "meshgen: Delaunay mesh generation failed (error %d)\n", err);
        dem_free(&dem);
        /* Map DT error codes to meshgen error codes */
        switch (err) {
        case MESHGEN_DT_ERR_NULL_PTR:   return MESHGEN_ERR_PARAMS;
        case MESHGEN_DT_ERR_POLYGON:    return MESHGEN_ERR_POLYGON;
        case MESHGEN_DT_ERR_PARAMS:     return MESHGEN_ERR_PARAMS;
        case MESHGEN_DT_ERR_ALLOC:      return MESHGEN_ERR_ALLOC;
        case MESHGEN_DT_ERR_TOPOLOGY:   return MESHGEN_ERR_TOPOLOGY;
        case MESHGEN_DT_ERR_QUALITY:    return MESHGEN_ERR_QUALITY;
        case MESHGEN_DT_ERR_SIZEFIELD:  return MESHGEN_ERR_SIZEFIELD;
        case MESHGEN_DT_ERR_BREAKLINE:  return MESHGEN_ERR_BREAKLINE;
        case MESHGEN_DT_ERR_HOLE:       return MESHGEN_ERR_HOLE;
        default:                        return MESHGEN_ERR_TOPOLOGY;
        }
    }

    /* --- Step 5: Interpolate DEM elevations onto mesh vertices --- */

    if (mesh && config->verbosity >= 1) {
        fprintf(stderr, "meshgen: assigning DEM elevations to %d vertices...\n",
                mesh->num_verts);
    }

    if (mesh) {
        for (int i = 0; i < mesh->num_verts; i++) {
            double x = (double)mesh->vert_x[i];
            double y = (double)mesh->vert_y[i];
            float elev = dem_sample(&dem, x, y);
            if (dem.has_nodata && elev == dem.nodata) {
                elev = 0.0f;
            }
            mesh->vert_z[i] = elev;
        }
        /* Recompute cell_z (average of 3 vertex elevations) since
         * mesh2d_compute_geometry was called before elevations were set */
        for (int i = 0; i < mesh->num_cells; i++) {
            int v0 = mesh->cell_verts[i * 3 + 0];
            int v1 = mesh->cell_verts[i * 3 + 1];
            int v2 = mesh->cell_verts[i * 3 + 2];
            mesh->cell_z[i] = (mesh->vert_z[v0] + mesh->vert_z[v1]
                              + mesh->vert_z[v2]) / 3.0f;
        }
    }

    dem_free(&dem);

    /* --- Step 6: Return mesh and/or report --- */

    if (mesh && config->verbosity >= 1) {
        fprintf(stderr, "meshgen: generated mesh with %d vertices, %d triangles\n",
                mesh->num_verts, mesh->num_cells);
    }

    if (config->output_file && config->verbosity >= 1) {
        fprintf(stderr, "meshgen: mesh generation complete: %s\n",
                config->output_file);
    }

    /* Return mesh via output_mesh if requested */
    if (config->output_mesh) {
        *config->output_mesh = mesh;
    } else {
        /* Caller doesn't want the mesh struct — free it */
        if (mesh) {
            mesh2d_destroy(&mesh);
        }
    }

    return MESHGEN_OK;
}

#else /* !SWMM2D_MESH_GENERATION */

/*
 * Stub implementations when mesh generation is not compiled in.
 * These provide clear error messages directing the user to enable
 * the feature at build time.
 */

#include "meshgen.h"

#include <stdio.h>
#include <string.h>

void meshgen_config_defaults(MeshGenConfig *config)
{
    if (!config) return;
    memset(config, 0, sizeof(MeshGenConfig));
    config->area_max          = MESHGEN_DEFAULT_AREA_MAX;
    config->area_min          = MESHGEN_DEFAULT_AREA_MIN;
    config->height_threshold  = MESHGEN_DEFAULT_HEIGHT_THRESHOLD;
    config->growth_tight      = MESHGEN_DEFAULT_GROWTH_TIGHT;
    config->growth_relax      = MESHGEN_DEFAULT_GROWTH_RELAX;
    config->default_bc        = MESHGEN_DEFAULT_BC;
    config->verbosity         = MESHGEN_DEFAULT_VERBOSITY;
}

int meshgen_generate(const MeshGenConfig *config)
{
    (void)config;
    fprintf(stderr,
        "meshgen: mesh generation is not available in this build.\n"
        "  Rebuild with -DSWMM2D_MESH_GENERATION=ON and ensure GDAL "
        "is installed.\n");
    return MESHGEN_ERR_ALLOC;
}

int meshgen_read_polygon(const char *filepath,
                          double **polygon_x, double **polygon_y,
                          int *num_pts)
{
    (void)filepath;
    (void)polygon_x;
    (void)polygon_y;
    (void)num_pts;
    fprintf(stderr,
        "meshgen: mesh generation is not available in this build.\n");
    return -1;
}

int meshgen_read_polygon_crs(const char *filepath, char **crs_wkt)
{
    (void)filepath;
    (void)crs_wkt;
    fprintf(stderr,
        "meshgen: mesh generation is not available in this build.\n");
    return -1;
}

#endif /* SWMM2D_MESH_GENERATION */
