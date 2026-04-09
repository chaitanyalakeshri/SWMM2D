/**
 * @file meshgen_validate.c
 * @brief Implementation of pre-meshing validation checks.
 */

#ifdef SWMM2D_MESH_GENERATION

#include "meshgen_validate.h"

#include <stdio.h>

/* ---- Internal helper ----------------------------------------------------- */

/**
 * Log a message to the structured log (if non-NULL) and/or stderr.
 *
 * Errors and warnings always go to stderr.
 * Info messages go to stderr only when verbosity >= 1 (not available here,
 * so info messages from validation are always printed when log is NULL).
 */
static void validate_report(MeshGenLog *log, MeshGenLogLevel level, int code,
                             const char *fmt, ...)
{
    va_list ap;

    if (log) {
        va_start(ap, fmt);
        meshgen_log_addv(log, level, code, fmt, ap);
        va_end(ap);
    }

    /* Always print errors/warnings to stderr; info only when no log struct */
    if (level >= MESHGEN_LOG_WARNING || !log) {
        const char *prefix = (level == MESHGEN_LOG_ERROR)   ? "ERROR" :
                             (level == MESHGEN_LOG_WARNING) ? "WARNING" :
                                                              "meshgen";
        fprintf(stderr, "%s: ", prefix);
        va_start(ap, fmt);
        vfprintf(stderr, fmt, ap);
        va_end(ap);
        fprintf(stderr, "\n");
    }
}

/* ---- Public API ---------------------------------------------------------- */

int meshgen_validate_config(const MeshGenConfig *config, MeshGenLog *log)
{
    int first_err = 0;

#define RECORD_ERR(code) do { if (first_err == 0) first_err = (code); } while (0)

    /* AOI polygon */
    if (!config->polygon_x || !config->polygon_y) {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_POLYGON,
                        "meshgen: AOI polygon coordinate arrays are NULL");
        RECORD_ERR(MESHGEN_ERR_POLYGON);
    } else if (config->num_polygon_pts < 3) {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_POLYGON,
                        "meshgen: AOI polygon has %d vertices (need at least 3)",
                        config->num_polygon_pts);
        RECORD_ERR(MESHGEN_ERR_POLYGON);
    }

    /* Triangle area bounds */
    if (config->area_min <= 0.0 || config->area_max <= 0.0) {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_PARAMS,
                        "meshgen: area_min (%.3g) and area_max (%.3g) must be positive",
                        config->area_min, config->area_max);
        RECORD_ERR(MESHGEN_ERR_PARAMS);
    } else if (config->area_min >= config->area_max) {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_PARAMS,
                        "meshgen: area_min (%.3g) must be less than area_max (%.3g)",
                        config->area_min, config->area_max);
        RECORD_ERR(MESHGEN_ERR_PARAMS);
    }

    /* Height threshold */
    if (config->height_threshold <= 0.0) {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_PARAMS,
                        "meshgen: height_threshold (%.3g) must be positive",
                        config->height_threshold);
        RECORD_ERR(MESHGEN_ERR_PARAMS);
    }

    /* DEM file */
    if (!config->dem_file || config->dem_file[0] == '\0') {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_DEM_NOT_FOUND,
                        "meshgen: DEM file path is required");
        RECORD_ERR(MESHGEN_ERR_DEM_NOT_FOUND);
    }

    /* Output destination */
    if (!config->output_file && !config->output_mesh) {
        validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_OUTPUT,
                        "meshgen: either output_file or output_mesh must be set");
        RECORD_ERR(MESHGEN_ERR_OUTPUT);
    }

    /* Hole polygons */
    if (config->num_holes > 0) {
        if (!config->hole_x || !config->hole_y || !config->hole_sizes) {
            validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_HOLE,
                            "meshgen: hole polygon data incomplete (arrays are NULL)");
            RECORD_ERR(MESHGEN_ERR_HOLE);
        } else {
            for (int i = 0; i < config->num_holes; i++) {
                if (config->hole_sizes[i] < 3) {
                    validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_HOLE,
                                    "meshgen: hole polygon %d has %d vertices "
                                    "(need at least 3)",
                                    i, config->hole_sizes[i]);
                    RECORD_ERR(MESHGEN_ERR_HOLE);
                }
            }
        }
    }

#undef RECORD_ERR

    return first_err;
}

int meshgen_validate_aoi_dem(const MeshGenConfig *config, const DEM *dem,
                              MeshGenLog *log)
{
    /* Compute DEM extent at pixel-edge boundaries */
    double dem_x_min = dem->origin_x - 0.5 * dem->pixel_size_x;
    double dem_x_max = dem->origin_x + (dem->width  - 0.5) * dem->pixel_size_x;
    double dem_y_max = dem->origin_y + 0.5 * dem->pixel_size_y;
    double dem_y_min = dem->origin_y - (dem->height - 0.5) * dem->pixel_size_y;

    int outside_count = 0;

    for (int i = 0; i < config->num_polygon_pts; i++) {
        double x = config->polygon_x[i];
        double y = config->polygon_y[i];

        if (x < dem_x_min || x > dem_x_max || y < dem_y_min || y > dem_y_max) {
            validate_report(log, MESHGEN_LOG_ERROR, MESHGEN_ERR_POLYGON,
                            "meshgen: AOI vertex %d (%.6g, %.6g) is outside DEM extent "
                            "[%.6g, %.6g] x [%.6g, %.6g]",
                            i, x, y,
                            dem_x_min, dem_x_max, dem_y_min, dem_y_max);
            outside_count++;
        }
    }

    return (outside_count > 0) ? MESHGEN_ERR_POLYGON : 0;
}

#endif /* SWMM2D_MESH_GENERATION */
