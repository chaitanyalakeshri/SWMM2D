/**
 * @file meshgen_cli.c
 * @brief Command-line interface for mesh generation.
 *
 * Parses CLI arguments and invokes meshgen_generate().
 */

#include "meshgen_cli.h"
#include "meshgen/meshgen.h"
#include "meshgen/mesh_to_shp.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void print_meshgen_usage(void)
{
    printf(
        "\nSWMM2D MESH GENERATION\n\n"
        "Usage:\n"
        "  runswmm --meshgen --dem <file.tif> --polygon <file> -o <mesh.msh> [options]\n\n"
        "Required:\n"
        "  --dem <path>          GeoTIFF DEM file\n"
        "  --polygon <path>      Area-of-interest polygon file\n"
        "                        Any OGR-supported format: shp, geojson, gpkg, kml, etc.\n"
        "  -o, --output <path>   Output mesh file (.msh)\n\n"
        "Optional:\n"
        "  --area-max <val>      Maximum triangle area in m^2 (default: 2500.0)\n"
        "  --area-min <val>      Minimum triangle area in m^2 (default: 25.0)\n"
        "  --height-tol <val>    Height deviation threshold in meters (default: 2.0)\n"
        "  --growth-tight <val>  Size growth rate in steep zones (default: 0.15)\n"
        "  --growth-relax <val>  Size growth rate in flat zones (default: 0.50)\n"
        "  --bc <type>           Default boundary condition (default: normal)\n"
        "                        Options: normal, wall, inflow, wlevel\n"
        "  -v, --verbose         Show detailed output\n"
        "  -q, --quiet           Suppress all output\n"
        "  --help                Show this help message\n\n"
        "Example:\n"
        "  runswmm --meshgen --dem terrain.tif --polygon area.shp -o mesh.msh --area-min 10 --area-max 1000 --height-tol 1.5\n"
        "  runswmm --meshgen --dem terrain.tif --polygon area.geojson -o mesh.msh\n\n"
    );
}

static int parse_bc_type(const char *str)
{
    if (strcmp(str, "normal") == 0)  return MESH_BC_NORMAL;
    if (strcmp(str, "wall") == 0)    return MESH_BC_WALL;
    if (strcmp(str, "inflow") == 0)  return MESH_BC_INFLOW;
    if (strcmp(str, "wlevel") == 0)  return MESH_BC_WLEVEL;
    return -1;
}

int meshgen_cli(int argc, char *argv[])
{
    const char *dem_file = NULL;
    const char *polygon_file = NULL;
    const char *output_file = NULL;
    const char *bc_str = NULL;
    double area_max = -1.0;
    double area_min = -1.0;
    double height_tol = -1.0;
    double growth_tight = -1.0;
    double growth_relax = -1.0;
    int verbosity = 1;

    if (argc == 0) {
        print_meshgen_usage();
        return 0;
    }

    /* Parse arguments */
    for (int i = 0; i < argc; i++) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            print_meshgen_usage();
            return 0;
        }
        else if (strcmp(argv[i], "--dem") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --dem requires a path\n"); return 1; }
            dem_file = argv[i];
        }
        else if (strcmp(argv[i], "--polygon") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --polygon requires a path\n"); return 1; }
            polygon_file = argv[i];
        }
        else if (strcmp(argv[i], "-o") == 0 || strcmp(argv[i], "--output") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: -o/--output requires a path\n"); return 1; }
            output_file = argv[i];
        }
        else if (strcmp(argv[i], "--area-max") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --area-max requires a value\n"); return 1; }
            area_max = atof(argv[i]);
        }
        else if (strcmp(argv[i], "--area-min") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --area-min requires a value\n"); return 1; }
            area_min = atof(argv[i]);
        }
        else if (strcmp(argv[i], "--height-tol") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --height-tol requires a value\n"); return 1; }
            height_tol = atof(argv[i]);
        }
        else if (strcmp(argv[i], "--growth-tight") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --growth-tight requires a value\n"); return 1; }
            growth_tight = atof(argv[i]);
        }
        else if (strcmp(argv[i], "--growth-relax") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --growth-relax requires a value\n"); return 1; }
            growth_relax = atof(argv[i]);
        }
        else if (strcmp(argv[i], "--bc") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --bc requires a type\n"); return 1; }
            bc_str = argv[i];
        }
        else if (strcmp(argv[i], "-v") == 0 || strcmp(argv[i], "--verbose") == 0) {
            verbosity = 2;
        }
        else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            verbosity = 0;
        }
        else {
            fprintf(stderr, "Error: unknown option '%s'\n", argv[i]);
            fprintf(stderr, "Run 'runswmm --meshgen --help' for usage.\n");
            return 1;
        }
    }

    /* Validate required arguments */
    if (!dem_file) {
        fprintf(stderr, "Error: --dem is required\n");
        fprintf(stderr, "Run 'runswmm --meshgen --help' for usage.\n");
        return 1;
    }
    if (!polygon_file) {
        fprintf(stderr, "Error: --polygon is required\n");
        fprintf(stderr, "Run 'runswmm --meshgen --help' for usage.\n");
        return 1;
    }
    if (!output_file) {
        fprintf(stderr, "Error: -o/--output is required\n");
        fprintf(stderr, "Run 'runswmm --meshgen --help' for usage.\n");
        return 1;
    }

    /* Read polygon from vector file (any OGR-supported format) */
    double *poly_x = NULL, *poly_y = NULL;
    int num_pts = 0;

    int err = meshgen_read_polygon(polygon_file, &poly_x, &poly_y, &num_pts);
    if (err != 0) {
        fprintf(stderr, "Error: failed to read polygon from '%s'\n", polygon_file);
        return 1;
    }

    if (verbosity >= 1) {
        printf("\n... SWMM2D Mesh Generation\n");
        printf("    DEM:     %s\n", dem_file);
        printf("    Polygon: %s (%d vertices)\n", polygon_file, num_pts);
        printf("    Output:  %s\n", output_file);
    }

    /* Configure mesh generation */
    MeshGenConfig cfg;
    meshgen_config_defaults(&cfg);

    cfg.polygon_x = poly_x;
    cfg.polygon_y = poly_y;
    cfg.num_polygon_pts = num_pts;
    cfg.dem_file = dem_file;
    cfg.output_file = output_file;
    cfg.verbosity = verbosity;

    if (area_max > 0)    cfg.area_max = area_max;
    if (area_min > 0)    cfg.area_min = area_min;
    if (height_tol > 0)  cfg.height_threshold = height_tol;
    if (growth_tight > 0) cfg.growth_tight = growth_tight;
    if (growth_relax > 0) cfg.growth_relax = growth_relax;

    if (bc_str) {
        int bc = parse_bc_type(bc_str);
        if (bc < 0) {
            fprintf(stderr, "Error: unknown boundary condition '%s'\n", bc_str);
            fprintf(stderr, "  Valid options: normal, wall, inflow, wlevel\n");
            free(poly_x);
            free(poly_y);
            return 1;
        }
        cfg.default_bc = bc;
    }

    if (verbosity >= 1) {
        printf("    Area:    %.3g - %.3g m^2\n", cfg.area_min, cfg.area_max);
        printf("    Height threshold: %.3g m\n", cfg.height_threshold);
    }

    /* Generate mesh */
    err = meshgen_generate(&cfg);

    free(poly_x);
    free(poly_y);

    if (err != MESHGEN_OK) {
        fprintf(stderr, "\nError: mesh generation failed (code %d)\n", err);
        return 1;
    }

    if (verbosity >= 1) {
        printf("\n... Mesh generation complete.\n");
    }

    return 0;
}

/* ---- mesh2shp CLI ------------------------------------------------------- */

int mesh2shp_cli(int argc, char *argv[])
{
    const char *msh_file = NULL;
    const char *shp_file = NULL;
    const char *crs_from_file = NULL;

    if (argc == 0) {
        printf("\nSWMM2D MESH TO SHAPEFILE CONVERTER\n\n"
               "Usage:\n"
               "  runswmm --mesh2shp <mesh.msh> -o <output.shp> [--crs-from <file>]\n\n"
               "Converts a Gmsh MSH 2.2 mesh file to an ESRI Shapefile.\n"
               "Each triangle becomes a polygon feature with elevation attributes.\n\n"
               "Options:\n"
               "  --crs-from <path>   Copy CRS from a vector file (shp, geojson, gpkg, etc.)\n\n");
        return 0;
    }

    for (int i = 0; i < argc; i++) {
        if ((strcmp(argv[i], "-o") == 0 || strcmp(argv[i], "--output") == 0)) {
            if (++i >= argc) { fprintf(stderr, "Error: -o requires a path\n"); return 1; }
            shp_file = argv[i];
        }
        else if (strcmp(argv[i], "--crs-from") == 0) {
            if (++i >= argc) { fprintf(stderr, "Error: --crs-from requires a path\n"); return 1; }
            crs_from_file = argv[i];
        }
        else if (argv[i][0] != '-') {
            if (!msh_file)
                msh_file = argv[i];
        }
        else {
            fprintf(stderr, "Error: unknown option '%s'\n", argv[i]);
            return 1;
        }
    }

    if (!msh_file) {
        fprintf(stderr, "Error: input .msh file is required\n");
        return 1;
    }
    if (!shp_file) {
        fprintf(stderr, "Error: -o <output.shp> is required\n");
        return 1;
    }

    /* Read CRS from source file if provided */
    char *crs_wkt = NULL;
    if (crs_from_file) {
        meshgen_read_polygon_crs(crs_from_file, &crs_wkt);
        if (!crs_wkt) {
            fprintf(stderr, "Warning: no CRS found in '%s'\n", crs_from_file);
        }
    }

    printf("\n... Converting mesh to shapefile\n");
    printf("    Input:  %s\n", msh_file);
    printf("    Output: %s\n", shp_file);
    if (crs_wkt) {
        printf("    CRS:    from %s\n", crs_from_file);
    }

    int err = mesh_to_shapefile(msh_file, shp_file, crs_wkt);
    free(crs_wkt);

    if (err != 0) {
        fprintf(stderr, "\nError: conversion failed\n");
        return 1;
    }

    printf("... Conversion complete.\n");
    return 0;
}
