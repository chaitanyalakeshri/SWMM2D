/**
 * @file meshgen_cli.h
 * @brief Command-line interface for mesh generation.
 *
 * Parses CLI arguments and invokes meshgen_generate().
 * Called from main.c when the first argument is "--meshgen".
 */

#ifndef SWMM2D_MESHGEN_CLI_H
#define SWMM2D_MESHGEN_CLI_H

/**
 * Run mesh generation from command-line arguments.
 *
 * Usage:
 *   runswmm --meshgen --dem <file.tif> --polygon <file> -o <mesh.msh> [options]
 *
 * Required:
 *   --dem <path>          GeoTIFF DEM file
 *   --polygon <path>      Area-of-interest polygon file.
 *                         Accepts any OGR-supported vector format:
 *                         Shapefile (.shp), GeoJSON (.geojson),
 *                         GeoPackage (.gpkg), KML (.kml), and more.
 *   -o, --output <path>   Output mesh file (.msh)
 *
 * Optional:
 *   --size-min <val>      Minimum triangle edge length (default: 5.0)
 *   --size-max <val>      Maximum triangle edge length (default: 50.0)
 *   --slope-flat <val>    Slope threshold for coarse mesh (default: 0.01)
 *   --slope-steep <val>   Slope threshold for fine mesh (default: 0.30)
 *   --bc <type>           Default boundary condition: normal, wall, inflow, wlevel
 *                         (default: normal)
 *   --gmsh <path>         Path to gmsh executable (default: search PATH)
 *   -v, --verbose         Show detailed Gmsh output
 *   -q, --quiet           Suppress all output
 *
 * @param argc  Argument count (excluding the "--meshgen" argument itself).
 * @param argv  Argument array (starting after "--meshgen").
 * @return 0 on success, non-zero on error.
 */
int meshgen_cli(int argc, char *argv[]);

/**
 * Convert a Gmsh MSH 2.2 file to an ESRI Shapefile.
 *
 * Usage:
 *   runswmm --mesh2shp <mesh.msh> -o <output.shp>
 *
 * @param argc  Argument count (excluding "--mesh2shp").
 * @param argv  Argument array (starting after "--mesh2shp").
 * @return 0 on success, non-zero on error.
 */
int mesh2shp_cli(int argc, char *argv[]);

#endif /* SWMM2D_MESHGEN_CLI_H */
