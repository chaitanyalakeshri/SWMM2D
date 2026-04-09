/**
 * @file sizefield.h
 * @brief Size field computation, downsampling, and Gmsh Structured binary
 *        field output.
 *
 * Computes element sizes from DEM height deviation with gradient limiting,
 * optionally downsamples the resulting grid with min-pooling, and writes
 * the size field as a Gmsh Structured binary field file for use as a
 * background mesh size field.
 */

#ifndef SWMM2D_SIZEFIELD_H
#define SWMM2D_SIZEFIELD_H

#include "dem_reader.h"

/**
 * Compute size field from DEM height deviation with gradient limiting.
 *
 * Computes local elevation range (max-min) in a window proportional to h_max,
 * maps height deviation to element size, then enforces smooth size transitions
 * using iterative raster sweeps with spatially varying growth rates.
 *
 * @param dem              Input DEM data.
 * @param h_min            Minimum element edge length (from area_min).
 * @param h_max            Maximum element edge length (from area_max).
 * @param height_threshold Elevation range (m) at which size = h_min.
 * @param growth_tight     Growth rate for steep zones (m/m, e.g. 0.15).
 * @param growth_relax     Growth rate for flat zones (m/m, e.g. 0.50).
 * @param size_out         Receives allocated size grid [height * width].
 *                         Caller must free().
 * @return 0 on success, -1 on error.
 */
int sizefield_from_heightdev(const DEM *dem,
                              double h_min, double h_max,
                              double height_threshold,
                              double growth_tight, double growth_relax,
                              float **size_out);

/**
 * Downsample a size field grid using min-pooling.
 * Takes the minimum value in each (factor x factor) block to preserve
 * steep-slope signals (conservative — never coarsens where terrain demands
 * fine mesh).
 *
 * @param grid       Input size grid [height * width].
 * @param width      Input grid width.
 * @param height     Input grid height.
 * @param factor     Downsample factor (e.g., 5 means 5x5 blocks -> 1 cell).
 *                   If factor <= 1, copies the input unchanged.
 * @param out_grid   Receives allocated downsampled grid. Caller must free().
 * @param out_width  Receives output grid width.
 * @param out_height Receives output grid height.
 * @return 0 on success, -1 on error.
 */
int sizefield_downsample(const float *grid, int width, int height,
                         int factor,
                         float **out_grid, int *out_width, int *out_height);

/**
 * Write a size field as a Gmsh Structured binary field file.
 *
 * Gmsh's Structured field reads a regular grid with bilinear interpolation.
 * Binary format: header (6 doubles + 3 int32) + nx*ny doubles (row-major).
 *
 * Header: Ox, Oy, Oz (origin), Dx, Dy, Dz (spacing), nx, ny, nz (grid size)
 * Values: size[0,0], size[0,1], ..., size[ny-1,nx-1] as float64
 *
 * @param filepath     Output file path.
 * @param size_grid    Size field grid [height * width] as float32.
 * @param width        Grid width (columns) = nx.
 * @param height       Grid height (rows) = ny.
 * @param origin_x     X coordinate of grid origin (pixel center of [0,0]).
 * @param origin_y     Y coordinate of grid origin (pixel center of [0,0]).
 * @param pixel_size_x Grid spacing in X direction.
 * @param pixel_size_y Grid spacing in Y direction (positive, even though
 *                     DEM uses negative for north-up).
 * @return 0 on success, -1 on error.
 */
int sizefield_write_structured(const char *filepath,
                               const float *size_grid,
                               int width, int height,
                               double origin_x, double origin_y,
                               double pixel_size_x, double pixel_size_y);

#endif /* SWMM2D_SIZEFIELD_H */
