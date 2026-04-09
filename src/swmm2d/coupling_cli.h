/**
 * @file coupling_cli.h
 * @brief CLI entry point for 1D-2D coupled simulation.
 *
 * Called from main.c when the --coupled flag is used:
 *   runswmm --coupled <config.ini>
 */

#ifndef SWMM2D_COUPLING_CLI_H
#define SWMM2D_COUPLING_CLI_H

/**
 * Run a coupled 1D-2D simulation from the command line.
 *
 * @param argc  Number of arguments after --coupled.
 * @param argv  Arguments after --coupled (argv[0] = config file path).
 * @return 0 on success, non-zero on error.
 */
int coupling_cli(int argc, char *argv[]);

#endif /* SWMM2D_COUPLING_CLI_H */
