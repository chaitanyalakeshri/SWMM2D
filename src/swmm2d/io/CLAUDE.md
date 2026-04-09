# io/ — Input/Output Module

This module handles reading mesh input files and writing simulation results.

## Scope

- **Mesh input parsing**: Read 2D mesh definition from input files (format TBD by Architect)
- **Result output**: Write 2D simulation results (depths, velocities, fluxes) per time step
- **Consistency with 1D**: Follow patterns established by the 1D engine's I/O where appropriate

## Design Considerations

- **Large data volumes**: 2D meshes can have millions of cells, each with timeseries output. The output format must handle this efficiently.
- **Crash recovery**: Simulation engines can crash mid-run. The output format should support incremental writes so partial results are recoverable, not lost.
- **Modern formats**: Investigating columnar formats (e.g., GeoParquet) for efficient storage and query of spatiotemporal data. Architect + Research will evaluate trade-offs.
- **Backward compatibility**: The 1D engine writes to a custom binary format (`output.c`). The 2D output should integrate cleanly but is not required to use the same format.

## Coordination

- **Output format decision**: consult Architect (who will use Research for evaluation)
- **Mesh input format**: must match what the Mesh teammate implements
- All plans require user approval before implementation
