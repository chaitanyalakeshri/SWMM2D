# SWMM2D

A coupled 1D-2D flood modelling engine built on top of [EPA SWMM 5.2.4](https://www.epa.gov/water-research/storm-water-management-model-swmm).

SWMM2D extends the Storm Water Management Model (SWMM) with a 2D surface flood modelling module. The goal is to keep the 1D and 2D engines as separate as possible, so that existing 1D models continue to produce reliable results. However, since this project is in early development, the architecture and coupling strategy may evolve as integration challenges are understood.

> **Status:** Early development. The 1D engine (EPA SWMM 5.2.4) is functional. The 2D surface module is not yet implemented.

## Prerequisites

- **CMake** 3.10 or higher ([download](https://cmake.org/download/))
- **A C compiler** - one of:
  - Visual Studio 2022 or 2019 (Windows)
  - GCC (Linux / macOS)
  - Clang (macOS / Linux)
- **OpenMP** (optional - usually included with your compiler)

Verify CMake is installed:

```bash
cmake --version
```

## Building

### Command Line (All Platforms)

```bash
git clone https://github.com/YOUR_USERNAME/SWMM2D.git
cd SWMM2D
mkdir build && cd build
cmake ..
cmake --build . --config Release
```

**Windows with Visual Studio compiler:**

```bash
mkdir build && cd build
cmake -G "Visual Studio 17 2022" -A x64 ..
cmake --build . --config Release
```

| Visual Studio Version | Generator Name              |
|-----------------------|-----------------------------|
| VS 2022               | `"Visual Studio 17 2022"`   |
| VS 2019               | `"Visual Studio 16 2019"`   |

### Visual Studio 2022

**Option A — Open as CMake project (recommended):**
1. **File > Open > Folder** and select the project root
2. VS auto-detects `CMakeLists.txt` and configures
3. Build with `Ctrl+Shift+B`

**Option B — Open the generated solution:**
1. Generate with cmake (see command line steps above)
2. Open `build/SWMM2D.sln`
3. Set configuration to **Release | x64** and build

### Visual Studio Code

**Required extensions:**
- [C/C++](https://marketplace.visualstudio.com/items?itemName=ms-vscode.cpptools) (Microsoft)
- [CMake Tools](https://marketplace.visualstudio.com/items?itemName=ms-vscode.cmake-tools) (Microsoft)

**Setup:**
1. Open the project folder in VS Code
2. Select a compiler kit when prompted (e.g., **Visual Studio Community 2022 Release - amd64**)
3. VS Code auto-configures via CMake

| Action             | Shortcut                                    |
|--------------------|---------------------------------------------|
| Build              | `Ctrl+Shift+B`                              |
| Configure          | `Ctrl+Shift+P` > "CMake: Configure"         |
| Debug              | `F5`                                        |
| Switch Debug/Release | Click build type in status bar            |

### CLion

Open the project folder. CLion auto-detects `CMakeLists.txt`. Select Debug/Release from the toolbar and build with `Ctrl+F9`.

### Xcode (macOS)

```bash
mkdir build && cd build
cmake -G Xcode ..
open SWMM2D.xcodeproj
```

## Build Outputs

| Platform | Library                    | Executable      | Location             |
|----------|----------------------------|-----------------|----------------------|
| Windows  | `swmm5.dll`                | `runswmm.exe`   | `build/Release/`     |
| Linux    | `libswmm5.so`              | `runswmm`       | `build/`             |
| macOS    | `libswmm5.dylib`           | `runswmm`       | `build/`             |

## Running a Simulation

```bash
runswmm <input-file.inp> <report-file.rpt> [output-file.out]

# Example using included files
./build/Release/runswmm docs/apps_manual/files/Example1-Pre.inp report.rpt output.out

# Help and version
runswmm --help
runswmm --version
```

## SWMM API

The engine compiles to a shared library with a C API defined in `src/swmm5/swmm5.h`:

```c
#include "swmm5.h"

// Run a complete simulation
swmm_run("input.inp", "report.rpt", "output.out");

// Or step through manually
swmm_open("input.inp", "report.rpt", "output.out");
swmm_start(1);
double elapsed;
do {
    swmm_step(&elapsed);
} while (elapsed > 0);
swmm_end();
swmm_report();
swmm_close();
```

Python and Pascal bindings are available in `docs/api_guide/`.

## Documentation

| Document | Location |
|----------|----------|
| Engine source code roadmap | `docs/Roadmap.txt` |
| SWMM 5.2.4 API Guide | `docs/api_guide/` |
| Applications Manual (with examples) | `docs/apps_manual/` |
| Reference Manuals (Hydrology, Hydraulics, Water Quality) | `docs/reference_manuals/` |

## Contributing

Contributions are welcome.

**Build configuration** is managed through `CMakeLists.txt`. Do not use IDE-specific dialogs to add files or projects. Edit `CMakeLists.txt` instead — all IDEs (Visual Studio, VS Code, CLion, Xcode) read from it and stay in sync automatically.

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/my-feature`)
3. Make your changes
4. Build and test locally
5. Submit a pull request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

The EPA SWMM 5.2.4 engine source code (`src/swmm5/`) is in the public domain as a work of the United States Government.

## Acknowledgments

- [U.S. EPA](https://www.epa.gov/) for the SWMM 5.2.4 computational engine
- Lewis Rossman (EPA) - original SWMM 5 author
