<!--
This file is part of Physica.

SPDX-FileCopyrightText: 2025-2027 Weibo He
SPDX-License-Identifier: GFDL-1.3-no-invariants-or-later
-->

# Install

## Installation

1. We use CMake as our build system. See [CMakeLists.txt](../CMakeLists.txt) for the minimum required CMake version.

2. A compiler that supports C++23 is required. The following compilers are tested:

   - [GCC](https://gcc.gnu.org/) 14, 15
   - [Clang](https://clang.llvm.org/) 23 (libstdc++ and libc++)
   - [MSVC](https://visualstudio.microsoft.com/) 14.52

3. Additional libraries:

   - [hwloc](https://www.open-mpi.org/projects/hwloc/)
   - [FFTW](http://www.fftw.org)
   - [HDF5](https://www.hdfgroup.org/solutions/hdf5/) (optional, recommended data format)
   - [oneMKL](https://www.intel.com/) (optional)
   - [OpenMPI](https://www.open-mpi.org/) (optional)
   - [CUDA](https://developer.nvidia.com/cuda-downloads) (optional)
   - [cuDSS](https://developer.nvidia.com/cudss) (required when using CUDA)
   - [Qt](https://www.qt.io/) (optional, plotting support)
   - [mimalloc](https://github.com/microsoft/mimalloc) (optional)
   - [LLVM](https://llvm.org/) (optional, same version as Clang)
   - [vectorclass](https://github.com/vectorclass/version2) (bundled)

   See [minimal requirements](../.github/env/minimal.yml), [full requirements](../.github/env/full.yml), and [CUDA requirements](../.github/env/cuda.yml) for detailed version requirements. We recommend installing them incrementally according to your needs.

4. Build *Physica* using the following commands:

```bash
mkdir -p /path/to/Physica/build
cd /path/to/Physica/build
cmake -DCMAKE_INSTALL_PREFIX=/path/to/install -DCMAKE_BUILD_TYPE=Release ../
cmake --build .
cmake --install .
```

On Windows, run these commands from a Developer Command Prompt so that the MSVC toolchain is available.

Note: Set CMake options as needed. See [CMakeLists.txt](../CMakeLists.txt) for a full list of options.

5. Test *Physica* using the following commands:

```bash
cd /path/to/Physica/build/test
ctest --parallel
```

Do not use *Physica* if any test fails.

To use *Physica*, examples installed under `/path/to/install/Physica/examples` are ready to use (note that `BUILD_EXAMPLES` is `OFF` by default). Link *Physica* as a library in your project for production use.

## Versioning

*Physica* uses a year-based semantic versioning scheme of the form `Physica <year>[a-z]`, and the optional lowercase letter denotes a backport release.

- **Major version (`<year>`)**: Versions with different years are incompatible with each other. Upgrading from one year to another may require source changes.
- **Minor version (optional `[a-z]`)**: Adds a bug-fix backport within the same year. Backport releases preserve compatibility with their major version and do not introduce new features.
- For example, `Physica 2027` is the initial release of the 2027 series, and `Physica 2027a` is its first backport release.
