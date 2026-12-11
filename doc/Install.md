<!--
This file is part of Physica.

SPDX-FileCopyrightText: 2025-2026 Weibo He
SPDX-License-Identifier: GFDL-1.3-no-invariants-or-later
-->

# Install

1. We adopt CMake as our building system:

[CMake](https://cmake.org/) Refer [CMakeLists.txt](../CMakeLists.txt) for version requirements  

2. A C++ compiler that support C++ 23, the following compilers are tested:

[GCC](https://gcc.gnu.org/) 14,15  
[clang](https://clang.llvm.org/) 23 (libstdc++ and libc++)  
[MSVC](https://visualstudio.microsoft.com/) 14.52  

3. Addtional libraries:

[hwloc](https://www.open-mpi.org/projects/hwloc/)  
[fftw](http://www.fftw.org)  
[HDF5](https://www.hdfgroup.org/solutions/hdf5/) (Optional, Recommended data format)  
[oneMKL](https://www.intel.com/) (Optional)  
[openMPI](https://www.open-mpi.org/) (Optional)  
[CUDA](https://developer.nvidia.com/cuda-downloads) (Optional)  
[cuDSS](https://developer.nvidia.com/cudss) (Required by CUDA)  
[Qt](https://www.qt.io/) (Optional, Plotting support)  
[mimalloc](https://github.com/microsoft/mimalloc) (Optional)  
[LLVM](https://llvm.org/) The same version as clang (Optional)  
[vectorclass](https://github.com/vectorclass/version2) (Bundled)  

See [minimal requirements](../.github/env/minimal.yml), [full requirements](../.github/env/full.yml) and [cuda requirements](../.github/env/cuda.yml) for detailed version. We recommend incrementally installing them according to your specific requirements.

4. Compile *Physica* using the following command:  

``` Bash
mkdir -p /path/to/Physica/build
cd /path/to/Physica/build
cmake -DCMAKE_INSTALL_PREFIX=/path/to/install -DCMAKE_BUILD_TYPE=Release ../
cmake --build .
cmake --install .
```

On Windows, run these commands from a Developer Command Prompt so that the MSVC toolchain is available.

Note: Set CMake options as you need, refer to [CMakeLists.txt](../CMakeLists.txt) for a full list of options.  

5. Test *Physica* using the following command:  

``` Bash
cd /path/to/Physica/build/test
ctest --parallel
```

Do not use *Physica* if any test were failed.  

To use *Physica*, examples that under /path/to/install/Physica/examples are ready to use(Note: BUILD_EXAMPLES is OFF by default). Link *Physica* as a part of your project for production use.
