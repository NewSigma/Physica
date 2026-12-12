/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Test.h"
#include <cstdlib>
#include <print>
#include "Physica/Core/Parallel/Distributed.h"
#ifdef PHYSICA_MPI
    #include <mpi.h>
    #include "Physica/Core/Parallel/DistributedImpl/MPI.h"
#endif
#ifdef PHYSICA_OpenSHMEM
    #include <shmem.h>
    #include "Physica/Core/Parallel/DistributedImpl/SHMEM.h"
#endif
#ifdef _MSC_VER
    #include <crtdbg.h>
#endif

namespace {
#ifdef _MSC_VER
    struct CrtReportMode {
        CrtReportMode() noexcept {
            _set_error_mode(_OUT_TO_STDERR);
            _CrtSetReportMode(_CRT_ASSERT, _CRTDBG_MODE_FILE);
            _CrtSetReportFile(_CRT_ASSERT, _CRTDBG_FILE_STDERR);
            _CrtSetReportMode(_CRT_ERROR, _CRTDBG_MODE_FILE);
            _CrtSetReportFile(_CRT_ERROR, _CRTDBG_FILE_STDERR);
        }
    } crtReportMode;
#endif

    [[noreturn, gnu::cold]] void expect_fail(std::source_location loc, uint64_t seed) noexcept {
        using namespace Physica;
        std::println("Failed at file: {}:{}:{}", loc.file_name(), loc.line(), loc.column());
        std::println("          func: {}", loc.function_name());
        if (seed != 0)
            std::println("          seed: {}", seed);
        std::fflush(nullptr);

    #ifdef PHYSICA_MPI
        if (MPI::initialized() && Distributed::getRank() > 1)
            MPI_Abort(MPI_Comm(MPI::World), EXIT_FAILURE);
    #elifdef PHYSICA_OpenSHMEM
        if (SHMEM::initialized())
            shmem_global_exit(EXIT_FAILURE);
    #endif
        exit(EXIT_FAILURE);
    }
}

namespace Physica {
    void expect(bool pass, std::source_location loc, uint64_t seed) noexcept {
        if (!pass) [[unlikely]]
            expect_fail(loc, seed);
    }
}
