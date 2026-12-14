/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <bit>
#include <cassert>
#include <stdexcept>
#include <shmem.h>
#include "Physica/Core/Parallel/DistributedImpl/SHMEM.h"
#include "Physica/Core/Exception/SHMEMException.h"
#include "SHMEM.h"

using namespace Physica;

namespace {
    constinit bool flag = false;
}

namespace Physica::SHMEM {
    void init() {
        int provided = -1;
        if (!initialized())
            check_shmem(shmem_init_thread(SHMEM_THREAD_MULTIPLE, &provided));
        shmem_query_thread(&provided);
        if (provided < SHMEM_THREAD_MULTIPLE)
            throw std::runtime_error("[Error]: Physica requires SHMEM_THREAD_MULTIPLE");
        flag = true;
    }

    void finalize() noexcept {
        shmem_finalize();
        flag = false;
    }
    /**
     * TODO: OpenMPI does not support OpenSHMEM v1.6; implement initialized() using shmem_query_initialized once they are ready
     */
    bool initialized() noexcept {
        return flag;
    }

    int getPE() noexcept {
        return shmem_my_pe();
    }

    int getNumPE() noexcept {
        return shmem_n_pes();
    }

    void* allocate(size_t bytes) noexcept {
        return shmem_malloc(bytes);
    }

    void* allocate(size_t bytes, size_t alignment) noexcept {
        assert(std::has_single_bit(alignment) && "[Error]: Alignment must be a power of two");
        return shmem_align(alignment, bytes);
    }

    void deallocate(void* p) noexcept {
        if (p != nullptr)
            shmem_free(p);
    }
}
