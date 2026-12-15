/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cstdlib>
#include <print>
#include <stdexcept>
#include "Physica/Core/Parallel/Distributed.h"
#include "Physica/Core/Parallel/DistributedImpl/MPI.h"
#include "Physica/Core/Parallel/DistributedImpl/SHMEM.h"
#include "DistributedImpl/MPI.h"
#include "DistributedImpl/SHMEM.h"

using namespace Physica;

Distributed::Distributed() noexcept {
    if constexpr (HasMPI() || HasSHMEM()) {
        try {
            if constexpr (HasMPI() && HasSHMEM()) {
                if (MPI::initialized() && !SHMEM::initialized())
                    throw std::runtime_error("[Error]: SHMEM must be initialized before MPI");
            }

            if constexpr (HasSHMEM())
                SHMEM::init();

            if constexpr (HasMPI())
                MPI::init();

            if constexpr (HasMPI() && HasSHMEM()) {
                if (MPI::getRank() != SHMEM::getPE() || MPI::getNumRank() != SHMEM::getNumPE())
                    throw std::runtime_error("[Error]: Rank and PE must be identical");
            }
        }
        catch (std::exception& e) {
            std::println(stderr, "{}", e.what());
            std::abort();
        }
    }
}

Distributed::~Distributed() {
    if constexpr (HasSHMEM())
        SHMEM::finalize();
    if constexpr (HasMPI())
        MPI::finalize();
}

Distributed& Distributed::getInstance() noexcept {
    static Distributed inst{};
    return inst;
}

int Distributed::getNumRank() noexcept {
    if constexpr (HasMPI())
        return MPI::getNumRank();
    else if constexpr (HasSHMEM())
        return SHMEM::getNumPE();
    else
        return 1;
}

int Distributed::getRank() noexcept {
    if constexpr (HasMPI())
        return MPI::getRank();
    else if constexpr (HasSHMEM())
        return SHMEM::getPE();
    else
        return 0;
}
