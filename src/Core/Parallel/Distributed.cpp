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
    if constexpr (HasMPI() || HasOpenSHMEM()) {
        try {
            if constexpr (HasMPI() && HasOpenSHMEM()) {
                if (MPI::initialized() && !SHMEM::initialized())
                    throw std::runtime_error("[Error]: OpenSHMEM must be initialized before MPI");
            }

            if constexpr (HasOpenSHMEM())
                SHMEM::init();

            if constexpr (HasMPI())
                MPI::init();

            if constexpr (HasMPI() && HasOpenSHMEM()) {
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
    if constexpr (HasOpenSHMEM())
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
    else if constexpr (HasOpenSHMEM())
        return SHMEM::getNumPE();
    else
        return 1;
}

int Distributed::getRank() noexcept {
    if constexpr (HasMPI())
        return MPI::getRank();
    else if constexpr (HasOpenSHMEM())
        return SHMEM::getPE();
    else
        return 0;
}
