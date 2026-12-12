/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <print>
#include "Physica/Core/Scalar/Real.h"
#include "Physica/Core/Parallel/DistributedImpl/MPI.h"

using namespace Physica;

void Real<Float32>::dump() const noexcept {
    std::println("{}", *this);
}

void Real<Float64>::dump() const noexcept {
    std::println("{}", *this);
}

auto Real<Float32>::dtype_mpi() noexcept -> Handle<HandleType::MPI_Dtype> {
    return MPI::dtype<float>();
}

auto Real<Float64>::dtype_mpi() noexcept -> Handle<HandleType::MPI_Dtype> {
    return MPI::dtype<double>();
}
