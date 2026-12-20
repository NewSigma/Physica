/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cassert>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/PermMatrixImpl/PermMatrixBase.h"

using namespace Physica;

PermMatrixBase::PermMatrixBase(size_t order) : indices(order) {
    for (size_t i = 0; i < order; ++i)
        indices[i] = i;
}

PermMatrixBase::PermMatrixBase(Array<size_t> indices_) : indices(std::move(indices_)) {
    std::unordered_set<size_t> buffer{};
    for (size_t index : indices) {
        if (index >= indices.getLength())
            throw std::invalid_argument("[Error]: Invalid index");
        buffer.insert(index);
    }
    if (buffer.size() != indices.getLength())
        throw std::invalid_argument("[Error]: Duplicate index is not allowed");
}

auto PermMatrixBase::operator=(This obj) noexcept -> This& {
    swap(obj);
    return *this;
}

auto PermMatrixBase::inv() const noexcept -> This {
    Array<size_t> result(indices.getLength());
    for (size_t i = 0; i < result.getLength(); ++i)
        result[indices[i]] = i;
    return PermMatrixBase(std::move(result));
}

auto PermMatrixBase::transpose() const noexcept -> This {
    return inv();
}

int PermMatrixBase::parity() const noexcept {
    int count = 0;
    for (size_t i = 0; i < getOrder(); ++i)
        for (size_t j = i + 1; j < getOrder(); ++j)
            count += indices[j] < indices[i];
    return count % 2;
}

size_t PermMatrixBase::getOrder() const noexcept {
    return indices.getLength();
}

void PermMatrixBase::swap_row(size_t row1, size_t row2) {
    std::swap(indices[row1], indices[row2]);
}

void PermMatrixBase::swap(This& __restrict obj) noexcept {
    assert(this != &obj && "[Error]: Self swap is likely a bug");
    indices.swap(obj.indices);
}
