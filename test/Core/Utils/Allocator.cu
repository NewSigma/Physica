/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Utils/Allocator/DeviceAllocator.cuh"
#include "Physica/Core/Utils/Allocator/PageLockedAllocator.cuh"
#include "Allocator.h"

using namespace Physica;

int main() {
    check_allocator<DeviceAllocator<int>>();
    check_allocator<PageLockedAllocator<int>>();
    return 0;
}
