/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Utils/Allocator/HostAllocator.h"
#ifdef __linux__
    #include "Physica/Core/Utils/Allocator/MMapAllocator.h"
#endif
#include "Allocator.h"

using namespace Physica;

int main() {
    check_allocator<HostAllocator<int>>();
    check_allocator<HostAllocator<int, 64>>();
#ifdef __linux__
    check_allocator<MMapAllocator<int>>();
#endif
    return 0;
}
