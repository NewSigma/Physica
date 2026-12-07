/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cstdlib>
#include <iostream>
#include "Physica/Core/Exception/IOException.h"
#include "Physica/Logger/Logger/FileLogger.h"

using namespace Physica;

FileLogger::FileLogger(const char* filename, bool trunc)
        : file(filename, std::ios_base::out | std::ios_base::binary | (trunc ? std::ios_base::trunc : std::ios_base::app)) {
    if (!file)
        throw IOException("[Error]: Failed to open file");
}

void FileLogger::log(LogBuffer& buffer) {
    file << buffer.makeMsgString() << '\n';
    if (!file) {
        std::cerr << "[Error]: Failed to write to log file\n";
        exit(EXIT_FAILURE);
    }
}
