/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <fstream>
#include "AbstractLogger.h"

namespace Physica {
    class PHYSICA_API FileLogger final : public AbstractLogger {
        using This = FileLogger;
        std::ofstream file;
    public:
        FileLogger(const char* filename, bool trunc);
        FileLogger(const This&) = delete;
        ~FileLogger() override = default;
        /* Operators */
        This& operator=(const This&) = delete;
        /* Operations */
        void log(LogBuffer& buffer) final;
    };
}
