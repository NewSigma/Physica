/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <fstream>
#include "AbstractLogger.h"

namespace Physica {
    class PHYSICA_API FileLogger final : public AbstractLogger {
        std::ofstream file;
    public:
        FileLogger(const char* filename, bool trunc);
        ~FileLogger() override = default;
        /* Operations */
        void log(LogBuffer& buffer) override final;
    };
}
