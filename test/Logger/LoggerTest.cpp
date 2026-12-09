/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2025 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Logger/Logger/AbstractLogger.h"
#include "Physica/Logger/LoggerRuntime.h"

using namespace Physica;

int main() {
    Info(LoggerRuntime::STDOUT, "Test begin.");
    Warn(LoggerRuntime::STDERR, "This is %c %s%c", 'a', "Logger", '.');

    char str[] = "This is a dynamic string.";
    Info(LoggerRuntime::STDOUT, "%s", str);

    AbstractLogger& stdoutLogger = getLogger(LoggerRuntime::STDOUT);
    stdoutLogger.localLevel = LogLevel::Debug;
    Debug(LoggerRuntime::STDOUT, "This is debug mode.");
    stdoutLogger.localLevel = LogLevel::Info;
    Debug(LoggerRuntime::STDERR, "This message should not appear.");
    return 0;
}
