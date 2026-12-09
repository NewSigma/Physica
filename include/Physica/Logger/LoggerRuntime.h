/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2024 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cassert>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <unordered_map>
#include <thread>
#include <mutex>
#include <memory>
#include "LogBuffer.h"
#include "LoggerType.h"
#include "LoggerTimer.h"
#include "FormatAnalyzer.h"

namespace Physica {
    class AbstractLogger;
    /**
     * Three loggers will be created after initialized: std::clog, std::cout, std::cerr,
     * whose ids are 0, 1 and 2.
     *
     * The ids are arranged to equal to the file descriptors of stdio.
     *
     * The implementation is based on NanaLog[1]
     *
     * References:
     * [1] Yang. Stephen,Park. Seo Jin,Ousterhout. John. NanoLog: A nanosecond scale logging system[J]. Proceedings of the 2018 USENIX Annual Technical Conference, USENIX ATC 2018:335-349
     */
    class PHYSICA_API LoggerRuntime {
    public:
        constexpr static const char* __restrict levelString[4] = { "Fatal", "Warn", "Info", "Debug" };
        constexpr static size_t unassignedLogID = 0;
        constexpr static int STDOUT = 1;
        constexpr static int STDERR = 2;
        static LogLevel globalLevel;
    private:
        constexpr static size_t DefaultBufferSize = 1U << 20U;

        LoggerTimer timer;
        std::vector<LogBuffer*> bufferList;
        std::mutex bufferListMutex;
        /**
         * ID of buffer being logged.
         */
        int processingBufferID;
        std::vector<AbstractLogger*> loggerList;
        std::vector<LogInfo> logInfos;
        /**
         * The thread used to output logs.
         */
        std::thread logThread;
        bool shouldExit;
    public:
        LoggerRuntime(const LoggerRuntime&) = delete;
        LoggerRuntime(LoggerRuntime&&) noexcept = delete;
        ~LoggerRuntime();
        /* Operators */
        LoggerRuntime& operator=(const LoggerRuntime&) = delete;
        LoggerRuntime& operator=(LoggerRuntime&&) noexcept = delete;
        /* Operations */
        size_t registerLogger(std::unique_ptr<AbstractLogger>&& logger);
        void registerLogInfo(const LogInfo& info) { logInfos.push_back(info); }
        void loggerShouldExit() noexcept { shouldExit = true; }
        void waitExit() noexcept;
        /* Getters */
        [[nodiscard]] const LoggerTimer& getTimer() const noexcept { return timer; }
        [[nodiscard]] AbstractLogger& getLogger(size_t index) const { assert(index < loggerList.size()); return *loggerList[index]; }
        [[nodiscard]] size_t getNextLogID() const noexcept { return logInfos.size(); }
        [[nodiscard]] LogInfo getLogInfo(size_t index) const { return logInfos[index]; }
        [[nodiscard]] RingBuffer& getBuffer();
        /* Setters */
        void releaseBuffer() noexcept;
        /* Static Members */
        [[nodiscard]] static LoggerRuntime& getInstance() noexcept;
    private:
        LoggerRuntime();
        /* Operations */
        void logThreadMain();
        void findNextBufferToLog() noexcept;
        /* Static members */
        [[noreturn]] static void abort_handler(int sig) noexcept;
    };

    inline AbstractLogger& getLogger(size_t index) {
        return LoggerRuntime::getInstance().getLogger(index);
    }

    template<typename... Ts>
    void log(const ArgType* p_args, size_t logID, Ts... args);
}

#include "LoggerRuntimeImpl.h"
#include "Logger/AbstractLogger.h"

#define Log(loggerID, severity, format, ...)                                                        \
    do {                                                                                            \
        using namespace Physica;                                                                    \
        AbstractLogger& logger = LoggerRuntime::getInstance().getLogger(loggerID);                  \
        LogLevel level = logger.getCurrentLevel();                                                  \
        if(level >= LogLevel::severity) {                                                           \
            constexpr size_t argCount = getArgCount(format);                                        \
            static constexpr std::array<ArgType, argCount> argArray                                 \
                                                        = analyzeFormatString<argCount>(format);    \
            static size_t logID = LoggerRuntime::unassignedLogID;                                   \
                                                                                                    \
            if(logID == LoggerRuntime::unassignedLogID) {                                           \
                constexpr LogInfo info{                                                             \
                        LoggerRuntime::levelString[static_cast<int>(LogLevel::severity) - 1],       \
                        format,                                                                     \
                        getFileName(__FILE__),                                                      \
                        __LINE__,                                                                   \
                        argArray.data(),                                                            \
                        argCount};                                                                  \
                LoggerRuntime::getInstance().registerLogInfo(info);                                 \
                logID = LoggerRuntime::getInstance().getNextLogID();                                \
            }                                                                                       \
            constexpr const ArgType* p_args = argCount == 0 ? nullptr : argArray.data();            \
            writeArgs(p_args, static_cast<size_t>(loggerID));                                       \
            Physica::log(p_args, logID, ##__VA_ARGS__);                                             \
        }                                                                                           \
    } while(false)

#ifndef NDEBUG
    #define Debug(loggerID, format, ...) Log(loggerID, Debug, format, ##__VA_ARGS__)
#else
    #define Debug(loggerID, format, ...) do {} while(false)
#endif

#define Info(loggerID, format, ...) Log(loggerID, Info, format, ##__VA_ARGS__)

#define Warn(loggerID, format, ...) Log(loggerID, Warn, format, ##__VA_ARGS__)

#define Fatal(loggerID, format, ...)                    \
    do {                                                \
        using namespace Physica;                        \
        Log(loggerID, Fatal, format, ##__VA_ARGS__);    \
        std::abort();                                   \
    } while(false)
/**
 * Use Error instead of Fatal when a system call fails.
 */
#define Error(loggerID, message) Fatal(loggerID, "%s: %s", message, strerror(errno))

// TODO: A better logger for both C++ and CUDA is required.
#define cuDebug(x) do { printf("[] [Debug] [%s:%d]: %s\n", __FILENAME__, __LINE__, x); } while(false)
#define cuWarning(x) do { printf("[] [Warning] [%s:%d]: %s\n", __FILENAME__, __LINE__, x); } while(false)
#define cuCritical(x) do { printf("[] [Critical] [%s:%d]: %s\n", __FILENAME__, __LINE__, x); } while(false)
#define cuFatal(x)                                                    \
    do {                                                              \
        printf("[] [Fatal] [%s:%d]: %s\n", __FILENAME__, __LINE__, x);\
        cudaDeviceReset();                                            \
        exit(EXIT_FAILURE);                                           \
    } while(false)
#define cuInfo(x) do { printf("[] [Info] [%s:%d]: %s\n", __FILENAME__, __LINE__, x); } while(false)
