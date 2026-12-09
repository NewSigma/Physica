/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2025 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Logger/LoggerRuntime.h"
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include "Physica/Logger/Logger/StdLogger.h"

using namespace Physica;

namespace {
    thread_local LogBuffer* threadLogBuffer = nullptr;
}

LogLevel LoggerRuntime::globalLevel = LogLevel::Info;

LoggerRuntime::LoggerRuntime()
        : timer()
        , bufferList()
        , bufferListMutex()
        , processingBufferID(0)
        , shouldExit(false) {
    registerLogger(std::unique_ptr<AbstractLogger>(new StdLogger(std::clog)));
    registerLogger(std::unique_ptr<AbstractLogger>(new StdLogger(std::cout)));
    registerLogger(std::unique_ptr<AbstractLogger>(new StdLogger(std::cerr)));
    // Init buffer for current thread or logThread will try to access a empty bufferList
    std::ignore = getBuffer();

    logThread = std::thread(&LoggerRuntime::logThreadMain, this);

    if (std::signal(SIGABRT, abort_handler) == SIG_ERR)
        Debug(STDERR, "Implementation forbid us from handling SIGABRT");
}

LoggerRuntime::~LoggerRuntime() {
    waitExit();
    for (auto& logger : loggerList)
        delete logger;
    for (LogBuffer* buffer : bufferList)
        delete buffer;
}
/**
 * \param logger
 * Pointer to a logger thar is allocated on heap.
 *
 * \return
 * The id of the registered logger.
 */
size_t LoggerRuntime::registerLogger(std::unique_ptr<AbstractLogger>&& logger) {
    auto nextID = loggerList.size();
    loggerList.push_back(logger.release());
    return nextID;
}

void LoggerRuntime::waitExit() noexcept {
    loggerShouldExit();
    if (logThread.joinable())
        logThread.join();
}

RingBuffer& LoggerRuntime::getBuffer() {
    if (shouldExit) [[unlikely]]
        throw std::runtime_error("[Error]: Try to append log to closed LoggerRuntime");
    if (threadLogBuffer == nullptr) {
        threadLogBuffer = new LogBuffer(DefaultBufferSize);
        std::unique_lock<std::mutex> lock(bufferListMutex);
        bufferList.push_back(threadLogBuffer);
    }
    return *threadLogBuffer;
}

void LoggerRuntime::releaseBuffer() noexcept {
    threadLogBuffer->schedualDelete();
    threadLogBuffer = nullptr;
}

LoggerRuntime& LoggerRuntime::getInstance() noexcept {
    static LoggerRuntime runtime{};
    return runtime;
}

void LoggerRuntime::logThreadMain() {
    // Format [11:49:23] [Physica:12|Info]: This is a log.
    using namespace std::chrono_literals;

    while (!shouldExit || (processingBufferID >= 0)) {
        while (processingBufferID < 0) {
            if (shouldExit)
                return;
            std::this_thread::sleep_for(1s);
            findNextBufferToLog();
        }

        bufferListMutex.lock();
        LogBuffer& buffer = *bufferList[processingBufferID];
        bufferListMutex.unlock();

        while (!buffer.empty()) {
            size_t loggerID;
            buffer.read(&loggerID);
            loggerList[loggerID]->log(buffer);
        }
        findNextBufferToLog();
    }
}

void LoggerRuntime::findNextBufferToLog() noexcept {
    std::unique_lock<std::mutex> lock(bufferListMutex);
    std::vector<LogBuffer*> newBufferList{};
    newBufferList.reserve(bufferList.size());
    for (auto ite = bufferList.begin(); ite != bufferList.end(); ++ite) {
        auto buffer = *ite;
        if (!(buffer->empty() && buffer->getShouldDelete()))
            newBufferList.push_back(buffer);
    }
    bufferList.swap(newBufferList);

    const size_t size = bufferList.size();
    for (size_t i = 0; i < size; ++i) {
        processingBufferID = static_cast<int>((processingBufferID + 1) % size);
        auto* buffer = bufferList[processingBufferID];
        if (!buffer->empty())
            return;
    }
    processingBufferID = -1;
}

void LoggerRuntime::abort_handler(int) noexcept {
    getInstance().~LoggerRuntime();
    std::_Exit(EXIT_FAILURE);
}
