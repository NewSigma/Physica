/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <fstream>
#include <string>
#include <tuple>
#ifdef __linux__
    #include <fcntl.h>
    #include <unistd.h>
#endif
#include "Physica/Core/Physics/MD/ForceModel/QEModel.h"
#include "Physica/Core/Exception/IOException.h"
#include "Physica/Core/Exception/Syscall.h"
#include "Physica/Core/Parallel/Executor/ProcessExecutor.h"
#include "Physica/Core/Utils/Container/Array.h"
#include "Physica/Core/Utils/NoImpl.h"

using namespace Physica;

namespace Physica::Internal {
    ProcessFuture runQE(const std::string& pathToPW, unsigned int numMPIProcess, const char* inputPath, const char* outputPath) {
    #ifdef __linux__
        std::array<int, 2> fd{};
        check_syscall(pipe(fd.data()) == -1);
        const int outputFd = open(outputPath, O_WRONLY | O_TRUNC);
        check_syscall(outputFd == -1);

        ProcessFuture future = ProcessExecutor::schedule([&]() {
            const int standardErr = dup(STDERR_FILENO);
            check_syscall(dup2(outputFd, STDOUT_FILENO) == -1);
            check_syscall(dup2(outputFd, STDERR_FILENO) == -1);
            close(fd[1]);
            check_syscall(dup2(fd[0], STDIN_FILENO) == -1);
            close(fd[0]);
            /* Execute */ {
                constexpr int BufferSize = 16; // 16 is enough for unsigned int
                std::array<char, BufferSize> numProcess{};
                [[maybe_unused]] const auto count = std::format_to_n(numProcess.data(), numProcess.size(), "{}", numMPIProcess).size;
                assert(0 <= count && count < BufferSize && "[Error]: Unexpected bad format");
                execlp("mpirun", "mpirun", "-n", numProcess, pathToPW.c_str(), "-n", numProcess, "-nk", numProcess, nullptr);
            }
            dup2(standardErr, STDERR_FILENO);
            perror("[Error]: Failed to execute QE");
            _exit(EXIT_FAILURE);
        });

        close(outputFd);
        close(fd[0]);
        std::ifstream fin(inputPath);
        if (!fin) [[unlikely]]
            throw IOException("[Error]: No QE input found, this is impossible");
        fin.seekg(0, std::ios::end);
        const auto size = fin.tellg();
        fin.seekg(0, std::ios::beg);
        Array<char> buffer(size);
        fin.read(buffer.data(), size);
        check_syscall(write(fd[1], buffer.data(), size) == -1);
        close(fd[1]);
        return future;
    #else
        std::ignore = pathToPW;
        std::ignore = numMPIProcess;
        std::ignore = inputPath;
        std::ignore = outputPath;
        noImpl();
    #endif
    }
}
