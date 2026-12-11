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
#include <string>
#include <tuple>
#ifdef __linux__
    #include <fcntl.h>
    #include <unistd.h>
#endif
#include "Physica/Core/Physics/MD/ForceModel/VASPModel.h"
#include "Physica/Core/Exception/Syscall.h"
#include "Physica/Core/Parallel/Executor/ProcessExecutor.h"
#include "Physica/Core/Utils/NoImpl.h"

using namespace Physica;

namespace Physica::Internal {
    ProcessFuture runVASP(const std::string& pathToVasp, unsigned int numMPIProcess, const char* workingDir) {
    #ifdef __linux__
        const std::string logPath = std::string(workingDir) + "/log";
        const int logFd = open(logPath.c_str(), O_WRONLY | O_APPEND);
        check_syscall(logFd == -1);

        ProcessFuture future = ProcessExecutor::schedule([&]() {
            const int standardErr = dup(STDERR_FILENO);
            dup2(logFd, STDOUT_FILENO);
            dup2(logFd, STDERR_FILENO);
            [[maybe_unused]] int err = chdir(workingDir);
            /* Execute */ {
                constexpr int BufferSize = 16; // 16 is enough for unsigned int
                std::array<char, BufferSize> numProcess{};
                [[maybe_unused]] const auto count = std::format_to_n(numProcess.data(), numProcess.size(), "{}", numMPIProcess).size;
                assert(0 <= count && count < BufferSize && "[Error]: Unexpected bad format");
                execlp("mpirun", "mpirun", "-n", numProcess, pathToVasp.c_str(), nullptr);
            }
            dup2(standardErr, STDERR_FILENO);
            perror("[Error]: Failed to execute VASP");
            _exit(EXIT_FAILURE);
        });
        close(logFd);
        return future;
    #else
        std::ignore = pathToVasp;
        std::ignore = numMPIProcess;
        std::ignore = workingDir;
        noImpl();
    #endif
    }
}
