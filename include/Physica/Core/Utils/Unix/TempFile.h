/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <array>
#include <cstdlib>
#include <cstring>
#ifdef _MSC_VER
    #include <fcntl.h>
    #include <io.h>
    #include <share.h>
    #include <string_view>
    #include <sys/stat.h>
#else
    #include <unistd.h>
#endif
#include "Physica/Core/Exception/Syscall.h"

namespace Physica {
    template<size_t N>
    class TempFile {
        using This = TempFile<N>;

        std::array<char, N> name;
        int fd;
    public:
        TempFile(const char (&nameFmt)[N]);
        TempFile(const This&) = delete;
        TempFile(This&& obj) noexcept;
        ~TempFile();
        /* Operators */
        This& operator=(This obj) noexcept { swap(obj); return *this; }
        /* Operations */
        void reserve(int64_t size);
        void release() noexcept { fd = -1; }
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] const char* getName() const noexcept { return name.data(); }
        [[nodiscard]] int getFd() const noexcept { return fd; }
    };

    template<size_t N>
    TempFile<N>::TempFile(const char (&nameFmt)[N]) : fd(-1) {
    #ifdef _MSC_VER
        std::string_view fmt{nameFmt};
        const auto slash = fmt.find_last_of("/\\");
        if (slash != std::string_view::npos)
            fmt.remove_prefix(slash + 1);

        for (int attempt = 0; attempt < 16 && fd == -1; ++attempt) {
            std::memcpy(name.data(), fmt.data(), fmt.size());
            name[fmt.size()] = '\0';
            check_syscall(_mktemp_s(name.data(), N) != 0);
            if (_sopen_s(&fd, name.data(), _O_CREAT | _O_EXCL | _O_RDWR | _O_BINARY, _SH_DENYNO, _S_IREAD | _S_IWRITE) != 0)
                fd = -1;
        }
        check_syscall(fd == -1);
    #else
        std::memcpy(name.data(), nameFmt, N);
        fd = mkstemp(name.data());
        check_syscall(fd == -1);
    #endif
    }

    template<size_t N>
    TempFile<N>::TempFile(This&& obj) noexcept : fd(obj.fd) {
        std::memcpy(name.data(), obj.name.data(), N);
        obj.fd = -1;
    }

    template<size_t N>
    TempFile<N>::~TempFile() {
        if (fd != -1) {
        #ifdef _MSC_VER
            _close(fd);
            _unlink(name.data());
        #else
            close(fd);
            unlink(name.data());
        #endif
            fd = -1;
        }
    }

    template<size_t N>
    void TempFile<N>::reserve(int64_t size) {
    #ifdef _MSC_VER
        check_syscall(_chsize_s(fd, size) != 0);
    #else
        check_syscall(ftruncate64(fd, size) == -1);
    #endif
    }

    template<size_t N>
    void TempFile<N>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(name, obj.name);
        std::swap(fd, obj.fd);
    }
}
