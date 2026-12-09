/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <array>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <utility>
#ifdef _MSC_VER
    #include <direct.h>
    #include <string_view>
#else
    #include <unistd.h>
#endif
#include "Physica/Core/Exception/Syscall.h"

namespace Physica {
    template<size_t N>
    class TempDir {
        using This = TempDir<N>;

        std::array<char, N> name;
        bool valid;
    public:
        TempDir(const char (&name_template)[N]);
        TempDir(const TempDir&) = delete;
        TempDir(TempDir&& obj) noexcept;
        ~TempDir();
        /* Operators */
        TempDir& operator=(TempDir obj) noexcept { swap(obj); return *this; }
        /* Operations */
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] const char* getName() const noexcept { return name.data(); }
    };

    template<size_t N>
    TempDir<N>::TempDir(const char (&name_template)[N]) : valid(false) {
    #ifdef _MSC_VER
        std::string_view tmpl{name_template};
        const auto slash = tmpl.find_last_of("/\\");
        if (slash != std::string_view::npos)
            tmpl.remove_prefix(slash + 1);

        for (int attempt = 0; attempt < 16 && !valid; ++attempt) {
            std::memcpy(name.data(), tmpl.data(), tmpl.size());
            name[tmpl.size()] = '\0';
            check_syscall(_mktemp_s(name.data(), N) != 0);
            if (_mkdir(name.data()) == 0)
                valid = true;
        }
    #else
        std::memcpy(name.data(), name_template, N);
        valid = mkdtemp(name.data()) != nullptr;
    #endif
        check_syscall(!valid);
    }

    template<size_t N>
    TempDir<N>::TempDir(TempDir&& obj) noexcept : valid(std::exchange(obj.valid, false)) {
        std::memcpy(name.data(), obj.name.data(), N);
    }

    template<size_t N>
    TempDir<N>::~TempDir() {
        if (valid) {
            std::error_code error;
            std::filesystem::remove_all(name.data(), error);
            valid = false;
        }
    }

    template<size_t N>
    void TempDir<N>::swap(TempDir& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(name, obj.name);
        std::swap(valid, obj.valid);
    }
}
