/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstdlib>
#include <utility>
#include "Physica/Core/Utils/CRTP.h"
#include "Physica/Core/Utils/Builtin.h"
#include "Physica/Core/Utils/BuiltinNewDelete.h"
#include "Physica/Core/Utils/Suspend.h"

namespace Physica {
    /**
     * FIXME: GCC 15.2 (PR 118074), Clang 22 (LLVM #151067) and MSVC
     */
    #if defined(_MSC_VER) || (defined(__clang__) && __clang_major__ < 22) || (!defined(__clang__) && defined(__GNUC__) && __GNUC__ * 100 + __GNUC_MINOR__ < 1502)
        #define PHYSICA_CWG2563_WORKAROUND
    #endif
    /**
     * \class CRCoro is Curiously Recurring Coroutine
     *
     * Allow a normal function become a trivial coroutine without cost
     */
    template<class T>
    class PHYSICA_EMPTY_BASES CRCoro : public CRTP<CRCoro<T>>, public BuiltinNewDelete<CRCoro<T>> {
        static_assert(std::is_object<T>::value, "[Error]: Must save the return by value");
        using This = CRCoro;
        using Base = CRTP<This>;
    public:
        using promise_type = T;
    public:
        ~CRCoro() = default;
        /* Operators */
        using BuiltinNewDelete<This>::operator new;
        using BuiltinNewDelete<This>::operator delete;
        /* Operations */
        auto get_return_object() noexcept {
            struct RValueWrapper {
                This* p;
            #ifdef PHYSICA_CWG2563_WORKAROUND
                ~RValueWrapper() { std::coroutine_handle<T>::from_promise(p->getDerived()).destroy(); }
            #endif

                operator T&&() const noexcept { return std::move(p->getDerived()); }
            };
            return RValueWrapper(this);
        }
        static T get_return_object_on_allocation_failure() noexcept { unreachable("Expect coro frame is small"); }
        auto initial_suspend() noexcept { return suspend_never{}; }
        void await_transform(auto&&) noexcept = delete; // TODO: CXX26 = delete("[Error]: CRCoro never suspends");
        auto final_suspend() noexcept {
        #ifdef PHYSICA_CWG2563_WORKAROUND
            return suspend_always{};
        #else
            return suspend_never{};
        #endif
        }
        void return_value(auto&& x) noexcept { Base::getDerived() = std::forward<decltype(x)>(x); }
        [[noreturn]] void unhandled_exception() { throw; }
    protected:
        CRCoro() = default;
        CRCoro(const This&) = default;
        CRCoro(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
    };

    template<>
    class PHYSICA_EMPTY_BASES CRCoro<void> : public BuiltinNewDelete<CRCoro<void>> {
        using This = CRCoro;
    public:
        using promise_type = CRCoro<void>;
    public:
        CRCoro() = default;
        CRCoro(const This&) = default;
        CRCoro(This&&) noexcept = default;
        ~CRCoro() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        using BuiltinNewDelete<CRCoro<void>>::operator new;
        using BuiltinNewDelete<CRCoro<void>>::operator delete;
        /* Operations */
        static auto get_return_object() noexcept { return CRCoro<void>{}; }
        static CRCoro<void> get_return_object_on_allocation_failure() noexcept { unreachable("Expect coro frame is small"); }
        static auto initial_suspend() noexcept { return suspend_never{}; }
        void await_transform(auto&&) noexcept = delete; // TODO: CXX26 = delete("[Error]: CRCoro never suspends");
        static auto final_suspend() noexcept { return suspend_never{}; }
        void return_void() noexcept {}
        [[noreturn]] static void unhandled_exception() { throw; }
    };
}

namespace Physica {
    template<class T>
    class Traits<CRCoro<T>> {
    public:
        using Derived = T;
    };
}
