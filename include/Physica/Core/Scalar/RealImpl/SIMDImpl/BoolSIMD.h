/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

namespace Physica {
    template<Scalar T, int Size>
    class BoolSIMD : private Traits<BoolSIMD<T, Size>>::Pack {
        using This = BoolSIMD<T, Size>;
        using Base = Traits<This>::Pack;
        using HalfType = std::conditional<sizeof(Base) * CHAR_BIT != 128, BoolSIMD<T, Size / 2>, Empty>::type;
    public:
        BoolSIMD() = default;
        explicit BoolSIMD(Base value) noexcept : Base(value) {}
        using Base::Base;
        BoolSIMD(const This&) = default;
        BoolSIMD(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] This operator&&(This other) const noexcept;
        [[nodiscard]] This operator||(This other) const noexcept;
        [[nodiscard]] This operator^(This other) const noexcept;
        [[nodiscard]] This operator!() const noexcept;
        /* Operations */
        [[nodiscard]] bool horizontal_and() const noexcept;
        [[nodiscard]] bool horizontal_or() const noexcept;
        /* Getters */
        [[nodiscard]] constexpr static size_t size() noexcept { return Size; }
        [[nodiscard]] constexpr static size_t getSize() noexcept { return Size; }
        [[nodiscard]] Base& toMachine() noexcept { return *this; }
        [[nodiscard]] const Base& toMachine() const noexcept { return *this; }
        [[nodiscard]] auto getLow() const noexcept { return HalfType(Base::get_low()); }
        [[nodiscard]] auto getHigh() const noexcept { return HalfType(Base::get_high()); }
    };

    template<Scalar T, int Size>
    auto BoolSIMD<T, Size>::operator&&(This other) const noexcept -> This {
        return This(toMachine() && other.toMachine());
    }

    template<Scalar T, int Size>
    auto BoolSIMD<T, Size>::operator||(This other) const noexcept -> This {
        return This(toMachine() && other.toMachine());
    }

    template<Scalar T, int Size>
    auto BoolSIMD<T, Size>::operator^(This other) const noexcept -> This {
        return This(toMachine() ^ other.toMachine());
    }

    template<Scalar T, int Size>
    auto BoolSIMD<T, Size>::operator!() const noexcept -> This {
        return This(!toMachine());
    }

    template<Scalar T, int Size>
    bool BoolSIMD<T, Size>::horizontal_and() const noexcept {
        return VCL::horizontal_and(toMachine());
    }

    template<Scalar T, int Size>
    bool BoolSIMD<T, Size>::horizontal_or() const noexcept {
        return VCL::horizontal_or(toMachine());
    }

    template<Scalar T>
    class BoolSIMD<T, 1> {
        using This = BoolSIMD<T, 1>;
        using Base = Traits<This>::Pack;
    private:
        bool b;
    public:
        BoolSIMD() = default;
        explicit BoolSIMD(bool value) noexcept : b(value) {}
        BoolSIMD(const This&) = default;
        BoolSIMD(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard]] bool horizontal_or() const noexcept { return b; }
        /* Getters */
        [[nodiscard]] constexpr static size_t size() noexcept { return 1; }
        [[nodiscard]] constexpr static size_t getSize() noexcept { return 1; }
    };
}

namespace Physica {
    template<Scalar T, int Size>
    class Traits<BoolSIMD<T, Size>> {
    public:
        using ScalarType = T;
    private:
        constexpr static bool isSinglePrec = ScalarType::Prec == Float;

        using Size2Type = std::conditional<isSinglePrec, void, VCL::Vec2db>::type;
        using Size4Type = std::conditional<isSinglePrec, VCL::Vec4fb, VCL::Vec4db>::type;
        using Size8Type = std::conditional<isSinglePrec, VCL::Vec8fb, VCL::Vec8db>::type;
        using Size16Type = std::conditional<isSinglePrec, VCL::Vec16fb, void>::type;
        using Type1 = std::conditional<Size == 2, Size2Type, Size4Type>::type;
        using Type2 = std::conditional<Size == 8, Size8Type, Size16Type>::type;
    public:
        using Pack = std::conditional<Size <= 4, Type1, Type2>::type;
    };
}
