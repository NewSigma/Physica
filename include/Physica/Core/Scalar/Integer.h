/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cmath>
#include <cassert>
#include <compare>
#include "Physica/Core/Utils/Allocator/HostAllocator.h"
#include "Scalar.h"

namespace Physica {
    template<FloatPrec Prec> class Real;

    class PHYSICA_API Integer {
        using This = Integer;
        //Store effective digits using little endian standard.
        MPUnit* __restrict byte = nullptr;
        /*
         * Length of byte = abs(length).
         * sign of length and sign of Integer are same. (when Integer != 0)
         *
         * Warning: length can not equal to INT_MIN, or length will not return the correct answer.
         *
         * Optimize: use the end position of byte instead of length may improve performance.
         * Optimize: length of byte is known and is stored in stack so the extra space that is taken up by malloc() is unnecessary.
         */
        int length;
    public:
        Integer(int i); //NOLINT Conversion is always available.
        template<FloatPrec Prec>
        explicit Integer(const Real<Prec>& s);
        Integer(const This& obj);
        Integer(This&& obj) noexcept;
        ~Integer();
        /* Operators */
        Integer& operator=(Integer obj) noexcept;
        Integer operator+(const Integer& i) const;
        Integer operator-(const Integer& i) const;
        Integer operator*(const Integer& i) const;
        Integer operator/(const Integer& i) const;
        Integer operator%(const Integer& i) const;
        Integer operator<<(int bits) const;
        Integer operator>>(int bits) const;
        Integer operator-() const;
        [[nodiscard]] auto operator<=>(const Integer& i) const noexcept -> std::strong_ordering;
        [[nodiscard]] bool operator==(const Integer& i) const noexcept;
        void operator+=(const Integer& i) { *this = *this + i; }
        void operator-=(const Integer& i) { *this = *this - i; }
        void operator*=(const Integer& i) { *this = *this * i; }
        void operator/=(const Integer& i) { *this = *this / i; }
        void operator%=(const Integer& i) { *this = *this % i; }
        void operator<<=(int bits) { *this = *this << bits; }
        void operator>>=(int bits) { *this = *this >> bits; }
        Integer& operator++();
        Integer& operator--();
        Integer operator++(int);
        Integer operator--(int);
        explicit operator double() const noexcept;
        /* Operations */
        Integer& toOpposite() noexcept { length = -length; return *this; }
        Integer& toAbs() noexcept { length = getSize(); return *this; }
        void swap(Integer& __restrict i) noexcept;
        /* Getters */
        [[nodiscard]] const MPUnit* getByte() const noexcept { return byte; }
        [[nodiscard]] int getLength() const noexcept { return length; }
        [[nodiscard]] int getSize() const noexcept { return std::abs(length); }
        [[nodiscard]] bool isZero() const noexcept { return byte[getSize() - 1] == 0; }
        [[nodiscard]] bool isPositive() const noexcept { return !isZero() && length > 0; }
        [[nodiscard]] bool isNegative() const noexcept { return !isZero() && length < 0; }
        [[nodiscard]] bool isOdd() const noexcept { return byte[0] & 1U; }
        [[nodiscard]] bool isEven() const noexcept { return !(byte[0] & 1U); }
        /* Setters */
        void setSign(bool sign) noexcept { length = sign ? length : -length; }
        void setByte(unsigned int index, MPUnit value) noexcept;
        /* Static members */
        static inline bool matchSign(const Integer& i1, const Integer& i2) noexcept;
        static bool absCompare(const Integer& i1, const Integer& i2) noexcept;
    protected:
        /**
         * Designed for performance,
         * this constructor should only be called operator+, -, *, / and etc.
         */
        Integer(MPUnit* byte_, int length_) noexcept : byte(byte_), length(length_) {}
        /* Operations */
        void cutZero();
        /* Static members */
        static Integer integerAddImpl(const Integer& i1, const Integer& i2);
        static Integer integerSubImpl(const Integer& i1, const Integer& i2);
    };

    template<FloatPrec Prec>
    Integer::Integer(const Real<Prec>& s) {
        if constexpr (Prec == FloatMP) {
            const auto power = s.getPower();
            if (power < 0) {
                byte = HostAllocator<MPUnit>{}.allocate(1);
                byte[0] = 0;
                length = 1;
            }
            length = power + 1;
            byte = HostAllocator<MPUnit>{}.allocate(length);
            memcpy(byte, s.byte, length * sizeof(MPUnit));
        }
        else
            *this = Integer(static_cast<int>(s.toMachine()));
    }
    /**
     * Returns true if i1 and i2 has the same sign. Both i1 and i2 do not equal to zero.
     * This function provide a quick sign check compare to using isPositive() and isNegative().
     */
    inline bool Integer::matchSign(const Integer& i1, const Integer& i2) noexcept {
        assert(!i1.isZero() && !i2.isZero());
        return (i1.length ^ i2.length) >= 0;
    }

    Integer factorial(const Integer& i);

    inline void swap(Integer& i1, Integer& i2) noexcept {
        i1.swap(i2);
    }
}

namespace std {
    template<>
    struct numeric_limits<Physica::Integer> {
        constexpr static bool is_integer = true;
    };
}

#include "IntegerImpl/Math.h"
