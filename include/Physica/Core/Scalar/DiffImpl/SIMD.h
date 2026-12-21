/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../Diff.h"

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order, size_t Length>
    class BestPacket<Diff<T, Mode, Order>, Length> {
        using ScalarType = Diff<T, Mode, Order>;
    public:
        constexpr static int Size = BestPacket<T, Length>::Size;
        using Type = std::conditional<Size <= 1, ScalarType, SIMD<ScalarType, Size>>::type;
    };

    template<Scalar T, DiffMode Mode, int Order, size_t Length>
    class device_obj<BestPacket<Diff<T, Mode, Order>, Length>> {
    public:
        constexpr static int Size = 1;
        using Type = Diff<T, Mode, Order>;
    };

    template<DiffMode Mode, int Order, size_t Length>
    class device_obj<BestPacket<Diff<float16, Mode, Order>, Length>> {
        using ScalarType = std::conditional<Mode == DiffMode::Forward, Diff<float16, Mode, Order>, float16>::type;
    public:
        constexpr static int Size = Length == 1 ? 1 : 2;
        using Type = SIMD<ScalarType, Size>;
    };

    template<Scalar T, DiffMode Mode, int Order, int Size>
    class SIMD<Diff<T, Mode, Order>, Size>
            : public SIMDMixin<SIMD<Diff<T, Mode, Order>, Size>>
            , public std::conditional<Mode == DiffMode::Forward, CRCoro<SIMD<Diff<T, Mode, Order>, Size>>, Empty>::type {
        using This = SIMD<Diff<T, Mode, Order>, Size>;
        using Base = SIMDMixin<This>;
        using RealType = SIMD<Diff<typename T::RealType, Mode, Order>, Size>;
    public:
        using typename Base::ScalarType;
        using typename Base::ValueType;
        using typename Base::GradType;
        using typename Base::FullRealType;
        using typename Base::BoolSIMDType;
        using PtrTy = ScalarType::PtrTy;
        using ConstPtrTy = ScalarType::ConstPtrTy;
        using HalfType = std::conditional<sizeof(ValueType) * CHAR_BIT != 128, SIMD<ScalarType, Size / 2>, Empty>::type;
    private:
        ValueType values;
        GradType grads;
    public:
        SIMD() = default;
        explicit SIMD(int x) noexcept;
        explicit SIMD(double x) noexcept;
        explicit SIMD(Scalar auto x) noexcept;
        SIMD(ScalarType x, int count) noexcept;
        explicit SIMD(ValueType values_) noexcept;
        SIMD(ValueType values_, GradType grads_) noexcept;
        SIMD(HalfType a, HalfType b) noexcept;
        template<int OtherOrder>
        explicit SIMD(const SIMD<Diff<T, Mode, OtherOrder>, Size>& other) noexcept;
        SIMD(const SIMD&) = default;
        SIMD(SIMD&&) noexcept = default;
        ~SIMD() = default;
        /* Operators */
        SIMD& operator=(const SIMD&) = default;
        SIMD& operator=(SIMD&&) noexcept = default;
        [[nodiscard]] explicit operator ValueType() const noexcept { return values; }
        [[nodiscard]] ScalarType operator[](int index) const noexcept;
        [[nodiscard]] auto operator+(Packet auto x) const noexcept;
        [[nodiscard]] auto operator-(Packet auto x) const noexcept;
        [[nodiscard]] auto operator*(this const This& self, Packet auto x) noexcept;
        [[nodiscard]] auto operator*(const Scalar auto& x) const noexcept;
        [[nodiscard]] auto operator/(Packet auto x) const noexcept;
        [[nodiscard]] SIMD operator-() const noexcept;
        void operator+=(const SIMD& x) noexcept { *this = *this + x; }
        void operator-=(const SIMD& x) noexcept { *this = *this - x; }
        void operator*=(const SIMD& x) noexcept { *this = *this * x; }
        void operator/=(const SIMD& x) noexcept { *this = *this / x; }
        /* Operations */
        ValueType reverse(GradType grad = GradType(1), ValueType factor = ValueType(1)) const noexcept;

        void load(ConstPtrTy p) noexcept;
        void load(ConstPtrTy p, int n) noexcept;
        void store(PtrTy p) const noexcept;
        void store(PtrTy p, int n) const noexcept;
        template<int... Perm>
        [[nodiscard]] SIMD shuffle() const noexcept requires(!T::isComplex());
        template<int... Perm>
        [[nodiscard]] SIMD permute() const noexcept requires(!T::isComplex());

        This& cutoff(int count) noexcept;
        [[nodiscard]] This conjugate() const noexcept;
        [[nodiscard]] FullRealType swapRealImag() const noexcept;
        [[nodiscard]] FullRealType gatherRealImag() const noexcept;

        [[nodiscard]] auto sum() const noexcept;
        [[nodiscard]] auto max() const noexcept;
        [[nodiscard]] auto min() const noexcept;
        void swap(SIMD& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] FullRealType asReal() const noexcept;
        [[nodiscard]] BoolSIMDType isZero() const noexcept { return values.isZero(); }
        [[nodiscard]] BoolSIMDType isPositive() const noexcept { return values.isPositive(); }
        [[nodiscard]] BoolSIMDType isNegative() const noexcept { return values.isNegative(); }
        [[nodiscard]] auto& value(this auto&& self) noexcept { return self.values; }
        [[nodiscard]] auto& grad(this auto&& self) noexcept { return self.grads; }
        template<int MaskOrder>
        [[nodiscard]] auto grad_mask() const noexcept;
        [[nodiscard]] HalfType getLow() const noexcept { return HalfType(values.getLow(), grads.getLow()); }
        [[nodiscard]] HalfType getHigh() const noexcept { return HalfType(values.getHigh(), grads.getHigh()); }
        [[nodiscard]] RealType real() const noexcept;
        [[nodiscard]] RealType imag() const noexcept;
        /* Static members */
        [[nodiscard]] static SIMD zeros() noexcept;
        [[nodiscard]] static SIMD select(BoolSIMDType flags, const SIMD& x, const SIMD& y) noexcept;
        [[nodiscard]] static SIMD asComplex(const FullRealType& reals) noexcept;
    };
}

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order, int Size>
    class Traits<SIMD<Diff<T, Mode, Order>, Size>> : public Traits<SIMD<T, Size>> {
    public:
        using ScalarType = Diff<T, Mode, Order>;
        using GradType = SIMD<typename ScalarType::GradType, Size>;
        using FullRealType = SIMD<Diff<typename T::RealType, Mode, Order>, Size * (T::isComplex() ? 2 : 1)>;
    };
}

#include "SIMDImpl/SIMDImpl.h"
#include "SIMDImpl/MathForward.h"
#include "SIMDImpl/MathReverse.h"
