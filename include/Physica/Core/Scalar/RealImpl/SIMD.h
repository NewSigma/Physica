/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <format>
#pragma GCC diagnostic push // Necessary when install
#pragma GCC diagnostic ignored "-Wunused-function"
#ifdef _MSC_VER
    #pragma warning(push)
    #pragma warning(disable : 4702) // unreachable code: false positive in vectorclass
#endif
    #include <vectorclass/vectorclass.h>
#pragma GCC diagnostic pop
#ifdef _MSC_VER
    #pragma warning(pop)
#endif
#include "Physica/Core/Scalar/Scalar.h"
#include "Physica/Core/Scalar/ScalarImpl/SIMDMixin.h"
#include "Physica/Core/Utils/Empty.h"

namespace Physica {
    template<Scalar T, int Size> class BoolSIMD;

    template<Scalar T, int Size>
    class PHYSICA_API SIMD : public SIMDMixin<SIMD<T, Size>> {
        constexpr static bool isFloat32 = T::Prec == Float32;
        constexpr static bool isForward = T::isForwardDiff();
        using This = SIMD<T, Size>;
        using Base = SIMDMixin<This>;
        using Pack = Traits<This>::Pack;
        using HalfType = std::conditional<sizeof(Pack) * CHAR_BIT != 128, SIMD<T, Size / 2>, Empty>::type;
    public:
        using typename Base::MachineType;
        using Base::isSeparatable;
        using BoolSIMDType = Traits<This>::BoolSIMDType;
    private:
        Pack pack;
    public:
        constexpr SIMD() noexcept = default;
        [[gnu::always_inline, gnu::flatten]] constexpr inline explicit SIMD(T::MachineType x) noexcept;
        [[gnu::always_inline, gnu::flatten]] constexpr inline explicit SIMD(T x) noexcept;
        SIMD(T x, int count) noexcept;
        SIMD(Scalar auto... args) noexcept;
        SIMD(MachineType x) noexcept : pack(x) {}
        SIMD(Pack value) noexcept : pack(value) {}
        SIMD(HalfType a, HalfType b) noexcept;
        explicit SIMD(BoolSIMDType x) noexcept;
        constexpr SIMD(const SIMD&) = default;
        constexpr SIMD(SIMD&&) noexcept = default;
        ~SIMD() = default;
        /* Operators */
        SIMD& operator=(const SIMD&) = default;
        SIMD& operator=(SIMD&&) noexcept = default;
        [[nodiscard]] T operator[](int index) const noexcept;
        [[nodiscard]] SIMD operator+(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator-(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator*(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator*(const T& x) const noexcept;
        [[nodiscard]] SIMD operator/(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator-() const noexcept;
        [[nodiscard]] SIMD operator&(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator|(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator^(SIMD other) const noexcept;
        [[nodiscard]] SIMD operator!() const noexcept;
        void operator+=(const SIMD other) noexcept { *this = *this + other; }
        void operator-=(const SIMD other) noexcept { *this = *this - other; }
        void operator*=(const SIMD other) noexcept { *this = *this * other; }
        void operator*=(const T& x) noexcept { *this = *this * x; }
        void operator/=(const SIMD other) noexcept { *this = *this / other; }
        void operator&=(const SIMD other) noexcept { *this = *this & other; }
        void operator|=(const SIMD other) noexcept { *this = *this | other; }
        void operator^=(const SIMD other) noexcept { *this = *this ^ other; }
        [[nodiscard]] auto operator==(SIMD other) const noexcept;
        [[nodiscard]] auto operator>(SIMD other) const noexcept;
        [[nodiscard]] auto operator<(SIMD other) const noexcept;
        [[nodiscard]] auto operator!=(const SIMD other) const noexcept { return !(*this == other); }
        [[nodiscard]] auto operator>=(const SIMD other) const noexcept { return !(*this < other); }
        [[nodiscard]] auto operator<=(const SIMD other) const noexcept { return !(*this > other); }
        /* Operations */
        void load(this auto& self, const T* p) noexcept;
        void load(this auto& self, const T* p, int n) noexcept;
        void store(T* p) const noexcept;
        void store_nt(T* p) const noexcept;
        void store(T* p, int n) const noexcept;
        void insert(int index, const T& value) noexcept;
        template<int... Order> SIMD shuffle() const noexcept;
        template<int... Order> SIMD permute() const noexcept;
        template<int... Flags> SIMD change_sign() const noexcept;

        This& cutoff(int count) noexcept;

        [[nodiscard]] T sum() const noexcept;
        [[nodiscard]] T max() const noexcept;
        [[nodiscard]] T min() const noexcept;
        void swap(SIMD& __restrict other) noexcept { std::swap(*this, other); }
        /* Getters */
        [[nodiscard]] Pack& toMachine() noexcept { return pack; }
        [[nodiscard]] const Pack& toMachine() const noexcept { return pack; }
        [[nodiscard]] HalfType getLow() const noexcept { return pack.get_low(); }
        [[nodiscard]] HalfType getHigh() const noexcept { return pack.get_high(); }
        [[nodiscard]] This value() const noexcept { return *this; }
        [[nodiscard]] BoolSIMDType isZero() const noexcept;
        [[nodiscard]] BoolSIMDType isSubNormal() const noexcept;
        [[nodiscard]] BoolSIMDType isPositive() const noexcept;
        [[nodiscard]] BoolSIMDType isNegative() const noexcept;
        [[nodiscard]] BoolSIMDType isFinite() const noexcept;
        /* Static members */
        [[nodiscard]] static SIMD inf() noexcept;
        template<int... Order>
        static SIMD blend(SIMD x, SIMD y) noexcept;
        template<bool... Flags>
        [[nodiscard]] static SIMD makeSignBits() noexcept;
        template<RNG R>
        [[nodiscard]] static SIMD random_uniform() noexcept;
        [[nodiscard]] static SIMD zeros() noexcept;
        [[nodiscard]] static SIMD select(BoolSIMDType flags, SIMD x, SIMD y) noexcept;
    private:
        [[nodiscard]] operator MachineType() const noexcept { return toMachine(); }
        /* Static members */
        template<int Order, int... Orders>
        [[nodiscard]] constexpr static unsigned int makeShuffleMask(int order) noexcept;
        /* Friends */
        template<Scalar U, int Size1>
        friend SIMD<U, Size> nmul_add(SIMD<U, Size> a, SIMD<U, Size> b, SIMD<U, Size> c) noexcept;
        template<Scalar U, int Size1>
        friend SIMD<U, Size> mul_sub(SIMD<U, Size> a, SIMD<U, Size> b, SIMD<U, Size> c) noexcept;
        template<Scalar U, int Size1>
        friend SIMD<U, Size1> mul_addsub(SIMD<U, Size1> a, SIMD<U, Size1> b, SIMD<U, Size1> c) noexcept;
    };
}

namespace Physica {
    template<Scalar T, int S>
    class Traits<SIMD<T, S>> {
    public:
        constexpr static int Size = S;
    private:
        constexpr static bool isFloat32 = T::Prec == Float32;
        static_assert(isFloat32 || T::Prec == Float64, "[Error]: Unsupported float type");
        static_assert(!T::isComplex(), "[Error]: The main template targets on real scalar");
        static_assert(!T::isDiffable(), "[Error]: The main template targets on plain scalar");
        static_assert(Size % 2 == 0 && Size <= 16, "[Error]: Invalid Size");

        using Size2Type = std::conditional<isFloat32, void, VCL::Vec2d>::type;
        using Size4Type = std::conditional<isFloat32, VCL::Vec4f, VCL::Vec4d>::type;
        using Size8Type = std::conditional<isFloat32, VCL::Vec8f, VCL::Vec8d>::type;
        using Size16Type = std::conditional<isFloat32, VCL::Vec16f, void>::type;
        using Pack1 = std::conditional<Size == 2, Size2Type, Size4Type>::type;
        using Pack2 = std::conditional<Size == 8, Size8Type, Size16Type>::type;

        template<class, int I = 0> struct MachineTypeHelper; // We have to use specialization to avoid discarding type attribute
        template<int I> struct MachineTypeHelper<VCL::Vec4f, I> { using Type = __m128; };
        template<int I> struct MachineTypeHelper<VCL::Vec8f, I> { using Type = __m256; };
        template<int I> struct MachineTypeHelper<VCL::Vec16f, I> { using Type = __m512; };
        template<int I> struct MachineTypeHelper<VCL::Vec2d, I> { using Type = __m128d; };
        template<int I> struct MachineTypeHelper<VCL::Vec4d, I> { using Type = __m256d; };
        template<int I> struct MachineTypeHelper<VCL::Vec8d, I> { using Type = __m512d; };
    public:
        using Pack = std::conditional<Size <= 4, Pack1, Pack2>::type;

        using ScalarType = T;
        using ValueType = SIMD<T, Size>;
        using GradType = void;
        using RealType = ValueType;
        using FullRealType = ValueType;
        using MachineType = MachineTypeHelper<Pack>::Type;
        using BoolSIMDType = BoolSIMD<T, Size>;

        constexpr static bool isSeparatable = sizeof(MachineType) * CHAR_BIT != 128;
        static_assert(!std::is_same<Pack, void>::value, "[Error]: Bad packet");
    };
}

namespace std {
#define PacketType Physica::SIMD<T, Size>

    template<Physica::Scalar T, int Size>
    PacketType max(PacketType a, PacketType b) noexcept {
        static_assert(!T::isComplex(), "[Error]: Compare between complex number is ill defined");
        if constexpr (T::isForwardDiff()) {
            using GradPacket = PacketType::GradType;
            const auto values = max(a.value(), b.value());
            return PacketType(values, GradPacket::select(values == a.value(), a.grad(), b.grad()));
        }
        else
            return Physica::VCL::max(a.toMachine(), b.toMachine());
    }

    template<Physica::Scalar T, int Size>
    PacketType min(PacketType a, PacketType b) noexcept {
        static_assert(!T::isComplex(), "[Error]: Compare between complex number is ill defined");
        if constexpr (T::isForwardDiff()) {
            using GradPacket = PacketType::GradType;
            const auto values = min(a.value(), b.value());
            return PacketType(values, GradPacket::select(values == a.value(), a.grad(), b.grad()));
        }
        else
            return Physica::VCL::min(a.toMachine(), b.toMachine());
    }

    template<Physica::Scalar T, int Size>
    struct formatter<PacketType, char> {
        constexpr auto parse(std::format_parse_context& ctx) {
            return ctx.begin();
        }

        auto format(const PacketType& obj, auto& ctx) const {
            for (size_t i = 0; i < Size - 1; ++i)
                std::format_to(ctx.out(), "{} ", obj[i]);
            return std::format_to(ctx.out(), "{}", obj[Size - 1]);
        }
    };

#undef PacketType
}

#include "SIMDImpl/BestPacket.h"
#include "SIMDImpl/BoolSIMD.h"
#include "SIMDImpl/SIMDImpl.h"
#ifdef PHYSICA_CUDA
    #include "SIMDImpl/Half2.h"
#endif

namespace Physica {
#if defined(PHYSICA_X64) || defined(__SSE2__) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
    extern template void SIMD<Real<Float32>, 4>::load(this SIMD<Real<Float32>, 4>&, const Real<Float32>*, int) noexcept;
    extern template void SIMD<Real<Float64>, 2>::load(this SIMD<Real<Float64>, 2>&, const Real<Float64>*, int) noexcept;
    extern template void SIMD<Real<Float32>, 4>::store(Real<Float32>*, int) const noexcept;
    extern template void SIMD<Real<Float64>, 2>::store(Real<Float64>*, int) const noexcept;
#endif

#ifdef __AVX__
    extern template void SIMD<Real<Float32>, 8>::load(this SIMD<Real<Float32>, 8>&, const Real<Float32>*, int) noexcept;
    extern template void SIMD<Real<Float64>, 4>::load(this SIMD<Real<Float64>, 4>&, const Real<Float64>*, int) noexcept;
    extern template void SIMD<Real<Float32>, 8>::store(Real<Float32>*, int) const noexcept;
    extern template void SIMD<Real<Float64>, 4>::store(Real<Float64>*, int) const noexcept;
#endif

#if defined(__AVX512F__) || defined(__AVX512__)
    extern template void SIMD<Real<Float32>, 16>::load(this SIMD<Real<Float32>, 16>&, const Real<Float32>*, int) noexcept;
    extern template void SIMD<Real<Float64>, 8>::load(this SIMD<Real<Float64>, 8>&, const Real<Float64>*, int) noexcept;
    extern template void SIMD<Real<Float32>, 16>::store(Real<Float32>*, int) const noexcept;
    extern template void SIMD<Real<Float64>, 8>::store(Real<Float64>*, int) const noexcept;
#endif
}
