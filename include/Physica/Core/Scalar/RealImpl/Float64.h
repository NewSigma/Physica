/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cmath>
#include <format>
#include <istream>
#include <tuple>
#include "Physica/Core/Utils/CRCoro.h"
#include "Physica/Core/Utils/Handle.h"
#include "../Real.h"

namespace Physica {
    template<>
    class Traits<float64> {
    public:
        constexpr static FloatPrec Prec = Float64;
        constexpr static int Order = 0;
        constexpr static bool isComplex = false;
        constexpr static bool isForwardDiff = false;
        constexpr static bool isReverseDiff = false;

        using ValueType = float64;
        using ScalarType = ValueType;
        using PtrTy = ScalarType*;
        using ConstPtrTy = const ScalarType*;
        using RefTy = ScalarType&;
        using ConstRefTy = const ScalarType&;
        using RealType = ScalarType;
        using ComplexType = Complex<ScalarType>;
        using MachineType = double;
    };
}

namespace Physica {
    template<>
    class PHYSICA_API Real<Float64> : public ScalarMixin<Real<Float64>>, public CRCoro<Real<Float64>> {
        using This = Real<Float64>;
        using Base = ScalarMixin<This>;
    public:
        using device_obj_type = This;
    private:
        double d;
    public:
        constexpr Real() = default;
        [[gnu::always_inline, gnu::nodebug]] __host__ __device__ constexpr inline Real(std::floating_point auto d_) noexcept : d(d_) {}
        [[gnu::always_inline, gnu::nodebug]] __host__ __device__ constexpr inline Real(std::integral auto i) noexcept : d(i) {}
        Real(const Integer& i) : Real(double(i)) {}
        Real(const Rational& r) : Real(double(r)) {}
        template<Scalar T>
        __host__ __device__ explicit(Float64 < T::Prec) Real(const T& x) requires(!T::isComplex() && !Diffable<T>);
        constexpr Real(const Real&) = default;
        constexpr Real(Real&&) noexcept = default;
        constexpr ~Real() = default;
        /* Operators */
        using Base::operator=;
        using Base::operator<=>;
        This& operator=(const This& obj) = default;
        This& operator=(This&& obj) noexcept = default;
        [[nodiscard]] __host__ __device__ constexpr bool operator==(const Real& other) const noexcept { return d == other.d; }
        [[nodiscard]] __host__ __device__ constexpr auto operator<=>(const Real& other) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr explicit operator float() const noexcept { return float(d); }
        [[nodiscard]] __host__ __device__ constexpr explicit operator double() const noexcept { return d; }
        [[nodiscard]] __host__ __device__ constexpr Real operator+(const Real& x) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr Real operator-(const Real& x) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr Real operator*(const Real& x) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr Real operator/(const Real& x) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr Real operator-() const noexcept { return Real(-d); }
        [[nodiscard]] __host__ __device__ Real operator<<(int i) const { return Real(std::ldexp(d, i)); }
        [[nodiscard]] __host__ __device__ Real operator>>(int i) const { return Real(std::ldexp(d, -i)); }
        friend std::istream& operator>>(std::istream& is, Real& scalar);
        /* Operations */
        [[nodiscard]] __host__ __device__ inline Real mod() const noexcept;
        [[nodiscard]] __host__ __device__ inline Real stripSignificand() const noexcept;
        void dump() const noexcept;

        using Base::random_uniform;
        using Base::random_normal;
        __host__ __device__ void swap(Real& __restrict x) noexcept { std::swap(d, x.d); }
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr double toMachine() const noexcept { return d; }
        [[nodiscard]] __host__ __device__ constexpr double toMKL() const noexcept { return toMachine(); }
        [[nodiscard]] __host__ __device__ constexpr double toCUDA() const noexcept { return toMachine(); }
        [[nodiscard]] __host__ __device__ constexpr bool isZero() const noexcept{ return d == 0; }
        [[nodiscard]] __host__ __device__ constexpr bool isPositive() const noexcept { return d > 0; }
        [[nodiscard]] __host__ __device__ constexpr bool isNegative() const noexcept { return d < 0; }
        [[nodiscard]] __host__ __device__ constexpr bool isSubNormal() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr bool isFinite() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr bool isInfinity() const noexcept;
        /* Static Members */
        [[nodiscard]] constexpr static Real nan() noexcept;
        template<RNG R>
        [[nodiscard]] static Real random_uniform() noexcept;
        template<RNG R>
        [[nodiscard]] static Real random_normal() noexcept;
        template<RNG R>
        [[nodiscard]] static Real random_normal(GaussRandomPool<This, R>& pool) noexcept { return pool(); }
        template<RNG R>
        [[nodiscard]] static Real random_any(auto& distribution) noexcept { return Real(distribution(R::getInstance())); }
    #ifdef PHYSICA_HDF5
        [[nodiscard]] static H5Type dtype_hdf5() noexcept { return H5Type::get<double>(); }
    #endif
        [[nodiscard]] static auto dtype_mpi() noexcept -> Handle<HandleType::MPI_Dtype>;
    };

    template<Scalar T>
    __host__ __device__ Real<Float64>::Real(const T& x) requires(!T::isComplex() && !Diffable<T>) : d(double(x)) {}

    __host__ __device__ constexpr auto Real<Float64>::operator<=>(const Real& other) const noexcept {
        auto order = d <=> other.d;
        if (order == std::partial_ordering::equivalent)
            return std::strong_ordering::equivalent;
        if (order == std::partial_ordering::less)
            return std::strong_ordering::less;
        if (order == std::partial_ordering::greater)
            return std::strong_ordering::greater;
        unreachable("Encounter NAN");
    }

    __host__ __device__ constexpr auto Real<Float64>::operator+(const Real& x) const noexcept -> Real {
        return Real(d + x.d);
    }

    __host__ __device__ constexpr auto Real<Float64>::operator-(const Real& x) const noexcept -> Real {
        return Real(d - x.d);
    }

    __host__ __device__ constexpr auto Real<Float64>::operator*(const Real& x) const noexcept -> Real {
        return Real(d * x.d);
    }

    __host__ __device__ constexpr auto Real<Float64>::operator/(const This& x) const noexcept -> Real {
        if !consteval {
            assert((!x.isSubNormal() || x.isInfinity()) && "[Error]: Division overflow");
        }
        return Real(d / x.d);
    }

    __host__ __device__ inline Real<Float64> Real<Float64>::mod() const noexcept {
        double buffer{};
        return std::modf(toMachine(), &buffer);
    }

    __host__ __device__ inline auto Real<Float64>::stripSignificand() const noexcept -> Real {
        assert(isPositive() && isFinite() && !isSubNormal() && "[Error]: Input must be a normal positive value");
        int exp = 0;
        std::ignore = std::frexp(d, &exp);
        return Real(std::ldexp(Real(1).toMachine(), exp - 1));
    }

    [[clang::no_sanitize("numerical")]] __host__ __device__ constexpr bool Real<Float64>::isSubNormal() const noexcept {
    #if __has_builtin(__builtin_isnormal)
        return isFinite() && !__builtin_isnormal(d); // Use builtin to help no_sanitize
    #else
        return isFinite() && !std::isnormal(d);
    #endif
    }

    __host__ __device__ constexpr bool Real<Float64>::isFinite() const noexcept {
        return std::isfinite(d);
    }

    __host__ __device__ constexpr bool Real<Float64>::isInfinity() const noexcept {
        return std::isinf(d);
    }

    constexpr Real<Float64> Real<Float64>::nan() noexcept {
        return std::numeric_limits<float>::quiet_NaN();
    }

    template<RNG R>
    auto Real<Float64>::random_uniform() noexcept -> This {
        return Real(std::generate_canonical<double, std::numeric_limits<double>::digits>(R::getInstance()));
    }

    template<RNG R>
    auto Real<Float64>::random_normal() noexcept -> This {
        std::normal_distribution<double> dist{};
        return Real(dist(R::getInstance()));
    }
}

namespace std {
    template<>
    struct numeric_limits<Physica::Real<Physica::Float64>> :
    #ifdef PHYSICA_CUDA
        public ::cuda::std::numeric_limits<double>
    #else
        public numeric_limits<double>
    #endif
    {};

    template<>
    struct PHYSICA_API formatter<Physica::Real<Physica::Float64>, char> {
        constexpr static auto parse(std::format_parse_context& ctx) { return ctx.begin(); }
        static auto format(Physica::Real<Physica::Float64> obj, auto& ctx) {
            if (obj.isZero())
                return std::format_to(ctx.out(), "0");
            return std::format_to(ctx.out(), "{}", obj.toMachine());
        }
    };
}

namespace Physica {
    inline std::ostream& operator<<(std::ostream& os, Real<Float64> x) {
        return os << std::format("{}", x);
    }

    inline std::istream& operator>>(std::istream& is, Real<Float64>& scalar) {
        is >> scalar.d;
        return is;
    }
}
