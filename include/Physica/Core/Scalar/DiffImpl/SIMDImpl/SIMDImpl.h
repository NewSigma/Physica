/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../SIMD.h"

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(int x) noexcept : values(x), grads(0) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(double x) noexcept : values(x), grads(0) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(Scalar auto x) noexcept {
        if constexpr (Diffable<decltype(x)>) {
            values = ValueType(x.value());
            grads = GradType(x.grad());
        }
        else {
            values = ValueType(std::move(x));
            grads = GradType(0);
        }
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(ScalarType x, int count) noexcept : values(x.value(), count), grads(x.grad()) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(ValueType values_) noexcept : values(std::move(values_)), grads(0) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(ValueType values_, GradType grads_) noexcept : values(std::move(values_)), grads(std::move(grads_)) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(HalfType a, HalfType b) noexcept : values(a.value(), b.value()), grads(a.grad(), b.grad()) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    template<int OtherOrder>
    SIMD<Diff<T, Mode, Order>, Size>::SIMD(const SIMD<Diff<T, Mode, OtherOrder>, Size>& other) noexcept
            : values(other.value()), grads(other.grad()) {}

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator[](int index) const noexcept -> ScalarType {
        return ScalarType(values[index], grads[index]);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator+(const Packet auto x) const noexcept {
        using RtnTy = SIMD<typename Internal::BinaryScalarOpRtnTy<ScalarType, typename decltype(x)::ScalarType>::Type, Size>;
        if constexpr (x.isDiffable())
            return RtnTy(values + x.values, grads + x.grads);
        else
            return RtnTy(values + x.values, grads);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator-(const Packet auto x) const noexcept {
        using RtnTy = SIMD<typename Internal::BinaryScalarOpRtnTy<ScalarType, typename decltype(x)::ScalarType>::Type, Size>;
        if constexpr (x.isDiffable())
            return RtnTy(values - x.values, grads - x.grads);
        else
            return RtnTy(values - x.values, grads);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator*(this const This& self, Packet auto x) noexcept {
        using RtnTy = SIMD<typename Internal::BinaryScalarOpRtnTy<ScalarType, typename decltype(x)::ScalarType>::Type, Size>;
        if constexpr (x.isDiffable()) {
            using RtnGradTy = RtnTy::GradType;
            constexpr int MaskOrder = RtnTy::ScalarType::Order;
            return RtnTy(self.values * x.value(), RtnGradTy(x.template grad_mask<MaskOrder>() * self.grad() + self.grad_mask<MaskOrder>() * x.grad()));
        }
        else
            return RtnTy(self.values * x, self.grads * x);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator*(const Scalar auto& x) const noexcept {
        using RtnTy = SIMD<typename Internal::BinaryScalarOpRtnTy<ScalarType, std::remove_cvref_t<decltype(x)>>::Type, Size>;
        if constexpr (x.isDiffable()) {
            using RtnGradTy = RtnTy::GradType;
            constexpr int MaskOrder = RtnTy::ScalarType::Order;
            return RtnTy(values * x.value(), RtnGradTy(x.template grad_mask<MaskOrder>() * grad() + grad_mask<MaskOrder>() * x.grad()));
        }
        else
            return RtnTy(values * x, grads * x);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator/(const Packet auto x) const noexcept {
        using RtnTy = SIMD<typename Internal::BinaryScalarOpRtnTy<ScalarType, typename decltype(x)::ScalarType>::Type, Size>;
        if constexpr (x.isDiffable()) {
            using RtnGradTy = RtnTy::GradType;
            constexpr int MaskOrder = RtnTy::ScalarType::Order;
            const auto x1 = x.template grad_mask<MaskOrder>();
            const auto v = reciprocal(x1);
            return RtnTy(values * v.value(), RtnGradTy((x1 * grads - grad_mask<MaskOrder>() * x.grad()) * square(v)));
        }
        else {
            const auto v = reciprocal(x);
            return RtnTy(values * v, grads * v);
        }
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::operator-() const noexcept -> This {
        return This(-values, -grads);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::reverse(GradType grad, ValueType factor) const noexcept -> ValueType {
        auto& g = const_cast<GradType&>(this->grad());
        g = fma(grad, factor, g);
        return values;
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    void SIMD<Diff<T, Mode, Order>, Size>::load(ConstPtrTy p) noexcept {
        values.load(p.value_ptr());
        grads.load(p.grad_ptr());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    void SIMD<Diff<T, Mode, Order>, Size>::load(ConstPtrTy p, int n) noexcept {
        values.load(p.value_ptr(), n);
        grads.load(p.grad_ptr(), n);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    void SIMD<Diff<T, Mode, Order>, Size>::store(PtrTy p) const noexcept {
        values.store(p.value_ptr());
        grads.store(p.grad_ptr());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    void SIMD<Diff<T, Mode, Order>, Size>::store(PtrTy p, int n) const noexcept {
        values.store(p.value_ptr(), n);
        grads.store(p.grad_ptr(), n);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    template<int... Perm>
    auto SIMD<Diff<T, Mode, Order>, Size>::shuffle() const noexcept -> SIMD requires(!T::isComplex()) {
        return SIMD(values.template shuffle<Perm...>(), grads.template shuffle<Perm...>());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    template<int... Perm>
    auto SIMD<Diff<T, Mode, Order>, Size>::permute() const noexcept -> SIMD requires(!T::isComplex()) {
        return SIMD(values.template permute<Perm...>(), grads.template permute<Perm...>());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::cutoff(int count) noexcept -> This& {
        values.cutoff(count);
        grads.cutoff(count);
        return *this;
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::conjugate() const noexcept -> This {
        if constexpr (T::isComplex())
            return This(values.conjugate(), grads.conjugate());
        else
            return *this;
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::swapRealImag() const noexcept -> FullRealType {
        return FullRealType(values.swapRealImag(), grads.swapRealImag());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::gatherRealImag() const noexcept -> FullRealType {
        return FullRealType(values.gatherRealImag(), grads.gatherRealImag());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::sum() const noexcept {
        return ScalarType(values.sum(), grads.sum());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::max() const noexcept {
        const T x = values.max();
        return ScalarType(x, GradType::select(ValueType(x) == values, grads, GradType(0)).sum());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::min() const noexcept {
        const T x = values.min();
        return ScalarType(x, GradType::select(ValueType(x) == values, grads, GradType(0)).sum());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    void SIMD<Diff<T, Mode, Order>, Size>::swap(SIMD& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        values.swap(obj.values);
        grads.swap(obj.grads);
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::asReal() const noexcept -> FullRealType {
        if constexpr (T::isComplex())
            return FullRealType(values.asReal(), grads.asReal());
        else
            return *this;
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    template<int MaskOrder>
    auto SIMD<Diff<T, Mode, Order>, Size>::grad_mask() const noexcept {
        static_assert(MaskOrder >= 0, "[Error]: Invalid order");
        if constexpr (MaskOrder == 0)
            return values;
        else if constexpr (MaskOrder >= Order)
            return *this;
        else
            return SIMD<Diff<T, Mode, MaskOrder>, Size>(values, grads.template grad_mask<MaskOrder - 1>());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::real() const noexcept -> RealType {
        return RealType(values.real(), grads.real());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::imag() const noexcept -> RealType {
        return RealType(values.imag(), grads.imag());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::zeros() noexcept -> SIMD {
        return SIMD(ValueType::zeros(), GradType::zeros());
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::select(BoolSIMDType flags, const SIMD& x, const SIMD& y) noexcept -> This {
        return This(ValueType::select(flags, x.value(), y.value()), GradType::select(flags, x.grad(), y.grad()));
    }

    template<Scalar T, DiffMode Mode, int Order, int Size>
    auto SIMD<Diff<T, Mode, Order>, Size>::asComplex(const FullRealType& reals) noexcept -> This {
        This result{};
        result.values = ValueType::asComplex(reals.value());
        result.grads = GradType::asComplex(reals.grad());
        return result;
    }
}
