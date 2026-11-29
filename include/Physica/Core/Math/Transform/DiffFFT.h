/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Scalar/Diff.h"
#include "FFT.h"

namespace Physica {
    template<Scalar T, DiffMode Mode>
    class FFT<Diff<T, Mode, 1>, 1>
            : public RSpaceMixin<FFT<Diff<T, Mode, 1>, 1>, 1>
            , public KSpaceMixin<FFT<Diff<T, Mode, 1>, 1>, 1> {
        using This = FFT<Diff<T, Mode, 1>, 1>;
        using RSpace = RSpaceMixin<This, 1>;
        using KSpace = KSpaceMixin<This, 1>;

        using typename RSpace::Tr;
        using typename RSpace::Tc;
    private:
        using PlainRealType = T::RealType;
        using PlainComplexType = T::ComplexType;
        constexpr static bool isComplex = Traits<T>::isComplex;
        using FFTType = FFT<typename std::conditional<isComplex, PlainComplexType, PlainRealType>::type, 1>;

        FFTType fft_impl;
        VectorND<Tc> buffer;
    public:
        FFT();
        FFT(size_t rSpaceSize, FFTW::Flag flag);
        FFT(const VectorND<Diff<T, Mode, 1>>& data, FFTW::Flag flag);
        FFT(const FFT& fft) = default;
        FFT(FFT&& fft) noexcept = default;
        ~FFT() = default;
        /* Operators */
        FFT& operator=(FFT obj) noexcept { swap(obj); return *this; }
        /* Operations */
        using RSpace::transform;
        using KSpace::invTransform;
        void transform() { transform(*this, *this); }
        void invTransform() { invTransform(*this, *this); }
        void swap(FFT& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] constexpr static size_t getDim() { return 1; }
        [[nodiscard]] size_t getRSpaceSize() const noexcept { return fft_impl.getRSpaceSize(); }
        [[nodiscard]] size_t getKSpaceSize() const noexcept { return getKSpace().getSize(); }
        [[nodiscard]] Tr getRSpaceDelta() const noexcept { return fft_impl.getRSpaceDelta(); }
        [[nodiscard]] Tr getKSpaceDelta() const noexcept { return getKSpace().getDelta(); }
        [[nodiscard]] auto&& getRSpace(this auto&& self) noexcept;
        [[nodiscard]] auto&& getKSpace(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] static This makeEmptyFFT(size_t rSpaceSize);
        template<std::integral IndexType>
        [[nodiscard]] static IndexType rSizeToKSize(IndexType rSize) noexcept { return FFTType::rSizeToKSize(rSize); }
        static void transform(const This& planProvider, This& bufferProvider);
        static void invTransform(const This& planProvider, This& bufferProvider);
    private:
        FFT(size_t rSpaceSize);
        /* Getters */
        [[nodiscard]] auto asRealBuffer(this auto&& self) noexcept;
        [[nodiscard]] auto asComplexBuffer(this auto&& self) noexcept;
        /* Frients */
        friend class RSpaceMixin<This, 1>;
        friend class KSpaceMixin<This, 1>;
    };

    template<Scalar T, DiffMode Mode>
    FFT<Diff<T, Mode, 1>, 1>::FFT() : fft_impl(), buffer() {}

    template<Scalar T, DiffMode Mode>
    FFT<Diff<T, Mode, 1>, 1>::FFT(size_t rSpaceSize, FFTW::Flag flag)
            : fft_impl(rSpaceSize, flag) {
        buffer.resize(getKSpaceSize());
    }

    template<Scalar T, DiffMode Mode>
    FFT<Diff<T, Mode, 1>, 1>::FFT(const VectorND<Diff<T, Mode, 1>>& data, FFTW::Flag flag)
            : FFT(data.getLength(), flag) {
        RSpace::transform(data);
    }

    template<Scalar T, DiffMode Mode>
    FFT<Diff<T, Mode, 1>, 1>::FFT(size_t rSpaceSize)
            : fft_impl(FFTType::makeEmptyFFT(rSpaceSize)) {
        buffer.resize(getKSpaceSize());
    }

    template<Scalar T, DiffMode Mode>
    void FFT<Diff<T, Mode, 1>, 1>::swap(FFT& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        fft_impl.swap(obj.fft_impl);
        buffer.swap(obj.buffer);
    }

    template<Scalar T, DiffMode Mode>
    auto&& FFT<Diff<T, Mode, 1>, 1>::getRSpace(this auto&& self) noexcept {
        return static_cast<copy_cvref<decltype(self), RSpace>::type>(self);
    }

    template<Scalar T, DiffMode Mode>
    auto&& FFT<Diff<T, Mode, 1>, 1>::getKSpace(this auto&& self) noexcept {
        return static_cast<copy_cvref<decltype(self), KSpace>::type>(self);
    }

    template<Scalar T, DiffMode Mode>
    auto FFT<Diff<T, Mode, 1>, 1>::makeEmptyFFT(size_t rSpaceSize) -> This {
        return This(rSpaceSize);
    }

    template<Scalar T, DiffMode Mode>
    void FFT<Diff<T, Mode, 1>, 1>::transform(const This& planProvider, This& bufferProvider) {
        assert(planProvider.getRSpaceSize() == bufferProvider.getRSpaceSize());
        assert(planProvider.getKSpaceSize() == bufferProvider.getKSpaceSize());
        const size_t rSpaceSize = planProvider.getRSpaceSize();
        const size_t kSpaceSize = planProvider.getKSpaceSize();
        auto& rSpaceImpl = bufferProvider.fft_impl.getRSpace();
        auto& rSpace = bufferProvider.getRSpace();
        for (size_t i = 0; i < rSpaceSize; ++i)
            rSpaceImpl[i] = rSpace[i].value();
        FFTType::transform(planProvider.fft_impl, bufferProvider.fft_impl);

        auto& kSpaceImpl = bufferProvider.fft_impl.getKSpace();
        auto& kSpace = bufferProvider.getKSpace();
        if constexpr (isComplex) {
            for (size_t i = 0; i < rSpaceSize; ++i) {
                Tc& buffer_temp = rSpace[i];
                PlainComplexType& plan_temp = rSpaceImpl[i];
                buffer_temp.value() = plan_temp;
                plan_temp = buffer_temp.grad();
            }
        }
        else {
            size_t i = 0;
            for (; i < kSpaceSize - 1; ++i) {
                const PlainComplexType copy = kSpaceImpl[i];
                rSpaceImpl[2 * i] = rSpace[2 * i].grad();
                rSpaceImpl[2 * i + 1] = rSpace[2 * i + 1].grad();
                kSpace[i].value() = copy;
            }
            kSpace[i].value() = kSpaceImpl[i];
        }
        FFTType::transform(planProvider.fft_impl, bufferProvider.fft_impl);

        for (size_t i = 0; i < kSpaceSize; ++i)
            kSpace[i].grad() = kSpaceImpl[i];
    }

    template<Scalar T, DiffMode Mode>
    void FFT<Diff<T, Mode, 1>, 1>::invTransform(const This& planProvider, This& bufferProvider) {
        assert(planProvider.getRSpaceSize() == bufferProvider.getRSpaceSize());
        assert(planProvider.getKSpaceSize() == bufferProvider.getKSpaceSize());
        const size_t rSpaceSize = planProvider.getRSpaceSize();
        const size_t kSpaceSize = planProvider.getKSpaceSize();
        auto& kSpaceImpl = bufferProvider.fft_impl.getKSpace();
        auto& kSpace = bufferProvider.getKSpace();
        for (size_t i = 0; i < kSpaceSize; ++i)
            kSpaceImpl[i] = kSpace[i].value();
        FFTType::invTransform(planProvider.fft_impl, bufferProvider.fft_impl);

        auto& rSpaceImpl = bufferProvider.fft_impl.getRSpace();
        auto& rSpace = bufferProvider.getRSpace();
        if constexpr (isComplex) {
            for (size_t i = 0; i < rSpaceSize; ++i) {
                Tc& buffer_temp = rSpace[i];
                PlainComplexType& plan_temp = rSpaceImpl[i];
                buffer_temp.value() = plan_temp;
                plan_temp = buffer_temp.grad();
            }
        }
        else {
            size_t i = 0;
            for (; i < kSpaceSize - 1; ++i) {
                const PlainComplexType copy = kSpace[i].grad();
                rSpace[2 * i].value() = rSpaceImpl[2 * i];
                rSpace[2 * i + 1].value() = rSpaceImpl[2 * i + 1];
                kSpaceImpl[i] = copy;
            }
            kSpaceImpl[i] = kSpace[i].grad();
        }
        FFTType::invTransform(planProvider.fft_impl, bufferProvider.fft_impl);

        for (size_t i = 0; i < rSpaceSize; ++i)
            rSpace[i].grad() = rSpaceImpl[i];
    }

    template<Scalar T, DiffMode Mode>
    auto FFT<Diff<T, Mode, 1>, 1>::asRealBuffer(this auto&& self) noexcept {
        constexpr bool IsConst = std::is_const_v<std::remove_reference_t<decltype(self)>>;
        using RetTy = std::conditional_t<IsConst, typename Tr::ConstPtrTy, typename Tr::PtrTy>;
        return RetTy(self.buffer.data());
    }

    template<Scalar T, DiffMode Mode>
    auto FFT<Diff<T, Mode, 1>, 1>::asComplexBuffer(this auto&& self) noexcept {
        return self.buffer.data();
    }
}
