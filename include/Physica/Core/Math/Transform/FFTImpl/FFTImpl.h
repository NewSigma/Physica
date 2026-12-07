/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../FFT.h"

namespace Physica {
    template<Scalar T>
    FFT<T, 1>::FFT(size_t rSpaceSize_) : rSpaceSize(rSpaceSize_) {
        buffer = FFTW::allocate(getKSpaceSize() * sizeof(Tc));
    }

    template<Scalar T>
    FFT<T, 1>::FFT(size_t rSpaceSize_, FFTW::Flag flag)
            : FFT(rSpaceSize_) {
        fftw = FFTW(std::span<const size_t>(&rSpaceSize, 1), buffer, isComplex(), flag, isSinglePrec());
    }

    template<Scalar T>
    FFT<T, 1>::FFT(const VectorND<T>& data_, FFTW::Flag flag)
            : FFT(data_.getLength(), flag) {
        transform(data_);
    }

    template<Scalar T>
    FFT<T, 1>::FFT(const FFT& fft) : FFT(fft.rSpaceSize, fft.fftw.getFlag()) {}

    template<Scalar T>
    FFT<T, 1>::FFT(FFT&& fft) noexcept
            : fftw(std::move(fft.fftw))
            , buffer(std::exchange(fft.buffer, nullptr))
            , rSpaceSize(fft.rSpaceSize) {}

    template<Scalar T>
    FFT<T, 1>::~FFT() noexcept {
        FFTW::destroy(buffer);
    }

    template<Scalar T>
    void FFT<T, 1>::swap(FFT& __restrict fft) noexcept {
        assert(this != &fft && "[Error]: Self swap is likely a bug");
        fftw.swap(fft.fftw);
        std::swap(buffer, fft.buffer);
        std::swap(rSpaceSize, fft.rSpaceSize);
    }

    template<Scalar T>
    FFT<T, 1>::Tr FFT<T, 1>::getRSpaceDelta(Tr kSpaceDelta) const noexcept {
        return Tr(2) * MathConst<Tr>::pi / (kSpaceDelta * getRSpaceSize());
    }

    template<Scalar T>
    FFT<T, 1>::Tr FFT<T, 1>::getKSpaceDelta(Tr rSpaceDelta) const noexcept {
        return Tr(2) * MathConst<Tr>::pi / (rSpaceDelta * getRSpaceSize());
    }

    template<Scalar T>
    __host__ __device__ auto&& FFT<T, 1>::getRSpace(this auto&& self) noexcept {
        return static_cast<copy_cvref<decltype(self), RSpace>::type>(self);
    }

    template<Scalar T>
    __host__ __device__ auto&& FFT<T, 1>::getKSpace(this auto&& self) noexcept {
        return static_cast<copy_cvref<decltype(self), KSpace>::type>(self);
    }

    template<Scalar T>
    __host__ __device__ consteval bool FFT<T, 1>::isComplex() noexcept {
        return Traits<T>::isComplex;
    }

    template<Scalar T>
    __host__ __device__ consteval bool FFT<T, 1>::isSinglePrec() noexcept {
        return std::is_same<typename Traits<T>::MachineType, float>::value;
    }

    template<Scalar T>
    FFT<T, 1> FFT<T, 1>::makeEmptyFFT(size_t rSpaceSize) {
        return FFT<T, 1>(rSpaceSize);
    }

    template<Scalar T>
    template<std::integral IndexType>
    __host__ __device__ constexpr IndexType FFT<T, 1>::rSizeToKSize(IndexType rSize) noexcept {
        if constexpr (isComplex())
            return rSize;
        else
            return rSize / 2 + 1;
    }

    template<Scalar T>
    void FFT<T, 1>::transform(const This& planProvider, This& bufferProvider) {
        assert(!planProvider.fftw.empty() && "[Error]: Bad plan provider or working on a empry fft");
        assert(planProvider.getRSpaceSize() == bufferProvider.getRSpaceSize());
        assert(planProvider.getKSpaceSize() == bufferProvider.getKSpaceSize());
        planProvider.fftw.forward(bufferProvider.buffer);
    }

    template<Scalar T>
    void FFT<T, 1>::rawInvTransform(const This& planProvider, This& bufferProvider) {
        assert(!planProvider.fftw.empty());
        assert(planProvider.getRSpaceSize() == bufferProvider.getRSpaceSize());
        assert(planProvider.getKSpaceSize() == bufferProvider.getKSpaceSize());
        planProvider.fftw.backward(bufferProvider.buffer);
    }

    template<Scalar T>
    void FFT<T, 1>::invTransform(const This& planProvider, This& bufferProvider) {
        rawInvTransform(planProvider, bufferProvider);
        bufferProvider.getRSpace() *= reciprocal(Tr(planProvider.getRSpaceSize()));
    }

    template<Scalar T>
    __host__ __device__ auto* FFT<T, 1>::asRealBuffer(this auto&& self) noexcept {
        constexpr bool IsConst = std::is_const_v<std::remove_reference_t<decltype(self)>>;
        using RetTy = std::conditional_t<IsConst, typename Tr::ConstPtrTy, typename Tr::PtrTy>;
        return reinterpret_cast<RetTy>(self.buffer);
    }

    template<Scalar T>
    __host__ __device__ auto* FFT<T, 1>::asComplexBuffer(this auto&& self) noexcept {
        return reinterpret_cast<Tc*>(self.buffer);
    }

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::FFT(const Index<Dim>& rSpaceSize_)
            : rSpaceSize(rSpaceSize_.getLength()) {
        assert(checkSize(rSpaceSize_));
        for (size_t i = 0; i < rSpaceSize_.getLength(); ++i)
            rSpaceSize[i] = static_cast<int>(rSpaceSize_[i]);
        kSpaceSize = rSizeToKSize(rSpaceSize);
        buffer = FFTW::allocate(sumKSpaceSize(0) * sizeof(Tc));
    }

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::FFT(const Index<Dim>& rSpaceSize_, FFTW::Flag flag)
            : FFT(rSpaceSize_) {
        fftw = FFTW(std::span<const size_t>(rSpaceSize.data(), getDim()), buffer, isComplex(), flag, isSinglePrec());
    }

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::FFT(const FFT& fft) : FFT(fft.rSpaceSize, fft.fftw.getFlag()) {}

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::FFT(FFT&& fft) noexcept
            : fftw(std::move(fft.fftw))
            , buffer(std::exchange(fft.buffer, nullptr))
            , rSpaceSize(std::move(fft.rSpaceSize))
            , kSpaceSize(std::move(fft.kSpaceSize)) {}

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::~FFT() noexcept {
        FFTW::destroy(buffer);
    }

    template<Scalar T, size_t Dim>
    void FFT<T, Dim>::swap(FFT& __restrict fft) noexcept {
        assert(this != &fft && "[Error]: Self swap is likely a bug");
        fftw.swap(fft.fftw);
        std::swap(buffer, fft.buffer);
        rSpaceSize.swap(fft.rSpaceSize);
        kSpaceSize.swap(fft.kSpaceSize);
    }

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::Tr FFT<T, Dim>::getRSpaceDelta(
            Tr kSpaceDelta, unsigned int dim) const noexcept{
        return Tr(2) * MathConst<Tr>::pi / (kSpaceDelta * getRSpaceSize()[dim]);
    }

    template<Scalar T, size_t Dim>
    FFT<T, Dim>::Tr FFT<T, Dim>::getKSpaceDelta(
            Tr rSpaceDelta, unsigned int dim) const noexcept {
        return Tr(2) * MathConst<Tr>::pi / (rSpaceDelta * getRSpaceSize()[dim]);
    }

    template<Scalar T, size_t Dim>
    __host__ __device__ auto&& FFT<T, Dim>::getRSpace(this auto&& self) noexcept {
        return static_cast<copy_cvref<decltype(self), RSpaceType>::type>(self);
    }

    template<Scalar T, size_t Dim>
    __host__ __device__ auto&& FFT<T, Dim>::getKSpace(this auto&& self) noexcept {
        return static_cast<copy_cvref<decltype(self), KSpaceType>::type>(self);
    }

    template<Scalar T, size_t Dim>
    __host__ __device__ consteval bool FFT<T, Dim>::isComplex() noexcept {
        return Traits<T>::isComplex;
    }

    template<Scalar T, size_t Dim>
    __host__ __device__ consteval bool FFT<T, Dim>::isSinglePrec() noexcept {
        return std::is_same<typename Traits<T>::MachineType, float>::value;
    }

    template<Scalar T, size_t Dim>
    FFT<T, Dim> FFT<T, Dim>::makeEmptyFFT(const Index<Dim>& rSpaceSize) {
        return FFT(rSpaceSize);
    }

    template<Scalar T, size_t Dim>
    Index<Dim> FFT<T, Dim>::rSizeToKSize(const Index<Dim>& rSize) {
        Index<Dim> result(rSize.getLength());
        size_t i = 0;
        for (; i < rSize.getLength() - 1; ++i)
            result[i] = rSize[i];
        result[i] = FFT<T>::rSizeToKSize(rSize[i]);
        return result;
    }

    template<Scalar T, size_t Dim>
    void FFT<T, Dim>::transform(const This& planProvider, This& bufferProvider) {
        assert(!planProvider.fftw.empty() && "[Error]: Bad plan provider or working on a empry fft");
        assert(planProvider.getRSpaceSize() == bufferProvider.getRSpaceSize());
        assert(planProvider.getKSpaceSize() == bufferProvider.getKSpaceSize());
        planProvider.fftw.forward(bufferProvider.buffer);
    }

    template<Scalar T, size_t Dim>
    void FFT<T, Dim>::rawInvTransform(const This& planProvider, This& bufferProvider) {
        assert(!planProvider.fftw.empty());
        assert(planProvider.getRSpaceSize() == bufferProvider.getRSpaceSize());
        assert(planProvider.getKSpaceSize() == bufferProvider.getKSpaceSize());
        planProvider.fftw.backward(bufferProvider.buffer);
    }

    template<Scalar T, size_t Dim>
    void FFT<T, Dim>::invTransform(const This& planProvider, This& bufferProvider) {
        rawInvTransform(planProvider, bufferProvider);
        bufferProvider.getRSpace() *= reciprocal(Tr(planProvider.sumRSpaceSize(0)));
    }

    template<Scalar T, size_t Dim>
    size_t FFT<T, Dim>::sumRSpaceSize(size_t from_dim) const {
        size_t result = 1;
        for (size_t i = from_dim; i < getDim(); ++i)
            result *= getRSpaceSize()[i];
        return result;
    }

    template<Scalar T, size_t Dim>
    size_t FFT<T, Dim>::sumKSpaceSize(size_t from_dim) const {
        size_t result = 1;
        for (size_t i = from_dim; i < getDim(); ++i)
            result *= getKSpaceSize()[i];
        return result;
    }

    template<Scalar T, size_t Dim>
    void FFT<T, Dim>::normalizeIndexes(Array<ssize_t, Dim>& indexes) const {
        for (size_t i = 0; i < getDim(); ++i) {
            const int size_i = rSpaceSize[i];
            ssize_t index = indexes[i];
            assert(index <= size_i / 2);
            assert(-size_i / 2 <= index);
            if (index < 0)
                index += size_i;
            indexes[i] = index;
        }
    }

    template<Scalar T, size_t Dim>
    size_t FFT<T, Dim>::componentsSizeFrom(size_t dim) const {
        size_t result = 1;
        for (size_t i = dim; i < getDim(); ++i) {
            if constexpr (isComplex())
                result *= rSpaceSize[i] / 2 * 2 + 1;
            else {
                if (i == getDim() - 1)
                    result *= rSpaceSize[i] / 2 + 1;
                else
                    result *= rSpaceSize[i] / 2 * 2 + 1;
            }
        }
        return result;
    }

    template<Scalar T, size_t Dim>
    Array<ssize_t, Dim> FFT<T, Dim>::linearIndexToDim(size_t index) const {
        Array<ssize_t, Dim> result(getDim());
        for (size_t i = 0; i < getDim(); ++i) {
            const size_t componentsSizeFrom_i = componentsSizeFrom(i + 1);
            ssize_t dim_i = index / componentsSizeFrom_i;
            index -= componentsSizeFrom_i * dim_i;
            if constexpr (isComplex())
                result[i] = dim_i - rSpaceSize[i] / 2;
            else {
                if (i == getDim() - 1)
                    result[i] = dim_i;
                else
                    result[i] = dim_i - rSpaceSize[i] / 2;
            }
        }
        return result;
    }

    template<Scalar T, size_t Dim>
    __host__ __device__ auto* FFT<T, Dim>::asRealBuffer(this auto&& self) noexcept {
        constexpr bool IsConst = std::is_const_v<std::remove_reference_t<decltype(self)>>;
        using RetTy = std::conditional_t<IsConst, typename Tr::ConstPtrTy, typename Tr::PtrTy>;
        return reinterpret_cast<RetTy>(self.buffer);
    }

    template<Scalar T, size_t Dim>
    __host__ __device__ auto* FFT<T, Dim>::asComplexBuffer(this auto&& self) noexcept {
        return reinterpret_cast<Tc*>(self.buffer);
    }

    template<Scalar T, size_t Dim>
    bool FFT<T, Dim>::checkSize(const Index<Dim>& rSpaceSize) {
        return std::all_of(rSpaceSize.begin(), rSpaceSize.end(), [](size_t elem) {
            return elem <= static_cast<size_t>(std::numeric_limits<int>::max());
        });
    }
}
