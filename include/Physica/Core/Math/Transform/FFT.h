/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <span>
#include "Physica/Core/Math/Algebra/LinearAlgebra/IndexVar/Index.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/CompactMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/LValueTensor.h"
#include "FFTImpl/FFTW.h"
#include "FFTImpl/RSpaceMixin.h"
#include "FFTImpl/KSpaceMixin.h"

namespace Physica {
    template<Scalar, size_t Dim = 1> class FFT;
    /**
     * A FFT transform a tensor in r-space to a tensor in k-space.
     */
    template<Scalar T>
    class FFT<T, 1>
            : public RSpaceMixin<FFT<T, 1>, 1>
            , public KSpaceMixin<FFT<T, 1>, 1> {
        static_assert(!T::isDiffable(), "[Error]: Header of differentiable fft should be included");
        using This = FFT<T, 1>;
    public:
        using RSpace = RSpaceMixin<This, 1>;
        using KSpace = KSpaceMixin<This, 1>;

        using typename RSpace::Tr;
        using typename RSpace::Tc;
    private:
        FFTW fftw;
        void* buffer = nullptr;
        size_t rSpaceSize;
    public:
        FFT() = default;
        FFT(size_t rSpaceSize_, FFTW::Flag flag);
        FFT(const VectorND<T>& data, FFTW::Flag flag);
        FFT(const FFT& fft);
        FFT(FFT&& fft) noexcept;
        ~FFT() noexcept;
        /* Operators */
        FFT& operator=(FFT obj) noexcept { swap(obj); return *this; }
        /* Operations */
        using RSpace::transform;
        using KSpace::invTransform;
        void transform() { transform(*this, *this); }
        void rawInvTransform() { rawInvTransform(*this, *this); }
        void invTransform() { invTransform(*this, *this); }
        void swap(FFT& __restrict fft) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr static size_t getDim() { return 1; }
        [[nodiscard]] __host__ __device__ auto* getBuffer(this auto&& self) noexcept { return self.asComplexBuffer(); }
        [[nodiscard]] __host__ __device__ size_t getRSpaceSize() const noexcept { return rSpaceSize; }
        [[nodiscard]] __host__ __device__ size_t getKSpaceSize() const noexcept { return getKSpace().getSize(); }
        [[nodiscard]] Tr getRSpaceDelta(Tr kSpaceDelta) const noexcept;
        [[nodiscard]] Tr getKSpaceDelta(Tr rSpaceDelta) const noexcept;
        [[nodiscard]] __host__ __device__ auto&& getRSpace(this auto&& self) noexcept;
        [[nodiscard]] __host__ __device__ auto&& getKSpace(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isComplex() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isSinglePrec() noexcept;
        [[nodiscard]] static FFT<T, 1> makeEmptyFFT(size_t rSpaceSize);
        template<std::integral IndexType>
        [[nodiscard]] __host__ __device__ constexpr static IndexType rSizeToKSize(IndexType rSize) noexcept;
        static void transform(const This& planProvider, This& bufferProvider);
        static void rawInvTransform(const This& planProvider, This& bufferProvider);
        static void invTransform(const This& planProvider, This& bufferProvider);
    private:
        FFT(size_t rSpaceSize_);
        /* Getters */
        [[nodiscard]] __host__ __device__ auto* asRealBuffer(this auto&& self) noexcept;
        [[nodiscard]] __host__ __device__ auto* asComplexBuffer(this auto&& self) noexcept;
        /* Friends */
        friend class RSpaceMixin<This, 1>;
        friend class KSpaceMixin<This, 1>;
    };

    template<Scalar T, size_t Dim>
    class FFT : public RSpaceMixin<FFT<T, Dim>, Dim>
              , public KSpaceMixin<FFT<T, Dim>, Dim> {
        static_assert(!T::isDiffable(), "[Error]: Not implemented");
        using This = FFT<T, Dim>;
        using IndexArray = Index<Dim>;
    public:
        using RSpaceType = RSpaceMixin<This, Dim>;
        using KSpaceType = KSpaceMixin<This, Dim>;

        using typename RSpaceType::Tr;
        using typename RSpaceType::Tc;
    private:
        FFTW fftw;
        void* buffer = nullptr;
        IndexArray rSpaceSize;
        IndexArray kSpaceSize;
    public:
        FFT() = default;
        FFT(const Index<Dim>& rSpaceSize_, FFTW::Flag flag_);
        FFT(const FFT&);
        FFT(FFT&&) noexcept;
        ~FFT() noexcept;
        /* Operators */
        FFT& operator=(FFT obj) noexcept { swap(obj); return *this; }
        /* Operations */
        using RSpaceType::transform;
        using KSpaceType::invTransform;
        void transform() { transform(*this, *this); }
        void rawInvTransform() { rawInvTransform(*this, *this); }
        void invTransform() { invTransform(*this, *this); }
        void swap(FFT& __restrict fft) noexcept;
        /* Getters */
        [[nodiscard]] size_t getDim() const noexcept { return Dim == Dynamic ? rSpaceSize.getLength() : Dim; }
        [[nodiscard]] __host__ __device__ auto* getBuffer(this auto&& self) noexcept { return self.asComplexBuffer(); }
        [[nodiscard]] const auto& getRSpaceSize() const noexcept { return rSpaceSize; }
        [[nodiscard]] const auto& getKSpaceSize() const noexcept { return kSpaceSize; }
        [[nodiscard]] Tr getRSpaceDelta(Tr kSpaceDelta, unsigned int dim) const noexcept;
        [[nodiscard]] Tr getKSpaceDelta(Tr rSpaceDelta, unsigned int dim) const noexcept;
        [[nodiscard]] __host__ __device__ auto&& getRSpace(this auto&& self) noexcept;
        [[nodiscard]] __host__ __device__ auto&& getKSpace(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isComplex() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isSinglePrec() noexcept;
        [[nodiscard]] static FFT<T, Dim> makeEmptyFFT(const Index<Dim>& rSpaceSize);
        [[nodiscard]] static Index<Dim> rSizeToKSize(const Index<Dim>& rSize);
        static void transform(const This& planProvider, This& bufferProvider);
        static void rawInvTransform(const This& planProvider, This& bufferProvider);
        static void invTransform(const This& planProvider, This& bufferProvider);
    private:
        FFT(const Index<Dim>& rSpaceSize_);
        /* Operations */
        size_t sumRSpaceSize(size_t from_dim) const;
        size_t sumKSpaceSize(size_t from_dim) const;
        void normalizeIndexes(Array<ssize_t, Dim>& indexes) const;
        [[nodiscard]] size_t componentsSizeFrom(size_t dim) const;
        [[nodiscard]] Array<ssize_t, Dim> linearIndexToDim(size_t index) const;
        /* Getters */
        [[nodiscard]] __host__ __device__ auto* asRealBuffer(this auto&& self) noexcept;
        [[nodiscard]] __host__ __device__ auto* asComplexBuffer(this auto&& self) noexcept;
        /* Static members */
        static bool checkSize(const Index<Dim>& rSpaceSize);
        /* Friends */
        friend class RSpaceMixin<This, Dim>;
        friend class KSpaceMixin<This, Dim>;
    };
}

#include "FFTImpl/FFTImpl.h"
