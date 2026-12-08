/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueTensor.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/RValueMatrix.cuh"

namespace Physica {
    template<class X, int Dim>
    class device_obj<TensorSum<X, Dim>> : public device_obj<typename TensorSum<X, Dim>::Base> {
        using host_obj = TensorSum<X, Dim>;
        using This = device_obj<host_obj>;
        using Base = device_obj<typename host_obj::Base>;
        using Ref = add_device_obj_t<X>;

        constexpr static int NDimIn = host_obj::NDimIn;
        constexpr static int NDimOut = host_obj::NDimOut;
        constexpr static int RowDim = host_obj::RowDim;
        constexpr static int ColDim = host_obj::ColDim;
        constexpr static bool Degenerated = host_obj::Degenerated;
        using IndexIn = typename host_obj::IndexIn;
        using IndexOut = typename host_obj::IndexOut;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<X>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) noexcept;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] __device__ T calc(size_t row, size_t col) const requires(Degenerated);
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const requires(Degenerated);
        [[nodiscard]] __device__ T calc(const IndexOut& index) const;
        /* Reverse is planned together with TensorBroadcast */
        void reverse(const Matrix auto&) const noexcept requires(Degenerated);
        void reverse(const Tensor auto&) const noexcept requires(!Degenerated);
        /* Getters */
        [[nodiscard]] __host__ __device__ IndexOut getShape() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept requires(Degenerated);
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept requires(Degenerated);
    };

    template<class X, int Dim>
    __host__ __device__ device_obj<TensorSum<X, Dim>>::device_obj(Ref mat_) noexcept : mat(asStruct(mat_)) {}

    template<class X, int Dim>
    __device__ auto device_obj<TensorSum<X, Dim>>::calc(size_t row, size_t col) const -> T requires(Degenerated) {
        return calc(row, col, ThreadBlock<1>{});
    }

    template<class X, int Dim>
    __device__ auto device_obj<TensorSum<X, Dim>>::calc(size_t row, size_t col, [[maybe_unused]] instanceof_x<ThreadBlock> auto block) const -> T requires(Degenerated) {
        IndexOut index = IndexOut::zeros(NDimOut);
        index[0] = row;
        index[1] = col;
        return calc(index);
    }

    template<class X, int Dim>
    __device__ auto device_obj<TensorSum<X, Dim>>::calc(const IndexOut& index) const -> T {
        const auto& expr = mat.getDerived();
        IndexIn full = IndexIn::zeros(NDimIn);
        size_t j = 0;
        for (int i = 0; i < NDimIn; ++i)
            full[i] = (i == Dim) ? 0 : index[j++];
        T result = T(0);
        const size_t numReduced = expr.dim(Dim);
        for (size_t k = 0; k < numReduced; ++k) {
            full[Dim] = k;
            result += expr.calc(full);
        }
        return result;
    }

    template<class X, int Dim>
    void device_obj<TensorSum<X, Dim>>::reverse(const Matrix auto&) const noexcept requires(Degenerated) {
        noImpl();
    }

    template<class X, int Dim>
    void device_obj<TensorSum<X, Dim>>::reverse(const Tensor auto&) const noexcept requires(!Degenerated) {
        noImpl();
    }

    template<class X, int Dim>
    __host__ __device__ auto device_obj<TensorSum<X, Dim>>::getShape() const noexcept -> IndexOut {
        const auto shape = mat.getDerived().getShape();
        IndexOut result = IndexOut::zeros(NDimOut);
        size_t j = 0;
        for (int i = 0; i < NDimIn; ++i) {
            if (i != Dim)
                result[j++] = shape[i];
        }
        return result;
    }

    template<class X, int Dim>
    __host__ __device__ constexpr auto device_obj<TensorSum<X, Dim>>::getRow() const noexcept -> size_t requires(Degenerated) {
        return mat.getDerived().dim(RowDim);
    }

    template<class X, int Dim>
    __host__ __device__ constexpr auto device_obj<TensorSum<X, Dim>>::getCol() const noexcept -> size_t requires(Degenerated) {
        return mat.getDerived().dim(ColDim);
    }
}

namespace Physica {
    template<class X, int Dim>
    class Traits<device_obj<TensorSum<X, Dim>>> : public Traits<TensorSum<X, Dim>> {};
}
