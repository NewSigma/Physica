/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../LValueTensor.h"

namespace Physica {
    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    class TensorBlock<X> : public LValueTensor<TensorBlock<X>> {
        using This = TensorBlock;
        using Base = LValueTensor<This>;
    public:
        using typename Base::ScalarType;
        using IndexType = std::remove_cvref_t<X>::IndexType;
    private:
        decay_rvalue_t<X> tensor;
        IndexType from;
        IndexType shape;
    public:
        TensorBlock(X&& tensor, IndexType from, IndexType count);
        TensorBlock(const This&) = delete;
        TensorBlock(This&&) noexcept = delete;
        ~TensorBlock() = default;
        /* Operators */
        using Base::operator=;
        This& operator=(const This& b);
        This& operator=(This&& b) noexcept;
        /* Operations */
        using Base::resize;
        void resize(IndexType size);
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto grads(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr IndexType getShape() const noexcept { return shape; }
        [[nodiscard]] auto data_ptr(this auto&&, const IndexType& index) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static IndexType getShapeAtCompile() noexcept;
    };

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    TensorBlock<X>::TensorBlock(X&& tensor_, IndexType from_, IndexType count)
            : tensor(std::forward<X>(tensor_))
            , from(std::move(from_))
            , shape(std::move(count)) {
        for (int i = 0; i < Base::NDim; ++i) {
            assert(from[i] < tensor.dim(i));
            assert(from[i] + shape[i] <= tensor.dim(i));
        }
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    auto TensorBlock<X>::operator=(const This& b) -> This& {
        Base::operator=(static_cast<const Base::Base&>(b));
        return *this;
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    auto TensorBlock<X>::operator=(This&& b) noexcept -> This& {
        Base::operator=(static_cast<const Base::Base&>(b));
        return *this;
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    void TensorBlock<X>::resize([[maybe_unused]] IndexType size) {
        assert(size == shape && "[Error]: Resize part of a grid is not allowed");
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    decltype(auto) TensorBlock<X>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), X>(self.tensor).values().block(self.from, self.shape);
        else
            return std::forward<Self>(self);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    template<int GradOrder>
    auto TensorBlock<X>::grads(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), X>(self.tensor).template grads<GradOrder>().block(self.from, self.shape);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    auto TensorBlock<X>::data_ptr(this auto&& self, const IndexType& index) noexcept {
        IndexType global{};
        for (auto&& [g, f, i] : zip(global, self.from, index))
            g = f + i;
        return self.tensor.data_ptr(global);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    __host__ __device__ consteval auto TensorBlock<X>::getShapeAtCompile() noexcept -> IndexType {
        return IndexType::zeros(Base::NDim);
    }
}
