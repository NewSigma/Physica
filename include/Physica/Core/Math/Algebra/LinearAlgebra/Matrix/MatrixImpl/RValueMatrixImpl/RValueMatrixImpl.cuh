/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueMatrix.cuh"
#include "Physica/Core/Utils/PlainStruct.h"
#include "Flatten.cuh" // IWYU pragma: export

namespace Physica {
    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::operator*(this auto&& self, Vector auto&& v) noexcept {
        using Self = decltype(self);
        using V = decltype(v);
        static_assert(is_device_obj<V>::value, "[Error]: host-device mismatch");
        return device_obj<GEMV<remove_device_obj_t<Self>, remove_device_obj_t<V>>>(std::forward<Self>(self), std::forward<V>(v));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::operator*(this auto&& self, Matrix auto&& m) noexcept {
        using Self = decltype(self);
        using M = decltype(m);
        static_assert(is_device_obj<M>::value, "[Error]: host-device mismatch");
        constexpr bool ColVectorLHS = self.getColAtCompile() == 1;
        constexpr bool RowVectorLHS = self.getRowAtCompile() == 1;
        constexpr bool ColVectorRHS = m.getColAtCompile() == 1;
        constexpr bool RowVectorRHS = m.getRowAtCompile() == 1;
        if constexpr (RowVectorLHS)
            return (std::forward<M>(m).transpose() * std::forward<Self>(self).row(0)).transpose();
        else if constexpr (ColVectorRHS)
            return std::forward<Self>(self) * std::forward<M>(m).col(0);
        else if constexpr (ColVectorLHS || RowVectorRHS) {
            assert(self.getCol() == m.getRow());
            return std::forward<Self>(self).col(0) * std::forward<M>(m);
        }
        else {
            auto&& lhs = host_obj::minus2mul(std::forward<Self>(self));
            auto&& rhs = host_obj::minus2mul(std::forward<M>(m));
            using LHS = decltype(lhs);
            using RHS = decltype(rhs);
            constexpr bool ScaledLHS = host_obj::template isMatrixExprMul<LHS>();
            constexpr bool ScaledRHS = host_obj::template isMatrixExprMul<RHS>();
            if constexpr (ScaledLHS || ScaledRHS) {
                auto factor = [&]() {
                    if constexpr (ScaledLHS && ScaledRHS)
                        return lhs.getRHS() * rhs.getRHS();
                    else if constexpr (ScaledLHS)
                        return lhs.getRHS();
                    else
                        return rhs.getRHS();
                }();
                if constexpr (ScaledLHS && ScaledRHS)
                    return (std::forward<LHS>(lhs).getLHS() * std::forward<RHS>(rhs).getLHS()) * std::move(factor);
                else if constexpr (ScaledLHS)
                    return (std::forward<LHS>(lhs).getLHS() * std::forward<RHS>(rhs)) * std::move(factor);
                else
                    return (std::forward<LHS>(lhs) * std::forward<RHS>(rhs).getLHS()) * std::move(factor);
            }
            else
                return device_obj<GEMM<remove_device_obj_t<LHS>, remove_device_obj_t<RHS>>>(std::forward<LHS>(lhs), std::forward<RHS>(rhs));
        }
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::operator-(this auto&& self) noexcept {
        using Self = decltype(self);
        return device_obj<MatrixExpr<ExprID::Minus, remove_device_obj_t<Self>>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::assign(Matrix auto&& target) const {
        target.assert_assign(Base::getDerived());
        if (IsHost()) {
            auto func = [source_ = asStruct(Base::getDerived()), target_ = asStruct(target)] __device__() mutable {
                const auto& source = source_.getDerived();
                auto& target = target_.getDerived();
                const size_t maxMinor = target.getMaxMinor();
                const size_t minor = blockIdx.x * blockDim.x + threadIdx.x;
                if (minor < maxMinor) {
                    const size_t major = blockIdx.y;
                    const size_t r = target.rowFromMajorMinor(major, minor);
                    const size_t c = target.colFromMajorMinor(major, minor);
                    target[r, c] = source.calc(r, c);
                }
            };
            CUDAExecutor::launch<CUDADevAttr::DefaultThreadsPerBlock>(func, target.makeKernelConfig());
        }

        if constexpr (IsDevice())
            Base::getDerived().assign(target, ThreadBlock<1>{});
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::assign_add(Matrix auto&& target) const {
        const auto& x = Base::getDerived();
        target.assert_assign(x);
        target = target + x;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::assert_assign(const Matrix auto& source) const noexcept {
        static_assert_assign(source);
        if constexpr (std::same_as<device_obj<Derived>, std::remove_cvref_t<decltype(source)>>)
            assert(this != &source && "[Error]: Self assign is likely a bug");

        constexpr size_t Row1 = Derived::getRowAtCompile();
        constexpr size_t Row2 = source.getRowAtCompile();
        if constexpr (Row1 == Dynamic || Row2 == Dynamic) {
            [[maybe_unused]] size_t row = source.getRow();
            assert(getRow() == row && "[Error]: Dimensions do not match");
        }

        constexpr size_t Col1 = Derived::getColAtCompile();
        constexpr size_t Col2 = source.getColAtCompile();
        if constexpr (Col1 == Dynamic || Col2 == Dynamic) {
            [[maybe_unused]] size_t col = source.getCol();
            assert(getCol() == col && "[Error]: Dimensions do not match");
        }

        constexpr size_t Size1 = Derived::getSizeAtCompile();
        constexpr size_t Size2 = source.getSizeAtCompile();
        if constexpr (Size1 == Dynamic || Size2 == Dynamic)
            assert(getSize() > 0);
    }

    template<class Derived, Scalar ScalarT>
    __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::assign(this const auto& self, Matrix auto&& target, instanceof_x<ThreadBlock> auto block) {
        const size_t maxMinor = target.getMaxMinor();
        for (unsigned int i = block.tid(); i < target.getSize(); i += block.getNumThread()) {
            size_t major = i / maxMinor;
            size_t minor = i % maxMinor;
            const size_t r = target.rowFromMajorMinor(major, minor);
            const size_t c = target.colFromMajorMinor(major, minor);
            target[r, c] = self.calc(r, c);
        }
        block.sync();
    }

    template<class Derived, Scalar ScalarT>
    __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::assign_add(this const auto& self, Matrix auto&& target, instanceof_x<ThreadBlock> auto block) {
        const size_t maxMinor = target.getMaxMinor();
        for (unsigned int i = block.tid(); i < target.getSize(); i += block.getNumThread()) {
            size_t major = i / maxMinor;
            size_t minor = i % maxMinor;
            const size_t r = target.rowFromMajorMinor(major, minor);
            const size_t c = target.colFromMajorMinor(major, minor);
            target[r, c] += self.calc(r, c);
        }
        block.sync();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr KernelConfig  device_obj<RValueMatrix<Derived, ScalarT>>::makeKernelConfig() const noexcept {
        constexpr size_t MaxThread = CUDADevAttr::DefaultThreadsPerBlock;
        const uint32_t numThread = std::min<uint32_t>(getMaxMinor(), MaxThread);
        const uint32_t numBlockX = (getMaxMinor() + numThread - 1) / numThread;
        const uint32_t numBlockY = getMaxMajor();
        return KernelConfig ({numBlockX, numBlockY}, numThread);
    }

    template<class Derived, Scalar ScalarT>
    __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::calc(size_t row, size_t col) const {
        return calc(row, col, ThreadBlock<1>{});
    }

    template<class Derived, Scalar ScalarT>
    __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const {
        return Base::getDerived().calc(row, col, block);
    }

    template<class Derived, Scalar ScalarT>
    __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::calc_value(size_t row, size_t col) const {
        return calc_value(row, col, ThreadBlock<1>{});
    }

    template<class Derived, Scalar ScalarT>
    __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::calc_value(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const {
        return Base::getDerived().values().calc_value(row, col, block);
    }

    template<class Derived, Scalar ScalarT>
    __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::calcFromMajorMinor(this const auto& self, size_t major, size_t minor) -> T {
        return self.calc(rowFromMajorMinor(major, minor), colFromMajorMinor(major, minor));
    }

    template<class Derived, Scalar ScalarT>
    void device_obj<RValueMatrix<Derived, ScalarT>>::reverse(const Matrix auto&, const Matrix auto& grad) const noexcept {
        static_assert(isReverseDiff());
        Base::getDerived().reverse(grad);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::resize(this auto& self, size_t order) {
        self.resize(order, order);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::resize(this auto& self, const Matrix auto& m, auto&&... args) {
        self.resize(m.getRow(), m.getCol(), std::forward<decltype(args)>(args)...);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::row(this auto&& self, size_t r) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M, 1, Dynamic>>(std::forward<Self>(self), r, 1, 0, self.getCol());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::col(this auto&& self, size_t c) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M, Dynamic, 1>>(std::forward<Self>(self), 0, self.getRow(), c, 1);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::rows(this auto&& self, size_t fromRow, size_t rowCount) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), fromRow, rowCount, 0, self.getCol());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::topRows(this auto&& self, size_t to) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, to, 0, self.getCol());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::bottomRows(this auto&& self, size_t from) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), from, self.getRow() - from, 0, self.getCol());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::cols(this auto&& self, size_t fromCol, size_t colCount) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, self.getRow(), fromCol, colCount);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::leftCols(this auto&& self, size_t to) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, self.getRow(), 0, to);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::rightCols(this auto&& self, size_t from) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, self.getRow(), from, self.getCol() - from);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::topLeftCorner(this auto&& self, size_t toRow, size_t toCol) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, toRow, 0, toCol);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::topLeftCorner(this auto&& self, size_t to) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, to, 0, to);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::topRightCorner(this auto&& self, size_t toRow, size_t fromCol) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), 0, toRow, fromCol, self.getRow() - fromCol);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::bottomLeftCorner(this auto&& self, size_t fromRow, size_t toCol) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), fromRow, self.getRow() - fromRow, 0, toCol);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::bottomRightCorner(this auto&& self, size_t fromRow, size_t fromCol) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), fromRow, self.getRow() - fromRow, fromCol, self.getCol() - fromCol);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::bottomRightCorner(this auto&& self, size_t from) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), from, self.getRow() - from, from, self.getCol() - from);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::block(this auto&& self, size_t fromRow, size_t rowCount, size_t fromCol, size_t colCount) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<RMatrixBlock<M>>(std::forward<Self>(self), fromRow, rowCount, fromCol, colCount);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::diag(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<MainDiag<M>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::diag(this auto&& self, ssize_t offset) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<OffsetDiag<M>>(std::forward<Self>(self), offset);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::triu(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<MatrixTrig<M, true, false>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::triu_unit(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<MatrixTrig<M, true, true>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::tril(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<MatrixTrig<M, false, false>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::tril_unit(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<MatrixTrig<M, false, true>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::sum_rows() const {
        return device_obj<MatrixSum<Derived, false>>(Base::getDerived());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::sum_cols() const {
        return device_obj<MatrixSum<Derived, true>>(Base::getDerived());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::inv(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<Inverse<M>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::transpose(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<Transpose<M>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ decltype(auto) device_obj<RValueMatrix<Derived, ScalarT>>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isComplex()) {
            using M = remove_device_obj<Self>::type;
            return device_obj<Conjugate<M>>(std::forward<Self>(self));
        }
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::hermite(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isComplex()) {
            using M = remove_device_obj<Self>::type;
            return device_obj<Hermite<M>>(std::forward<Self>(self));
        }
        else
            return std::forward<Self>(self).transpose();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::flatten() const noexcept {
        return device_obj<Flatten<Derived>>(Base::getDerived());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ decltype(auto) device_obj<RValueMatrix<Derived, ScalarT>>::reals(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        if constexpr (isComplex())
            return device_obj<RealMatrix<M>>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::imags(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<ImagMatrix<M>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::squaredNorms(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<SquaredNormMatrix<M>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::norms(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<NormMatrix<M>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ decltype(auto) device_obj<RValueMatrix<Derived, ScalarT>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        if constexpr (isDiffable())
            return device_obj<ValueMatrix<M>>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    template<int GradOrder>
    __host__ __device__ auto device_obj<RValueMatrix<Derived, ScalarT>>::grads(this auto&& self) noexcept {
        using Self = decltype(self);
        using M = remove_device_obj<Self>::type;
        return device_obj<GradMatrix<M, GradOrder>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr auto device_obj<RValueMatrix<Derived, ScalarT>>::getRow() const noexcept {
        if constexpr (isStaticSquare())
            return getOrder();
        else
            return Base::getDerived().getRow();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr auto device_obj<RValueMatrix<Derived, ScalarT>>::getCol() const noexcept {
        if constexpr (isStaticSquare())
            return getOrder();
        else
            return Base::getDerived().getCol();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr auto device_obj<RValueMatrix<Derived, ScalarT>>::getOrder() const noexcept {
        assert(isSquare() && "[Error]: getOrder() assumes square matrix");
        return Base::getDerived().getOrder();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr size_t device_obj<RValueMatrix<Derived, ScalarT>>::getMaxMajor(this const auto& self) noexcept {
        return isColMatrix() ? self.getCol() : self.getRow();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr size_t device_obj<RValueMatrix<Derived, ScalarT>>::getMaxMinor(this const auto& self) noexcept {
        return isColMatrix() ? self.getRow() : self.getCol();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr bool device_obj<RValueMatrix<Derived, ScalarT>>::isSquare() const noexcept {
        if constexpr (isStaticSquare())
            return true;
        else
            return getRow() == getCol();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isComplex() noexcept {
        return ScalarType::isComplex();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isDiffable() noexcept {
        return ScalarType::isDiffable();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isForwardDiff() noexcept {
        return ScalarType::isForwardDiff();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isReverseDiff() noexcept {
        return ScalarType::isReverseDiff();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isLValueMatrix() noexcept {
        return false;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isStrided() noexcept {
        return Derived::isStrided();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isCompact() noexcept {
        return Derived::isCompact();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval size_t device_obj<RValueMatrix<Derived, ScalarT>>::getMinorStrideAtCompile() noexcept {
        return Derived::getMinorStrideAtCompile();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isSparse() noexcept {
        return Derived::isSparse();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isStaticSymm() noexcept {
        return Derived::isStaticSymm();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isStaticHermite() noexcept {
        return Derived::isStaticHermite();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isStaticSquare() noexcept {
        return Derived::isStaticSquare();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isColMatrix() noexcept {
        return Derived::isColMatrix();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isRowMatrix() noexcept {
        return Derived::isRowMatrix();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isBothMajor() noexcept {
        return Derived::isBothMajor();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueMatrix<Derived, ScalarT>>::isFastAssign() noexcept {
        return Derived::isFastAssign();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval size_t device_obj<RValueMatrix<Derived, ScalarT>>::getRowAtCompile() noexcept {
        return Derived::getRowAtCompile();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval size_t device_obj<RValueMatrix<Derived, ScalarT>>::getColAtCompile() noexcept {
        return Derived::getColAtCompile();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval size_t device_obj<RValueMatrix<Derived, ScalarT>>::getSizeAtCompile() noexcept {
        return Derived::getSizeAtCompile();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval int device_obj<RValueMatrix<Derived, ScalarT>>::getMajor() noexcept {
        return Derived::getMajor();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ size_t device_obj<RValueMatrix<Derived, ScalarT>>::rowFromMajorMinor(size_t major, size_t minor) noexcept {
        return MatrixMajor::rowFromMajorMinor<device_obj<Derived>>(major, minor);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ size_t device_obj<RValueMatrix<Derived, ScalarT>>::colFromMajorMinor(size_t major, size_t minor) noexcept {
        return MatrixMajor::colFromMajorMinor<device_obj<Derived>>(major, minor);
    }
    // Redeclare to expose it to base classes
    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval void device_obj<RValueMatrix<Derived, ScalarT>>::static_assert_assign(const Scalar auto& source) noexcept {
        Derived::static_assert_assign(source);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval void device_obj<RValueMatrix<Derived, ScalarT>>::static_assert_assign(const Matrix auto& source) noexcept {
        static_assert(getSizeAtCompile() != Dynamic || DeviceObj<decltype(source)>, "[Error]: Host object cannot be assigned to dynamic device object");
        Derived::static_assert_assign(source);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueMatrix<Derived, ScalarT>>::checkBlock(
            const Matrix auto& m, size_t fromRow, size_t rowCount, size_t fromCol, size_t colCount) noexcept {
        RValueMatrix<Derived, ScalarT>::checkBlock(m, fromRow, rowCount, fromCol, colCount);
    }
}

#include "Trig/MatrixTrig.cuh"
#include "Inverse.cuh"
