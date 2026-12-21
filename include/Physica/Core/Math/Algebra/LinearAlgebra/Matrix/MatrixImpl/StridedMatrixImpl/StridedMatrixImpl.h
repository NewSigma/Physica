/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <type_traits>
#include "Physica/Core/Utils/Builtin.h"
#include "Physica/Core/Utils/Memory.h"
#include "../StridedMatrix.h"

namespace Physica {
    template<class Derived>
    void StridedMatrix<Derived>::operator*=(const Matrix auto& m) {
        if constexpr (instanceof<decltype(m), PermMatrix>)
            (Base::getDerived() * m).assign_inplace();
        else
            Base::operator*=(m);
    }

    template<class Derived>
    constexpr StridedMatrix<Derived>::StridedMatrix() {
        static_assert(Derived::isRowMatrix() || Derived::isColMatrix(), "[Error]: StridedMatrix requires a known major");
    }

    template<class Derived>
    bool StridedMatrix<Derived>::operator==(this const auto& self, const Matrix auto& other) noexcept {
        if constexpr (isMinorCompact<decltype(self), decltype(other)>()) {
            if (self.getRow() != other.getRow())
                return false;
            if (self.getCol() != other.getCol())
                return false;
            const size_t maxMajor = self.getMaxMajor();
            for (size_t major = 0; major < maxMajor; ++major) {
                if constexpr (self.isRowMatrix()) {
                    if (self.row(major) != other.row(major))
                        return false;
                }
                else {
                    if (self.col(major) != other.col(major))
                        return false;
                }
            }
            return true;
        }
        else
            return self.LValueMatrix<Derived>::operator==(other);
    }

    template<class Derived>
    template<ExecutePolicy P>
    void StridedMatrix<Derived>::assign(Matrix auto&& target) const noexcept {
        if constexpr (isMinorCompact<Derived, std::remove_cvref_t<decltype(target)>>()) {
            static_assert(!(Derived::isCompact() && target.isCompact()), "compact-compact assign should be handled by CompactMatrix::assign");
            const auto& source = Base::getDerived();
            target.assert_assign(source);
            if constexpr (P == Sequential) {
                const size_t length = target.getMaxMinor();
                assert(source.getMajorStride() >= length && target.getMajorStride() >= length && "[Error]: Rows must not overlap");
                memcpy2D(target.data_handle(), target.getMajorStride() * sizeof(T),
                         source.data_handle(), source.getMajorStride() * sizeof(T),
                         length * sizeof(T), target.getMaxMajor());
            }
            else {
                const size_t maxMajor = target.getMaxMajor();
                for (size_t major = 0; major < maxMajor; ++major) {
                    if constexpr (MatrixMajor::isRowMatrix<Derived>())
                        source.row(major).template assign<P>(target.row(major));
                    else
                        source.col(major).template assign<P>(target.col(major));
                }
            }
        }
        else
            Base::template assign<P>(target);
    }

    template<class Derived>
    constexpr auto StridedMatrix<Derived>::data_ptr(this auto&& self, size_t row, size_t col) noexcept {
        assert(row < self.getRow());
        assert(col < self.getCol());
        return self.data_handle() + row * self.getRowStride() + col * self.getColStride();
    }

    template<class Derived>
    constexpr auto StridedMatrix<Derived>::row(this auto&& self, size_t r) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, 1, Derived::getColAtCompile()>(std::forward<Self>(self), r, 1, 0, self.getCol());
    }

    template<class Derived>
    constexpr auto StridedMatrix<Derived>::col(this auto&& self, size_t c) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Derived::getRowAtCompile(), 1>(std::forward<Self>(self), 0, self.getRow(), c, 1);
    }

    template<class Derived>
    template<size_t Row>
    auto StridedMatrix<Derived>::rows(this auto&& self, size_t fromRow, size_t rowCount) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Derived::getColAtCompile()>(std::forward<Self>(self), fromRow, rowCount, 0, self.getCol());
    }

    template<class Derived>
    template<size_t Row>
    auto StridedMatrix<Derived>::topRows(this auto&& self, size_t to) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Derived::getColAtCompile()>(std::forward<Self>(self), 0, to, 0, self.getCol());
    }

    template<class Derived>
    template<size_t Row>
    auto StridedMatrix<Derived>::bottomRows(this auto&& self, size_t from) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Derived::getColAtCompile()>(std::forward<Self>(self), from, self.getRow() - from, 0, self.getCol());
    }

    template<class Derived>
    template<size_t Col>
    auto StridedMatrix<Derived>::cols(this auto&& self, size_t fromCol, size_t colCount) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Derived::getRowAtCompile(), Col>(std::forward<Self>(self), 0, self.getRow(), fromCol, colCount);
    }

    template<class Derived>
    template<size_t Col>
    auto StridedMatrix<Derived>::leftCols(this auto&& self, size_t to) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Derived::getRowAtCompile(), Col>(std::forward<Self>(self), 0, self.getRow(), 0, to);
    }

    template<class Derived>
    template<size_t Col>
    auto StridedMatrix<Derived>::rightCols(this auto&& self, size_t from) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Derived::getRowAtCompile(), Col>(std::forward<Self>(self), 0, self.getRow(), from, self.getCol() - from);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::topLeftCorner(this auto&& self, size_t toRow, size_t toCol) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), 0, toRow, 0, toCol);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::topLeftCorner(this auto&& self, size_t to) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), 0, to, 0, to);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::topRightCorner(this auto&& self, size_t toRow, size_t fromCol) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), 0, toRow, fromCol, self.getRow() - fromCol);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::bottomLeftCorner(this auto&& self, size_t fromRow, size_t toCol) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), fromRow, self.getRow() - fromRow, 0, toCol);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::bottomRightCorner(this auto&& self, size_t fromRow, size_t fromCol) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), fromRow, self.getRow() - fromRow, fromCol, self.getCol() - fromCol);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::bottomRightCorner(this auto&& self, size_t from) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), from, self.getRow() - from, from, self.getCol() - from);
    }

    template<class Derived>
    template<size_t Row, size_t Col>
    auto StridedMatrix<Derived>::block(this auto&& self, size_t fromRow, size_t rowCount, size_t fromCol, size_t colCount) noexcept {
        using Self = decltype(self);
        return StridedMatrixBlock<Self, Row, Col>(std::forward<Self>(self), fromRow, rowCount, fromCol, colCount);
    }

    template<class Derived>
    void StridedMatrix<Derived>::zeros() noexcept {
        if constexpr (isMinorCompact<Derived, Derived>()) {
            auto& self = Base::getDerived();
            const size_t length = self.getMaxMinor();
            assert(self.getMajorStride() >= length && "[Error]: Rows must not overlap");
            memset2D(self.data_handle(), self.getMajorStride() * sizeof(T), 0, length * sizeof(T), self.getMaxMajor());
        }
        else
            Base::zeros();
    }

    template<class Derived>
    void StridedMatrix<Derived>::swap_row(size_t r1, size_t r2) noexcept {
        auto& self = Base::getDerived();
        assert(r1 < self.getRow() && r2 < self.getRow());
        assert(r1 != r2);
        const size_t col = self.getCol();
        if (self.getColStride() == 1) {
            if constexpr (!Derived::isDiffable() && std::is_trivially_copyable_v<T>) {
                assert(self.getRowStride() >= col && "[Error]: Rows must not overlap");
                auto* data = self.data_handle();
                memswap(data + r1 * self.getRowStride(), data + r2 * self.getRowStride(), col);
            }
            else {
                for (size_t c = 0; c < col; ++c)
                    self[r1, c].swap(self[r2, c]);
            }
        }
        else {
            for (size_t c = 0; c < col; ++c)
                self[r1, c].swap(self[r2, c]);
        }
    }

    template<class Derived>
    void StridedMatrix<Derived>::swap_col(size_t c1, size_t c2) noexcept {
        auto& self = Base::getDerived();
        assert(c1 < self.getCol() && c2 < self.getCol());
        assert(c1 != c2);
        const size_t row = self.getRow();
        if (self.getRowStride() == 1) {
            if constexpr (!Derived::isDiffable() && std::is_trivially_copyable_v<T>) {
                assert(self.getColStride() >= row && "[Error]: Columns must not overlap");
                auto* data = self.data_handle();
                memswap(data + c1 * self.getColStride(), data + c2 * self.getColStride(), row);
            }
            else {
                for (size_t r = 0; r < row; ++r)
                    self[r, c1].swap(self[r, c2]);
            }
        }
        else {
            for (size_t r = 0; r < row; ++r)
                self[r, c1].swap(self[r, c2]);
        }
    }

    template<class Derived>
    constexpr size_t StridedMatrix<Derived>::getRowStride() const noexcept {
        if constexpr (Derived::getRowStrideAtCompile() != Dynamic)
            return Derived::getRowStrideAtCompile();
        else
            return Base::getDerived().getRowStride();
    }

    template<class Derived>
    constexpr size_t StridedMatrix<Derived>::getColStride() const noexcept {
        if constexpr (Derived::getColStrideAtCompile() != Dynamic)
            return Derived::getColStrideAtCompile();
        else
            return Base::getDerived().getColStride();
    }

    template<class Derived>
    constexpr size_t StridedMatrix<Derived>::getMajorStride() const noexcept {
        if constexpr (Derived::isRowMatrix())
            return getRowStride();
        else
            return getColStride();
    }

    template<class Derived>
    constexpr size_t StridedMatrix<Derived>::getMinorStride() const noexcept {
        if constexpr (Derived::isRowMatrix())
            return getColStride();
        else
            return getRowStride();
    }

    template<class Derived>
    auto StridedMatrix<Derived>::data_handle() noexcept {
        return Base::getDerived().data_handle();
    }

    template<class Derived>
    auto StridedMatrix<Derived>::data_handle() const noexcept {
        return Base::getDerived().data_handle();
    }

    template<class Derived>
    __host__ __device__ consteval size_t StridedMatrix<Derived>::getMajorStrideAtCompile() noexcept {
        return Derived::isRowMatrix() ? Derived::getRowStrideAtCompile() : Derived::getColStrideAtCompile();
    }

    template<class Derived>
    __host__ __device__ consteval size_t StridedMatrix<Derived>::getMinorStrideAtCompile() noexcept {
        return Derived::isRowMatrix() ? Derived::getColStrideAtCompile() : Derived::getRowStrideAtCompile();
    }

    template<class Derived>
    template<class M1, class M2>
    consteval bool StridedMatrix<Derived>::isMinorCompact() noexcept {
        using U1 = std::remove_cvref_t<M1>;
        using U2 = std::remove_cvref_t<M2>;
        using T1 = U1::ScalarType;
        using T2 = U2::ScalarType;
        if constexpr (U1::isStrided() && U2::isStrided()) {
            return U1::getMinorStrideAtCompile() == 1 && U2::getMinorStrideAtCompile() == 1
                && MatrixMajor::isSameMajor<M1, M2>()
                && !U1::isBothMajor() && !U2::isBothMajor()
                && !U1::isDiffable() && !U2::isDiffable()
                && std::same_as<T1, T2>
                && std::is_trivially_copyable_v<T1>;
        }
        else
            return false;
    }
}
