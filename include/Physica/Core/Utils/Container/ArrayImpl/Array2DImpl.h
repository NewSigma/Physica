/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <memory>
#include <type_traits>
#include "Physica/Core/IO/HDF5/HDF5.h"
#include "Physica/Core/Parallel/Algorithm/Sequential.h"
#include "Physica/Core/Utils/Builtin.h"
#include "../Array2D.h"

namespace Physica {
    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr Array2D<T, Major, Row, Col, Allocator>::Array2D(size_t order)
            : Array2D(order, order) {}

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr Array2D<T, Major, Row, Col, Allocator>::Array2D(size_t row, size_t col, auto&&... args)
            : arr(ckd_mul(row, col), std::forward<decltype(args)>(args)...), r(row) {
        if constexpr (Row != Dynamic)
            assert(Row == row);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr Array2D<T, Major, Row, Col, Allocator>::Array2D(std::initializer_list<T> list) : arr(list) {
        static_assert(Row != Dynamic || Col != Dynamic, "[Error]: Either row or col must be given at compile");
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr Array2D<T, Major, Row, Col, Allocator>::Array2D(std::initializer_list<ArrayType> list)
            : Array2D(isColMajor ? list.begin()->getLength() : list.size(), isColMajor ? list.size() : list.begin()->getLength()) {
        size_t i = 0;
        for (auto& subarr : list) {
            assert(subarr.getLength() == getMaxMinor());
            for (auto& elem : subarr) {
                arr[i] = elem;
                i += 1;
            }
        }
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr Array2D<T, Major, Row, Col, Allocator>::Array2D(ArrayType arr_, IndexType r_) noexcept : arr(std::move(arr_)), r(r_) {}

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr T& Array2D<T, Major, Row, Col, Allocator>::operator[](size_t row, size_t col) noexcept {
        assert(row < getRow() && col < getCol());
        return arr[toIndex1D(row, col)];
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr const T& Array2D<T, Major, Row, Col, Allocator>::operator[](size_t row, size_t col) const noexcept {
        return const_cast<This&>(*this).operator[](row, col);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    bool Array2D<T, Major, Row, Col, Allocator>::operator==(this const This& lhs, const This& rhs) {
        if constexpr (isDynamicArray)
            if (lhs.r != rhs.r)
                return false;
        return lhs.arr == rhs.arr;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::resize(size_t row, size_t col, auto&&... args) {
        assert((Row == row || Row == Dynamic) && "[Error]: Cannot resize a fixed array");
        assert((Col == col || Col == Dynamic) && "[Error]: Cannot resize a fixed array");
        arr.resize(ckd_mul(row, col), std::forward<decltype(args)>(args)...);
        r = row;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::resize(size_t order) {
        resize(order, order);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::reserve(size_t size) noexcept {
        arr.reserve(size);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    auto Array2D<T, Major, Row, Col, Allocator>::transpose() const noexcept {
        using RetTy = Array2D<T, TransOption, Col, Row, Allocator>;
        RetTy result{};
        result.arr = arr;
        result.r = r;
        return result;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    auto Array2D<T, Major, Row, Col, Allocator>::row(size_t r) const noexcept {
        static_assert(Major == MatrixMajor::Row, "[Error]: Not continuous this way");
        return std::span<T, Col == Dynamic ? std::dynamic_extent : Col>(data_ptr(r, 0), getCol());
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    auto Array2D<T, Major, Row, Col, Allocator>::col(size_t c) const noexcept {
        static_assert(Major == MatrixMajor::Col, "[Error]: Not continuous this way");
        return std::span<T, Row == Dynamic ? std::dynamic_extent : Row>(data_ptr(0, c), getRow());
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr void Array2D<T, Major, Row, Col, Allocator>::zeros() noexcept {
        asArray().zeros();
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::junk() noexcept {
        asArray().junk();
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr auto Array2D<T, Major, Row, Col, Allocator>::zeros(size_t row, size_t col) -> This {
        This result(row, col);
        result.zeros();
        return result;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    constexpr auto Array2D<T, Major, Row, Col, Allocator>::zeros(size_t order) -> This {
        return zeros(order, order);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    auto Array2D<T, Major, Row, Col, Allocator>::junk(size_t row, size_t col) -> This {
        This result(row, col);
        result.junk();
        return result;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    auto Array2D<T, Major, Row, Col, Allocator>::junk(size_t order) -> This {
        return junk(order, order);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::read(const T* __restrict p) noexcept {
        arr.read(p);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        arr.swap(obj.arr);
        std::swap(r, obj.r);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::swap_row(size_t r1, size_t r2) noexcept {
        assert(r1 < getRow() && r2 < getRow());
        assert(r1 != r2);
        if constexpr (isColMajor) {
            const size_t row = getRow();
            const size_t col = getCol();
            for (size_t i = 0, temp = 0; i < col; ++i, temp += row)
                arr[temp + r1].swap(arr[temp + r2]);
        }
        else {
            const size_t col = getCol();
            const size_t offset1 = r1 * col;
            const size_t offset2 = r2 * col;
            if constexpr (std::is_trivially_copyable_v<T>)
                memswap(arr.data() + offset1, arr.data() + offset2, col);
            else
                for (size_t i = 0; i < col; ++i)
                    arr[offset1 + i].swap(arr[offset2 + i]);
        }
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::swap_col(size_t c1, size_t c2) noexcept {
        assert(c1 < getCol() && c2 < getCol());
        assert(c1 != c2);
        if constexpr (isColMajor) {
            const size_t row = getRow();
            const size_t offset1 = c1 * row;
            const size_t offset2 = c2 * row;
            if constexpr (std::is_trivially_copyable_v<T>)
                memswap(arr.data() + offset1, arr.data() + offset2, row);
            else
                for (size_t i = 0; i < row; ++i)
                    arr[offset1 + i].swap(arr[offset2 + i]);
        }
        else {
            const size_t row = getRow();
            const size_t col = getCol();
            for (size_t i = 0, temp = 0; i < row; ++i, temp += col)
                arr[temp + c1].swap(arr[temp + c2]);
        }
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr auto* Array2D<T, Major, Row, Col, Allocator>::data(this auto&& self) noexcept {
        return self.arr.data();
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr auto* Array2D<T, Major, Row, Col, Allocator>::data_ptr(this auto&& self, size_t row, size_t col) noexcept {
        return self.data() + self.toIndex1D(row, col);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::getRow() const noexcept {
        if constexpr (Row == Dynamic) {
            if constexpr (Col == Dynamic)
                return r;
            else {
                const size_t size = getSize();
                assert(size % Col == 0);
                return size / Col;
            }
        }
        else
            return Row;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::getCol() const noexcept {
        if constexpr (Col == Dynamic) {
            const size_t size = getSize();
            if constexpr (Row == Dynamic) {
                assert(r == 0 || size % getRow() == 0);
                return r == 0 ? 0 : size / getRow();
            }
            else {
                assert(size % Row == 0);
                return size / Row;
            }
        }
        else
            return Col;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::getSize() const noexcept {
        return arr.getLength();
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::getOrder() const noexcept {
        assert(getRow() == getCol() && "[Error]: getOrder() assumes square array");
        if constexpr (Row != Dynamic)
            return Row;
        else
            return r;
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::getMaxMajor() const noexcept {
        return isColMajor ? getCol() : getRow();
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::getMaxMinor() const noexcept {
        return isColMajor ? getRow() : getCol();
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ bool Array2D<T, Major, Row, Col, Allocator>::empty() const noexcept {
        return arr.empty();
    }
    /**
     * Helper function that communicates with C libraries.
     */
    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    auto Array2D<T, Major, Row, Col, Allocator>::read(size_t row, size_t col, const T* __restrict p) noexcept -> This {
        This result{};
        std::construct_at(&result.arr, ArrayType::read(ckd_mul(row, col), p));
        result.r = row;
        return result;
    }

#ifdef PHYSICA_HDF5
    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::read(this auto& self, const auto& loc, const char* name) {
        if constexpr (std::is_trivially_copyable_v<T>) {
            const auto dataset = loc.template openDataSet<2>(name);
            const size_t maxMajor = dataset.getSize(0);
            const size_t maxMinor = dataset.getSize(1);
            if constexpr (isColMajor)
                self.resize(maxMinor, maxMajor);
            else
                self.resize(maxMajor, maxMinor);

            const auto space = H5DataSpace<2>({maxMajor, maxMinor});
            dataset.read(self.data(), space, space);
        }
        else {
            auto group = loc.openGroup(name);
            size_t row = 0;
            if constexpr (Row != Dynamic)
                row = Row;
            else
                group.readAttr("row", row);

            size_t col = 0;
            if constexpr (Col != Dynamic)
                col = Col;
            else {
                auto dataGroup = group.openGroup("data");
                const size_t size = dataGroup.getNumLinks();
                assert(row != 0 && size % row == 0);
                col = size / row;
            }

            self.resize(row, col, T{});
            self.asArray().read(group, "data");
        }
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    void Array2D<T, Major, Row, Col, Allocator>::write(this const auto& self, auto& loc, const char* name) {
        if constexpr (std::is_trivially_copyable_v<T>) {
            const size_t maxMajor = self.getMaxMajor();
            const size_t maxMinor = self.getMaxMinor();
            const auto space = H5DataSpace<2>({maxMajor, maxMinor});
            H5Dataset<2> dataset;
            if (loc.exists(name))
                dataset = loc.template openDataSet<2>(name);
            else
                dataset = loc.template createDataSet<2>(name, H5Type::get<T>(), space);
            dataset.write(self.data(), space, space);
        }
        else {
            auto group = loc.openGroup(name);
            if constexpr (Row == Dynamic)
                group.writeAttr("row", self.getRow());
            self.asArray().write(group, "data");
        }
    }
#endif

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    template<ExecutePolicy P>
    auto Array2D<T, Major, Row, Col, Allocator>::generate(std::invocable<size_t, size_t> auto fn, size_t row, size_t col) -> This {
        auto generator = [=](size_t index) {
            if constexpr (isColMajor)
                return fn(index % row, index / row);
            else
                return fn(index / col, index % col);
        };

        if constexpr (Row == Dynamic || Col == Dynamic)
            return This(ArrayType::template generate<P>(std::move(generator), ckd_mul(row, col)), row);
        else
            return This(ArrayType::template generate<P>(std::move(generator)), row);
    }

    template<class T, int Major, size_t Row, size_t Col, class Allocator>
    __host__ __device__ constexpr size_t Array2D<T, Major, Row, Col, Allocator>::toIndex1D(size_t row, size_t col) const noexcept {
        assert(row < getRow());
        assert(col < getCol());
        if constexpr (isColMajor)
            return getRow() * col + row;
        else
            return getCol() * row + col;
    }
}
