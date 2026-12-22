/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Utils/PlainStruct.h"
#include "RVectorBlock.h"

namespace Physica {
    template<Vector V, size_t Length>
    class device_obj<RVectorBlock<V, Length>> : public device_obj<RValueVector<RVectorBlock<V, Length>>> {
        using host_obj = RVectorBlock<V, Length>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueVector<host_obj>>;
        using Ref = add_device_obj<V>::type;
    protected:
        using typename Base::T;
    private:
        Physica::PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> vec;
        size_t from;
        size_t to;
    public:
        __host__ __device__ device_obj(Ref vec_, size_t from_, size_t to_);
        __host__ __device__ device_obj(Ref vec_, size_t from_);
        device_obj(const This& block) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t index, instanceof_x<ThreadBlock> auto block) const;

        template<size_t Length_ = Dynamic>
        [[nodiscard]] __host__ __device__ auto head(this auto&&, size_t to = Length_) noexcept;
        template<size_t Length_ = Dynamic>
        [[nodiscard]] __host__ __device__ auto tail(this auto&&, size_t from) noexcept;
        template<size_t Length_ = Dynamic>
        [[nodiscard]] __host__ __device__ auto segment(this auto&&, size_t from, size_t to) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept;
    };

    template<Vector V, size_t Length>
    __host__ __device__ device_obj<RVectorBlock<V, Length>>::device_obj(
            Ref vec_, size_t from_, size_t to_) : vec(asStruct(vec_)), from(from_), to(to_) {
        assert(from_ < to);
        assert(to <= vec.getLength());
        assert(Length == Dynamic || Length == getLength());
    }

    template<Vector V, size_t Length>
    __host__ __device__ device_obj<RVectorBlock<V, Length>>::device_obj(Ref vec_, size_t from_) : device_obj(vec_, from_, vec_.getLength()) {}

    template<Vector V, size_t Length>
    __device__ auto device_obj<RVectorBlock<V, Length>>::calc(size_t index, instanceof_x<ThreadBlock> auto block) const -> T {
        return vec.getDerived().calc(index + from, block);
    }

    template<Vector V, size_t Length>
    template<size_t Length_>
    __host__ __device__ auto device_obj<RVectorBlock<V, Length>>::head(this auto&& self, size_t to) noexcept {
        return device_obj<RVectorBlock<V, Length_>>(self.vec.getDerived(), self.from, self.from + to);
    }

    template<Vector V, size_t Length>
    template<size_t Length_>
    __host__ __device__ auto device_obj<RVectorBlock<V, Length>>::tail(this auto&& self, size_t from) noexcept {
        return device_obj<RVectorBlock<V, Length_>>(self.vec.getDerived(), self.from + from, self.to);
    }

    template<Vector V, size_t Length>
    template<size_t Length_>
    __host__ __device__ auto device_obj<RVectorBlock<V, Length>>::segment(this auto&& self, size_t from, size_t to) noexcept {
        return device_obj<RVectorBlock<V, Length_>>(self.vec.getDerived(), self.from + from, self.from + to);
    }

    template<Vector V, size_t Length>
    __host__ __device__ constexpr size_t device_obj<RVectorBlock<V, Length>>::getLength() const noexcept {
        if constexpr (Length == Dynamic)
            return to - from;
        else
            return Length;
    }
}

namespace Physica {
    template<Vector V, size_t Length>
    class Traits<device_obj<RVectorBlock<V, Length>>> : public Traits<RVectorBlock<V, Length>> {};
}
