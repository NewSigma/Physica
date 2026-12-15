/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../LValueVector.cuh"

namespace Physica {
    template<Vector V, size_t Length>
    class device_obj<LVectorBlock<V, Length>> : public device_obj<LValueVector<LVectorBlock<V, Length>>> {
        using host_obj = LVectorBlock<V, Length>;
        using This = device_obj<host_obj>;
        using Base = device_obj<LValueVector<host_obj>>;
        using Ref = add_device_obj<V>::type;
    private:
        Physica::PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> vec;
        size_t from;
        size_t to;
    public:
        __host__ __device__ device_obj(Ref vec_, size_t from, size_t to);
        __host__ __device__ device_obj(Ref vec_, size_t from);
        device_obj(const This& block) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        using Base::operator=;
        This& operator=(const This& v);
        This& operator=(This&& v) noexcept;
        /* Operations */
        template<size_t Length_ = Dynamic>
        [[nodiscard]] __host__ __device__ auto head(this auto&&, size_t to = Length_) noexcept;
        template<size_t Length_ = Dynamic>
        [[nodiscard]] __host__ __device__ auto tail(this auto&&, size_t from) noexcept;
        template<size_t Length_ = Dynamic>
        [[nodiscard]] __host__ __device__ auto segment(this auto&&, size_t from, size_t to) noexcept;

        using Base::resize;
        __host__ __device__ void resize([[maybe_unused]] size_t length) { assert(length == getLength()); }
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept;
        [[nodiscard]] __host__ __device__ auto data_ptr(this auto&& self, size_t index) noexcept;
    };

    template<Vector V, size_t Length>
    __host__ __device__ device_obj<LVectorBlock<V, Length>>::device_obj(
            Ref vec_, size_t from, size_t to) : vec(asStruct(vec_)), from(from), to(to) {
        assert(from < to);
        assert(to <= vec.getLength());
        assert(Length == Dynamic || Length == getLength());
    }

    template<Vector V, size_t Length>
    __host__ __device__ device_obj<LVectorBlock<V, Length>>::device_obj(
            Ref vec_, size_t from) : device_obj(vec_, from, vec_.getLength()) {}

    template<Vector V, size_t Length>
    auto device_obj<LVectorBlock<V, Length>>::operator=(const This& v) -> This& {
        Base::operator=(static_cast<const RValueVector<This>&>(v));
        return *this;
    }

    template<Vector V, size_t Length>
    auto device_obj<LVectorBlock<V, Length>>::operator=(This&& v) noexcept -> This& {
        Base::operator=(static_cast<const RValueVector<This>&>(v));
        return *this;
    }

    template<Vector V, size_t Length>
    template<size_t Length_>
    __host__ __device__ auto device_obj<LVectorBlock<V, Length>>::head(this auto&& self, size_t to) noexcept {
        return device_obj<LVectorBlock<V, Length_>>(self.vec.getDerived(), self.from, self.from + to);
    }

    template<Vector V, size_t Length>
    template<size_t Length_>
    __host__ __device__ auto device_obj<LVectorBlock<V, Length>>::tail(this auto&& self, size_t from) noexcept {
        return device_obj<LVectorBlock<V, Length_>>(self.vec.getDerived(), self.from + from, self.to);
    }

    template<Vector V, size_t Length>
    template<size_t Length_>
    __host__ __device__ auto device_obj<LVectorBlock<V, Length>>::segment(this auto&& self, size_t from, size_t to) noexcept {
        return device_obj<LVectorBlock<V, Length_>>(self.vec.getDerived(), self.from + from, self.from + to);
    }

    template<Vector V, size_t Length>
    __host__ __device__ constexpr size_t device_obj<LVectorBlock<V, Length>>::getLength() const noexcept {
        if constexpr (Length == Dynamic)
            return to - from;
        else
            return Length;
    }

    template<Vector V, size_t Length>
    __host__ __device__ auto device_obj<LVectorBlock<V, Length>>::data_ptr(this auto&& self, size_t index) noexcept {
        assert((self.from + index) < self.to);
        return self.vec.getDerived().data_ptr(self.from + index);
    }
}

namespace Physica {
    template<Vector V, size_t Length>
    class Traits<device_obj<LVectorBlock<V, Length>>> : public Traits<LVectorBlock<V, Length>> {
        static_assert(!DeviceObj<V>);
    };
}
