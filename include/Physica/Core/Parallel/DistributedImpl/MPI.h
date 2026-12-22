/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <concepts>
#include <cstdint>
#include <ranges>
#include <type_traits>
#include "Physica/Core/Macro.h"
#include "Physica/Core/Utils/PrimitiveType.h"
#include "Physica/Core/Parallel/MPI/Request.h"

namespace Physica::MPI {
    using comm_handle = Handle<HandleType::MPI_Comm>;
    using dtype_handle = Handle<HandleType::MPI_Dtype>;
    using op_handle = Handle<HandleType::MPI_Op>;
    using request_handle = Request::handle_t;
    enum class ReduceOp : int8_t {
        Sum,
        Prod,
        Max,
        Min,
        Land,
        Lor,
        BAnd,
        BOr,
        LXor,
        BXor,
    };

    PHYSICA_API extern const comm_handle World;

    [[nodiscard]] PHYSICA_API bool initialized() noexcept;
    [[nodiscard]] PHYSICA_API auto send(int to, const void* data, int count, dtype_handle dtype, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto recv(int from, void* data, int count, dtype_handle dtype, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto pass(int from, int to, void* data, int count, dtype_handle dtype, comm_handle comm) -> Request;
    PHYSICA_API void sendrecv(int send_to, int recv_from, void* data, int count, dtype_handle dtype, comm_handle comm);
    [[nodiscard]] PHYSICA_API auto bcast(int root, void* data, int count, dtype_handle dtype, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto reduce(int to, const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, ReduceOp op, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto allreduce(const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, ReduceOp op, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto gather(int to, const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto scatter(int from, const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, comm_handle comm) -> Request;
    [[nodiscard]] PHYSICA_API auto allgather(const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, comm_handle comm) -> Request;
    PHYSICA_API void wait(comm_handle comm);
    [[nodiscard]] PHYSICA_API dtype_handle dtype_primitive(PrimitiveType type) noexcept;

    template<class T>
    [[nodiscard]] auto dtype() noexcept -> dtype_handle {
        if constexpr (HasMPI()) {
            if constexpr (std::is_same_v<T, int8_t>)
                return dtype_primitive(PrimitiveType::Int8);
            else if constexpr (std::is_same_v<T, int16_t>)
                return dtype_primitive(PrimitiveType::Int16);
            else if constexpr (std::is_same_v<T, int32_t>)
                return dtype_primitive(PrimitiveType::Int32);
            else if constexpr (std::is_same_v<T, int64_t>)
                return dtype_primitive(PrimitiveType::Int64);
            else if constexpr (std::is_same_v<T, uint8_t>)
                return dtype_primitive(PrimitiveType::UInt8);
            else if constexpr (std::is_same_v<T, uint16_t>)
                return dtype_primitive(PrimitiveType::UInt16);
            else if constexpr (std::is_same_v<T, uint32_t>)
                return dtype_primitive(PrimitiveType::UInt32);
            else if constexpr (std::is_same_v<T, uint64_t>)
                return dtype_primitive(PrimitiveType::UInt64);
            else if constexpr (std::is_same_v<T, bool>)
                return dtype_primitive(PrimitiveType::Bool);
            else if constexpr (std::is_same_v<T, char>)
                return dtype_primitive(PrimitiveType::Char);
            else if constexpr (std::is_same_v<T, signed char>)
                return dtype_primitive(PrimitiveType::SignedChar);
            else if constexpr (std::is_same_v<T, unsigned char>)
                return dtype_primitive(PrimitiveType::UnsignedChar);
            else if constexpr (std::is_same_v<T, short>)
                return dtype_primitive(PrimitiveType::Short);
            else if constexpr (std::is_same_v<T, unsigned short>)
                return dtype_primitive(PrimitiveType::UnsignedShort);
            else if constexpr (std::is_same_v<T, int>)
                return dtype_primitive(PrimitiveType::Int);
            else if constexpr (std::is_same_v<T, unsigned int>)
                return dtype_primitive(PrimitiveType::UnsignedInt);
            else if constexpr (std::is_same_v<T, long>)
                return dtype_primitive(PrimitiveType::Long);
            else if constexpr (std::is_same_v<T, unsigned long>)
                return dtype_primitive(PrimitiveType::UnsignedLong);
            else if constexpr (std::is_same_v<T, long long>)
                return dtype_primitive(PrimitiveType::LongLong);
            else if constexpr (std::is_same_v<T, unsigned long long>)
                return dtype_primitive(PrimitiveType::UnsignedLongLong);
            else if constexpr (std::is_same_v<T, float>)
                return dtype_primitive(PrimitiveType::Float);
            else if constexpr (std::is_same_v<T, double>)
                return dtype_primitive(PrimitiveType::Double);
            else if constexpr (std::is_same_v<T, long double>)
                return dtype_primitive(PrimitiveType::LongDouble);
            else if constexpr (std::is_enum_v<T>)
                return dtype<std::underlying_type_t<T>>();
            else
                return T::dtype_mpi();
        }
        else
            return {};
    }

    [[nodiscard]] auto send(int to, const std::ranges::contiguous_range auto& buffer, comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(buffer)>;
        return send(to, std::ranges::data(buffer), std::ranges::size(buffer), dtype<T>(), comm);
    }

    [[nodiscard]] auto recv(int from, std::ranges::contiguous_range auto& buffer, comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(buffer)>;
        return recv(from, std::ranges::data(buffer), std::ranges::size(buffer), dtype<T>(), comm);
    }

    [[nodiscard]] auto pass(int from, int to, std::ranges::contiguous_range auto& buffer, comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(buffer)>;
        return pass(from, to, std::ranges::data(buffer), std::ranges::size(buffer), dtype<T>(), comm);
    }

    void sendrecv(int send_to, int recv_from, std::ranges::contiguous_range auto& buffer, comm_handle comm = World) {
        using T = std::ranges::range_value_t<decltype(buffer)>;
        sendrecv(send_to, recv_from, std::ranges::data(buffer), std::ranges::size(buffer), dtype<T>(), comm);
    }

    [[nodiscard]] auto bcast(int root, std::ranges::contiguous_range auto& buffer, comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(buffer)>;
        return bcast(root, std::ranges::data(buffer), std::ranges::size(buffer), dtype<T>(), comm);
    }

    [[nodiscard]] auto reduce(int to,
                              const std::ranges::contiguous_range auto& sendbuf,
                              std::ranges::contiguous_range auto& recvbuf,
                              ReduceOp op,
                              comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(sendbuf)>;
        using U = std::ranges::range_value_t<decltype(recvbuf)>;
        static_assert(std::same_as<T, U>, "[Error]: sendbuf and recvbuf must have the same value type");
        return reduce(to, std::ranges::data(sendbuf), std::ranges::data(recvbuf), std::ranges::size(sendbuf), dtype<T>(), op, comm);
    }

    [[nodiscard]] auto allreduce(const std::ranges::contiguous_range auto& sendbuf,
                                 std::ranges::contiguous_range auto& recvbuf,
                                 ReduceOp op,
                                 comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(sendbuf)>;
        using U = std::ranges::range_value_t<decltype(recvbuf)>;
        static_assert(std::same_as<T, U>, "[Error]: sendbuf and recvbuf must have the same value type");
        return allreduce(std::ranges::data(sendbuf), std::ranges::data(recvbuf), std::ranges::size(sendbuf), dtype<T>(), op, comm);
    }

    [[nodiscard]] auto gather(int to,
                              const std::ranges::contiguous_range auto& sendbuf,
                              std::ranges::contiguous_range auto& recvbuf,
                              comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(sendbuf)>;
        using U = std::ranges::range_value_t<decltype(recvbuf)>;
        static_assert(std::same_as<T, U>, "[Error]: sendbuf and recvbuf must have the same value type");
        return gather(to, std::ranges::data(sendbuf), std::ranges::data(recvbuf), std::ranges::size(sendbuf), dtype<T>(), comm);
    }

    [[nodiscard]] auto scatter(int from,
                               const std::ranges::contiguous_range auto& sendbuf,
                               std::ranges::contiguous_range auto& recvbuf,
                               comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(sendbuf)>;
        using U = std::ranges::range_value_t<decltype(recvbuf)>;
        static_assert(std::same_as<T, U>, "[Error]: sendbuf and recvbuf must have the same value type");
        return scatter(from, std::ranges::data(sendbuf), std::ranges::data(recvbuf), std::ranges::size(sendbuf), dtype<T>(), comm);
    }

    [[nodiscard]] auto allgather(const std::ranges::contiguous_range auto& sendbuf,
                                 std::ranges::contiguous_range auto& recvbuf,
                                 comm_handle comm = World) -> Request {
        using T = std::ranges::range_value_t<decltype(sendbuf)>;
        using U = std::ranges::range_value_t<decltype(recvbuf)>;
        static_assert(std::same_as<T, U>, "[Error]: sendbuf and recvbuf must have the same value type");
        return allgather(std::ranges::data(sendbuf), std::ranges::data(recvbuf), std::ranges::size(sendbuf), dtype<T>(), comm);
    }
}
