/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cassert>
#include <stdexcept>
#include "Physica/Core/Parallel/DistributedImpl/MPI.h"
#include "Physica/Core/Exception/MPI.h"
#include "Physica/Core/Utils/Builtin.h"
#include "MPI.h"
#include <mpi.h>

using namespace Physica;

namespace {
    constinit bool owner = false;

    constexpr void checkPID([[maybe_unused]] int pid) noexcept {
        assert(0 <= pid && pid < Physica::MPI::getNumRank());
    }

    constexpr void checkPID(int pid, auto... pids) {
        checkPID(pid);
        checkPID(pids...);
    }

    [[nodiscard]] constexpr Physica::MPI::op_handle toOpHandle(Physica::MPI::ReduceOp op) noexcept {
        switch (op) {
        case Physica::MPI::ReduceOp::Sum:
            return Physica::MPI::op_handle(MPI_SUM);
        case Physica::MPI::ReduceOp::Prod:
            return Physica::MPI::op_handle(MPI_PROD);
        case Physica::MPI::ReduceOp::Max:
            return Physica::MPI::op_handle(MPI_MAX);
        case Physica::MPI::ReduceOp::Min:
            return Physica::MPI::op_handle(MPI_MIN);
        case Physica::MPI::ReduceOp::Land:
            return Physica::MPI::op_handle(MPI_LAND);
        case Physica::MPI::ReduceOp::Lor:
            return Physica::MPI::op_handle(MPI_LOR);
        case Physica::MPI::ReduceOp::BAnd:
            return Physica::MPI::op_handle(MPI_BAND);
        case Physica::MPI::ReduceOp::BOr:
            return Physica::MPI::op_handle(MPI_BOR);
        case Physica::MPI::ReduceOp::LXor:
            return Physica::MPI::op_handle(MPI_LXOR);
        case Physica::MPI::ReduceOp::BXor:
            return Physica::MPI::op_handle(MPI_BXOR);
        default:
            unreachable();
        }
    }
}

namespace Physica::MPI {
    const comm_handle World = comm_handle(MPI_COMM_WORLD);

    void init() {
        int provided = -1;
        if (!initialized()) {
            check_mpi(MPI_Init_thread(nullptr, nullptr, MPI_THREAD_MULTIPLE, &provided));
            owner = true;
        }
        check_mpi(MPI_Query_thread(&provided));
        if (provided < MPI_THREAD_MULTIPLE)
            throw std::runtime_error("[Error]: Physica requires MPI_THREAD_MULTIPLE");
        check_mpi(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN));
    }

    void finalize() noexcept {
        if (owner) {
            int finalized = 0;
            MPI_Finalized(&finalized);
            if (!finalized) {
                MPI_Finalize();
            }
        }
    }

    bool initialized() noexcept {
        int result = 0;
        MPI_Initialized(&result);
        return result != 0;
    }

    int getNumRank() noexcept {
        int result{};
        MPI_Comm_size(MPI_COMM_WORLD, &result);
        return result;
    }

    int getRank() noexcept {
        int result{};
        MPI_Comm_rank(MPI_COMM_WORLD, &result);
        return result;
    }

    auto send(int to, const void* data, int count, dtype_handle dtype, comm_handle comm) -> Request {
        checkPID(to);
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Isend(data, count, MPI_Datatype(dtype), to, 0, MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto recv(int from, void* data, int count, dtype_handle dtype, comm_handle comm) -> Request {
        checkPID(from);
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Irecv(data, count, MPI_Datatype(dtype), from, MPI_ANY_TAG, MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto pass(int from, int to, void* data, int count, dtype_handle dtype, comm_handle comm) -> Request {
        assert(from != to);
        const int rank = getRank();
        if (rank == from)
            return send(to, data, count, dtype, comm);
        if (rank == to)
            return recv(from, data, count, dtype, comm);
        return {};
    }

    void sendrecv(int send_to, int recv_from, void* data, int count, dtype_handle dtype, comm_handle comm) {
        checkPID(send_to, recv_from);
        MPI_Status status;
        check_mpi(MPI_Sendrecv_replace(data, count, MPI_Datatype(dtype), send_to, 0, recv_from, MPI_ANY_TAG, MPI_Comm(comm), IsDebug() ? &status : MPI_STATUS_IGNORE));
        if constexpr (IsDebug()) {
            int recv_count{};
            MPI_Get_count(&status, MPI_Datatype(dtype), &recv_count);
            assert(recv_count == count && "[Error]: Recv length do not match");
        }
    }

    auto bcast(int root, void* data, int count, dtype_handle dtype, comm_handle comm) -> Request {
        checkPID(root);
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Ibcast(data, count, MPI_Datatype(dtype), root, MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto reduce(int to,
                const void* sendbuf,
                void* recvbuf,
                int count,
                dtype_handle dtype,
                ReduceOp op,
                comm_handle comm) -> Request {
        checkPID(to);
        if (getRank() == to && sendbuf == recvbuf)
            sendbuf = MPI_IN_PLACE;
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Ireduce(sendbuf, recvbuf, count, MPI_Datatype(dtype), MPI_Op(toOpHandle(op)), to, MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto allreduce(const void* sendbuf,
                   void* recvbuf,
                   int count,
                   dtype_handle dtype,
                   ReduceOp op,
                   comm_handle comm) -> Request {
        if (sendbuf == recvbuf)
            sendbuf = MPI_IN_PLACE;
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Iallreduce(sendbuf, recvbuf, count, MPI_Datatype(dtype), MPI_Op(toOpHandle(op)), MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto gather(int to, const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, comm_handle comm) -> Request {
        checkPID(to);
        const int rank = getRank();
        const int numRank = getNumRank();
        if (rank == to) {
            assert(count % numRank == 0);
            count /= numRank;
        }
        if (rank == to && sendbuf == recvbuf)
            sendbuf = MPI_IN_PLACE;
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Igather(sendbuf, count, MPI_Datatype(dtype), recvbuf, count, MPI_Datatype(dtype), to, MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto scatter(int from, const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, comm_handle comm) -> Request {
        checkPID(from);
        const int rank = getRank();
        const int numRank = getNumRank();
        if (rank == from) {
            assert(count % numRank == 0);
            count /= numRank;
        }
        if (rank == from && sendbuf == recvbuf)
            recvbuf = MPI_IN_PLACE;
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Iscatter(sendbuf, count, MPI_Datatype(dtype), recvbuf, count, MPI_Datatype(dtype), from, MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    auto allgather(const void* sendbuf, void* recvbuf, int count, dtype_handle dtype, comm_handle comm) -> Request {
        const int numRank = getNumRank();
        assert(count % numRank == 0);
        count /= numRank;
        if (sendbuf == recvbuf)
            sendbuf = MPI_IN_PLACE;
        MPI_Request h = MPI_REQUEST_NULL;
        check_mpi(MPI_Iallgather(sendbuf, count, MPI_Datatype(dtype), recvbuf, count, MPI_Datatype(dtype), MPI_Comm(comm), &h));
        return Request::handle_t(h);
    }

    void wait(comm_handle comm) {
        check_mpi(MPI_Barrier(MPI_Comm(comm)));
    }

    auto dtype_primitive(PrimitiveType type) noexcept -> dtype_handle {
        switch (type) {
        case PrimitiveType::Int8:
            return dtype_handle(MPI_INT8_T);
        case PrimitiveType::Int16:
            return dtype_handle(MPI_INT16_T);
        case PrimitiveType::Int32:
            return dtype_handle(MPI_INT32_T);
        case PrimitiveType::Int64:
            return dtype_handle(MPI_INT64_T);
        case PrimitiveType::UInt8:
            return dtype_handle(MPI_UINT8_T);
        case PrimitiveType::UInt16:
            return dtype_handle(MPI_UINT16_T);
        case PrimitiveType::UInt32:
            return dtype_handle(MPI_UINT32_T);
        case PrimitiveType::UInt64:
            return dtype_handle(MPI_UINT64_T);
        case PrimitiveType::Bool:
            return dtype_handle(MPI_C_BOOL);
        case PrimitiveType::Char:
            return dtype_handle(MPI_CHAR);
        case PrimitiveType::SignedChar:
            return dtype_handle(MPI_SIGNED_CHAR);
        case PrimitiveType::UnsignedChar:
            return dtype_handle(MPI_UNSIGNED_CHAR);
        case PrimitiveType::Short:
            return dtype_handle(MPI_SHORT);
        case PrimitiveType::UnsignedShort:
            return dtype_handle(MPI_UNSIGNED_SHORT);
        case PrimitiveType::Int:
            return dtype_handle(MPI_INT);
        case PrimitiveType::UnsignedInt:
            return dtype_handle(MPI_UNSIGNED);
        case PrimitiveType::Long:
            return dtype_handle(MPI_LONG);
        case PrimitiveType::UnsignedLong:
            return dtype_handle(MPI_UNSIGNED_LONG);
        case PrimitiveType::LongLong:
            return dtype_handle(MPI_LONG_LONG);
        case PrimitiveType::UnsignedLongLong:
            return dtype_handle(MPI_UNSIGNED_LONG_LONG);
        case PrimitiveType::Float:
            return dtype_handle(MPI_FLOAT);
        case PrimitiveType::Double:
            return dtype_handle(MPI_DOUBLE);
        case PrimitiveType::LongDouble:
            return dtype_handle(MPI_LONG_DOUBLE);
        default:
            unreachable();
        }
    }
}
