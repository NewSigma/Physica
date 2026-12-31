/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DiffVector.h" // IWYU pragma: export
#include "DenseMatrix.h"

namespace Physica {
    /**
     * Reference:
     * [1] Giles, M. An extended collection of matrix derivative results for forward and reverse mode algorithmic differentiation (2008); https://people.maths.ox.ac.uk/gilesm/files/NA-08-01.pdf.
     */
    template<Scalar T, DiffMode Mode, int Order, int Major, size_t Row, size_t Col>
    class DenseMatrix<Diff<T, Mode, Order>, Major, Row, Col>
            : public CompactMatrix<DenseMatrix<Diff<T, Mode, Order> , Major, Row, Col>>
            , public std::conditional<Mode == DiffMode::Forward, CRCoro<DenseMatrix<Diff<T, Mode, Order>, Major, Row, Col>>, Empty>::type {
        using This = DenseMatrix<Diff<T, Mode, Order>, Major, Row, Col>;
        using Base = CompactMatrix<This>;
        constexpr static bool IsStaticShape = Row != Dynamic && Col != Dynamic;
    public:
        using typename Base::ScalarType;
        using device_obj_type = device_obj<This>;
        using Base::isForwardDiff;
        using Base::isReverseDiff;
        template<Scalar U>
        using rebind_scalar = DenseMatrix<U, Major, Row, Col>;
    protected:
        using typename Base::Tv;
    private:
        using ValueMatrix = DenseMatrix<T, Major, Row, Col>;
        using VectorIniter = ValueMatrix::VectorIniter;
        using GradType = ScalarType::GradType;
        using GradMatrix = std::conditional<Order == 1, ValueMatrix, DenseMatrix<GradType, Major, Row, Col>>::type;

        ValueMatrix v;
        GradMatrix g;
    public:
        DenseMatrix() = default;
        explicit DenseMatrix(size_t order);
        DenseMatrix(size_t row, size_t col);
        DenseMatrix(size_t row, size_t col, T init);
        DenseMatrix(size_t row, size_t col, ScalarType init) requires(isForwardDiff());
        DenseMatrix(std::initializer_list<Tv> list);
        DenseMatrix(std::initializer_list<VectorIniter> list);
        DenseMatrix(ValueMatrix v_, GradMatrix g_);
        explicit(isReverseDiff()) DenseMatrix(const Vector auto& vec);
        explicit(isReverseDiff()) DenseMatrix(const Matrix auto& mat);
        DenseMatrix(const This&) = default;
        DenseMatrix(This&&) noexcept = default;
        ~DenseMatrix() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        using Base::operator=;
        using Base::operator[];
        /* Operations */
        using Base::resize;
        void resize(this auto&, size_t row, size_t col, auto&&... args);
        void reserve(this auto&, size_t size) noexcept;
        [[nodiscard]] auto toDevice() const;
        [[nodiscard]] auto toDeviceAsync() const;
        void toDevice(device_obj<This>& obj) const;
        void toDeviceAsync(device_obj<This>& obj) const;

        template<RNG R>
        void random_uniform(this auto&);
        template<RNG R>
        void random_normal(this auto&);
        template<RNG R>
        void random_any(this auto&, auto& distribution);

        void zero_grad(this auto&);
        void zeros(this auto&) noexcept;
        void junk(this auto&);
        void swap(This& __restrict obj) noexcept;
        void swap_row(this auto&, size_t r1, size_t r2) noexcept;
        void swap_col(this auto&, size_t c1, size_t c2) noexcept;
        /* Getters */
        [[nodiscard]] auto data_handle(this auto&&) noexcept;
        [[nodiscard]] constexpr size_t getCol() const noexcept { return v.getCol(); }
        [[nodiscard]] constexpr size_t getRow() const noexcept { return v.getRow(); }
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return v.getOrder(); }
        [[nodiscard]] bool empty() const noexcept { return v.empty(); }

        [[nodiscard]] auto&& values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto&& grads(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept { return Row; }
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept { return Col; }
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return Major; }
        [[nodiscard]] static This zeros(size_t order) { return zeros(order, order); }
        [[nodiscard]] static This zeros(size_t row, size_t col);
        [[nodiscard]] static This junk(size_t order) { return junk(order, order); }
        [[nodiscard]] static This junk(size_t row, size_t col);
        [[nodiscard]] static This identity(size_t order);
        template<RNG R>
        [[nodiscard]] static auto random_uniform(size_t row, size_t col);
        template<RNG R>
        [[nodiscard]] static auto random_normal(size_t row, size_t col);
        template<RNG R>
        [[nodiscard]] static auto random_any(size_t row, size_t col, auto& distribution);
    private:
        friend class device_obj<This>;
    };
}

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order, int Major, size_t Row, size_t Col>
    class Traits<DenseMatrix<Diff<T, Mode, Order>, Major, Row, Col>> : public Traits<DenseMatrix<T, Major, Row, Col>> {
    public:
        using ScalarType = Diff<T, Mode, Order>;
    };
}

#include "MatrixImpl/DiffDenseMatrixImpl.h"
