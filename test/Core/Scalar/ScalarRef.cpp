/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Scalar/Diff.h"
#include "Physica/Core/Scalar/Complex.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DiffVector.h"
#include "Test.h"

using namespace Physica;

namespace {
    template<Scalar T, DiffMode Mode>
    void literal() {
        using dfloat = Diff<T, Mode>;
        VectorND<dfloat> v(1);

        v[0].grad() = T(3);
        *v.begin() = 1;
        expect(v[0].value() == T(1));
        expect(v[0].grad() == T(0));

        v[0].grad() = T(3);
        *v.begin() = 2.5;
        expect(v[0].value() == T(2.5));
        expect(v[0].grad() == T(0));
    }

    void format() {
        using dfloat = Diff<float64, DiffMode::Reverse>;
        VectorND<dfloat> v(1);
        *v.begin() = 1;
        expect(std::format("{}", *v.begin()) == "1");
        *v.begin() = 2.5;
        expect(std::format("{}", *v.begin()) == "2.5");
    }
}

static_assert(std::formattable<ScalarRef<Diff<float64, DiffMode::Reverse>>, char>);

int main() {
    literal<float32, DiffMode::Forward>();
    literal<float32, DiffMode::Reverse>();
    literal<float64, DiffMode::Forward>();
    literal<float64, DiffMode::Reverse>();
    literal<cfloat64, DiffMode::Forward>();
    literal<cfloat64, DiffMode::Reverse>();
    format();
    return 0;
}
