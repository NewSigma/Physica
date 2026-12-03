/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Utils/Container/Array2D.h"
#include "Physica/Core/Utils/Unix/TempFile.h"
#include "Test.h"

using namespace Physica;

namespace {
    void hdf5() {
    #ifdef PHYSICA_HDF5
        using T = float64;
        Array2D<T> data(8, 5);
        for (size_t i = 0; i < data.getRow(); ++i)
            for (size_t j = 0; j < data.getCol(); ++j)
                data[i, j] = T(i * 10 + j);

        TempFile tmp("/tmp/tmpXXXXXX");
        {
            auto h5f = H5File::open(tmp.getName());
            data.write(h5f, "/set");
        }

        Array2D<T> buffer;
        {
            auto h5f = H5File::open(tmp.getName(), H5File::ReadOnly);
            buffer.read(h5f, "/set");
        }
        expect(buffer == data);
    #endif
    }
}

int main() {
    hdf5();
    return 0;
}
