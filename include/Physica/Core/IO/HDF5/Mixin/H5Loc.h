/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cassert>
#include <hdf5.h>
#include "Physica/Core/Exception/IOException.h"
#include "H5ID.h"
#include "Attributable.h"

namespace Physica {
    template<size_t Dim> class H5DataSpace;
    template<size_t Dim> class H5Dataset;
    class H5Group;

    class PHYSICA_API H5Loc : public H5ID, public Attributable {
        using This = H5Loc;
    public:
        H5Loc() = default;
        explicit H5Loc(H5ID id_) noexcept;
        H5Loc(const This&) = default;
        H5Loc(This&&) noexcept = default;
        ~H5Loc() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        template<size_t Dim>
        [[nodiscard]] H5Dataset<Dim> createDataSet(const char* name, const H5Type& dtype, const H5DataSpace<Dim>& data_space) const;

        template<size_t Dim>
        [[nodiscard]] H5Dataset<Dim> openDataSet(const char* name);
        template<size_t Dim>
        [[nodiscard]] const H5Dataset<Dim> openDataSet(const char* name) const;

        [[nodiscard]] H5Group openGroup(const char* name);
        [[nodiscard]] H5Group openGroup(const char* name) const;
        /* Getters */
        [[nodiscard]] bool exists(const char* name) const;
        [[nodiscard]] size_t getNumLinks() const;
    };

    template<size_t Dim>
    H5Dataset<Dim> H5Loc::createDataSet(const char* name, const H5Type& dtype, const H5DataSpace<Dim>& data_space) const {
        checkWrite();
        return H5Dataset<Dim>(H5ID(H5Dcreate2(getHID(), name, dtype.getHID(), data_space.getHID(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)));
    }

    template<size_t Dim>
    H5Dataset<Dim> H5Loc::openDataSet(const char* name) {
        if (!exists(name))
            throw IOException("[Error]: Dataset not found");
        H5ID id(H5Dopen2(getHID(), name, H5P_DEFAULT));
        if (!id.isValid())
            throw IOException("[Error]: Dataset not found");
        return H5Dataset<Dim>(std::move(id));
    }

    template<size_t Dim>
    const H5Dataset<Dim> H5Loc::openDataSet(const char* name) const {
        if (!exists(name))
            throw IOException("[Error]: Dataset not found");
        H5ID id(H5Dopen2(getHID(), name, H5P_DEFAULT));
        if (!id.isValid())
            throw IOException("[Error]: Dataset not found");
        return H5Dataset<Dim>(std::move(id));
    }
}
