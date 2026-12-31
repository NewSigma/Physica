/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <print>
#include <string>

#include "Physica/Core/Physics/SolidState/VASP/Poscar.h"
#include "Physica/Core/Physics/SolidState/QE/PWscfOut.h"
#include "Physica/Core/Parallel/Future/ProcessFuture.h"
#include "Physica/Core/Physics/MD/MDCell.h"
#include "Physica/Core/Utils/Unix/TempFile.h"

namespace Physica {
    namespace Internal {
        [[nodiscard]] PHYSICA_API ProcessFuture runQE(const std::string& pathToPW, unsigned int numMPIProcess, const char* inputPath, const char* outputPath);
    }

    template<Scalar T>
    class QEModel {
        using This = QEModel<T>;
        using MDCellType = MDCell<T>;
        using ElementTypeArray = Poscar<T>::ElementTypeArray;

        std::string pathToPW;
        Array<char> input;
        ElementTypeArray elementTypes;
        unsigned int numMPIProcess;
    public:
        QEModel(const char* pathToPW_, const char* pathToInput, ElementTypeArray elementTypes_, unsigned int numMPIProcess_);
        QEModel(const This&) = default;
        QEModel(This&&) noexcept = default;
        ~QEModel() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        template<ExecutePolicy P>
        [[nodiscard]] VectorND<T> force(const MDCellType& cell) const;
        template<ExecutePolicy P>
        void forceAsync(const MDCellType& cell, Vector auto& result) const noexcept;
        template<ExecutePolicy P>
        [[nodiscard]] VectorND<T> force_short(const MDCellType& cell) const { return force<P>(cell); }
        template<ExecutePolicy P>
        [[nodiscard]] VectorND<T> force_long(const MDCellType& cell) const { return VectorND<T>(cell.getDOF(), 0); }
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] size_t getNumParticle() const noexcept { return elementTypes.getLength(); }
        [[nodiscard]] unsigned int getNumMPIProcess() const noexcept { return numMPIProcess; }
        /* Static members */
        [[nodiscard]] consteval static bool isPeriodBoundary() noexcept { return true; }
    };

    template<Scalar T>
    QEModel<T>::QEModel(const char* pathToPW_, const char* pathToInput, ElementTypeArray elementTypes_, unsigned int numMPIProcess_)
            : pathToPW(pathToPW_)
            , elementTypes(std::move(elementTypes_))
            , numMPIProcess(numMPIProcess_) {
        std::ifstream fin(pathToInput);
        if (!fin)
            throw IOException("[Error]: No QE input file found");
        fin.seekg(0, std::ios::end);
        const std::streamsize size = fin.tellg();
        fin.seekg(0, std::ios::beg);
        input.resize(size + 1);
        fin.read(input.data(), size);
        input[size] = '\0';
    }

    template<Scalar T>
    template<ExecutePolicy P>
    VectorND<T> QEModel<T>::force(const MDCellType& cell) const {
        VectorND<T> result(cell.getNumParticle());
        forceAsync<P>(cell, result);
        return result;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void QEModel<T>::forceAsync(const MDCellType& cell, Vector auto& result) const noexcept {
        assert(cell.getNumParticle() == getNumParticle());
        try {
            auto inputTmp = TempFile("/tmp/tmpXXXXXX");
            /* Make input */ {
                std::ofstream os(inputTmp.getName());
                os << input.data() << '\n';
                os << "CELL_PARAMETERS bohr\n";
                os << cell.getLattice().format() << '\n';
                os << "ATOMIC_POSITIONS bohr\n";
                for (size_t i = 0; i < getNumParticle(); ++i) {
                    const auto row = cell.getPos().row(i);
                    os << PhyConst<SI>::elementSymbol[elementTypes[i]] << ' '
                    << row[0] << ' '
                    << row[1] << ' '
                    << row[2] << '\n';
                }
            }
            auto outputTmp = TempFile("/tmp/tmpXXXXXX");
            const int err = Internal::runQE(pathToPW, numMPIProcess, inputTmp.getName(), outputTmp.getName()).wait();
            if (err != 0) [[unlikely]] {
                inputTmp.release();
                outputTmp.release();
                throw std::runtime_error("[Error]: QE finished with non zero exit code");
            }
            PWscfOut out_scf(outputTmp.getName(), getNumParticle());
            result = out_scf.getForce();
        }
        catch (std::exception& e) {
            std::println(stderr, "{}", e.what());
            std::abort();
        }
    }

    template<Scalar T>
    void QEModel<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        pathToPW.swap(obj.pathToPW);
        input.swap(obj.input);
        elementTypes.swap(obj.elementTypes);
        std::swap(numMPIProcess, obj.numMPIProcess);
    }
}

namespace Physica {
    template<Scalar T>
    class Traits<QEModel<T>> {
    public:
        constexpr static bool IsContractable = false;
    };
}
