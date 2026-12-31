/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <filesystem>
#include <fstream>
#include <print>
#include <string>
#include "Physica/Core/Parallel/Future/ProcessFuture.h"
#include "Physica/Core/Physics/MD/MDCell.h"
#include "Physica/Core/Physics/SolidState/VASP/Outcar.h"
#include "Physica/Core/Utils/Unix/TempDir.h"

namespace Physica {
    namespace Internal {
        [[nodiscard]] PHYSICA_API ProcessFuture runVASP(const std::string& pathToVasp, unsigned int numMPIProcess, const char* workingDir);
    }

    template<Scalar T>
    class VASPModel {
        using This = VASPModel<T>;
        using MDCellType = MDCell<T>;
        using WorkingDirType = TempDir<15>;
    private:
        std::string pathToVasp;
        WorkingDirType workingDir;
        Array<size_t> numOfEachType;
        unsigned int numMPIProcess;
    public:
        VASPModel() = default;
        VASPModel(
            std::string pathToVasp_,
            const char* pathToINCAR,
            const char* pathToPOTCAR,
            const char* pathToKpoints,
            Array<size_t> numOfEachType_,
            unsigned int numMPIProcess_);
        VASPModel(const This&) = delete;
        VASPModel(This&&) noexcept = default;
        ~VASPModel() = default;
        /* Operators */
        This& operator=(const This&) = delete;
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
        [[nodiscard]] const WorkingDirType& getWorkingDir() const noexcept { return workingDir; }
        [[nodiscard]] size_t getNumParticle() const noexcept;
        /* Static members */
        [[nodiscard]] consteval static bool isPeriodBoundary() noexcept { return true; }
    };

    template<Scalar T>
    VASPModel<T>::VASPModel(std::string pathToVasp_,
                            const char* pathToINCAR,
                            const char* pathToPOTCAR,
                            const char* pathToKPOINTS,
                            Array<size_t> numOfEachType_,
                            unsigned int numMPIProcess_)
            : pathToVasp(std::move(pathToVasp_))
            , workingDir("/tmp/tmpXXXXXX")
            , numOfEachType(std::move(numOfEachType_))
            , numMPIProcess(numMPIProcess_) {
        const std::filesystem::path workingDirPath = workingDir.getName();
        std::ofstream logFile(workingDirPath / "log");
        constexpr auto Overwrite = std::filesystem::copy_options::overwrite_existing;
        std::filesystem::copy_file(pathToINCAR, workingDirPath / "INCAR", Overwrite);
        std::filesystem::copy_file(pathToPOTCAR, workingDirPath / "POTCAR", Overwrite);
        std::filesystem::copy_file(pathToKPOINTS, workingDirPath / "KPOINTS", Overwrite);
    }

    template<Scalar T>
    template<ExecutePolicy P>
    VectorND<T> VASPModel<T>::force(const MDCellType& cell) const {
        VectorND<T> result(cell.getNumParticle());
        forceAsync<P>(cell, result);
        return result;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void VASPModel<T>::forceAsync(const MDCellType& cell, Vector auto& result) const noexcept {
        try {
            /* Make POSCAR */ {
                const std::filesystem::path path = std::filesystem::path(workingDir.getName()) / "POSCAR";
                std::ofstream os(path, std::ios_base::out | std::ios_base::trunc);
                os << '\n';
                os << PhyConst<AU>::bohrToAngstrom(1) << '\n';
                os << cell.getLattice();
                for (size_t elem : numOfEachType)
                    os << elem << ' ';
                os << "\nCartesian\n";
                os << cell.getPos();
            }
            const int error = Internal::runVASP(pathToVasp, numMPIProcess, workingDir.getName()).wait();
            if (error != 0) [[unlikely]]
                throw std::runtime_error("[Error]: VASP finished with non zero exit code");
            const std::filesystem::path path = std::filesystem::path(workingDir.getName()) / "OUTCAR";
            const Outcar outcar(path.c_str(), getNumParticle());
            result = outcar.getForce();
        }
        catch (std::exception& e) {
            std::println(stderr, "{}", e.what());
            std::abort();
        }
    }

    template<Scalar T>
    void VASPModel<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        pathToVasp.swap(obj.pathToVasp);
        workingDir.swap(obj.workingDir);
        numOfEachType.swap(obj.numOfEachType);
        std::swap(numMPIProcess, obj.numMPIProcess);
    }

    template<Scalar T>
    size_t VASPModel<T>::getNumParticle() const noexcept {
        size_t result = 0;
        for (size_t elem : numOfEachType)
            result += elem;
        return result;
    }
}

namespace Physica {
    template<Scalar T>
    class Traits<VASPModel<T>> {
    public:
        constexpr static bool IsContractable = false;
    };
}
