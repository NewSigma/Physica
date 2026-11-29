/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cassert>
#include <mutex>
#include <utility>
#include <vector>
#include <fftw3.h>
#include "Physica/Core/Utils/Builtin.h"
#include "Physica/Core/Math/Transform/FFTImpl/FFTW.h"

using namespace Physica;

namespace {
    [[nodiscard]] std::mutex& getPlanMutex() noexcept {
        constinit static std::mutex mutex{};
        return mutex;
    }

    [[nodiscard]] FFTW::Plan makePlan(std::span<const int> dims, void* buffer, bool forward, bool isSinglePrec, unsigned int flag) noexcept {
        const int rank = static_cast<int>(dims.size());
        const int sign = forward ? FFTW_FORWARD : FFTW_BACKWARD;
        int* n = const_cast<int*>(dims.data());
        if (isSinglePrec) {
            auto* inout = reinterpret_cast<fftwf_complex*>(buffer);
            return FFTW::Plan(::fftwf_plan_dft(rank, n, inout, inout, sign, flag));
        }
        auto* inout = reinterpret_cast<fftw_complex*>(buffer);
        return FFTW::Plan(::fftw_plan_dft(rank, n, inout, inout, sign, flag));
    }

    [[nodiscard]] FFTW::Plan makePlanR2C(std::span<const int> dims, void* buffer, bool isSinglePrec, unsigned int flag) noexcept {
        const int rank = static_cast<int>(dims.size());
        int* n = const_cast<int*>(dims.data());
        if (isSinglePrec) {
            auto* realBuffer = reinterpret_cast<float*>(buffer);
            auto* complexBuffer = reinterpret_cast<fftwf_complex*>(buffer);
            return FFTW::Plan(::fftwf_plan_dft_r2c(rank, n, realBuffer, complexBuffer, flag));
        }
        auto* realBuffer = reinterpret_cast<double*>(buffer);
        auto* complexBuffer = reinterpret_cast<fftw_complex*>(buffer);
        return FFTW::Plan(::fftw_plan_dft_r2c(rank, n, realBuffer, complexBuffer, flag));
    }

    [[nodiscard]] FFTW::Plan makePlanC2R(std::span<const int> dims, void* buffer, bool isSinglePrec, unsigned int flag) noexcept {
        const int rank = static_cast<int>(dims.size());
        int* n = const_cast<int*>(dims.data());
        if (isSinglePrec) {
            auto* in = reinterpret_cast<fftwf_complex*>(buffer);
            auto* out = reinterpret_cast<float*>(buffer);
            return FFTW::Plan(::fftwf_plan_dft_c2r(rank, n, in, out, flag));
        }
        auto* in = reinterpret_cast<fftw_complex*>(buffer);
        auto* out = reinterpret_cast<double*>(buffer);
        return FFTW::Plan(::fftw_plan_dft_c2r(rank, n, in, out, flag));
    }

    [[nodiscard]] unsigned int toFlag(FFTW::Flag flag) noexcept {
        switch (flag) {
        case FFTW::Measure:
            return FFTW_MEASURE;
        case FFTW::Estimate:
            return FFTW_ESTIMATE;
        case FFTW::Patient:
            return FFTW_PATIENT;
        case FFTW::Exhaustive:
            return FFTW_EXHAUSTIVE;
        default:
            unreachable();
        }
    }
}

FFTW::FFTW(std::span<const size_t> rSpaceSize, void* buffer, bool isComplex_, Flag flag_, bool isSinglePrec_) noexcept
        : flag(flag_), isComplex(isComplex_), isSinglePrec(isSinglePrec_) {
    std::vector<int> dims;
    dims.reserve(rSpaceSize.size());
    for (const size_t size : rSpaceSize) {
        assert(size <= static_cast<size_t>(std::numeric_limits<int>::max()));
        dims.push_back(static_cast<int>(size));
    }
    initializePlan(dims, buffer, isComplex_);
}

FFTW::FFTW(This&& obj) noexcept
        : forwardPlan(obj.forwardPlan)
        , backwardPlan(obj.backwardPlan)
        , flag(obj.flag)
        , isComplex(obj.isComplex)
        , isSinglePrec(obj.isSinglePrec) {
    obj.forwardPlan = FFTW::Plan(nullptr);
    obj.backwardPlan = FFTW::Plan(nullptr);
}

FFTW::~FFTW() noexcept {
    if (empty())
        return;
    std::unique_lock<std::mutex> locker(getPlanMutex());
    if (isSinglePrec) {
        ::fftwf_destroy_plan(fftwf_plan(forwardPlan));
        ::fftwf_destroy_plan(fftwf_plan(backwardPlan));
    }
    else {
        ::fftw_destroy_plan(fftw_plan(forwardPlan));
        ::fftw_destroy_plan(fftw_plan(backwardPlan));
    }
}

FFTW& FFTW::operator=(This&& obj) noexcept {
    swap(obj);
    return *this;
}

void FFTW::forward(void* buffer) const noexcept {
    if (isComplex) {
        if (isSinglePrec) {
            auto* plan = fftwf_plan(forwardPlan);
            auto* inout = reinterpret_cast<fftwf_complex*>(buffer);
            ::fftwf_execute_dft(plan, inout, inout);
        }
        else {
            auto* plan = fftw_plan(forwardPlan);
            auto* inout = reinterpret_cast<fftw_complex*>(buffer);
            ::fftw_execute_dft(plan, inout, inout);
        }
    }
    else {
        if (isSinglePrec) {
            auto* plan = fftwf_plan(forwardPlan);
            auto* realBuffer = reinterpret_cast<float*>(buffer);
            auto* complexBuffer = reinterpret_cast<fftwf_complex*>(buffer);
            ::fftwf_execute_dft_r2c(plan, realBuffer, complexBuffer);
        }
        else {
            auto* plan = fftw_plan(forwardPlan);
            auto* realBuffer = reinterpret_cast<double*>(buffer);
            auto* complexBuffer = reinterpret_cast<fftw_complex*>(buffer);
            ::fftw_execute_dft_r2c(plan, realBuffer, complexBuffer);
        }
    }
}

void FFTW::backward(void* buffer) const noexcept {
    if (isComplex) {
        if (isSinglePrec) {
            auto* plan = fftwf_plan(backwardPlan);
            auto* inout = reinterpret_cast<fftwf_complex*>(buffer);
            ::fftwf_execute_dft(plan, inout, inout);
        }
        else {
            auto* plan = fftw_plan(backwardPlan);
            auto* inout = reinterpret_cast<fftw_complex*>(buffer);
            ::fftw_execute_dft(plan, inout, inout);
        }
    }
    else {
        if (isSinglePrec) {
            auto* plan = fftwf_plan(backwardPlan);
            auto* complexBuffer = reinterpret_cast<fftwf_complex*>(buffer);
            auto* realBuffer = reinterpret_cast<float*>(buffer);
            ::fftwf_execute_dft_c2r(plan, complexBuffer, realBuffer);
        }
        else {
            auto* plan = fftw_plan(backwardPlan);
            auto* complexBuffer = reinterpret_cast<fftw_complex*>(buffer);
            auto* realBuffer = reinterpret_cast<double*>(buffer);
            ::fftw_execute_dft_c2r(plan, complexBuffer, realBuffer);
        }
    }
}

void FFTW::swap(This& obj) noexcept {
    assert(this != &obj && "[Error]: Self swap is likely a bug");
    std::swap(forwardPlan, obj.forwardPlan);
    std::swap(backwardPlan, obj.backwardPlan);
    std::swap(flag, obj.flag);
    std::swap(isComplex, obj.isComplex);
    std::swap(isSinglePrec, obj.isSinglePrec);
}

bool FFTW::empty() const noexcept {
    assert((forwardPlan == Plan(nullptr)) == (backwardPlan == Plan(nullptr)) && "[Error]: Forward and backward plans must be both empty or both non-empty");
    return forwardPlan == Plan(nullptr);
}

void* FFTW::allocate(size_t size) noexcept {
    return ::fftw_malloc(size);
}

void FFTW::destroy(void* p) noexcept {
    ::fftw_free(p);
}

void FFTW::initializePlan(std::span<const int> rSpaceSize, void* buffer, bool isComplex_) noexcept {
    std::unique_lock<std::mutex> locker(getPlanMutex());
    const unsigned int nativeFlag = toFlag(flag);
    if (isComplex_) {
        forwardPlan = makePlan(rSpaceSize, buffer, true, isSinglePrec, nativeFlag);
        backwardPlan = makePlan(rSpaceSize, buffer, false, isSinglePrec, nativeFlag);
    }
    else {
        forwardPlan = makePlanR2C(rSpaceSize, buffer, isSinglePrec, nativeFlag);
        backwardPlan = makePlanC2R(rSpaceSize, buffer, isSinglePrec, nativeFlag);
    }
}
