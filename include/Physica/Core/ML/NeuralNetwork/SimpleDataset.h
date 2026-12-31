/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Utils/Container/Array.h"
#include "Physica/Core/Math/Random/Random.h"

namespace Physica {
    template<class SampleType, class LabelType>
    class SimpleDataset {
        using This = SimpleDataset<SampleType, LabelType>;
        using SplitResultType = std::pair<This, This>;
    public:
        using device_obj_type = device_obj<This>;
        using SampleArray = Array<SampleType>;
        using LabelArray = Array<LabelType>;
        using DataType = std::pair<SampleType, LabelType>;
    private:
        SampleArray samples;
        LabelArray labels;
    public:
        SimpleDataset() = default;
        SimpleDataset(SampleArray samples_, LabelArray labels_);
        template<class OtherSample, class OtherLabel>
        SimpleDataset(const SimpleDataset<OtherSample, OtherLabel>& other);
        SimpleDataset(const This&) = default;
        SimpleDataset(This&&) noexcept = default;
        ~SimpleDataset() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] DataType operator[](size_t index) const;
        /* Operations */
        void reserve(size_t size);
        void append(DataType data);
        template<RNG R>
        SplitResultType randomSplit(size_t firstSize) const;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] auto&& getSamples(this auto&&) noexcept;
        [[nodiscard]] auto&& getLabels(this auto&&) noexcept;
        [[nodiscard]] size_t getSize() const noexcept { return samples.getLength(); }
    private:
        friend class device_obj<This>;
    };

    template<class SampleType, class LabelType>
    SimpleDataset<SampleType, LabelType>::SimpleDataset(SampleArray samples_, LabelArray labels_)
            : samples(std::move(samples_)), labels(std::move(labels_)) {
        assert(samples.getLength() == labels.getLength() && "[Error]: Length of samples and labels do not match");
    }

    template<class SampleType, class LabelType>
    template<class OtherSample, class OtherLabel>
    SimpleDataset<SampleType, LabelType>::SimpleDataset(const SimpleDataset<OtherSample, OtherLabel>& other) {
        const size_t size = other.getSize();
        reserve(size);
        for (size_t i = 0; i < size; ++i) {
            auto pair = other[i];
            append(std::make_pair(SampleType(std::move(pair.first)), LabelType(std::move(pair.second))));
        }
    }

    template<class SampleType, class LabelType>
    SimpleDataset<SampleType, LabelType>::DataType
    SimpleDataset<SampleType, LabelType>::operator[](size_t index) const {
        assert(index < getSize() && "[Error]: Index overflow");
        return std::make_pair(samples[index], labels[index]);
    }

    template<class SampleType, class LabelType>
    void SimpleDataset<SampleType, LabelType>::reserve(size_t size) {
        samples.reserve(size);
        labels.reserve(size);
    }

    template<class SampleType, class LabelType>
    void SimpleDataset<SampleType, LabelType>::append(DataType data) {
        samples.append(std::move(data.first));
        labels.append(std::move(data.second));
    }

    template<class SampleType, class LabelType>
    template<RNG R>
    SimpleDataset<SampleType, LabelType>::SplitResultType
    SimpleDataset<SampleType, LabelType>::randomSplit(size_t firstSize) const {
        assert(firstSize > 0 && "[Error]: Spliting a zero size dataset does nothing");
        assume((firstSize < getSize()) && "[Error]: Split a dataset whose size is larger than original"); // TODO: Use assume to silence a GCC false-positive warning; but the message is not pretty
        const size_t secondSize = getSize() - firstSize;
        const bool isFirstLarger = firstSize >= secondSize;
        const size_t largeSize = isFirstLarger ? firstSize : secondSize;
        const size_t smallSize = isFirstLarger ? secondSize : firstSize;
        This largePart{}, smallPart{};
        largePart.reserve(largeSize);
        smallPart.reserve(smallSize);

        Array<size_t> permutation(getSize());
        for (size_t i = 0; i < getSize(); ++i)
            permutation[i] = i;

        for (size_t i = 0; i < smallSize; ++i) {
            std::uniform_int_distribution<size_t> dist(i, getSize() - 1);
            const size_t j = dist(R::getInstance());
            std::swap(permutation[i], permutation[j]);
            smallPart.append((*this)[j]);
        }
        for (size_t i = smallSize; i < getSize(); ++i)
            largePart.append((*this)[permutation[i]]);

        if (isFirstLarger)
            return std::make_pair(std::move(largePart), std::move(smallPart));
        return std::make_pair(std::move(smallPart), std::move(largePart));
    }

    template<class SampleType, class LabelType>
    auto&& SimpleDataset<SampleType, LabelType>::getSamples(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).samples;
    }

    template<class SampleType, class LabelType>
    auto&& SimpleDataset<SampleType, LabelType>::getLabels(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).labels;
    }

    template<class SampleType, class LabelType>
    void SimpleDataset<SampleType, LabelType>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        samples.swap(obj.samples);
        labels.swap(obj.labels);
    }
}
