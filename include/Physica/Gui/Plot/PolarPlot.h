/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2025 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <QtCharts/QPolarChart>
#include <QtCharts/QSplineSeries>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/RValueVector.h"
#include "PlotImpl/ChartView.h"

namespace Physica {
    class PHYSICA_API PolarPlot : public ChartView {
        using Base = ChartView;
    public:
        PolarPlot(QWidget* parent = nullptr);

        QSplineSeries& spline(const Vector auto& theta, const Vector auto& rho);
        /* Getters */
        [[nodiscard]] QPolarChart* chart() { return static_cast<QPolarChart*>(getChart()); }
    };

    QSplineSeries& PolarPlot::spline(const Vector auto& theta, const Vector auto& rho) {
        assert(rho.getLength() == theta.getLength());
        auto* series = new QSplineSeries();
        for (size_t i = 0; i < rho.getLength(); ++i)
            *series << QPointF(double(theta.calc(i)), double(rho.calc(i)));
        addSeries(*series);

        update();
        return *series;
    }
}
