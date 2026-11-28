# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2024-2025 Weibo He
# SPDX-License-Identifier: MPL-2.0
physica_add_example(FokkerPlanck FokkerPlanck.cpp)

if(${PHYSICA_GUI})
    physica_add_example(DuffingOscillator DuffingOscillator.cpp)
    physica_add_example(Vegas Vegas.cpp)
endif()
