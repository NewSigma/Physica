# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
if(PHYSICA_FFTW)
    target_sources(PhysicaCore PRIVATE FFTImpl/FFTW.cpp)
endif()
