# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2024-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
physica_add_example(DiffBerry DiffBerry.cpp)
add_subdirectory(ManyBody)
add_subdirectory(MD)

if(${PHYSICA_GUI})
    physica_add_example(HF ElectronicStructure/HF.cpp)
    # Anonymous
    physica_add_example(CrossSection CrossSection/CrossSection.cpp)
    physica_add_example(WaterDrop WaterDrop/WaterDrop.cpp)
    physica_add_example(HamiltonMC HamiltonMC.cpp)
    physica_add_example(Ising Ising.cpp)
    physica_add_example(VariationalSchrodinger VariationalSchrodinger.cpp)
endif()
