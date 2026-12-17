<!--
This file is part of Physica.

SPDX-FileCopyrightText: 2025-2026 Weibo He
SPDX-License-Identifier: GFDL-1.3-no-invariants-or-later
-->

# Notes on Implementation of DQMC

## Rank-1 Update

We apply the $\Delta$ matrix from the right, so the update formulas differ slightly from [1]. Ignoring spin indices, Eq. (7.43) and Eq. (7.45) should be modified respectively to:

$$R = 1 + (1 - G_{ii})\Delta_{ii}$$

$$G \to G - \frac{1}{R}(I - G)\Delta G$$

## Reference

[1] Gubernatis J, Kawashima N, Werner P. Quantum Monte Carlo Methods: Algorithms for Lattice Models. Cambridge University Press; 2016:194  
