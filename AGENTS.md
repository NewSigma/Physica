<!--
This file is part of Physica.

SPDX-FileCopyrightText: 2026 Weibo He
SPDX-License-Identifier: MPL-2.0
-->

# AGENTS.md

1. Follow [style guide](doc/StyleGuide.md) for all code you write or modify.
2. Prioritize reusing existing capabilities:
    - Search the `include/Physica` first. Reuse what you find there if it fits the requirement.
    - Only write a manual implementation when nothing in the library meets the need. In that case, add a comment at the implementation site: `// TODO: <what Physica lacks that forced this manual implementation>`
3. Prefer *LinearAlgebra* views over manual loops:
    - Traverse vectors, matrices and tensors through sub-view operations instead of element-wise index loops, including but not limited to: `row()`, `col()`, `rows()`, `cols()`, `block()`, `head()`, `tail()`, `segment()`, `diag()`, `flatten()`, `reshape()`.
    - Views are zero-copy and stay inside the expression templates, so `mat.row(i) = mat.row(i) * 2 + vec;` is both clearer and no slower than an element-wise loop.
    - Use `Ein`/`Contract` for multi-axis contractions and reductions instead of nested loops.

## Constraints

1. `find /` and any other full-disk or large-scale scanning commands must not be used:
    - The location should preferably be obtained from build system caches, package managers, IDE configurations, environment variables, etc.
    - Only when all of the above have failed and the target directory is already known may a scope-limited search be performed within a specific directory.
2. The git index (staging area) belongs to the user and must not be modified:
    - Never stage, unstage or otherwise write the index, whether it is empty or not, including but not limited to: `git add` (in any form, e.g. `-A`, `-u`, `-p`, `-N`), `git rm`, `git mv`, `git reset`, `git restore --staged`, `git update-index`, `git stash`, `git commit -a` and `git apply --index`/`--cached`.
    - Do not run `git commit`, `git push`, `git merge`, `git rebase` or `git cherry-pick` unless asked to; when asked to, operate on the index as it stands and stage nothing first.
    - Edits go to the working tree only. When a file needs to be staged, name it and let the user run `git add` themselves.
