---
name: version-bump
description: Use ONLY when the user explicitly asks to bump the Physica version number
---
<!--
This file is part of Physica.

SPDX-FileCopyrightText: 2026-2027 Weibo He
SPDX-License-Identifier: MPL-2.0
-->

# Version bump

Manually trigger a version update for the Physica project.

## Authoritative locations

| # | File | Field |
|---|------|-------|
| 1 | `CMakeLists.txt` | `project(Physica VERSION <ver> ...)` |
| 2 | `doc/conf.py`    | `release = '<ver>'`                  |

## Steps

1. Determine the new version
  - If the user gave an explicit version, use it verbatim.
  - Otherwise query the local machine for today's year.
2. Apply the version to all authoritative locations
3. Update the `SPDX-FileCopyrightText` year range in every file you modify to include the new version's year.
4. Summarize the commits since January 1 of the new version's year
  - Collect all commits
  - Group by theme (features, API/layout changes, backends & performance, physics algorithms, build/CI) rather than listing commits verbatim; ignore noise such as `(NFC)`, typos and one-off fixes unless they mark an architectural shift.
  - Present a condensed changelog for the year and the architecture evolution direction inferred from the commits, citing representative commits where useful.
