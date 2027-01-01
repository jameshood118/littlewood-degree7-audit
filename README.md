# Degree 7 Littlewood Polynomial Classification — Clean-Room Audit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25611635.svg)](https://doi.org/10.5281/zenodo.25611635)

> *"Match the box on the paper to the box on the screen."* — If the polynomial signs say `+-` all the way to degree 7, we don't take it on vibes. We put it in a bare-metal sandbox, run the Jacobian math cold, and see what survives the shredder.

Independent clean-room computational verification repository for Brian Eisold's December 24, 2026 checkpoint: **Degree-seven Littlewood square values: 128-case candidate classification** (`round8`).

**Status:** Provisional computational research checkpoint — not a completed proof, priority claim, or peer-reviewed result.

## Provenance and Roles
* **Primary Author / Lead Inquiry:** Brian Eisold
* **Red Team, Researcher & Project Archivist:** James Jerrell Hood (Saiph House LLC)
* **Sibling Audit Repository (referenced by name only):** `stirling-triangular-audit`
* **Zenodo Version DOI (v1.0.0):** `10.5281/zenodo.25611635` — https://doi.org/10.5281/zenodo.25611635
* **Source Archive:** `audit/Eisold_Littlewood_Degree7_128_Case_Candidate_Review.zip`
* **Archive SHA-256:** `6206cb7483cff75dd5780816a4b536d13ff632a8a61b403f3909f4c28be7a7eb`
* **Author's Original Notes:** `audit/raw/README.md`

## The 128-Case Candidate Classification (Monic, Integer x >= 3)
* **124 of 128 sign patterns:** no square values.
* **`++----++`:** only `x = 7`, `f(7) = 960^2`.
* **`+---+-++`:** only `x = 3`, `f(3) = 34^2`.
* **`+-+--+-+`:** `x + 1` square.
* **`++++----`:** `x - 1` square.

## Clean-Room Verification Receipts (Ubuntu 24.04.3 LTS / WSL2)
Environment: Python 3.12.3, `cypari2==2.2.4`, `cysignals==1.12.6`, `mpmath==1.3.0`, `numpy==2.5.5`, `sympy==1.14.0`.

* **`replay_closures.py`:** 5/5 `REPLAY PASS` — zero diff vs. `audit/raw/round8/replay_closures_fixed.log` (`logs/replay_closures_local.log`).
* **`compare_shifts.py`:** 11/11 `SHIFT MATCH` — zero diff vs. `audit/raw/round8/compare_shifts.log` (`logs/compare_shifts_local.log`).
* **`verify_coeffs.py`:** 9/9 `INDEPENDENT COEFF CHECK PASS` across all 100 primary root representatives (`2+42+30+3+4+4+5+4+6`) — zero diff vs. `audit/raw/round8/verify_*.log` baselines (`logs/verify_*_local.log`).

## Open Proof Obligations (No Vibes Allowed)
* Explicit rigorous precision estimates for omitted Frobenius expansion terms, rational primitives, eigenspace projections, and global height matrix inversion.
* Independent review of geometric regular-model arguments and constant non-p local correction for `+---+-++`.
* Reproduction of prior Magma genus-3 rank upper bounds (`audit/raw/round8/magma_genus3_ranks.txt`) and earlier checkpoint descents.
* Literature check prior to any novelty claim.

## AI-Assistance Disclosure

This repository archives an AI-assisted mathematical research checkpoint prepared by **Brian Eisold** (primary author) with assistance from his customized ChatGPT instance (**Atlas**), used as an external working-memory and drafting tool. Clean-room computational replay, provenance hardening, and archival packaging were performed by **James Jerrell Hood** (Saiph House LLC) under manual terminal custody. AI systems are **not** listed as coauthors and do not substitute for independent human specialist peer review (such as external Magma verification).
