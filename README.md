# Degree 7 Littlewood Polynomial Classification — Clean-Room Audit

Independent clean-room computational verification repository for Brian Eisold's December 24, 2026 checkpoint: **Degree-seven Littlewood square values: 128-case candidate classification** (`round8`).

**Status:** Provisional computational research checkpoint — not a completed proof, priority claim, or peer-reviewed result.

## Provenance and Attribution
* **Primary Author / Lead Inquiry:** Brian Eisold
* **Repository Organizer & Clean-Room Verification:** James Jerrell Hood (Saiph House LLC)
* **Source Archive:** `audit/Eisold_Littlewood_Degree7_128_Case_Candidate_Review.zip`
* **SHA-256:** `6206cb7483cff75dd5780816a4b536d13ff632a8a61b403f3909f4c28be7a7eb`
* **Original Package Notes:** See `audit/raw/README.md` for full mathematical summary, verification notes, and remaining proof obligations.

## Candidate Classification (Monic, Integer x >= 3)
* **124 of 128 sign patterns:** no square values.
* **`++----++`:** only `x = 7`, `f(7) = 960^2`.
* **`+---+-++`:** only `x = 3`, `f(3) = 34^2`.
* **`+-+--+-+`:** `x + 1` square.
* **`++++----`:** `x - 1` square.

## Clean-Room Reproduction
Run from `audit/raw/round8/` using the repository `.venv` (`sympy`, `numpy`, `cypari2`):

    ../../../.venv/bin/python replay_closures.py
    ../../../.venv/bin/python compare_shifts.py

## Open Proof Obligations
* Explicit rigorous precision estimates for omitted Frobenius expansion terms, rational primitives, eigenspace projections, and global height matrix inversion.
* Independent review of geometric regular-model arguments for `+---+-++`.
* Reproduction of prior Magma genus-3 rank bounds (`audit/raw/round8/magma_genus3_ranks.txt`) and earlier checkpoint descents.
* Literature check prior to any novelty claim.
