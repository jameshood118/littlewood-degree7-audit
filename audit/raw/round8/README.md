# Degree-seven Littlewood square values: 128-case candidate classification

**Computational research checkpoint, 24 December 2026. Not a completed proof, a priority claim, or a peer-reviewed result.** This round gives candidate classifications for the five previously unclassified sign patterns, bringing the tally to 128/128. The previous 120 classifications had their own audit requirements, and the eight quadratic Chabauty additions remain conditional on rigorous precision estimates for the global and local p-adic heights. In particular, cross-checks with two Frobenius lifts and independent formal-group logs do not establish all analytic truncation bounds.

## Candidate classification (monic leading term, integer x >= 3)
- 124 of the 128 polynomials: no square values.
- ++----++: only x=7, f(7)=960^2.
- +---+-++: only x=3, f(3)=34^2.
- +-+--+-+: exactly x+1 square, since f=(x-1)^2(x+1)(x^2+1)^2.
- ++++----: exactly x-1 square, since f=(x-1)(x+1)^2(x^2+1)^2.
The existence of the isolated points and the factorizations are exact. The uniqueness and no-solution statements have the qualifications noted above. classification.csv accounts for every normalized sign pattern and identifies the checkpoint assigning it a candidate classification. The normalized problem is not a claim about all degrees.

## Five new candidate closures and exact replay
The rank-three Jacobian generators are listed in rank3_cert.log. Prior rank bounds and square-class descents are in the nested review packages. All moduli below are odd, so the reducible case's rational 2-torsion does not obstruct the saturation argument.

### ++-+++++
QC at p=5: only x=0 disk allowed, two simple roots in t=x/5, t=0 or 763 mod 5^5. At p=7 all allowed disks also considered. Moduli 25 and 7 for QC coefficient constraints, plus mod3 saturation, M=525. Exact reduction at q=269 (d=525) then q=19 (d=105) reduces 1296 coefficient vectors to 18. Projection mod25 leaves only +(1,0,0) or its negative, associated exclusively with the simple root t=0. Thus no x>=3 conditional on QC precision. See composite_first.log. Both QC functions reproduced with the shifted Frobenius lift.

### +++---++
QC at p=5 (three allowed disks 0,2,3). Mod25 logarithm constraints plus mod3/mod7 saturation, M=525. Finite reductions q=431,443,41,47,617,1097,307,7,29,31 reduce 111132 coefficient vectors to 308. Their projection mod25 leaves only ±(1,0,0), associated with x=0 disk and t in 625 Z_5. Here normalized constant is exactly zero by (0,1), coefficient of t is 2260 mod3125 with valuation 1, and other coefficients are integral. For nonzero t in 625 Z_5 that linear term strictly dominates all higher terms, so t=0 is the only zero in the ball. See composite_second.log. Shifted Frobenius reproduces all coefficients and root balls.

### +-+-++-+
QC at p=7, all allowed disks. M=735 from mod49 QC, mod3 and mod5 saturation. Exact reductions q=389,83,137 reduce 20250 vectors to 1350. Projection mod49 leaves ±(1,0,0) associated exclusively with the simple root at x=0. An alternate M=231 scheme using QC at p=7 and p=11, mod3 saturation, yields the same closure (cross_third.log). Both Frobenius lifts reproduce the QC polynomials.

### +---+-++ (reducible)
This was the missing global height system. Its factorization is (x-1) times an irreducible sextic. Prior square-class descent selects x-1=2a^2, sextic=2b^2, x=3 mod8. At 7 and 229 the model is regular with irreducible special fibers (singular point has f-value valuation one). At 2 and 3 the original model has singular points over x=1. For disjoint Mumford supports choose only pairs such that at each of these two primes at least one support avoids x=1. Its anti-invariant horizontal divisor then specializes entirely to the smooth part of the main component with intersection degree zero on all components (hyperelliptic involution preserves the main component). Its vertical correction may be taken zero. Intersections with this support are computed by original affine index because resolution is an isomorphism there. This removes the need to compute the other divisor's unknown vertical correction. The selected pairs give six independent height equations. At p=2 integral points in the surviving branch specialize to the smooth blowup chart u=(x-1)/2, v=y/2, v^2=f(1+2u)/4, both u and v odd. At 3 the branch excludes the singular section modulo 9. Thus the non-p correction is constant across the surviving branch, as in the previous checkpoint; use the known (3,34) to evaluate rho's constant rather than explicitly compute it. This regular-model/height argument still requires independent review.
At p=5 all allowed disks 3,4 yield four simple root candidates; at p=11 all allowed disks 0,3,7,9 yield four simple candidates. M=165 from mod5/mod11 QC and mod3 saturation. Exact reductions 11,17,43,83,109 reduce 1728 vectors to 16. Projection mod5 leaves ±(1,1,4), associated exclusively with simple root x=3. Separate M=525 sieve using mod25 QC plus mod3/mod7 gives the same closure (composite_fifth.log). Both p=5 and p=11 coefficients reproduced by shifted Frobenius. Known integral solution verified exactly by substitution.

### +-+-+---
QC at p=7,11,13; all allowed disks considered. M=3003 from all three QC log constraints plus mod3 saturation. Exact reductions q=7,11,31 reduce 25920 vectors to 240. Projection mod11 leaves ±(1,1,10), associated exclusively with simple root x=2 (y=±9). No x>=3. All three QC functions reproduced using shifted Frobenius. Separate p=5 QC system obtained by including higher-degree unramified Mumford supports complementary to small divisors (expand_divs.py), then QC at p=5,7,11 plus mod3 saturation, M=5775. This also isolates x=2 via the projection mod25 (final_cross.log). The p=5 coefficients agree at two Frobenius lifts. Note failure of earlier limited-divisor p=5 system is explicitly preserved in qc_+-+-+---_p5_insufficient.log.

## Verification performed
- replay_closures.py replays only recorded finite-field rank-three saturation witnesses, CRT combinations, and exact sieve reduction witnesses. All five pass (replay_closures_fixed.log). This independently checks exact finite arithmetic *given the input QC coefficient constraints*. All recorded root representatives in each closure input are covered by those coefficients.
- verify_coeffs.py uses the formal Jacobian group algorithm (qc_logs.get_logs) instead of Coleman Frobenius integrals to recompute basis and candidate-point logarithms, confirming coefficients mod the required prime power. Nine checks covering all primary inputs passed (100 root representatives in total: 2+42+30+3+4+4+5+4+6). Three additional alternate-route checks passed (9 more representatives), making 12 formal-group log checks and 109 root representatives in total. These are computational consistency checks, not an independent rigorous proof of precision in the height.
- compare_shifts.py confirms identical normalized 5-digit QC coefficients and root lift records in eleven different curve/prime combinations under a shifted Frobenius lift and increased truncation. Additional explorations at primes 17, 23, 29, 31 are not needed for the five stated closures.
- At all primary primes the applicable square-class filter has no unresolved branch disk. The p=11 exploration for +++---++ explicitly has an unhandled branch disk and is not used as a closure certificate.
- Conditional Taylor-tail bound: for odd p and unit y in the disk x=r+p*t, coefficients of x^i/(2y) in x-r are integral. The coefficients of the integrated series have valuation at least n-v_p(n). Products and double integrals of total degree n have valuation at least n-2 floor(log_p n) plus lower bounds for matrix and initial integral entries. For p>=5 and n>=16 this is >=12 before matrix/initial/normalization losses. New qc_roots.py prints a normalized bound using these lower bounds. This controls Taylor truncation **conditional on certified input height/log entries**, not the earlier Frobenius rational-primitive truncations.

## Remaining proof obligations
1. Give explicit rigorous precision estimates for omitted Frobenius expansion terms through f-pole and u-pole reduction, the rational primitive for the absolute local height, normalized constants, the Frobenius eigenspace projection, and global height matrix inversion. Establish that all required 5-digit QC coefficients and coefficient residue constraints are correct within the claimed precision. Existing numerical comparisons across lifts and truncation lengths do not suffice. For p=5, PARI's documented standard basis restriction p>=degree means the direct Frobenius, characteristic polynomial and cup-product checks are used instead of treating PARI's p=5 matrix as an independent check in this basis.
2. Independently review the geometric regular-model arguments and constant non-p local correction, especially for +---+-++.
3. Reproduce prior Magma rank upper bounds, earlier integral point computations (some outputs were transcribed), previous number-field descent and classical Chabauty precision. All previous stages' limitations are inherited, not erased by this final tally.
4. Check against the literature before any novelty claim. This is a proposed complete classification, not a statement that the problem has been solved in the literature or that we have proved a new theorem.

## Reproduction
Python 3 with SymPy, NumPy, cypari2 + PARI/GP. Run from round8; logs and inputs included.
    python replay_closures.py
    python compare_shifts.py
    python verify_coeffs.py ++-+++++ 5 2
    python verify_coeffs.py ++-+++++ 7 1
    python verify_coeffs.py +++---++ 5 2
    python verify_coeffs.py +-+-++-+ 7 2
    python verify_coeffs.py +---+-++ 5 1
    python verify_coeffs.py +---+-++ 11 1
    python verify_coeffs.py +-+-+--- 7 1
    python verify_coeffs.py +-+-+--- 11 1
    python verify_coeffs.py +-+-+--- 13 1

Recompute QC using qc_roots.py SIGN PRIME K SHIFT. K=14 for p=5, K=10 for p=7, K=9 for p=11,13 (unless noted in prior checkpoint); shift=0. Alternative lift K=16 (p=5), K=12 (p=7), K=11 (p=11,13), shift=1. For full sieves use composite_rank3.py. Its ordering was changed during exploration to sequential small primes before finishing; replay_closures.py reproduces the exact original recorded witness order. For full 128 classification history unpack prior ZIP recursively.

The package preserves intermediate unsuccessful experiments for transparency. Treat the new candidate classifications as conditional pending the proof obligations above.
