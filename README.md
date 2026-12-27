# Erdős #470 ($10) — complete census of primitive weird numbers of the form 2^k·p·q·r·s up to 2^50

Finite partial result only. Erdős #470 asks (i) whether an odd weird
number exists ($10 prize) and (ii) whether there are infinitely many
primitive weird numbers. Both remain open; nothing here is
prize-eligible. All numbers below are even.

## Claim

A weird number is abundant (σ(n) > 2n) but not semiperfect (no subset
of its distinct proper divisors sums to n); it is primitive if no
proper divisor is weird. Let Δ(n) = σ(n) − 2n.

`data/terms_2pow50.txt` lists, with factorisations and Δ values, ALL
primitive weird numbers of the form

    n = 2^k · p · q · r · s,   k ≥ 1,  p < q < r < s odd primes,

with n ≤ 2^50 = 1,125,899,906,842,624. There are 200 such numbers,
138 of them exceeding 1,590,817,681,408, the largest term of the
OEIS A002975 b-file (1161 terms), and 104 of them exceeding
2^48 = 281,474,976,710,656 (the range of our earlier census of
2026-12-27, 96 terms, included as `data/terms_2pow48.txt`, itself
extending our 82-term census to 2^46; the largest term is
1,123,461,833,653,552 = 2^4·59·67·7933·2239103). This is the OEIS A258884 form; its
b-file has 24 terms, up to 9,843,119,884.

## Novelty / prior work (checked 2026-12-27)

- OEIS A258884 b-file: 24 terms to 9,843,119,884. OEIS A002975
  (primitive weird) b-file: 1161 terms to 1,590,817,681,408.
  OEIS A258883 b-file: 121 terms. A258401/A275493 also checked.
- sen-ltd/weird-numbers (GitHub, Dec 2026): complete census of all
  weird numbers below 2^36; 52 of them have the present form (the
  24 b-file terms plus 28 more). Our enumeration reproduces exactly
  those 52 below 2^36 (see Verification).
- Amato–Hasler–Melfi–Parton, arXiv:1803.00324: constructions of
  primitive weird numbers with ≥4 distinct prime factors; individual
  5-distinct-prime examples are listed there, some larger than 2^46
  (e.g. 83,701,780,710,848 = 2^6·181·563·3407·3767, which is
  one of the 14 terms in (2^46, 2^48]). We therefore claim
  completeness of the census up to 2^50, not that every term
  is previously unknown.
- Dec-2026 #470 activity located: Yu (Zenodo 2026-12-01) bounds for
  the 2^k·p·q form and odd-weird cutoffs; excess-five odd weird
  bound >10^64 (Zenodo 2026-12-10); EPAD partial 2026-12-11;
  Parton et al. conditional (RH) infinitude with prescribed number
  of distinct prime factors (Palomar 2026-12-24). Zenodo/DataCite/
  EPAD searches on 2026-12-27 located no census of the A258884 form
  beyond the ranges above; this is a negative search, not a
  priority proof.

## Method and completeness argument

`code/census470.c` enumerates candidates and classifies each exactly:

1. If n is primitive weird, every proper divisor is deficient: a
   semiperfect proper divisor d would make n semiperfect (scale the
   subset by n/d), a weird proper divisor contradicts primitivity,
   and a perfect divisor is semiperfect. In particular
   m = n/s = 2^k·p·q·r is deficient.
2. The program loops over k ≥ 1 and odd primes p < q < r with
   m deficient (exact integer test σ(m) < 2m), subject only to
   necessary conditions for n ≤ X and σ(n) > 2n (size bounds
   n > 2^k p^4, n > 2^k p q^3, n ≥ m(r+2), and abundancy bounds
   using q, r, s ≥ p+2 etc., applied with a 1−10^-9 safety margin
   so floating-point error can only add candidates, never remove
   one). For each (k,p,q,r), s ranges over primes r < s with
   s ≤ X/m and Δ(n) = σ(m) − s·def(m) > 0, i.e.
   s ≤ (σ(m)−1)/def(m) exactly, where def(m) = 2m − σ(m) > 0.
   (def(m) ≥ 4 since σ(m) ≡ 0 mod 8 and 2m ≡ 0 or 4 mod 8, so
   s < m/2 and s < sqrt(X/2); the prime sieve to 5·10^7 covers
   X = 2^50 (sqrt(X/2) < 2.4·10^7), and the program aborts if a
   bound ever exceeds it.)
3. An abundant n is weird iff Δ(n) is not a subset sum of distinct
   divisors of n (standard complement argument; Δ(n) < n here
   since σ(n)/n = (σ(m)/m)(1+1/s) < 2(1+1/s) ≤ 24/11).
   Candidates are certified semiperfect by exhibiting such a subset
   sum via greedy / randomized greedy (fixed seed; success is a
   proof, failure proves nothing). Every candidate not certified
   that way is decided by an exact subset-sum test (bitset DP for
   Δ ≤ 3·10^7, meet-in-the-middle otherwise).
4. A weird candidate is output iff all maximal proper divisors
   n/2, n/p, n/q, n/r, n/s are deficient (exact σ values). Since
   σ(d)/d is monotone under divisibility, all proper divisors are
   then deficient, so n is primitive.

Run statistics (X = 2^50, four k-shards k=1–4, 5, 6, 7+ run
in parallel under `nice -n 10` on a shared machine; shard logs
concatenated in `data/census_2pow50.log`): 909,108,497 abundant
candidates with deficient m; 710,072,185 certified semiperfect
by greedy, 199,036,112 by randomized greedy, and the remaining
200 decided by the exact subset-sum test (all 200 weird, none
semiperfect, none non-primitive); 2046.8 s total shard CPU time.
The 96 terms ≤ 2^48 reproduce our earlier census exactly.

## Verification

- `./run.sh` compiles `code/census470.c`, re-runs the census at
  X = 2^36 and checks it reproduces exactly the 52 known terms of
  this form below 2^36 (24th term 9,843,119,884 = end of the
  A258884 b-file; next terms 11,097,907,192, 12,985,220,152,
  23,941,578,736 as in sen-ltd's census), then runs the independent
  Python verifier and its negative controls.
- `code/verify_terms.py` is a second implementation: for every term
  in `data/terms_2pow50.txt` it rechecks primality (deterministic
  Miller–Rabin), the product, Δ, exact non-representability of Δ
  as a divisor subset sum (Python-integer bitset DP), and
  deficiency of every proper divisor by enumeration. Negative
  controls (Δ off by one, mutated prime, semiperfect/wrong-form
  inputs) are correctly rejected.
- `code/reenumerate.py` is a third, independent enumeration in
  Python (exact integer bounds only, no floating-point pruning),
  run at X = 2^36: cand=1,002,016 (same candidate count as the C program), 1,001,962 certified semiperfect by greedy/randomized-greedy certificates, 2 more by exact bitset subset-sum, and the 52 unresolved are exactly the 52 terms below 2^36. It agrees with the C census.
- SHA256SUMS included. To reproduce the full census:
  `gcc -O2 -o census470 code/census470.c -lm &&
   nice -n 10 ./census470 1125899906842624 terms.txt`
  (909,108,497 abundant candidates; 2046.8 s total shard CPU
  time under `nice -n 10` on a shared machine; the program also
  accepts optional k-range arguments `kmin kmax` for sharding,
  as used for the run reported here).

## Authorship / disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent: yes.
AI disclosure: produced with Muse (Meta) Spark 1.3; David authorised
the work and did not personally check the mathematics/code.
No peer review.
