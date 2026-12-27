#!/usr/bin/env python3
"""Independent verifier for census470 terms (second implementation).

For each claimed term n=2^k*p*q*r*s it checks, from scratch:
  * p<q<r<s are prime (deterministic Miller-Rabin for <2^64), product = n
  * Delta = sigma(n)-2n > 0 and equals the claimed Delta
  * Delta is NOT a subset sum of distinct divisors of n (exact bitset DP
    over Python integers -- a different method from the C program's
    greedy/randomized certificates + bitset/MITM residue test)
  * every proper divisor d of n is deficient (sigma(d) < 2d), checked by
    enumerating all divisors -- hence n is primitive weird.
Negative controls are run with --controls.
"""
import sys
from itertools import combinations

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n-1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def sigma_from_factors(fac):  # fac: dict prime->exp
    s = 1
    for p, e in fac.items():
        s *= (p**(e+1)-1)//(p-1)
    return s

def all_divisors(fac):
    divs = [1]
    for p, e in fac.items():
        divs = [d*p**i for d in divs for i in range(e+1)]
    return sorted(divs)

def check_term(n, k, p, q, r, s, Delta):
    errs = []
    if not (k >= 1 and 3 <= p < q < r < s): errs.append("ordering/k")
    for v in (p, q, r, s):
        if not is_prime(v): errs.append(f"{v} not prime")
    if (1 << k)*p*q*r*s != n: errs.append("product != n")
    fac = {2: k, p: 1, q: 1, r: 1, s: 1}
    sig = sigma_from_factors(fac)
    if sig - 2*n != Delta: errs.append(f"Delta mismatch {sig-2*n} != {Delta}")
    if Delta <= 0: errs.append("not abundant")
    divs = all_divisors(fac)
    # exact subset-sum via integer bitset
    bits = 1
    mask = (1 << (Delta+1)) - 1
    for d in divs:
        if d <= Delta:
            bits = (bits | (bits << d)) & mask
    if (bits >> Delta) & 1: errs.append("Delta is a subset sum (semiperfect)")
    # primitivity: every proper divisor deficient. sigma(d) via factoring d
    # against the known prime factors of n.
    primes = [2, p, q, r, s]
    for d in divs:
        if d == n: continue
        x, facd = d, {}
        for pr in primes:
            e = 0
            while x % pr == 0: x //= pr; e += 1
            if e: facd[pr] = e
        if x != 1: errs.append(f"divisor {d} has unexpected factor"); break
        if sigma_from_factors(facd) >= 2*d:
            errs.append(f"proper divisor {d} not deficient"); break
    return errs

def main():
    if "--controls" in sys.argv:
        # known primitive weird of the form: must PASS
        good = [(4199030,1,5,11,59,647,20),
                (9210347984,4,83,89,149,523,32),
                (23941578736,4,73,103,127,1567,32)]
        # mutations / non-weird / wrong form: must FAIL
        bad = [(4199030,1,5,11,59,647,21),          # Delta off by one
               (4199030*653//647,1,5,11,59,653,20), # s mutated to next prime
               (4199030,1,5,11,61,647,20),          # r mutated, product wrong
               (12,2,3,5,7,11,4),                   # semiperfect, wrong product
               (70,1,5,7,11,13,4)]                  # weird but not of the form
        ok = True
        for t in good:
            e = check_term(*t)
            print("control-good", t[0], "PASS" if not e else f"FAIL {e}")
            ok &= not e
        for t in bad:
            e = check_term(*t)
            print("control-bad ", t[0], "rejected" if e else "NOT REJECTED")
            ok &= bool(e)
        print("CONTROLS", "OK" if ok else "FAILED")
        return 0 if ok else 1
    path = sys.argv[1]
    terms = []
    for line in open(path):
        if line.startswith("#") or not line.strip(): continue
        terms.append(tuple(int(x) for x in line.split()))
    bad = 0
    for t in terms:
        e = check_term(*t)
        if e:
            bad += 1; print("FAIL", t, e)
    ns = [t[0] for t in terms]
    assert ns == sorted(ns) and len(set(ns)) == len(ns), "not sorted/unique"
    print(f"verified {len(terms)} terms from {path}: {bad} failures")
    if terms:
        print(f"min={ns[0]} max={ns[-1]}")
        for thr in (9843119884, 68719476736, 1590817681408):
            print(f"terms > {thr}: {sum(1 for n in ns if n > thr)}")
    return 1 if bad else 0

if __name__ == "__main__":
    sys.exit(main())
