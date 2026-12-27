#!/usr/bin/env python3
"""Independent re-enumeration (Python) of census470 candidates to X.

Written separately from census470.c: plain nested loops over k,p,q,r with
exact integer bounds only (no floating-point abundancy pruning), s range
from Delta>0 exactly.  Classifies candidates by greedy certificate, then by a vectorised
(numpy) randomized-greedy certificate with an independent RNG, then by
exact bitset subset-sum when Delta <= 2_000_000; anything unresolved
is reported (expected: exactly the weird terms).
Usage: reenumerate.py X
"""
import sys
from bisect import bisect_right
import numpy as np
rng = np.random.default_rng(20261227)

def primes_upto(N):
    sieve = bytearray(b"\x01")*(N+1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N**0.5)+1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00"*len(sieve[i*i::i])
    return [i for i, v in enumerate(sieve) if v]

def main():
    X = int(sys.argv[1])
    primes = primes_upto(2_000_000)
    cand = greedy_ok = exact_semi = 0
    unresolved = []
    k = 1
    while (1 << k)*3*5*7*11 <= X:
        pow2 = 1 << k
        A2num = (1 << (k+1)) - 1
        for pi, p in enumerate(primes):
            if p < 3: continue
            if pow2*p**4 > X: break
            for qi in range(pi+1, len(primes)):
                q = primes[qi]
                if pow2*p*q**3 > X: break
                for ri in range(qi+1, len(primes)):
                    r = primes[ri]
                    m = pow2*p*q*r
                    if m*(r+2) > X: break
                    sigma_m = A2num*(p+1)*(q+1)*(r+1)
                    defm = 2*m - sigma_m
                    if defm <= 0: continue
                    smax = min((sigma_m-1)//defm, X//m)
                    si = bisect_right(primes, r)
                    while si < len(primes) and primes[si] <= smax:
                        s = primes[si]; si += 1
                        n = m*s
                        Delta = sigma_m - s*defm
                        cand += 1
                        # divisors
                        odd = [1, p, q, r, s, p*q, p*r, p*s, q*r, q*s, r*s,
                               p*q*r, p*q*s, p*r*s, q*r*s, p*q*r*s]
                        divs = sorted(d*(1 << e) for d in odd
                                      for e in range(k+1))
                        rem = Delta
                        for d in reversed(divs):
                            if d <= rem: rem -= d
                        if rem == 0:
                            greedy_ok += 1; continue
                        # vectorised randomized greedy, 512 trials at once
                        divs_desc = divs[::-1]
                        take = rng.integers(0, 8, size=(len(divs_desc), 512)) != 0
                        rems = np.full(512, Delta, dtype=np.int64)
                        for j, d in enumerate(divs_desc):
                            can = take[j] & (d <= rems)
                            rems = rems - np.where(can, d, 0)
                        if (rems == 0).any():
                            greedy_ok += 1; continue
                        if Delta <= 2_000_000:
                            bits = 1; mask = (1 << (Delta+1)) - 1
                            for d in divs:
                                if d <= Delta:
                                    bits = (bits | (bits << d)) & mask
                            if (bits >> Delta) & 1:
                                exact_semi += 1; continue
                        unresolved.append((n, k, p, q, r, s, Delta))
        print(f"k={k} cand={cand} unresolved={len(unresolved)}", flush=True)
        k += 1
    print(f"DONE X={X} cand={cand} greedy_ok={greedy_ok} "
          f"exact_semi={exact_semi} unresolved={len(unresolved)}")
    for t in sorted(unresolved):
        print("UNRES", *t)

if __name__ == "__main__":
    main()
