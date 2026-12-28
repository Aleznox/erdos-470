#!/usr/bin/env python3
"""Independent term checker for Erdos 470 census.
Reads terms file (n k p q r s Delta per line, '#' comments allowed).
For each term checks from first principles:
 - p<q<r<s primes (deterministic trial division / Miller-Rabin), n=2^k p q r s
 - sigma(n) > 2n (abundant), Delta = sigma(n)-2n
 - every maximal proper divisor deficient (hence no proper divisor abundant,
   hence none weird: primitivity)
 - no subset of proper divisors sums to n, via complement: no subset sums
   to Delta.  Exact bitset subset-sum over all proper divisors.
Controls: 12 and 20 are abundant semiperfect (Delta representable);
70 is weird.  The checker must classify them correctly.
"""
import sys
from math import isqrt

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n-1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,3,5,7,11,13):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def sigma_from_factors(factors):
    s = 1
    for p, e in factors: s *= (p**(e+1)-1)//(p-1)
    return s

def proper_divisors(factors):
    divs = [1]
    for p, e in factors:
        divs = [d*p**i for d in divs for i in range(e+1)]
    n = max(divs)
    return [d for d in divs if d < n]

def delta_representable(factors, delta):
    bits = 1
    mask = (1 << (delta+1)) - 1
    for d in proper_divisors(factors):
        if d <= delta:
            bits = (bits | (bits << d)) & mask
    return (bits >> delta) & 1 == 1

def check_term(n, k, p, q, r, s, delta):
    assert k >= 1 and p < q < r < s, "shape"
    assert all(is_prime(x) for x in (p,q,r,s)), "primality"
    assert n == (1 << k)*p*q*r*s, "factorisation"
    factors = [(2,k),(p,1),(q,1),(r,1),(s,1)]
    sig = sigma_from_factors(factors)
    assert sig > 2*n and sig - 2*n == delta, "abundance/Delta"
    for prime, _ in factors:
        m = n//prime
        mf = [(pp, e-1 if pp == prime else e) for pp, e in factors]
        mf = [(pp,e) for pp,e in mf if e > 0]
        assert sigma_from_factors(mf) < 2*m, f"maximal divisor n/{prime} not deficient"
    assert not delta_representable(factors, delta), "semiperfect (Delta representable)"

def main():
    # controls
    assert delta_representable([(2,2),(3,1)], 4)      # 12 semiperfect
    assert delta_representable([(2,2),(5,1)], 2)      # 20 semiperfect
    assert not delta_representable([(2,1),(5,1),(7,1)], 4)  # 70 weird
    print("controls PASS (12,20 semiperfect; 70 weird)")
    path = sys.argv[1] if len(sys.argv) > 1 else "terms.txt"
    terms = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"): continue
        parts = line.replace("=", " ").split()
        # accept either "n k p q r s Delta" plain or TERM n=.. k=.. form
        nums = [int(x) for x in parts if x.lstrip("-").isdigit()]
        assert len(nums) == 7, line
        terms.append(nums)
    for t in terms: check_term(*t)
    ns = sorted(t[0] for t in terms)
    assert len(set(ns)) == len(ns), "duplicate terms"
    print(f"PASS {len(terms)} terms verified independently; "
          f"max n = {ns[-1]}; counts <=2^36/2^46/2^48/2^50: "
          f"{sum(n<=2**36 for n in ns)}/{sum(n<=2**46 for n in ns)}/"
          f"{sum(n<=2**48 for n in ns)}/{sum(n<=2**50 for n in ns)}")

if __name__ == "__main__":
    main()
