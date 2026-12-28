# Erdős #470 — primitive weird numbers of the form 2^k·p·q·r·s up to 2^50

**Claim.** There are exactly **200** primitive weird numbers
`n = 2^k · p · q · r · s` with `k ≥ 1`, `p < q < r < s` distinct odd
primes, and `n ≤ 2^50 = 1125899906842624`. They are listed in
`terms.txt` (columns `n k p q r s Delta`, where
`Delta = sigma(n) − 2n`), sorted by `n`.

This is a finite census about even numbers. It does not decide whether
odd weird numbers exist or whether there are infinitely many primitive
weird numbers, the two questions of Erdős problem #470 ($10 prize).

## Prior work and credit

- **sen-ltd** (`sen-ltd/weird-numbers`, 19 Dec 2026) classified every
  integer below 2^36; 52 numbers of this shape lie below 2^36
  (OEIS A258884 b-file had 24).
- **David Balsa** (`davidbp87-droid/erdos-470-primitive-weird-2kpqrs-2pow46`,
  erdosproblemaday `lyls7l`, VERIFIED 27 Dec 2026) extended completeness
  to 2^46 (82 numbers), and
  (`...-2pow48`, `vfs4u3`, VERIFIED 27 Dec 2026) to 2^48 (96 numbers,
  343,676,490 candidates examined). The key reduction — `n/s` must be
  deficient, which bounds `s` — is his, and is used here with credit.
- Classical context: Amato–Hasler–Melfi–Parton (arXiv:1803.00324);
  OEIS A002975, A258884. Individual terms may already appear in the
  literature; what is new here is completeness up to 2^50. A web/GitHub
  search on 28 Dec 2026 found no census of this shape beyond 2^48.

Of the 200 terms, 104 lie in (2^48, 2^50]; 98 of them have `k=4`
(mostly the family `p=59, q=67`), a family that only enters the range
just above 2^48, which is why the count jumps from 96 to 200.

## Method

`census470.c` (own implementation) enumerates every candidate forced
by the reduction above: writing `m = n/s = 2^k p q r`, primitivity
forces every maximal proper divisor to be deficient, in particular
`sigma(m) < 2m`; abundance of `n` then forces
`s < sigma(m)/(2m − sigma(m))`, together with `r < s` and `m·s ≤ 2^50`.
For each of the 909,108,497 candidates it decides semiperfectness
exactly: `n` is semiperfect iff `Delta = sigma(n) − 2n` is a subset sum
of proper divisors, iff `Delta = Σ_e e·t_e` over `e | p q r s` with
`0 ≤ t_e ≤ 2^(k+1)−1` (top coefficient `≤ 2^k−1`), decided by exact
bounded-knapsack recursion. The full completeness argument is in the
header comment of `census470.c`.

## Verification

Controls first (the program must reproduce the published censuses):

```
gcc -O3 -march=native -o census470 census470.c
./census470 36   # 52 terms, 1,002,016 candidates
./census470 46   # 82 terms
./census470 48   # 96 terms, 343,676,490 candidates (matches Balsa)
./census470 50   # 200 terms, 909,108,497 candidates (~6.5 min, 1 core)
```

Independent term check (different method: exact bitset subset-sum over
all proper divisors, maximal divisors checked deficient, controls
12/20 semiperfect and 70 weird):

```
python3 verify_terms.py terms.txt
# controls PASS (12,20 semiperfect; 70 weird)
# PASS 200 terms verified independently; counts <=2^36/2^46/2^48/2^50: 52/82/96/200
```

## Disclosure

Prepared by Aleznox with AI assistance (Muse, Meta). The mathematics
was not personally checked by a human mathematician; no peer review.
Code and data under MIT license (see `LICENSE`).
