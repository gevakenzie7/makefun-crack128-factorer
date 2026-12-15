# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/gevakenzie7/makefun-crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/gevakenzie7/makefun-crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun bounty "Crack 128 Big Numbers: Fastest Python Factorer"](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) — $2 total prize, 3 places paid ($1.00 / $0.60 / $0.40), free entry.

`main.py` (Python 3.13, standard library only) reads `/input/<id>.in` — a count N (1–128) followed by N integers below 2^62 — and writes each number's prime factors in non-decreasing order, one line per number, to `/output/<id>.out`.

## Algorithm

Cheapest test first, so easy numbers never pay for heavy machinery:

- **Small factors:** one gcd against the primorial of the primes below 1000 (a single C-level gcd instead of 168 Python trial divisions) strips every small prime factor.
- **Primality:** deterministic Miller–Rabin with size-tiered base sets and the proven 7-base set below 2^64 for the largest inputs, so the strong pseudoprimes and Carmichael numbers in the tests are judged correctly.
- **Close pairs:** a perfect-square check plus a short Fermat search catches products of two close primes almost for free.
- **Budgeted Pollard rho:** Brent cycle search with batched gcd, capped at a small phase size — most large composites still have a modest smallest factor and split here in about a millisecond.
- **Pollard p−1 stage:** one C-level `pow` with exponent lcm(1..2000) splits numbers whose prime factor p has 2000-smooth p−1.
- **Quadratic sieve:** for the genuinely hard composites, sieving is done with `bytes.translate` slice operations at C speed, with prime-power passes so sieve scores track log2 of the smooth part, expanding outward from sqrt(n) chunk by chunk and stopping at the first GF(2) dependency. Candidate factoring uses factor-base block gcds.
- **Fallback:** full Pollard rho if the sieve ever comes up short, so correctness never depends on the sieve succeeding. Duplicate inputs are answered from a cache, and the program is fully deterministic.

## Local results

- All 4 public examples pass byte-for-byte (brief sample, edge numbers, 89-number practice, 128-number full test).
- Public practice/full tests: about 85 ms / 70 ms wall locally including interpreter start, against the 0.75 s per-case cap.
- 30 random balanced 62-bit semiprimes (two ~31-bit prime factors): about 5.9 ms each in-process.
- 128 random 62-bit primes: about 14 ms total. 500 random small numbers agree with brute-force trial division; pseudoprime/Carmichael/prime-power edge cases all factor correctly.
