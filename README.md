# Divisor Sum Sprint: Fastest Python

![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/benzplay/makefun-divisor-sum-sprint/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/benzplay/makefun-divisor-sum-sprint/reward.svg)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` (Python 3.13, standard library only) reads the single input
file in `MAKEFUN_INPUT_DIR` (fallback `/input`): a count `N` (1..128)
followed by `N` integers `X` with `2 <= X <= 2^62 - 1`. For each `X`
it writes sigma(X), the exact sum of all positive divisors, one per
line, to the same basename with a `.out` suffix in
`MAKEFUN_OUTPUT_DIR` (fallback `/output`).

## How it works

- Small prime factors are stripped first (primes below 1000, grouped
  into primorial chunks so one C-level gcd tests dozens of primes at
  once), which finishes smooth numbers and prime powers of small
  primes outright. Split-off factors inherit the stripping, so it is
  only ever done once per input.
- Perfect squares are split with `math.isqrt`, so a square of a large
  prime never reaches the factor search.
- Primality is decided by Miller-Rabin with the seven bases that are
  deterministic for every integer below 2^64, so strong pseudoprimes
  and Carmichael numbers are still recognised as composite.
- Remaining composites first get a short Fermat probe, which catches
  close factor pairs immediately, and are otherwise split with
  Pollard's rho in Brent's form, batching 256 steps between gcds; if
  a polynomial cycle closes
  without a factor (the classic `x^2 + 1` trap), it retries with the
  next constant.
- Sigma is multiplicative: it is assembled from the prime
  factorisation as a product of `(p^(e+1) - 1) / (p - 1)`, in exact
  integer arithmetic at any size. Repeated inputs are cached.

## License

MIT. See [LICENSE](LICENSE).
