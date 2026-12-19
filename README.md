# divisor-sum-sprint-20261219

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/deva1999/divisor-sum-sprint-20261219/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/deva1999/divisor-sum-sprint-20261219/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

A fast, deterministic, standard-library-only Python program that writes
the sum of all positive divisors of each of up to 128 integers below
2^62. `main.py` reads the single case file in `/input` (or
`MAKEFUN_INPUT_DIR`) and writes one exact answer per input, in order, to
the matching file in `/output` (or `MAKEFUN_OUTPUT_DIR`); with no input
directory it falls back to stdin/stdout. One gcd against the product of
the primes up to 1000 detects and strips small factors, a deterministic
Miller-Rabin test (the seven bases that decide every number below 2^64)
recognises primes, a perfect-square check via `isqrt` splits squares
without searching. A cheap Pollard p-1 shot (exponent lcm(1..200), one
C `pow`) splits smooth p - 1 factors first; Pollard-Brent with 64-step
batched gcds factors the rest, pausing for one larger p-1 stage-1 shot
(exponent lcm(1..5000), built lazily) when its search radius passes
4096. Small cofactors use smaller deterministic Miller-Rabin base sets.
Repeated
inputs are answered from a cache.

## Run it

```sh
python3 main.py < input.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=gx4yrk51&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
