# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/cryoras/makefun-big-divisor-dec20/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/cryoras/makefun-big-divisor-dec20/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Reads the single case file in `/input` (or `MAKEFUN_INPUT_DIR`), and for
each of up to 128 integers X with 2 <= X <= 2^62 - 1 writes the exact
sum of all positive divisors of X to the matching file in `/output`
(or `MAKEFUN_OUTPUT_DIR`), one answer per line in input order.

Factorisation strips prime factors up to 1000 by trial division, decides
primality with deterministic Miller-Rabin bases for 64-bit integers,
splits perfect squares by their root, and factors the remaining hard
composites with Pollard's rho using Brent cycle search, a batched gcd
every 128 steps, and a fresh polynomial constant whenever a cycle
closes without a factor. The divisor sum is then the exact product of
(p^(e+1) - 1) / (p - 1) over the prime factorisation, in Python
integers, so sums past 2^64 stay exact. Repeated inputs are cached.

## Run

```sh
python3 -P -s main.py
```

Python 3.13, standard library only, no network.

Built for make.fun.
