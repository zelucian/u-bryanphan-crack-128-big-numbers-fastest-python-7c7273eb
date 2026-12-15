# Crack 128 Big Numbers: Fastest Python Factorer

![make.fun badge](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![make.fun rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zelucian/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)
![make.fun reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zelucian/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)

A fast pure-Python prime factorizer for batches of up to 128 integers up to
2^62 - 1, built for the
[make.fun bounty: Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

## How it works

- **Batch-gcd trial division**: a single `math.gcd` against the primorial of
  all primes below 1000 (embedded as a hex literal) strips every small
  factor at once, instead of a Python modulo loop over 168 primes.
- **Perfect powers first**: `math.isqrt` and a float cube-root check split
  prime squares and cubes before any primality test or rho run.
- **Deterministic Miller-Rabin** with proven base sets by size, ending in
  the Sorenson-Webster seven bases that decide every integer below 2^64 —
  strong pseudoprimes and Carmichael numbers are handled exactly.
- **Pollard-Brent rho** with batch gcd every 128 steps, an unrolled inner
  loop that accumulates eight differences per modular reduction, and a
  deterministic polynomial sequence (c = 1, 2, ...), so runs are
  byte-identical.
- Duplicate inputs are answered from a cache; input is parsed and output
  written in one shot.

## Run it

The grader runs `python3 -P -s main.py`, reading the single file in
`/input/` and writing the matching file in `/output/`. For a local check,
pipe numbers on stdin instead:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

*Built with Muse.*
