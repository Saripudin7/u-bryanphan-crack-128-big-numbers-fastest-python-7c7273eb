# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Saripudin7/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Saripudin7/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/)

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers below 2^62 into primes, least CPU
time wins.

`main.py` (Python 3.13, standard library only) reads the single
`/input/<id>.in` file (or `$MAKEFUN_INPUT_DIR`) and writes prime
factors, in non-decreasing order, one line per input, to
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`).

Approach: strip prime factors below 5000 with one gcd against their
primorial, recognise prime squares with `isqrt`, decide primality with
a deterministic Miller-Rabin test (tiered first-prime bases for
smaller inputs, the seven bases known to decide every number below
2^64 for large ones), and split the rest with Pollard's rho using
Brent's cycle search and batched gcds. Results are cached so repeated
inputs are free, and everything is deterministic.

Licensed under the MIT License (see `LICENSE`).
