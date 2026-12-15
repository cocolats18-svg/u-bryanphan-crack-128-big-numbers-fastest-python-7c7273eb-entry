# Crack 128 Big Numbers — Fastest Python Solver

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/cocolats18-svg/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/cocolats18-svg/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 (`main.py`, Python 3.13, standard
library only), reading `/input/<id>.in` and writing `/output/<id>.out`.

Algorithm portfolio: strip small primes, exact square/cube checks, a few Fermat steps for close prime pairs,
deterministic Miller–Rabin tiered by size (2/7/61 below 4.76e9,
2/3/5/7/11 below 2.16e12, the seven-base set below 2^64 above that),
a short Pollard–Brent rho run with batch gcd, then
Pollard p−1 (B=2000 extended to B=6000, batched four numbers at a time
through a product modulus so the exponentiation runs in C `pow`), then
rho resumed to completion. Duplicate inputs are factored once.
