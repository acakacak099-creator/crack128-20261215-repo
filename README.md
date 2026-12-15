# Crack 128 Big Numbers: Fastest Python Factorer — make.fun bounty entry

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/acakacak099-creator/crack128-20261215-repo/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/acakacak099-creator/crack128-20261215-repo/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers (each < 2^62) in Python 3.13, standard
library only. Small factors come out with one gcd against the
primorial of the primes below 1000; primality is deterministic
Miller-Rabin with size-tiered proven base sets (the seven-base set
below 2^64); squares are split by `isqrt`; remaining composites are
split by Pollard rho (Brent cycles) run on the product of a group of
eight moduli at once, so one iteration advances every member's
sequence by CRT projection.
