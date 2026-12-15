# Crack 128 Big Numbers: Packed-Rho Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Muspinku/makefun-crack-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Muspinku/makefun-crack-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Prime factorisation of batches of up to 128 integers below 2^62, in pure
Python 3.13 (standard library only), tuned for least CPU time. The program
reads the single batch file in `/input` and writes one line of prime
factors per number, in non-decreasing order, to the matching file in
`/output`.

## How it works

- **Batch-gcd trial division** — one gcd against the primorial of the
  primes below 1000 replaces 168 trial divisions. On a hit, the gcd is
  exactly the product of the distinct small prime factors present, so
  extraction only walks the prime list as far as the largest small
  factor actually present.
- **Deterministic Miller-Rabin** with the fewest proven bases for the
  size at hand (2, 7, 61 below 4.76e9; the first five primes below
  2.16e12; Sinclair's seven bases below 2^64), so strong pseudoprimes to
  small base sets are caught. Leftovers below 1009^2 with no small factor
  are prime outright, and perfect squares split via `isqrt`.
- **Packed Pollard rho** — up to three remaining composites run inside a
  single big integer modulo the product of their moduli. The iteration
  `y -> y^2 + 1` is componentwise, so each packed step advances all of
  them at once and amortises the Python loop overhead that dominates a
  plain rho. Each component keeps its own Brent snapshot schedule with
  doubling windows; the packed snapshot is rebuilt from the components
  by CRT whenever one updates. Solved components leave the pack and
  fresh composites are topped up at batch boundaries, keeping the pack
  full while work remains.

## Run

The grader runs `python3 -P -s main.py` once per test with the batch in
`/input/<id>.in`; answers land in `/output/<id>.out`.
