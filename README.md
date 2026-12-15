# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fikrichn/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fikrichn/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Pure-Python factorization of up to 128 integers in `2 .. 2⁶²−1`
(the factorer itself is correct for all `n < 2⁶⁴`).
For each input number the output is one line with its prime factors
in ascending order, space separated, with multiplicity
(e.g. `360` → `2 2 2 3 3 5`). A prime prints itself.

## Algorithm

Each number goes through a cheap-to-expensive pipeline, so easy
numbers never pay for the heavy machinery:

1. **Factor 2** is stripped with a trailing-zero bit trick.
2. **Trial division** by the primes up to 1000, skipped in bulk:
   the odd small primes are precomputed as two primorial products,
   and `gcd(n, product) == 1` (C speed) proves a whole block of
   primes does not divide `n`. Only a block that shares a factor
   is walked prime by prime. A leftover below 10⁶ after this stage
   is certainly prime.
3. **Deterministic Miller–Rabin** for `n < 2⁶⁴` using Sinclair's
   seven bases `{2, 325, 9375, 28178, 450775, 9780504, 1795265022}`
   (three bases `{2, 7, 61}` below 4,759,123,141), so primes are
   certified, never guessed.
4. **Pollard's rho with Brent cycle detection** splits the remaining
   composites: one polynomial evaluation `y = (y² + c) mod n` per
   step, the product of differences accumulated over batches of 128
   steps between `gcd` calls, and the inner loop unrolled ×8 with
   the batch product reduced only every 8 steps. The seed and
   polynomial constant are derived deterministically from `n`
   (splitmix64), with a fresh retry if a polynomial degenerates.
   Perfect squares are split instantly via `isqrt`, which also
   handles prime squares `p²` that are rho's worst case.

Factoring is **serial by default**: the grader runs on a single CPU
with a 0.75 s per-case cap and rejects runs whose wall/CPU ratio
exceeds 1.15, so a fork pool would only add overhead there.
Parallel factoring is available as an explicit opt-in for
multi-core machines: set `CRACK128_PARALLEL=1` and, when a batch
contains at least eight genuinely hard composites, they are factored
with a `multiprocessing` fork pool (one number per task, so slow
numbers don't block the rest); anything cheap is finished inline,
and any pool failure falls back to serial factoring.
`CRACK128_SERIAL=1` forces serial mode even if parallel is enabled.

The core is a plain function, independent of I/O:

```python
from main import factor, factor_many
factor(18446744073709551615)   # [3, 5, 17, 257, 641, 65537, 6700417]
```

## Running

```sh
python3 main.py            # read integers from stdin, write to stdout
echo "12 97 561" | python3 main.py
# 2 2 3
# 97
# 3 11 17

python3 main.py input.txt output.txt
```

Grader contract: the program reads `/input/<id>.in` — line 1 is
`N` (1–128), followed by `N` integers in `2 .. 2⁶²−1`, one per
line — and writes `/output/<id>.out` with `N` lines, each holding
that number's prime factors in ascending order, separated by single
spaces. When an `/input` directory containing `*.in` files exists,
every such file is processed this way into the matching
`/output/<id>.out`. Integers in an input may be separated by any
whitespace; a leading count token `N` followed by exactly `N`
numbers is treated as the count prefix rather than data, which also
makes the stdin sample above (`3` / `360` / `999999937` /
`1000000016000000063`) work unchanged.

## License

MIT — see [LICENSE](LICENSE).
