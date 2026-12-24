# Exact Set Cover: fractional-packing bound + decision search

[![make.fun bounty](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/stfu-onad/setcoverluna-20261224-2202/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/stfu-onad/setcoverluna-20261224-2202/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![make.fun bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/stfu-onad/setcoverluna-20261224-2202/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/stfu-onad/setcoverluna-20261224-2202/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

`main.py` (Python standard library only) reads the single batch file in
`/input` (or `$MAKEFUN_INPUT_DIR`), and writes one exact minimum cover
count per instance (or `-1`) to `/output/<id>.out`. With no input file it
falls back to standard input/output, so the brief's sample runs as
`python3 main.py < sample_in.txt`.

Per instance, subsets are bitmasks over elements renumbered rarest-first,
so the lowest set bit of the uncovered mask is always a rarest uncovered
element. A lower bound combines a counting bound (the largest subsets'
sizes), a greedy packing bound (elements no two of which share a subset),
and a fractional packing bound: dual-feasible element weights from capped
coordinate ascent, whose sum over uncovered elements bounds the subsets
still needed. Then a decision search tries to cover with that many
subsets, one more, and so on: branch on a rarest uncovered element over
the subsets holding it (dominated gains dropped, candidates ordered by
covered weight near the root), prune with the packing, counting and
fractional bounds, and memoize failed uncovered masks. The first feasible
count is the exact optimum.

Verified locally against brute force on 600 small random instances and
against all four public examples in the kit.
