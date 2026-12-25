# Set Cover Blitz — exact minimum set cover, fast

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) [![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/15315980484c-lgtm/set-cover-blitz-makefun/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) [![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/15315980484c-lgtm/set-cover-blitz-makefun/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

`main.py` reads a batch of set-cover instances (T instances; universe
U ≤ 40, M ≤ 64 subsets each) from the single file in the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`) and writes one answer per line to
the matching `.out` file in the output directory (`MAKEFUN_OUTPUT_DIR`,
default `/output`): the exact minimum number of subsets covering the
universe, or `-1` when some element is in no subset.

## Method

Subsets are Python-int bitmasks. Per instance:

- preprocessing removes empty/duplicate subsets, dominated subsets, and
  implied elements (an element contained in every subset that contains
  another element), iterating to a fixed point;
- a greedy cover (plus a rare-element-weighted variant) gives an upper
  bound;
- lower bounds come from the largest subset sizes, a packing of
  elements no two of which share a subset, and a fractional-packing
  (LP-dual) weighting computed in several element orders;
- if the bounds do not meet, iterative deepening runs a memoized
  depth-first decision search for r = lower bound, lower bound + 1, …:
  it branches on the uncovered element contained in the fewest subsets,
  tries candidate subsets largest-first with dominated parts dropped,
  and prunes with the size bound, the packing bound, and a
  failed-state memo.

## Tests

`python3 test_main.py` checks the solver against an independent
brute-force oracle on thousands of random small instances plus edge
cases (empty/duplicate subsets, whole-universe subset, impossible
instances, greedy traps, chains, stars), and verifies the file I/O
contract end to end.
