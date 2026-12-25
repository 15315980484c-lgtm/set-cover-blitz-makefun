"""Tests for main.solve_one against brute force, plus file I/O.

Run: python3 test_main.py
"""

import os
import random
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from main import solve_one


def brute(u, masks):
    # BFS over reachable unions, level by level (independent oracle).
    full = (1 << u) - 1
    if full == 0:
        return 0
    masks = list({m for m in masks if m})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    masks = [m for m in masks
             if not any(m != k and m | k == k for k in masks)]
    seen = {0}
    frontier = {0}
    for r in range(1, len(masks) + 1):
        nxt = set()
        for union in frontier:
            for m in masks:
                new = union | m
                if new == full:
                    return r
                if new not in seen:
                    seen.add(new)
                    nxt.add(new)
        frontier = nxt
        if not frontier:
            break
    return -1


def mask_of(elems):
    m = 0
    for e in elems:
        m |= 1 << e
    return m


def check(u, masks):
    got = solve_one(u, list(masks))
    want = brute(u, masks)
    assert got == want, (u, masks, got, want)


def test_edges():
    check(1, [0])                      # empty subset only -> -1
    check(1, [1])                      # single element covered
    check(1, [0, 1, 1, 0])             # duplicates and empties
    assert solve_one(40, [(1 << 40) - 1]) == 1   # whole universe, one subset
    assert solve_one(40, [(1 << 39) - 1]) == -1  # element 39 in no subset
    assert solve_one(40, [1 << i for i in range(40)] + [0] * 24) == 40
    check(5, [mask_of([0, 1]), mask_of([2, 3])])        # 4 uncovered -> -1
    # Greedy trap: two halves vs one big overlapping subset.
    check(14, [mask_of(range(7)), mask_of(range(7, 14)),
               mask_of([0, 1, 2, 3, 7, 8, 9, 10])])
    # Chain of pairs: optimum overlaps.
    check(13, [mask_of([i, i + 1]) for i in range(12)])
    # Star: pairs sharing element 0.
    check(10, [mask_of([0, i]) for i in range(1, 10)])
    # Identical element membership (implied-element reduction).
    check(4, [mask_of([0, 1, 2]), mask_of([0, 1, 3]), mask_of([2, 3])])
    check(3, [mask_of([0, 1]), mask_of([0, 1, 2])])     # dominated subset
    # Empty universe is outside the spec (U >= 1) but must not crash.
    assert solve_one(0, []) == 0


def test_random_small():
    rng = random.Random(20261225)
    trials = 0
    for _ in range(8000):
        u = rng.randint(1, 13)
        m = rng.randint(1, 15)
        style = rng.randrange(3)
        masks = []
        for _ in range(m):
            if style == 0:      # fixed subset size
                k = rng.randint(0, min(u, 6))
                masks.append(mask_of(rng.sample(range(u), k)))
            elif style == 1:    # per-element chance
                p = rng.choice([0.1, 0.25, 0.5, 0.8])
                masks.append(mask_of([e for e in range(u) if rng.random() < p]))
            else:               # planted partition plus noise
                masks.append(mask_of(rng.sample(range(u), rng.randint(0, u))))
        check(u, masks)
        trials += 1
    # Larger but still brute-forceable, denser instances.
    for _ in range(300):
        u = rng.randint(14, 19)
        m = rng.randint(10, 19)
        masks = [mask_of(rng.sample(range(u), rng.randint(2, 8)))
                 for _ in range(m)]
        check(u, masks)
        trials += 1
    print(f"random brute-force trials: {trials}")


def test_file_io():
    # Brief-style batch: answers 2 and -1, via MAKEFUN_*_DIR file I/O.
    text = "2\n4 3\n2 0 1\n2 2 3\n3 0 1 2\n3 2\n1 0\n1 1\n"
    with tempfile.TemporaryDirectory() as tmp:
        in_dir = os.path.join(tmp, "in")
        out_dir = os.path.join(tmp, "out")
        os.makedirs(in_dir)
        with open(os.path.join(in_dir, "case1.in"), "w") as f:
            f.write(text)
        env = dict(os.environ, MAKEFUN_INPUT_DIR=in_dir,
                   MAKEFUN_OUTPUT_DIR=out_dir)
        here = os.path.dirname(os.path.abspath(__file__))
        subprocess.run([sys.executable, "-P", "-s",
                        os.path.join(here, "main.py")],
                       env=env, check=True, timeout=10)
        with open(os.path.join(out_dir, "case1.out")) as f:
            assert f.read() == "2\n-1\n", "unexpected output file"


if __name__ == "__main__":
    test_edges()
    test_random_small()
    test_file_io()
    print("all tests passed")
