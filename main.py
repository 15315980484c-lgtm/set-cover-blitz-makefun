"""Exact minimum set cover for a batch of instances.

Reads the single file in the input directory (MAKEFUN_INPUT_DIR or /input)
and writes answers to the same-named .out file in the output directory
(MAKEFUN_OUTPUT_DIR or /output).  One line per instance: the fewest
subsets covering the universe, or -1 if some element is in no subset.

Method: bitmask preprocessing (duplicate / dominated subsets and implied
elements removed), a greedy upper bound, lower bounds from subset sizes
and from a packing of elements no two of which share a subset, then
iterative deepening: a memoized depth-first decision search asks whether
r subsets suffice for r = lower bound, lower bound + 1, ...  The search
branches on the uncovered element contained in the fewest subsets and
prunes with the packing bound and a failed-state memo.
"""

import os
import sys


def solve_one(universe_size, masks):
    """Minimum number of masks covering all universe_size bits, or -1."""
    full = (1 << universe_size) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full == 0:
        return 0

    # Drop empty and duplicate subsets.
    masks = list({m for m in masks if m})
    if full in masks:
        return 1

    # Remove implied elements: if every subset containing b also contains
    # a, covering b covers a, so a can be dropped from the universe.
    # Repeat with subset dominance until neither reduction fires; both
    # preserve the minimum cover size.
    while True:
        # Dominated subsets: a subset of another subset is never needed.
        masks.sort(key=int.bit_count, reverse=True)
        kept = []
        for m in masks:
            for k in kept:
                if m | k == k:
                    break
            else:
                kept.append(m)
        masks = kept

        # Element -> bitmask (over subset indices) of subsets holding it.
        elem_sets = [0] * universe_size
        for i, m in enumerate(masks):
            bit = 1 << i
            mm = m
            while mm:
                low = mm & -mm
                elem_sets[low.bit_length() - 1] |= bit
                mm ^= low
        implied = 0
        for a in range(universe_size):
            ea = elem_sets[a]
            for b in range(universe_size):
                # b's subsets all contain a; for equal membership keep
                # only the first such element as the representative.
                if a != b and elem_sets[b] | ea == ea and (
                    elem_sets[b] != ea or b < a
                ):
                    implied |= 1 << a
                    break
        if not implied:
            break
        # Renumber the surviving elements densely.
        remap = {}
        nxt = 0
        for e in range(universe_size):
            if not (implied >> e) & 1:
                remap[e] = nxt
                nxt += 1
        new_masks = []
        for m in masks:
            nm = 0
            mm = m
            while mm:
                low = mm & -mm
                e = low.bit_length() - 1
                if e in remap:
                    nm |= 1 << remap[e]
                mm ^= low
            if nm:
                new_masks.append(nm)
        universe_size = nxt
        full = (1 << universe_size) - 1
        masks = list(set(new_masks))
        if full in masks:
            return 1

    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    max_size = sizes[0]

    # Per-element data: subsets containing it, and the conflict mask
    # (union of those subsets) used for the packing lower bound.
    by_elem = [[] for _ in range(universe_size)]
    for m in masks:
        mm = m
        while mm:
            low = mm & -mm
            by_elem[low.bit_length() - 1].append(m)
            mm ^= low
    conflict = []
    for e in range(universe_size):
        c = 0
        for m in by_elem[e]:
            c |= m
        conflict.append(c)
    # Elements ordered for branching (fewest subsets first) and for
    # packing (smallest conflict first).
    branch_order = sorted(range(universe_size),
                          key=lambda e: (len(by_elem[e]),
                                         -conflict[e].bit_count()))
    pack_order = sorted(range(universe_size), key=lambda e: conflict[e].bit_count())
    for e in range(universe_size):
        by_elem[e].sort(key=int.bit_count, reverse=True)

    pack_items = [(1 << e, conflict[e]) for e in pack_order]
    branch_items = [(1 << e, e) for e in branch_order]

    def packing_bound(uncovered):
        """Elements pairwise sharing no subset: each needs its own subset."""
        count = 0
        rest = uncovered
        for bit, conf in pack_items:
            if rest & bit:
                count += 1
                rest &= ~conf
                if not rest:
                    break
        return count

    # Lower bound: largest subset sizes must add up to the universe,
    # and the packing bound.
    total = 0
    size_bound = 0
    for s in sizes:
        total += s
        size_bound += 1
        if total >= universe_size:
            break
    lower = max(size_bound, packing_bound(full))

    # Greedy upper bound (also a second pass preferring subsets that
    # cover rare elements, scored by sum of inverse degrees).
    def greedy(score):
        uncovered = full
        used = 0
        while uncovered:
            best = 0
            best_score = -1.0
            for m in masks:
                part = m & uncovered
                if part:
                    s = score(part)
                    if s > best_score:
                        best_score = s
                        best = m
            uncovered &= ~best
            used += 1
        return used

    inv_deg = [1.0 / len(by_elem[e]) for e in range(universe_size)]

    def rare_score(part):
        s = 0.0
        while part:
            low = part & -part
            s += inv_deg[low.bit_length() - 1]
            part ^= low
        return s

    upper = greedy(int.bit_count)
    if lower < upper:
        upper = min(upper, greedy(rare_score))
    if lower >= upper:
        return upper

    # Fractional packing (LP-dual) lower bound: give each element a
    # weight so the weights in any one subset sum to at most 1; then
    # the total weight lower-bounds any cover.  Greedily saturate
    # elements in several orders and keep the best total.
    elem_idx = [[] for _ in range(universe_size)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            low = mm & -mm
            elem_idx[low.bit_length() - 1].append(i)
            mm ^= low

    def dual_bound(order):
        cap = [1.0] * len(masks)
        total = 0.0
        for e in order:
            idxs = elem_idx[e]
            w = min(cap[i] for i in idxs)
            if w > 0.0:
                total += w
                for i in idxs:
                    cap[i] -= w
        return total

    orders = [branch_order, branch_order[::-1],
              pack_order, pack_order[::-1]]
    for order in orders:
        total = dual_bound(order)
        bound = int(total - 1e-9) + 1
        if bound > lower:
            lower = bound
            if lower >= upper:
                return upper

    failed = {}  # uncovered mask -> largest r already proved impossible
    sys.setrecursionlimit(10000)

    def can_cover(uncovered, r):
        if not uncovered:
            return True
        if r == 0:
            return False
        if r == 1:
            return any(uncovered | m == m for m in masks)
        seen = failed.get(uncovered)
        if seen is not None and seen >= r:
            return False
        # Cheap size bound, then packing bound.
        if uncovered.bit_count() > r * max_size or packing_bound(uncovered) > r:
            if seen is None or r > seen:
                failed[uncovered] = r
            return False
        # Branch on the uncovered element in the fewest subsets.
        for bit, e in branch_items:
            if uncovered & bit:
                break
        # Candidate subsets through e, reduced to their uncovered parts,
        # largest first, dominated parts dropped.
        parts = []
        for m in by_elem[e]:
            part = m & uncovered
            for p in parts:
                if part | p == p:
                    break
            else:
                parts.append(part)
        parts.sort(key=int.bit_count, reverse=True)
        for part in parts:
            if can_cover(uncovered & ~part, r - 1):
                return True
        if seen is None or r > seen:
            failed[uncovered] = r
        return False

    for r in range(lower, upper):
        if can_cover(full, r):
            return r
    return upper


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        u = nums[pos]
        m = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(m):
            k = nums[pos]
            pos += 1
            mask = 0
            for j in range(pos, pos + k):
                mask |= 1 << nums[j]
            pos += k
            masks.append(mask)
        answers.append(str(solve_one(u, masks)))
    out_name = name.rsplit(".", 1)[0] + ".out" if "." in name else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
