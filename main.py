import os
import sys
from math import ceil

BIT = [1 << i for i in range(64)]


def solve_one(U, masks, deg0):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    masks = list({m for m in masks if m})
    if full in masks:
        return 1
    # Renumber elements rarest-first: the lowest set bit of the uncovered
    # mask is then always a rarest uncovered element, and greedy packing
    # by lowest bit picks rare elements first too.
    order = sorted(range(U), key=deg0.__getitem__)
    newpos = [0] * U
    for i, e in enumerate(order):
        newpos[e] = i
    renumbered = []
    for m in masks:
        nm = 0
        while m:
            lsb = m & -m
            nm |= BIT[newpos[lsb.bit_length() - 1]]
            m ^= lsb
        renumbered.append(nm)
    masks = renumbered
    masks.sort(key=lambda m: -m.bit_count())
    sizes = [m.bit_count() for m in masks]
    # pref[r] = most elements r subsets can cover (counting bound)
    pref = [0]
    for s in sizes:
        pref.append(pref[-1] + s)
    deg = [0] * U
    elem = [[] for _ in range(U)]        # element -> subset indices
    elem_masks = [[] for _ in range(U)]  # element -> subset masks
    co = [0] * U                         # element -> union of subsets holding it
    for i, m in enumerate(masks):
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            deg[e] += 1
            elem[e].append(i)
            elem_masks[e].append(m)
            co[e] |= m
            mm ^= lsb
    lb = 1
    while pref[lb] < U:
        lb += 1
    # Greedy packing bound: elements no two of which share a subset.
    avail = full
    pack = 0
    while avail:
        lsb = avail & -avail
        pack += 1
        avail &= ~co[lsb.bit_length() - 1]
    if pack > lb:
        lb = pack
    # Fractional packing weights (dual feasible): w[e] >= 0 and the weights
    # in any one subset sum to at most 1, so the weight of the uncovered
    # elements lower-bounds the subsets still needed.  Coordinate ascent,
    # first pass capped near 1 / (mean size of subsets holding e) so early
    # elements cannot hog the slack, second pass uncapped.
    w = [0.0] * U
    ss = [0.0] * len(masks)
    caps = [1.15 / (sum(sizes[i] for i in elem[e]) / deg[e]) for e in range(U)]
    for p in range(2):
        for e in range(U):
            d = 2.0
            for i in elem[e]:
                s = 1.0 - ss[i]
                if s < d:
                    d = s
            if p == 0 and d > caps[e]:
                d = caps[e]
            if d > 1e-12:
                w[e] += d
                for i in elem[e]:
                    ss[i] += d
    W = sum(w)
    dual_lb = ceil(W - 1e-9)
    if dual_lb > lb:
        lb = dual_lb

    failed = {}

    # Decision search: can the uncovered elements be covered with r more
    # subsets?  The fractional bound is only tracked near the root, where
    # it prunes whole subtrees; deeper, packing + counting are cheaper.
    def dfs(unc, r, pc, wsum, depth, pref=pref, co=co, elem_masks=elem_masks, w=w):
        if not unc:
            return True
        if r == 0 or pc > pref[r] or (depth <= 2 and wsum > r + 1e-9):
            return False
        if failed.get(unc, -1) >= r:
            return False
        # Packing bound on the uncovered elements.
        avail = unc
        cnt = 0
        while avail:
            lsb = avail & -avail
            cnt += 1
            if cnt > r:
                failed[unc] = r
                return False
            avail &= ~co[lsb.bit_length() - 1]
        # Branch on a rarest uncovered element: every cover uses one of
        # the subsets holding it.
        e = (unc & -unc).bit_length() - 1
        cands = [((g := m & unc).bit_count(), g) for m in elem_masks[e]]
        cands.sort(reverse=True)
        if pc - cands[0][0] > pref[r - 1]:
            failed[unc] = r
            return False
        kept = []
        if depth <= 2:
            todo = []
            for gc, g in cands:
                for kg in kept:
                    if g | kg == kg:  # gain dominated by an earlier candidate
                        break
                else:
                    kept.append(g)
                    gw = 0.0
                    mm = g
                    while mm:
                        lsb = mm & -mm
                        gw += w[lsb.bit_length() - 1]
                        mm ^= lsb
                    if wsum - gw <= r - 1 + 1e-9:
                        todo.append((gw, gc, g))
            todo.sort(reverse=True)
            for gw, gc, g in todo:
                if dfs(unc & ~g, r - 1, pc - gc, wsum - gw, depth + 1):
                    return True
        else:
            for gc, g in cands:
                for kg in kept:
                    if g | kg == kg:
                        break
                else:
                    kept.append(g)
                    if dfs(unc & ~g, r - 1, pc - gc, 0.0, depth + 1):
                        return True
        if failed.get(unc, -1) < r:
            failed[unc] = r
        return False

    k = lb
    while not dfs(full, k, U, W, 0):
        k += 1
    return k


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    data = None
    name = None
    try:
        for fn in os.listdir(in_dir):
            if fn.endswith(".in"):
                name = fn[:-3]
                with open(os.path.join(in_dir, fn), "rb") as f:
                    data = f.read()
                break
    except OSError:
        data = None
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    p = 1
    out = []
    for _ in range(nums[0]):
        U = nums[p]
        M = nums[p + 1]
        p += 2
        masks = []
        deg = [0] * U
        for _ in range(M):
            k = nums[p]
            p += 1
            m = 0
            for _ in range(k):
                e = nums[p]
                p += 1
                m |= BIT[e]
                deg[e] += 1
            masks.append(m)
        out.append(str(solve_one(U, masks, deg)))
    text = "\n".join(out) + "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name + ".out"), "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
