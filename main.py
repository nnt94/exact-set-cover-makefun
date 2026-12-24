import os
import sys

BC = int.bit_count


def solve_case(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Dedupe, drop empty, largest first.
    sets = sorted({m for m in masks if m}, key=BC, reverse=True)
    if sets[0] == full:
        return 1
    sizes = [BC(m) for m in sets]
    maxsz = sizes[0]

    # One pass: degree, sets per element, conflict mask per element.
    deg = [0] * U
    by_elem = [[] for _ in range(U)]
    conflict0 = [0] * U
    for m, sz in zip(sets, sizes):
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            deg[e] += 1
            by_elem[e].append((sz, m))
            conflict0[e] |= m
            x ^= b
    # Drop dominated sets: a subset of another set is never needed, and
    # a dominator must contain the set's rarest element.
    kept = []
    kept_sizes = []
    for m, sz in zip(sets, sizes):
        x = m
        rare = -1
        rare_deg = 1 << 30
        while x:
            b = x & -x
            e = b.bit_length() - 1
            if deg[e] < rare_deg:
                rare_deg = deg[e]
                rare = e
            x ^= b
        for ksz, k in by_elem[rare]:
            if ksz > sz and not m & ~k:
                break
        else:
            kept.append(m)
            kept_sizes.append(sz)
    sets = kept
    sizes = kept_sizes

    # Renumber elements by conflict size (how many elements share a set
    # with them), then degree. Low bits are the most constrained
    # elements: the packing bound and the branching choice both take
    # the lowest uncovered bits first.
    order = sorted(range(U), key=lambda e: (BC(conflict0[e]), deg[e]))
    remap_idx = [0] * U
    for new, old in enumerate(order):
        remap_idx[old] = new
    rsets = []
    cover = [[] for _ in range(U)]
    cover_sz = [[] for _ in range(U)]
    conflict = [0] * U
    for m, sz in zip(sets, sizes):
        nm = 0
        idxs = []
        x = m
        while x:
            b = x & -x
            e = remap_idx[b.bit_length() - 1]
            idxs.append(e)
            nm |= 1 << e
            x ^= b
        rsets.append(nm)
        for e in idxs:
            cover[e].append(nm)
            cover_sz[e].append(sz)
            conflict[e] |= nm
    sets = rsets
    cover = [tuple(c) for c in cover]
    cover_sz = [tuple(c) for c in cover_sz]
    deg2 = [len(c) for c in cover]

    def packing(uncovered, limit):
        # Greedy maximal set of elements no two of which share a subset:
        # each needs its own subset in any cover. Stops past limit.
        avail = uncovered
        cnt = 0
        while avail:
            b = avail & -avail
            cnt += 1
            if cnt > limit:
                return cnt
            avail &= ~conflict[b.bit_length() - 1]
        return cnt

    # Greedy upper bound. Restarts rotate the pool order so greedy ties
    # break differently; a restart stops as soon as it cannot beat ub.
    def greedy(pool, limit):
        unc = full
        c = 0
        pc = U
        while unc:
            if c + (pc + maxsz - 1) // maxsz >= limit:
                return limit
            best = 0
            bg = -1
            for m in pool:
                g = BC(m & unc)
                if g > bg:
                    bg = g
                    best = m
            unc &= ~best
            pc -= bg
            c += 1
        return c

    ub = greedy(sets, 99)
    lb = packing(full, ub - 1)
    t = (U + maxsz - 1) // maxsz
    if t > lb:
        lb = t
    acc = 0
    for i, sz in enumerate(sizes, 1):
        acc += sz
        if acc >= U:
            if i > lb:
                lb = i
            break
    if lb >= ub:
        return ub
    nsets = len(sets)
    for s in range(30):
        if ub <= lb:
            break
        r = (s * 13 + 7) % nsets
        v = greedy(sets[r:] + sets[:r], ub)
        if v < ub:
            ub = v
    if lb >= ub:
        return ub

    best = [ub]
    memo = {}

    def dfs(uncovered, chosen, cover=cover, cover_sz=cover_sz,
            conflict=conflict, deg2=deg2, memo=memo, best=best,
            maxsz=maxsz, bc=BC):
        if not uncovered:
            if chosen < best[0]:
                best[0] = chosen
            return
        seen = memo.get(uncovered, 99)
        if seen <= chosen:
            return
        pc = bc(uncovered)
        need = (pc + maxsz - 1) // maxsz
        d = best[0] - 1 - chosen  # sets usable while still beating best
        if need > d:
            if chosen < seen:
                memo[uncovered] = chosen
            return
        # Packing bound, early exit once it beats d.
        avail = uncovered
        p = 0
        while avail:
            b = avail & -avail
            p += 1
            if p > d:
                if chosen < seen:
                    memo[uncovered] = chosen
                return
            avail &= ~conflict[b.bit_length() - 1]
        if p > need:
            need = p
        memo[uncovered] = chosen
        if d <= 2:
            # Finish in one or two sets, nested loops instead of
            # recursing into the cheapest levels of the tree.
            e = (uncovered & -uncovered).bit_length() - 1
            if d == 1:
                for m in cover[e]:
                    if not uncovered & ~m:
                        best[0] = chosen + 1
                        return
                return
            min_gain = pc - maxsz
            for m in cover[e]:
                if bc(m & uncovered) >= min_gain:
                    child = uncovered & ~m
                    if not child:
                        best[0] = chosen + 1
                        return
                    e2 = (child & -child).bit_length() - 1
                    cpc = bc(child)
                    for m2 in cover[e2]:
                        if bc(m2 & child) == cpc:
                            best[0] = chosen + 2
                            return
            return
        # Each pick must add enough new elements or the rest cannot
        # finish within d sets. Branch on the most constrained of the
        # first three uncovered elements (fewest viable sets).
        min_gain = pc - (d - 1) * maxsz
        if min_gain <= 1:
            # Every set containing the branch element is viable; pick
            # the lowest-degree of the first three uncovered elements.
            x = uncovered
            scanned = 0
            e = -1
            bd = 1 << 30
            while x and scanned < 3:
                b = x & -x
                ee = b.bit_length() - 1
                x ^= b
                scanned += 1
                if deg2[ee] < bd:
                    bd = deg2[ee]
                    e = ee
            cands = cover[e]
        else:
            cands = None
            x = uncovered
            scanned = 0
            while x and scanned < 3:
                b = x & -x
                e = b.bit_length() - 1
                x ^= b
                scanned += 1
                if cands is None:
                    cands = [m for m, sz in zip(cover[e], cover_sz[e])
                             if sz >= min_gain
                             and bc(m & uncovered) >= min_gain]
                    if len(cands) <= 1:
                        break
                else:
                    # Only a strictly smaller viable set matters; stop
                    # counting once this element cannot beat the best.
                    cur = []
                    cap = len(cands)
                    for m, sz in zip(cover[e], cover_sz[e]):
                        if sz >= min_gain and bc(m & uncovered) >= min_gain:
                            cur.append(m)
                            if len(cur) >= cap:
                                break
                    if len(cur) < cap:
                        cands = cur
                        if len(cur) <= 1:
                            break
        for m in cands:
            dfs(uncovered & ~m, chosen + 1)
            if need >= best[0] - chosen:
                return

    dfs(full, 0)
    return best[0]


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    T = nums[0]
    i = 1
    out = []
    for _ in range(T):
        U = nums[i]
        M = nums[i + 1]
        i += 2
        masks = []
        for _ in range(M):
            k = nums[i]
            i += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[i]
                i += 1
            masks.append(m)
        out.append(str(solve_case(U, masks)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
