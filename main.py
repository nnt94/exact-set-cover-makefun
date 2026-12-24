import os
import random
import sys


def solve_case(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Dedupe, drop empty, largest first.
    sets = sorted({m for m in masks if m}, key=int.bit_count, reverse=True)
    if sets[0] == full:
        return 1
    maxsz = sets[0].bit_count()

    deg = [0] * U
    by_elem = [[] for _ in range(U)]
    for m in sets:
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            deg[e] += 1
            by_elem[e].append(m)
            x ^= b
    # Drop dominated sets: a subset of another set is never needed, and
    # a dominator must contain the set's rarest element.
    kept = []
    for m in sets:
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
        ms = m.bit_count()
        for k in by_elem[rare]:
            if k.bit_count() > ms and not m & ~k:
                break
        else:
            kept.append(m)
    sets = kept

    # Renumber elements by conflict size (how many elements share a set
    # with them), then degree. Low bits are the most constrained
    # elements: the packing bound and the branching choice both take
    # the lowest uncovered bit first.
    conflict0 = [0] * U
    for m in sets:
        x = m
        while x:
            b = x & -x
            conflict0[b.bit_length() - 1] |= m
            x ^= b
    order = sorted(
        range(U), key=lambda e: (conflict0[e].bit_count(), deg[e])
    )
    remap = [0] * U
    for new, old in enumerate(order):
        remap[old] = 1 << new
    rsets = []
    for m in sets:
        nm = 0
        x = m
        while x:
            b = x & -x
            nm |= remap[b.bit_length() - 1]
            x ^= b
        rsets.append(nm)
    sets = rsets

    cover = [[] for _ in range(U)]
    conflict = [0] * U
    for m in sets:
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            cover[e].append(m)
            conflict[e] |= m
            x ^= b
    cover = [tuple(c) for c in cover]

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

    # Greedy upper bound, plus shuffled-order restarts (ties in the
    # greedy choice break differently each restart).
    def greedy(pool):
        unc = full
        c = 0
        while unc:
            best = 0
            bg = -1
            for m in pool:
                g = (m & unc).bit_count()
                if g > bg:
                    bg = g
                    best = m
            unc &= ~best
            c += 1
        return c

    ub = greedy(sets)
    rng = random.Random(1234567)
    pool = list(sets)
    for _ in range(10):
        rng.shuffle(pool)
        v = greedy(pool)
        if v < ub:
            ub = v

    lb = packing(full, ub - 1)
    t = (U + maxsz - 1) // maxsz
    if t > lb:
        lb = t
    acc = 0
    for i, m in enumerate(sets, 1):
        acc += m.bit_count()
        if acc >= U:
            if i > lb:
                lb = i
            break
    if lb >= ub:
        return ub

    best = [ub]
    memo = {}

    def dfs(uncovered, chosen, cover=cover, conflict=conflict,
            memo=memo, best=best, maxsz=maxsz):
        if not uncovered:
            if chosen < best[0]:
                best[0] = chosen
            return
        seen = memo.get(uncovered, 99)
        if seen <= chosen:
            return
        pc = uncovered.bit_count()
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
                if (m & uncovered).bit_count() >= min_gain:
                    child = uncovered & ~m
                    if not child:
                        best[0] = chosen + 1
                        return
                    e2 = (child & -child).bit_length() - 1
                    cpc = child.bit_count()
                    for m2 in cover[e2]:
                        if (m2 & child).bit_count() == cpc:
                            best[0] = chosen + 2
                            return
            return
        # Each pick must add enough new elements or the rest cannot
        # finish within d sets.
        min_gain = pc - (d - 1) * maxsz
        if chosen <= 2:
            # Near the root, branch on the most constrained of the
            # first few uncovered elements (fewest viable sets).
            cands = None
            x = uncovered
            scanned = 0
            while x and scanned < 3:
                b = x & -x
                e = b.bit_length() - 1
                x ^= b
                scanned += 1
                cur = [m for m in cover[e]
                       if (m & uncovered).bit_count() >= min_gain]
                if cands is None or len(cur) < len(cands):
                    cands = cur
                    if len(cur) <= 1:
                        break
        else:
            e = (uncovered & -uncovered).bit_length() - 1
            cands = [m for m in cover[e]
                     if (m & uncovered).bit_count() >= min_gain]
        for m in cands:
            dfs(uncovered & ~m, chosen + 1)
            if need >= best[0] - chosen:
                return

    dfs(full, 0)
    return best[0]


def solve(data):
    it = iter(map(int, data.split()))
    try:
        T = next(it)
    except StopIteration:
        return ""
    out = []
    for _ in range(T):
        U = next(it)
        M = next(it)
        masks = []
        for _ in range(M):
            k = next(it)
            m = 0
            for _ in range(k):
                m |= 1 << next(it)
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
