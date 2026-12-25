"""Exact minimum set cover in least CPU (v2).

Per instance (U <= 40 elements, M <= 64 subsets, both as Python int bitmasks):

  * drop empty / duplicate / dominated subsets (a subset contained in another
    is never needed);
  * renumber elements by increasing degree, so the rarest uncovered element
    is always the lowest set bit of the uncovered mask;
  * upper bound: greedy cover with redundant picks stripped;
  * lower bounds: the smallest d whose d largest subset sizes add up to the
    uncovered count, and greedy maximal packings (elements no two of which
    share a subset -- each needs its own subset);
  * proof: iterative-deepening DFS for a cover of lb, lb+1, ... subsets.
    Branch on the rarest uncovered element; candidates are the subsets
    holding it, ordered by new coverage (ties: coverage of rare elements),
    filtered by the gain the size bound requires, dominated candidates
    skipped.  Branch i bans candidates 0..i-1 (partition branching: a cover
    is counted under the first candidate it uses, so no permutation of the
    same cover is re-explored), and failed (uncovered, banned) states are
    memoised with the largest depth that failed.

The grader gives one file /input/<id>.in and expects /output/<id>.out;
without an /input directory the program falls back to stdin/stdout.
"""

import os
import sys

sys.setrecursionlimit(10000)


def solve_one(U, masks_in):
    if U == 0:
        return 0
    full = (1 << U) - 1
    union = 0
    for m in masks_in:
        union |= m
    if union != full:
        return -1

    # Maximal subsets only, largest first.
    uniq = list({m for m in masks_in if m})
    uniq.sort(key=int.bit_count, reverse=True)
    masks = []
    sizes = []
    for m in uniq:
        s = m.bit_count()
        for k, ks in zip(masks, sizes):
            if ks > s and m & ~k == 0:
                break
        else:
            masks.append(m)
            sizes.append(s)

    # Element degrees, then renumber elements rarest-first.
    deg = [0] * U
    for m in masks:
        mm = m
        while mm:
            b = mm & -mm
            deg[b.bit_length() - 1] += 1
            mm ^= b
    perm = sorted(range(U), key=lambda e: deg[e])
    newpos = [0] * U
    for ni, oe in enumerate(perm):
        newpos[oe] = ni
    rmasks = []
    for m in masks:
        nm = 0
        mm = m
        while mm:
            b = mm & -mm
            nm |= 1 << newpos[b.bit_length() - 1]
            mm ^= b
        rmasks.append(nm)
    masks = rmasks
    deg = [deg[perm[i]] for i in range(U)]

    elem_cands = [[] for _ in range(U)]  # element -> [(subset index, mask)]
    conflict = [0] * U  # element -> elements sharing a subset with it
    score = [0.0] * len(masks)  # rarity score, candidate tie-break
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            elem_cands[e].append((i, m))
            conflict[e] |= m
            score[i] += 1.0 / deg[e]
            mm ^= b

    # top_sums[d] = total size of the d largest subsets.
    top_sums = [0]
    for s in sorted(sizes, reverse=True):
        top_sums.append(top_sums[-1] + s)

    # Greedy maximal packings under several element orders; keep the four
    # largest.  |packing & uncovered| is a lower bound at every node.
    orders = [sorted(range(U), key=lambda e: conflict[e].bit_count()),
              list(range(U))]
    seed = 0x9E3779B9 ^ full ^ (len(masks) << 7)
    for _ in range(8):
        order = list(range(U))
        for i in range(U - 1, 0, -1):
            seed = (seed * 6364136223846793005 + 1442695040888963407) & (
                (1 << 64) - 1)
            j = (seed >> 33) % (i + 1)
            order[i], order[j] = order[j], order[i]
        orders.append(order)
    packings = []
    seen = set()
    for order in orders:
        blocked = 0
        pack = 0
        for e in order:
            if not (blocked >> e) & 1:
                pack |= 1 << e
                blocked |= conflict[e]
        if pack not in seen:
            seen.add(pack)
            packings.append(pack)
    packings.sort(key=int.bit_count, reverse=True)
    packings = packings[:4]

    # Greedy upper bound, redundant picks stripped.
    unc = full
    picks = []
    while unc:
        gains = [(m & unc).bit_count() for m in masks]
        i = gains.index(max(gains))
        picks.append(masks[i])
        unc &= ~masks[i]
    i = 0
    while i < len(picks):
        rest = 0
        for j, p in enumerate(picks):
            if j != i:
                rest |= p
        if rest == full:
            picks.pop(i)
        else:
            i += 1
    ub = len(picks)

    lb = 0
    while top_sums[lb] < U:
        lb += 1
    for p in packings:
        c = p.bit_count()
        if c > lb:
            lb = c
    if lb >= ub:
        return ub

    failed = {}

    def dfs(unc, pop, depth, banned):
        if unc == 0:
            return True
        if depth == 0 or pop > top_sums[depth]:
            return False
        for p in packings:
            if (p & unc).bit_count() > depth:
                return False
        key = (unc << 64) | banned
        if failed.get(key, -1) >= depth:
            return False
        e = (unc & -unc).bit_length() - 1  # rarest uncovered element
        need = pop - top_sums[depth - 1]
        cands = []
        for i, m in elem_cands[e]:
            if (banned >> i) & 1:
                continue
            cov = m & unc
            g = cov.bit_count()
            if g >= need:
                cands.append((g, score[i], i, cov))
        if not cands:
            failed[key] = depth
            return False
        cands.sort(reverse=True)
        ban = banned
        tried = []
        for g, _sc, i, cov in cands:
            dominated = False
            for t in tried:
                if cov & ~t == 0:
                    dominated = True
                    break
            if dominated:
                ban |= 1 << i
                continue
            tried.append(cov)
            if dfs(unc & ~cov, pop - g, depth - 1, ban):
                return True
            ban |= 1 << i
        if failed.get(key, -1) < depth:
            failed[key] = depth
        return False

    for k in range(lb, ub):
        if dfs(full, U, k, 0):
            return k
    return ub


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            masks.append(mask)
        out.append(str(solve_one(U, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as f:
            data = f.read()
        result = solve(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", out_name), "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
