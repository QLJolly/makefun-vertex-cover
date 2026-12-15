# SPDX-License-Identifier: MIT
"""Exact minimum vertex cover size for batches of graphs (N <= 40).

A minimum vertex cover is the complement of a maximum independent
set, and for a bipartite graph Koenig's theorem says its size is the
size of a maximum matching.  Each connected component is therefore
solved by whichever exact method suits it:

* bipartite components: maximum matching (augmenting paths);
* sparse components with a vertex of degree at most 2: branch and
  reduce over bitmasks -- degree-0/1 vertices and degree-2 vertices
  in a triangle are always taken into the independent set, a
  degree-2 vertex whose neighbours are not adjacent branches into
  "take it" versus "take both neighbours", and otherwise the search
  branches on a vertex of maximum degree, splitting components and
  memoising subproblems;
* all other components: maximum clique in the complement graph by
  branch and bound with a greedy-colouring bound (Tomita-style),
  seeded with a greedy independent set.

The program reads the batch from the single ``.in`` file in
``$MAKEFUN_INPUT_DIR`` (default ``/input``) and writes one answer per
graph to the matching ``.out`` file in ``$MAKEFUN_OUTPUT_DIR``
(default ``/output``).
"""
import os
import sys

sys.setrecursionlimit(10000)


def components(adj, mask):
    """Yield the connected components of `mask` as submasks."""
    while mask:
        seed = mask & -mask
        comp = seed
        frontier = seed
        mask ^= seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                nxt |= adj[bit.bit_length() - 1]
                f ^= bit
            frontier = nxt & mask
            comp |= frontier
            mask &= ~frontier
        yield comp


def bipartite_cover(adj, comp):
    """Size of a minimum vertex cover if `comp` is bipartite (the
    size of a maximum matching, by Koenig's theorem), else None."""
    seed = comp & -comp
    black = seed
    white = 0
    colored = seed
    frontier = seed
    cur = black
    on_black = True
    while frontier:
        nxt = 0
        f = frontier
        while f:
            bit = f & -f
            nxt |= adj[bit.bit_length() - 1]
            f ^= bit
        if nxt & cur:
            return None
        nxt &= ~colored
        if not nxt:
            break
        colored |= nxt
        if on_black:
            white |= nxt
            cur = white
        else:
            black |= nxt
            cur = black
        on_black = not on_black
        frontier = nxt
    # Match from the smaller side.
    if black.bit_count() <= white.bit_count():
        left, right = black, white
    else:
        left, right = white, black
    neighbours = {}
    m = left
    while m:
        bit = m & -m
        v = bit.bit_length() - 1
        lst = []
        nb = adj[v] & right
        while nb:
            b = nb & -nb
            lst.append(b.bit_length() - 1)
            nb ^= b
        neighbours[v] = lst
        m ^= bit
    match_right = {}
    matched_left = set()
    for v, lst in neighbours.items():
        for w in lst:
            if w not in match_right:
                match_right[w] = v
                matched_left.add(v)
                break

    def augment(v, seen):
        for w in neighbours[v]:
            if w in seen:
                continue
            seen.add(w)
            if w not in match_right or augment(match_right[w], seen):
                match_right[w] = v
                return True
        return False

    size = len(matched_left)
    for v in neighbours:
        if v not in matched_left and augment(v, set()):
            size += 1
    return size


def alpha_branch(adj, closed, mask):
    """Exact independence number by branch and reduce over bitmasks."""
    memo = {}

    def rec(mask):
        hit = memo.get(mask)
        if hit is not None:
            return hit
        orig = mask
        count = 0
        while True:
            if not mask:
                memo[orig] = count
                return count
            branch_v = -1
            branch_d = -1
            deg2_v = -1
            reduced = False
            m = mask
            while m:
                bit = m & -m
                v = bit.bit_length() - 1
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    # Some maximum independent set contains v.
                    count += 1
                    mask &= ~closed[v]
                    reduced = True
                    break
                if d == 2:
                    a_bit = nb & -nb
                    if adj[a_bit.bit_length() - 1] & (nb ^ a_bit):
                        # v in a triangle: some optimum contains v.
                        count += 1
                        mask &= ~closed[v]
                        reduced = True
                        break
                    if deg2_v < 0:
                        deg2_v = v
                if d > branch_d:
                    branch_d = d
                    branch_v = v
                m ^= bit
            if not reduced:
                break
        # Split off one connected component, if there are several.
        seed = mask & -mask
        comp = seed
        frontier = seed
        rest = mask ^ seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                nxt |= adj[bit.bit_length() - 1]
                f ^= bit
            frontier = nxt & rest
            comp |= frontier
            rest &= ~frontier
        if rest:
            ans = count + rec(comp) + rec(rest)
            memo[orig] = ans
            return ans
        if deg2_v >= 0:
            # Either some optimum contains v, or one contains both of
            # its (non-adjacent) neighbours instead.
            nb = adj[deg2_v] & mask
            a_bit = nb & -nb
            a = a_bit.bit_length() - 1
            b = (nb ^ a_bit).bit_length() - 1
            take_v = 1 + rec(mask & ~closed[deg2_v])
            take_ab = 2 + rec(mask & ~(closed[a] | closed[b]))
            ans = count + (take_v if take_v >= take_ab else take_ab)
        else:
            take = 1 + rec(mask & ~closed[branch_v])
            drop = rec(mask & ~(1 << branch_v))
            ans = count + (take if take >= drop else drop)
        memo[orig] = ans
        return ans

    return rec(mask)


def alpha_mcq(adj, mask):
    """Exact independence number as a maximum clique in the complement
    graph, by branch and bound with a greedy-colouring bound."""
    cadj = [0] * len(adj)
    verts = []
    m = mask
    while m:
        bit = m & -m
        v = bit.bit_length() - 1
        cadj[v] = mask & ~adj[v] & ~bit
        verts.append(v)
        m ^= bit
    # Greedy independent set, lowest degree first, as the lower bound.
    verts.sort(key=lambda v: adj[v].bit_count())
    chosen = 0
    best = [0]
    for v in verts:
        if not adj[v] & chosen:
            chosen |= 1 << v
            best[0] += 1

    def expand(size, cand):
        vs = []
        colors = []
        vs_append = vs.append
        colors_append = colors.append
        color = 0
        uncolored = cand
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                vs_append(v)
                colors_append(color)
                uncolored ^= bit
                avail &= ~bit
                avail &= ~cadj[v]
        for i in range(len(vs) - 1, -1, -1):
            if size + colors[i] <= best[0]:
                return
            v = vs[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(size + 1, new_cand)
            elif size + 1 > best[0]:
                best[0] = size + 1
            cand &= ~(1 << v)

    expand(0, mask)
    return best[0]


def cover_size(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    if not active:
        return 0
    closed = [adj[v] | (1 << v) for v in range(n)]
    total = 0
    for comp in components(adj, active):
        bip = bipartite_cover(adj, comp)
        if bip is not None:
            total += bip
            continue
        k = comp.bit_count()
        min_deg = n
        deg_sum = 0
        m = comp
        while m:
            bit = m & -m
            d = adj[bit.bit_length() - 1].bit_count()
            deg_sum += d
            if d < min_deg:
                min_deg = d
            m ^= bit
        if min_deg <= 2 or deg_sum <= 3.4 * k:
            alpha = alpha_branch(adj, closed, comp)
        else:
            alpha = alpha_mcq(adj, comp)
        total += k - alpha
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    bits = [1 << i for i in range(40)]
    answers = []
    i = 1
    for _ in range(nums[0] if nums else 0):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(cover_size(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
