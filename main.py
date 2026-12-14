"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads the only .in file in MAKEFUN_INPUT_DIR (fallback /input) and writes
one integer per graph to the matching .out file in MAKEFUN_OUTPUT_DIR
(fallback /output). Standard library only.
"""

import os


def solve_graph(adj, full):
    # Active vertices: those incident to at least one edge.
    active = 0
    m = full
    while m:
        b = m & -m
        if adj[b.bit_length() - 1]:
            active |= b
        m ^= b
    if not active:
        return 0

    total = 0
    rest = active
    while rest:
        # Extract one connected component by bitmask frontier expansion.
        comp = 0
        frontier = rest & -rest
        while frontier:
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
        rest &= ~comp
        total += solve_component(adj, comp)
    return total


def bipartite_cover(adj, comp):
    """Return maximum-matching size if the component is bipartite, else -1.

    By Koenig's theorem that size is the minimum vertex cover size.
    """
    color = [-1] * 64
    left = []
    right_mask = 0
    seed = (comp & -comp).bit_length() - 1
    color[seed] = 0
    stack = [seed]
    while stack:
        v = stack.pop()
        cv = color[v]
        if cv == 0:
            left.append(v)
        else:
            right_mask |= 1 << v
        nbrs = adj[v] & comp
        while nbrs:
            b = nbrs & -nbrs
            u = b.bit_length() - 1
            cu = color[u]
            if cu < 0:
                color[u] = cv ^ 1
                stack.append(u)
            elif cu == cv:
                return -1
            nbrs ^= b

    # Greedy matching first (low degree first), then Kuhn augmentations
    # for the few left vertices the greedy pass could not match.
    left.sort(key=lambda v: (adj[v] & comp).bit_count())
    match_r = [-1] * 64
    matched = 0
    free_r = right_mask
    unmatched = []
    for v in left:
        cand = adj[v] & free_r
        if cand:
            b = cand & -cand
            match_r[b.bit_length() - 1] = v
            free_r ^= b
            matched += 1
        else:
            unmatched.append(v)

    seen = [0] * 64

    def augment(v, stamp):
        nbrs = adj[v] & comp
        while nbrs:
            b = nbrs & -nbrs
            u = b.bit_length() - 1
            if seen[u] != stamp:
                seen[u] = stamp
                w = match_r[u]
                if w < 0 or augment(w, stamp):
                    match_r[u] = v
                    return True
            nbrs ^= b
        return False

    stamp = 0
    for v in unmatched:
        stamp += 1
        if augment(v, stamp):
            matched += 1
    return matched


def bbmc_cover(adj, comp, verts, degs):
    """Exact cover size via maximum clique on the complement graph.

    A minimum vertex cover is the complement of a maximum independent
    set, which is a maximum clique in the complement graph.  The search
    is a bitset branch-and-bound (BBMC): each node greedily colours the
    candidate set (colour classes are cliques of the original graph),
    and branches on the last-coloured vertices first, pruning whenever
    the colour number cannot beat the incumbent clique.

    When degrees vary enough, vertices are first relabelled in
    increasing degree order, so the colouring always picks a
    lowest-degree remaining vertex first; that ordering is worth far
    more than the relabelling cost on irregular graphs.  On regular or
    dense graphs the relabelling is skipped.
    """
    k = len(verts)
    avg2 = sum(degs)  # twice the edge count
    if max(degs) - min(degs) >= 3 and avg2 <= 28 * k:
        order = sorted(range(k), key=degs.__getitem__)
        pos = [0] * 64
        for new_i, old_i in enumerate(order):
            pos[verts[old_i]] = new_i
        full = (1 << k) - 1
        cadj = [0] * k
        for new_i, old_i in enumerate(order):
            g = 0
            mm = adj[verts[old_i]] & comp
            while mm:
                b = mm & -mm
                g |= 1 << pos[b.bit_length() - 1]
                mm ^= b
            cadj[new_i] = full & ~g & ~(1 << new_i)
        cand0 = full
    else:
        cadj = [0] * 64
        for v in verts:
            cadj[v] = comp & ~adj[v] & ~(1 << v)
        cand0 = comp

    # Incumbent: greedy clique in the complement following vertex order
    # (degree order when relabelled).  Cheap and usually near-optimal.
    best = 0
    cand = cand0
    while cand:
        b = cand & -cand
        best += 1
        cand &= cadj[b.bit_length() - 1]
    holder = [best]

    def expand(rsize, P):
        # Greedy colouring of P; order holds (colour << 6) | vertex,
        # colours non-decreasing along the list.
        order = []
        append = order.append
        color = 0
        p = P
        while p:
            color += 1
            cand = p
            cbase = color << 6
            while cand:
                b = cand & -cand
                v = b.bit_length() - 1
                append(cbase | v)
                p &= ~b
                cand &= ~b & ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            code = order[i]
            if rsize + (code >> 6) <= holder[0]:
                return
            v = code & 63
            new_p = P & cadj[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > holder[0]:
                holder[0] = rsize + 1
            P &= ~(1 << v)

    expand(0, cand0)
    return k - holder[0]


def mis_branch_cover(adj, comp):
    """Exact cover size by maximum-independent-set branch-and-bound.

    Used for very sparse components, where leaf reductions and a
    clique-cover bound beat the complement-clique search.  Branches on
    a highest-degree vertex: take it into the independent set, or drop
    it.  Isolated vertices and leaves are taken in batches.
    """
    # Incumbent: dynamic lowest-degree greedy independent set.
    mask = comp
    best = 0
    while mask:
        best_v = -1
        best_d = 100
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
            m ^= b
        best += 1
        mask &= ~((1 << best_v) | adj[best_v])
    holder = [best]

    def search(mask, cur):
        if not mask:
            if cur > holder[0]:
                holder[0] = cur
            return
        while True:
            iso = 0
            leaves = 0
            best_v = -1
            best_d = -1
            best_nbrs = 0
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                nbrs = adj[v] & mask
                d = nbrs.bit_count()
                if d == 0:
                    iso |= b
                elif d == 1:
                    u = nbrs.bit_length() - 1
                    if (adj[u] & mask).bit_count() > 1:
                        leaves |= b
                if d > best_d:
                    best_d = d
                    best_v = v
                    best_nbrs = nbrs
                m ^= b
            if iso:
                cur += iso.bit_count()
                mask &= ~iso
            if leaves:
                cur += leaves.bit_count()
                drop = leaves
                m = leaves
                while m:
                    b = m & -m
                    drop |= adj[b.bit_length() - 1]
                    m ^= b
                mask &= ~drop
            if not iso and not leaves:
                break
            if not mask:
                if cur > holder[0]:
                    holder[0] = cur
                return
        # Clique-cover upper bound, with early exit once it exceeds
        # what the incumbent allows.
        room = holder[0] - cur
        bound = 0
        m = mask
        while m:
            bound += 1
            if bound > room:
                break
            cand = m
            while cand:
                b = cand & -cand
                v = b.bit_length() - 1
                m &= ~b
                cand &= adj[v]
        if bound <= room:
            return
        search(mask & ~((1 << best_v) | best_nbrs), cur + 1)
        search(mask & ~(1 << best_v), cur)

    search(comp, 0)
    return comp.bit_count() - holder[0]


def solve_component(adj, comp):
    verts = []
    degs = []
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        verts.append(v)
        degs.append((adj[v] & comp).bit_count())
        m ^= b
    k = len(verts)
    if k == 1:
        return 0
    bip = bipartite_cover(adj, comp)
    if bip >= 0:
        return bip
    if sum(degs) <= 3 * k or k <= 18:
        return mis_branch_cover(adj, comp)
    return bbmc_cover(adj, comp, verts, degs)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(adj, (1 << n) - 1)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
