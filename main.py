"""Exact minimum vertex cover solver (N <= 40, batches of graphs).

Reads every ``*.in`` batch file from MAKEFUN_INPUT_DIR (fallback /input)
and writes one answer per graph, in input order, to the same-named
``.out`` file in MAKEFUN_OUTPUT_DIR (fallback /output).
Pure Python standard library.

Method per graph (adjacency as int bitmasks, duplicates/self-loops in
the input are absorbed by the bitmask representation; a self-loop
forces its vertex into the cover):
  * split into connected components while 2-colouring each one;
  * bipartite component  -> Koenig: min cover = max matching
    (greedy matching first, then augmenting paths for the rest);
  * very sparse component (avg degree < 2.5) -> MIS branch-and-bound
    with degree<=1 reductions and a greedy clique-cover bound;
  * otherwise -> maximum clique on the complement graph (= maximum
    independent set of the original) by BBMC-style branch and bound
    with greedy colouring bounds, seeded with a degree-ordered greedy
    independent set.  When degrees are spread out and the average
    degree is moderate, vertices are relabelled by ascending degree
    first, which measurably tightens the colouring bound on
    medium-density graphs.  Leaf/isolated reductions run beforehand.
  min vertex cover of a component = |V| - alpha(component).
"""

import os

BITS = [1 << i for i in range(64)]
# Token -> int table: every number in the input (T, N, M, vertex ids)
# is <= 1560 by the spec, and dict lookup beats int() parsing.
_TABLE = {str(i).encode(): i for i in range(1601)}


def _konig(adj, comp, side_a):
    """Min vertex cover of a bipartite component = max matching size."""
    side_b = comp & ~side_a
    if side_a.bit_count() > side_b.bit_count():
        side_a, side_b = side_b, side_a
    match_to = {}  # b-vertex -> a-vertex
    matched_b = 0
    m = side_a
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        cand = adj[u] & side_b & ~matched_b
        if cand:
            bb = cand & -cand
            match_to[bb.bit_length() - 1] = u
            matched_b |= bb
    if len(match_to) == side_a.bit_count():
        return len(match_to)
    matched_a = set(match_to.values())

    def try_k(u, seen):
        mm = adj[u] & side_b
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            if v in seen:
                continue
            seen.add(v)
            if v not in match_to or try_k(match_to[v], seen):
                match_to[v] = u
                return True
        return False

    m = side_a
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        if u not in matched_a:
            try_k(u, set())
    return len(match_to)


def _clique_cover_bound(adj, mask, limit):
    """Greedy clique-cover count (upper bound on alpha); stops early
    once the count exceeds ``limit``."""
    cnt = 0
    m = mask
    while m:
        cnt += 1
        if cnt > limit:
            return cnt
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        cand = m & adj[v]
        while cand:
            b = cand & -cand
            u = b.bit_length() - 1
            m ^= b
            cand &= adj[u]
    return cnt


def _mis_branch(adj, comp, incumbent):
    """Alpha of a very sparse component by branch-and-bound."""
    best = [incumbent]
    closed = [adj[v] | BITS[v] for v in range(len(adj))]

    def search(mask, cur):
        while True:
            if not mask:
                if cur > best[0]:
                    best[0] = cur
                return
            reduced = False
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                nb = adj[v] & mask
                d = nb.bit_count()
                if d == 0:
                    cur += 1
                    mask ^= b
                    reduced = True
                elif d == 1:
                    cur += 1
                    mask &= ~(b | nb)
                    reduced = True
                m ^= b
                if reduced:
                    break
            if not reduced:
                break
        if cur + mask.bit_count() <= best[0]:
            return
        lim = best[0] - cur
        if _clique_cover_bound(adj, mask, lim) <= lim:
            return
        bv = -1
        bd = -1
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d > bd:
                bd = d
                bv = v
            m ^= b
        search(mask & ~closed[bv], cur + 1)  # take bv into the IS
        search(mask & ~BITS[bv], cur)        # leave bv out

    search(comp, 0)
    return best[0]


def _alpha_tomita(adj, comp, verts, degs, degsum, incumbent, spread):
    """Alpha via max clique on the complement (BBMC colouring bound)."""
    cn = len(verts)
    avg = degsum / cn
    if 3.0 <= avg <= 10.0 and spread >= 4:
        # Relabel by ascending degree (verts is already degree-sorted):
        # low-degree vertices get low labels and are coloured first.
        pos = [0] * len(adj)
        for i, v in enumerate(verts):
            pos[v] = i
        full = (1 << cn) - 1
        cadj = [0] * cn
        for i, v in enumerate(verts):
            cm = full & ~BITS[i]
            mm = adj[v] & comp
            while mm:
                b = mm & -mm
                cm &= ~BITS[pos[b.bit_length() - 1]]
                mm ^= b
            cadj[i] = cm
        p0 = full
    else:
        cadj = [0] * len(adj)
        for v in verts:
            cadj[v] = comp & ~adj[v] & ~BITS[v]
        p0 = comp
    best = [incumbent]

    def expand(r, p, cadj=cadj):
        if r + p.bit_count() <= best[0]:
            return
        order = []
        append = order.append
        color = 0
        avail = p
        while avail:
            color += 1
            cbits = color << 6
            q = avail
            while q:
                b = q & -q
                v = b.bit_length() - 1
                append(v | cbits)
                avail ^= b
                q &= ~(cadj[v] | b)
        for code in reversed(order):
            if r + (code >> 6) <= best[0]:
                return
            v = code & 63
            new_p = p & cadj[v]
            if new_p:
                expand(r + 1, new_p)
            elif r + 1 > best[0]:
                best[0] = r + 1
            p &= ~BITS[v]

    expand(0, p0)
    return best[0]


def _solve_component(adj, comp, side_a):
    cn = comp.bit_count()
    if cn <= 1:
        return 0
    if side_a is not None:
        return _konig(adj, comp, side_a)
    # Degrees / vertex list.
    degs = [0] * len(adj)
    verts = []
    degsum = 0
    dmin = 99
    dmax = -1
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        d = (adj[v] & comp).bit_count()
        degs[v] = d
        degsum += d
        if d < dmin:
            dmin = d
        if d > dmax:
            dmax = d
        verts.append(v)
        m ^= b
    vc_off = 0
    if dmin <= 1:
        # Leaf reduction: some optimum IS contains the leaf, so its
        # parent is in every corresponding cover (+1) and both leave.
        # Isolated vertices leave for free.
        while True:
            found = False
            m = comp
            while m:
                b = m & -m
                v = b.bit_length() - 1
                nb = adj[v] & comp
                d = nb.bit_count()
                if d == 0:
                    comp ^= b
                    found = True
                    break
                if d == 1:
                    vc_off += 1
                    comp &= ~(b | nb)
                    found = True
                    break
                m ^= b
            if not found:
                break
        cn = comp.bit_count()
        if cn == 0:
            return vc_off
        if cn == 1:
            return vc_off
        # Refresh degrees/verts for the reduced component.
        verts = []
        degsum = 0
        dmin = 99
        dmax = -1
        m = comp
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = (adj[v] & comp).bit_count()
            degs[v] = d
            degsum += d
            if d < dmin:
                dmin = d
            if d > dmax:
                dmax = d
            verts.append(v)
            m ^= b
    if degsum >= 14 * cn:
        # Dense: alpha is tiny and the search's first dive finds it;
        # a greedy incumbent (and the sort) would cost more than it saves.
        incumbent = 0
    else:
        # Degree-ordered greedy independent set as incumbent.  The sort
        # is reused as the relabelling order in _alpha_tomita.
        verts.sort(key=degs.__getitem__)
        taken = 0
        incumbent = 0
        for v in verts:
            if not adj[v] & taken:
                taken |= BITS[v]
                incumbent += 1
    if degsum < 2.5 * cn:
        alpha = _mis_branch(adj, comp, incumbent)
    else:
        alpha = _alpha_tomita(adj, comp, verts, degs, degsum, incumbent,
                              dmax - dmin)
    return vc_off + cn - alpha


def solve_graph(adj, n):
    mask = (1 << n) - 1
    total = 0
    for v in range(n):
        if adj[v] & BITS[v]:  # self-loop forces v into the cover
            total += 1
            mask &= ~BITS[v]
    rest = mask
    while rest:
        lsb = rest & -rest
        # BFS one component, 2-colouring as we go.
        color_a = lsb
        color_b = 0
        colored = lsb
        frontier = lsb
        side = 0
        bip = True
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            nbrs &= mask
            if bip and nbrs & (color_a if side == 0 else color_b):
                bip = False
            new = nbrs & ~colored
            if bip:
                if side == 0:
                    color_b |= new
                else:
                    color_a |= new
            colored |= new
            frontier = new
            side ^= 1
        rest &= ~colored
        total += _solve_component(adj, colored, color_a if bip else None)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    bits = BITS
    for fn in names:
        with open(os.path.join(in_dir, fn), "rb") as f:
            data = f.read()
        try:
            nums = list(map(_TABLE.__getitem__, data.split()))
        except KeyError:
            nums = list(map(int, data.split()))
        pos = 0
        t = nums[pos]
        pos += 1
        out = []
        for _ in range(t):
            n = nums[pos]
            m = nums[pos + 1]
            pos += 2
            adj = [0] * n
            end = pos + 2 * m
            for u, v in zip(nums[pos:end:2], nums[pos + 1:end:2]):
                adj[u] |= bits[v]
                adj[v] |= bits[u]
            pos = end
            out.append(str(solve_graph(adj, n)))
        with open(os.path.join(out_dir, fn[:-3] + ".out"), "wb") as f:
            f.write(("\n".join(out) + "\n").encode())


if __name__ == "__main__":
    main()
