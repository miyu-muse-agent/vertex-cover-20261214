"""Exact minimum vertex cover sizes for a batch of small graphs.

Reads the only .in file in /input and writes one answer per graph to the
matching .out file in /output.  Graphs have at most 40 vertices, so each
graph is held as bitmask adjacency (one Python int per vertex) and solved
exactly by whichever of these is cheapest for its shape:

* bipartite graphs (sparse enough): Koenig's theorem, so the answer is a
  maximum matching, found with Kuhn's augmenting-path search;
* disconnected sparse graphs: each connected component is solved apart
  and the answers are added;
* sparse graphs with uneven degrees: branch and bound on a maximum
  independent set (take a vertex of most neighbours, or leave it out),
  pruned by a greedy clique cover of the vertices left;
* everything else: maximum clique search on the complement graph with a
  greedy colouring bound (Tomita-style), since a minimum vertex cover is
  the complement of a maximum independent set.

Duplicate edges collapse into the bitmasks, and isolated vertices are
dropped before solving, so neither affects the answer.
"""

import os

BIT = tuple(1 << i for i in range(64))


def _greedy_independent(adj, cand):
    """Size of a greedy independent set: repeatedly take a vertex with the
    fewest neighbours among those left.  A lower bound for the optimum."""
    best = 0
    c = cand
    while c:
        m = c
        bv = -1
        bd = 99
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & c).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        c &= ~(adj[bv] | BIT[bv])
    return best


def _complement(adj, cand):
    """Complement adjacency bitmasks, restricted to cand."""
    cadj = [0] * len(adj)
    m = cand
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        cadj[v] = cand & ~adj[v] & ~lsb
    return cadj


def _max_clique_complement(adj, cand, k):
    """Minimum vertex cover of the induced subgraph on cand, via a maximum
    clique search on the complement graph with a colouring bound."""
    cadj = _complement(adj, cand)
    best = _greedy_independent(adj, cand)  # largest independent set so far

    def expand(rsize, p):
        nonlocal best
        # Greedy colouring of p in the complement graph.  A vertex coloured
        # c can extend the current clique to at most rsize + c, so only
        # vertices coloured above best - rsize can ever be branched on;
        # the rest are coloured (they block their colour class) but not
        # recorded.
        order = []
        colors = []
        app = order.append
        capp = colors.append
        thresh = best - rsize
        uncolored = p
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            cls = 0
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                if color > thresh:
                    app(v)
                    capp(color)
                cls |= lsb
                avail &= ~(cadj[v] | lsb)
            uncolored &= ~cls
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > best:
                best = rsize + 1
            p &= ~BIT[v]

    expand(0, cand)
    return k - best


def _independent_branch(adj, cand, k):
    """Minimum vertex cover of the induced subgraph on cand, via branch
    and bound on a maximum independent set.  Vertices with at most one
    neighbour left are always taken; otherwise branch on a vertex of
    most neighbours.  The bound is a greedy clique cover (colouring of
    the complement graph): an independent set meets each clique once."""
    cadj = _complement(adj, cand)
    best = _greedy_independent(adj, cand)

    def clique_cover_bound(cc):
        uncolored = cc
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            cls = 0
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                cls |= lsb
                avail &= ~(cadj[v] | lsb)
            uncolored &= ~cls
        return color

    def rec(cc, cur):
        nonlocal best
        while cc:
            m = cc
            found = -1
            maxv = -1
            maxd = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & cc).bit_count()
                if d <= 1:
                    found = v
                    break
                if d > maxd:
                    maxd = d
                    maxv = v
            if found >= 0:
                cur += 1
                cc &= ~(adj[found] | BIT[found])
                continue
            break
        if not cc:
            if cur > best:
                best = cur
            return
        if cur + cc.bit_count() <= best:
            return
        if cur + clique_cover_bound(cc) <= best:
            return
        v = maxv
        rec(cc & ~(adj[v] | BIT[v]), cur + 1)  # v joins the independent set
        rec(cc & ~BIT[v], cur)                 # v does not

    rec(cand, 0)
    return k - best


def _bipartite_cover(adj, cand):
    """Minimum vertex cover if the induced subgraph on cand is bipartite
    (the size of a maximum matching, by Koenig's theorem), else None."""
    left = 0
    right = 0
    unvisited = cand
    while unvisited:
        seed = unvisited & -unvisited
        frontier = seed
        unvisited &= ~seed
        left |= seed
        side = 0
        while frontier:
            expand = 0
            fr = frontier
            while fr:
                lsb = fr & -fr
                v = lsb.bit_length() - 1
                fr ^= lsb
                expand |= adj[v]
            expand &= cand
            if side == 0:
                if expand & left:
                    return None
                frontier = expand & unvisited
                right |= frontier
            else:
                if expand & right:
                    return None
                frontier = expand & unvisited
                left |= frontier
            unvisited &= ~frontier
            side ^= 1

    # Kuhn's algorithm from the left side.
    neighbours = {}
    m = left
    while m:
        lsb = m & -m
        u = lsb.bit_length() - 1
        m ^= lsb
        lst = []
        mm = adj[u] & cand
        while mm:
            lsb2 = mm & -mm
            lst.append(lsb2.bit_length() - 1)
            mm ^= lsb2
        neighbours[u] = lst
    match_r = [-1] * len(adj)
    seen = [0] * len(adj)
    mark = 0

    def try_k(u):
        for w in neighbours[u]:
            if seen[w] == mark:
                continue
            seen[w] = mark
            if match_r[w] < 0 or try_k(match_r[w]):
                match_r[w] = u
                return True
        return False

    res = 0
    for u in neighbours:
        mark += 1
        if try_k(u):
            res += 1
    return res


def _solve_mask(adj, cand, verts, degs):
    """Minimum vertex cover of the induced subgraph on cand.  verts lists
    the vertices of cand and degs their degrees inside cand."""
    k = len(verts)
    if k <= 1:
        return 0
    edges = sum(degs) // 2
    if edges == k * (k - 1) // 2:
        return k - 1  # complete graph
    if edges <= 170:
        r = _bipartite_cover(adj, cand)
        if r is not None:
            return r
        # Split into connected components; covers add over components.
        rest = cand
        comps = []
        while rest:
            seed = rest & -rest
            comp = seed
            frontier = seed
            rest &= ~seed
            while frontier:
                expand = 0
                fr = frontier
                while fr:
                    lsb = fr & -fr
                    v = lsb.bit_length() - 1
                    fr ^= lsb
                    expand |= adj[v]
                expand &= rest
                comp |= expand
                rest &= ~expand
                frontier = expand
            comps.append(comp)
        if len(comps) > 1:
            total = 0
            for comp in comps:
                if comp & (comp - 1):  # at least two vertices
                    cverts = []
                    cdegs = []
                    m = comp
                    while m:
                        lsb = m & -m
                        v = lsb.bit_length() - 1
                        m ^= lsb
                        cverts.append(v)
                        cdegs.append((adj[v] & comp).bit_count())
                    total += _solve_mask(adj, comp, cverts, cdegs)
            return total
    if 2 * sum(degs) <= 13 * k and max(degs) - min(degs) >= 4:
        # Sparse with uneven degrees: independent-set branching wins.
        return _independent_branch(adj, cand, k)
    return _max_clique_complement(adj, cand, k)


def _solve_graph(n, adj):
    verts = [v for v in range(n) if adj[v]]
    if not verts:
        return 0
    cand = 0
    degs = []
    for v in verts:
        cand |= BIT[v]
        degs.append(adj[v].bit_count())
    return _solve_mask(adj, cand, verts, degs)


def main():
    in_dir = "/input"
    out_dir = "/output"
    try:
        names = os.listdir(in_dir)
    except OSError:
        # Local testing only; the graded run always has /input.
        in_dir = os.environ.get("MAKEFUN_INPUT_DIR", in_dir)
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", out_dir)
        names = os.listdir(in_dir)
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    answers = []
    i = 1
    bit = BIT
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        us = nums[i:i + 2 * m:2]
        vs = nums[i + 1:i + 2 * m:2]
        i += 2 * m
        for u, v in zip(us, vs):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(str(_solve_graph(n, adj)))
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
