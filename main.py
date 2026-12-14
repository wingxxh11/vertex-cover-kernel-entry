"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads the batch from the single ``.in`` file in the input directory
(``MAKEFUN_INPUT_DIR``, default ``/input``) and writes one integer per
graph to the matching ``.out`` file in the output directory
(``MAKEFUN_OUTPUT_DIR``, default ``/output``).  With no input file it
falls back to standard input / standard output, which is how the
public sample in the brief is checked by hand.

Method, per connected component (isolated vertices need no cover):

* a complete component of k vertices needs k - 1;
* a bipartite component is solved by Koenig's theorem: the size of a
  maximum matching (greedy pre-match plus augmenting paths), tried
  only for average degree in [2.5, 8], where it beats the searches
  below and the colouring check is cheap;
* denser components go to a maximum-clique search on the complement
  graph (minimum cover = k - maximum independent set), branch and
  bound with a greedy colouring bound over bitmasks (MCS style),
  seeded by a greedy independent set;
* sparser components go to a branch-and-reduce maximum independent
  set search over bitmasks: vertices of degree at most one are taken,
  a degree-two vertex branches into taking it or both its neighbours,
  otherwise the search branches on a vertex of maximum degree.

The density switch and the bipartite band were picked by benchmarking
both searches on synthetic batches mirroring the published test
categories (random regular, medium/dense/sparse random, bipartite,
planted, symmetric, complements, disjoint unions, triangle-free).
Everything is deterministic and uses only the standard library.
"""

import os
import sys


def mis_branch_reduce(adj, mask):
    """Size of a maximum independent set inside ``mask``."""
    count = 0
    while True:
        scan = mask
        best_v = -1
        best_d = -1
        deg2_v = -1
        reduced = False
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            d = (adj[v] & mask).bit_count()
            if d <= 1:
                # A leaf (or isolated vertex) is in some maximum
                # independent set; take it and drop its neighbour.
                count += 1
                mask &= ~(lsb | adj[v])
                reduced = True
                break
            if d == 2 and deg2_v < 0:
                deg2_v = v
            if d > best_d:
                best_d = d
                best_v = v
        if reduced:
            if not mask:
                return count
            continue
        if not mask:
            return count
        if deg2_v >= 0:
            v = deg2_v
            nb = adj[v] & mask
            a_bit = nb & -nb
            b_bit = nb ^ a_bit
            a = a_bit.bit_length() - 1
            b = b_bit.bit_length() - 1
            if not (adj[a] & b_bit):
                # Either v is taken, or both neighbours are.
                rest = mask & ~((1 << v) | nb)
                take_v = 1 + mis_branch_reduce(adj, rest)
                take_ab = 2 + mis_branch_reduce(adj, rest & ~(adj[a] | adj[b]))
                return count + (take_v if take_v >= take_ab else take_ab)
        v = best_v
        bit = 1 << v
        include = 1 + mis_branch_reduce(adj, mask & ~(bit | adj[v]))
        exclude = mis_branch_reduce(adj, mask & ~bit)
        return count + (include if include >= exclude else exclude)


def alpha_complement_clique(adj, mask, verts, n):
    """Maximum independent set size via max clique on the complement."""
    hadj = [0] * n
    for v in verts:
        hadj[v] = mask & ~adj[v] & ~(1 << v)
    # Greedy independent set (lowest degree first) seeds the bound.
    order = sorted(verts, key=lambda v: (adj[v] & mask).bit_count())
    blocked = 0
    best = 0
    for v in order:
        if not (blocked >> v) & 1:
            best += 1
            blocked |= (1 << v) | adj[v]
    box = [best]

    def expand(depth, cand):
        # Greedy colouring of the complement candidates: the colour
        # numbers are upper bounds on any clique extending the current
        # one, in non-decreasing order along ``ordered``.
        ordered = []
        colours = []
        add_vertex = ordered.append
        add_colour = colours.append
        uncoloured = cand
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                add_vertex(v)
                add_colour(colour)
                uncoloured ^= lsb
                avail &= ~lsb & ~hadj[v]
        for i in range(len(ordered) - 1, -1, -1):
            if depth + colours[i] <= box[0]:
                return
            v = ordered[i]
            new = cand & hadj[v]
            if new:
                expand(depth + 1, new)
            elif depth + 1 > box[0]:
                box[0] = depth + 1
            cand &= ~(1 << v)

    expand(0, mask)
    return box[0]


def bipartite_cover(adj, comp, verts, n):
    """Maximum matching size if the component is bipartite, else None.

    By Koenig's theorem that size is the minimum vertex cover size.
    Colouring is a frontier-union BFS over bitmasks; the matching is a
    greedy pass followed by augmenting-path search (Kuhn).
    """
    colour = [-1] * n
    for s in verts:
        if colour[s] >= 0:
            continue
        colour[s] = 0
        frontier = 1 << s
        seen = frontier
        cur = 0
        while frontier:
            union = 0
            f = frontier
            while f:
                lsb = f & -f
                union |= adj[lsb.bit_length() - 1]
                f ^= lsb
            union &= comp
            old = union & seen
            while old:
                lsb = old & -old
                if colour[lsb.bit_length() - 1] == cur:
                    return None
                old ^= lsb
            cur ^= 1
            nxt = union & ~seen
            m = nxt
            while m:
                lsb = m & -m
                colour[lsb.bit_length() - 1] = cur
                m ^= lsb
            seen |= nxt
            frontier = nxt

    match_to = [-1] * n
    matched_left = [False] * n
    total = 0
    left = [v for v in verts if colour[v] == 0]
    for v in left:
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if match_to[u] < 0:
                match_to[u] = v
                matched_left[v] = True
                total += 1
                break

    seen_stamp = [0] * n
    stamp = [0]

    def augment(v):
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if seen_stamp[u] == stamp[0]:
                continue
            seen_stamp[u] = stamp[0]
            w = match_to[u]
            if w < 0 or augment(w):
                match_to[u] = v
                return True
        return False

    for v in left:
        if not matched_left[v]:
            stamp[0] += 1
            if augment(v):
                total += 1
    return total


def component_cover(adj, comp, n):
    """Minimum vertex cover size of one connected component."""
    k = comp.bit_count()
    if k <= 1:
        return 0
    verts = []
    deg_sum = 0
    min_deg = k
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        verts.append(v)
        d = (adj[v] & comp).bit_count()
        deg_sum += d
        if d < min_deg:
            min_deg = d
        m ^= lsb
    if deg_sum == k * (k - 1):
        return k - 1
    avg_deg = deg_sum / k
    if 2.5 <= avg_deg <= 8.0:
        matched = bipartite_cover(adj, comp, verts, n)
        if matched is not None:
            return matched
    if k > 10 and (avg_deg >= 7.0 or (avg_deg >= 4.0 and min_deg >= 3)):
        return k - alpha_complement_clique(adj, comp, verts, n)
    return k - mis_branch_reduce(adj, comp)


def graph_cover(n, adj):
    """Minimum vertex cover size, summed over connected components."""
    total = 0
    rest = (1 << n) - 1
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            union = 0
            f = frontier
            while f:
                lsb = f & -f
                union |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = union & rest & ~comp
            comp |= frontier
        rest &= ~comp
        if comp & (comp - 1):
            total += component_cover(adj, comp, n)
    return total


BITS = tuple(1 << i for i in range(64))


def solve(data):
    """Answer a whole batch: bytes in, answer text out."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    pos = 1
    answers = []
    bits = BITS
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        # Duplicate edge lines are harmless: setting a bit twice is
        # the same as setting it once.
        segment = numbers[pos:pos + 2 * m]
        pos += 2 * m
        pairs = iter(segment)
        for u, v in zip(pairs, pairs):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(graph_cover(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
