# SPDX-License-Identifier: MIT
"""Exact minimum vertex cover for batches of graphs with at most 40 vertices.

The cover size is n - alpha, where alpha is the maximum independent set
size.  Connected components are solved separately.  Bipartite components
use Koenig's theorem (maximum matching, Hopcroft-Karp).  Other components
use a bitset maximum-clique search (greedy colouring bound, Tomita style)
on the complement graph, where independent sets become cliques.
"""
import os
from collections import Counter, deque


def _matching_size(adj, left):
    """Hopcroft-Karp maximum matching from the left colour class,
    seeded with a greedy matching so most graphs need no augmenting
    phase at all."""
    size = len(adj)
    pair_u = [-1] * size
    pair_v = [-1] * size
    matching = 0
    for u in left:
        free = adj[u]
        while free:
            b = free & -free
            v = b.bit_length() - 1
            if pair_v[v] < 0:
                pair_u[u] = v
                pair_v[v] = u
                matching += 1
                break
            free ^= b
    if matching == len(left):
        return matching
    dist = [0] * size

    def bfs():
        q = deque()
        for u in left:
            if pair_u[u] < 0:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = -1
        found = False
        while q:
            u = q.popleft()
            m = adj[u]
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                pu = pair_v[v]
                if pu < 0:
                    found = True
                elif dist[pu] < 0:
                    dist[pu] = dist[u] + 1
                    q.append(pu)
        return found

    def dfs(u):
        m = adj[u]
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            pu = pair_v[v]
            if pu < 0 or (dist[pu] == dist[u] + 1 and dfs(pu)):
                pair_u[u] = v
                pair_v[v] = u
                return True
        dist[u] = -1
        return False

    while bfs():
        for u in left:
            if pair_u[u] < 0 and dfs(u):
                matching += 1
    return matching


def _alpha_clique(adj, comp):
    """Maximum independent set size via max clique on the complement."""
    # Complement adjacency restricted to the component.  Vertices arrive
    # in degree order (see solve_batch), so low bits are the vertices of
    # highest complement degree and greedy colouring picks them first.
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    cadj = [0] * (verts[-1] + 1)
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~(1 << v)

    # Greedy clique lower bound, trying vertices in complement-degree order.
    order = sorted(verts, key=lambda v: -cadj[v].bit_count())
    best = 0
    for s in range(min(4, len(order))):
        cand = comp
        size = 0
        for v in order[s:] + order[:s]:
            b = 1 << v
            if cand & b:
                size += 1
                cand &= cadj[v]
                if not cand:
                    break
        if size > best:
            best = size

    def expand(size, cand):
        nonlocal best
        # Greedy colouring of cand in the complement graph, keeping each
        # colour class as one bitmask.  A clique meets a class at most
        # once, so size + colour bounds any clique through this node.
        classes = []
        append_class = classes.append
        uncoloured = cand
        while uncoloured:
            avail = uncoloured
            class_mask = 0
            while avail:
                b = avail & -avail
                class_mask |= b
                uncoloured ^= b
                avail &= ~(b | cadj[b.bit_length() - 1])
            append_class(class_mask)
        colour = len(classes)
        while colour:
            if size + colour <= best:
                return
            class_mask = classes[colour - 1]
            while class_mask:
                b = class_mask & -class_mask
                class_mask ^= b
                new_cand = cand & cadj[b.bit_length() - 1]
                if new_cand:
                    expand(size + 1, new_cand)
                elif size + 1 > best:
                    best = size + 1
                cand &= ~b
            colour -= 1

    expand(0, comp)
    return best


def _alpha_branch(adj, comp):
    """Maximum independent set by branching on a maximum-degree vertex
    (take it, or leave it), with degree-0/1 vertices taken at once and
    memoised subproblems.  On very sparse graphs the colouring bound
    of the clique search is loose and this leaner search wins."""
    memo = {}

    def search(cand):
        taken = 0
        while cand:
            m = cand
            low = -1
            pick = -1
            pick_degree = -1
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                d = (adj[v] & cand).bit_count()
                if d <= 1:
                    low = v
                    break
                if d > pick_degree:
                    pick_degree = d
                    pick = v
            if low < 0:
                break
            taken += 1
            cand &= ~(1 << low)
            cand &= ~adj[low]
        if not cand:
            return taken
        cached = memo.get(cand)
        if cached is not None:
            return taken + cached
        b = 1 << pick
        with_pick = 1 + search(cand & ~b & ~adj[pick])
        if cand.bit_count() - 1 <= with_pick:
            result = with_pick
        else:
            without_pick = search(cand & ~b)
            result = with_pick if with_pick >= without_pick else without_pick
        memo[cand] = result
        return taken + result

    return search(comp)


def _component_cover(adj, comp, black, white):
    """Cover size of one component; black/white are its colour classes
    when the frontier colouring in solve_graph found it bipartite, and
    white is -1 when it did not."""
    size = comp.bit_count()
    if size == 1:
        return 0
    if white >= 0:
        # Koenig: minimum cover equals maximum matching.  Match from
        # the smaller colour class.
        left_mask = black if black.bit_count() <= white.bit_count() else white
        left = []
        m = left_mask
        while m:
            b = m & -m
            left.append(b.bit_length() - 1)
            m ^= b
        return _matching_size(adj, left)
    degree_sum = 0
    m = comp
    while m:
        b = m & -m
        degree_sum += (adj[b.bit_length() - 1] & comp).bit_count()
        m ^= b
    if 2 * degree_sum <= 7 * size:
        return size - _alpha_branch(adj, comp)
    return size - _alpha_clique(adj, comp)


def solve_graph(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    rest = active
    while rest:
        # Extract one connected component by frontier expansion, trying
        # a two-colouring at the same time: layers alternate colours,
        # and an edge inside one colour proves it is not bipartite.
        seed = rest & -rest
        comp = seed
        black = seed
        white = 0
        frontier = seed
        layer_is_black = True
        bipartite = True
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            nxt &= rest
            if bipartite:
                if layer_is_black:
                    if nxt & black:
                        bipartite = False
                    white |= nxt & ~comp
                else:
                    if nxt & white:
                        bipartite = False
                    black |= nxt & ~comp
            frontier = nxt & ~comp
            comp |= frontier
            layer_is_black = not layer_is_black
        rest &= ~comp
        total += _component_cover(adj, comp, black, white if bipartite else -1)
    return total


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        flat = nums[pos:pos + 2 * m]
        pos += 2 * m
        # Relabel vertices by increasing degree.  The answer is unchanged,
        # and the clique search then meets high complement-degree
        # vertices first, which tightens its colouring bound on
        # irregular graphs.
        degree = [0] * n
        for vertex, count in Counter(flat).items():
            degree[vertex] = count
        order = sorted(range(n), key=degree.__getitem__)
        new_label = [0] * n
        for label, vertex in enumerate(order):
            new_label[vertex] = label
        adj = [0] * n
        for i in range(0, 2 * m, 2):
            u = new_label[flat[i]]
            v = new_label[flat[i + 1]]
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        active_degrees = [d for d in degree if d]
        if (active_degrees and max(active_degrees) - min(active_degrees) <= 2
                and 7 * n < 2 * m <= 14 * n):
            # Near-regular graphs gain nothing from degree order; order
            # by greedy colour classes of the graph itself instead,
            # which measurably shrinks the clique search tree there.
            colour_order = []
            uncoloured = (1 << n) - 1
            while uncoloured:
                avail = uncoloured
                while avail:
                    b = avail & -avail
                    colour_order.append(b.bit_length() - 1)
                    uncoloured ^= b
                    avail &= ~(b | adj[b.bit_length() - 1])
            relabel = [0] * n
            for label, vertex in enumerate(colour_order):
                relabel[vertex] = label
            adj = [0] * n
            for i in range(0, 2 * m, 2):
                u = relabel[new_label[flat[i]]]
                v = relabel[new_label[flat[i + 1]]]
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "wb") as fh:
            fh.write(result)
        os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
