import os
import sys

sys.setrecursionlimit(10000)


def greedy_cover(adj, mask):
    """Repeatedly take a highest-degree vertex. Returns cover mask."""
    cover = 0
    m = mask
    while m:
        best_v = -1
        best_d = 0
        mm = m
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & m).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        if best_d == 0:
            break
        cover |= 1 << best_v
        m &= ~(1 << best_v)
    return cover


def greedy_independent(adj, mask):
    """Repeatedly take a lowest-degree vertex into an independent set."""
    indep = 0
    m = mask
    while m:
        best_v = -1
        best_d = 1 << 30
        mm = m
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & m).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
        indep |= 1 << best_v
        m &= ~((1 << best_v) | adj[best_v])
    return indep


def strip_redundant(adj, mask, cover):
    """Drop cover vertices whose neighbours are all covered anyway."""
    changed = True
    while changed:
        changed = False
        c = cover
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            if adj[v] & mask & ~cover == 0:
                cover &= ~lsb
                changed = True
    return cover


def improve_cover(adj, mask, cover, state_limit=16):
    """Local search: redundant removal plus equal-size (1,1) swaps.

    A swap removes v from the cover and adds its sole uncovered
    neighbour u; the result is still a cover of the same size, and
    after stripping redundant vertices it may become smaller.
    Breadth-first over equal-size covers, bounded by state_limit.
    """
    cover = strip_redundant(adj, mask, cover)
    best = cover
    best_size = cover.bit_count()
    seen = {cover}
    frontier = [cover]
    states = 0
    while frontier and states < state_limit:
        nxt = []
        for cur in frontier:
            outside = mask & ~cur
            c = cur
            while c:
                lsb = c & -c
                v = lsb.bit_length() - 1
                c ^= lsb
                unc = adj[v] & outside
                if unc and unc & (unc - 1) == 0:
                    cand = strip_redundant(adj, mask, (cur & ~lsb) | unc)
                    size = cand.bit_count()
                    if size < best_size:
                        best = cand
                        best_size = size
                        seen = {cand}
                        nxt = [cand]
                        break
                    if size == best_size and cand not in seen:
                        seen.add(cand)
                        nxt.append(cand)
            states += 1
            if states >= state_limit:
                break
        frontier = nxt
    return best


def matching_lb(adj, mask, order):
    """Size of a greedy maximal matching: a lower bound on the cover."""
    m = mask
    cnt = 0
    for v in order:
        if (m >> v) & 1:
            nb = adj[v] & m
            if nb:
                u = (nb & -nb).bit_length() - 1
                cnt += 1
                m &= ~((1 << v) | (1 << u))
    return cnt


def clique_cover_lb(adj, mask):
    """Partition into cliques; a clique of size s needs s-1 cover vertices."""
    lb = 0
    m = mask
    while m:
        cand = m
        clique = 0
        size = 0
        while cand:
            best_v = (cand & -cand).bit_length() - 1
            clique |= 1 << best_v
            size += 1
            cand &= adj[best_v]
        lb += size - 1
        m &= ~clique
    return lb


def bipartite_cover_size(adj, mask):
    """Exact min cover via Koenig if the induced subgraph is bipartite.

    Returns None when an odd cycle is found.
    """
    n = len(adj)
    color = [-1] * n
    left = []
    m = mask
    while m:
        lsb = m & -m
        start = lsb.bit_length() - 1
        m ^= lsb
        if color[start] != -1:
            continue
        color[start] = 0
        stack = [start]
        while stack:
            v = stack.pop()
            if color[v] == 0:
                left.append(v)
            nb = adj[v] & mask
            while nb:
                l2 = nb & -nb
                w = l2.bit_length() - 1
                nb ^= l2
                if color[w] == -1:
                    color[w] = color[v] ^ 1
                    stack.append(w)
                elif color[w] == color[v]:
                    return None
    # Kuhn's augmenting-path maximum matching from the left side.
    match_r = [-1] * n

    def augment(v, seen):
        nb = adj[v] & mask
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if seen[w]:
                continue
            seen[w] = True
            if match_r[w] == -1 or augment(match_r[w], seen):
                match_r[w] = v
                return True
        return False

    size = 0
    for v in left:
        if augment(v, [False] * n):
            size += 1
    return size


def split_components(adj, mask):
    comps = []
    m = mask
    while m:
        seed = m & -m
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            nxt &= m & ~comp
            comp |= nxt
            frontier = nxt
        comps.append(comp)
        m &= ~comp
    return comps


class Solver:
    """Exact minimum vertex cover of one connected graph (bitmask adj)."""

    def __init__(self, adj):
        self.adj = adj
        self.order = sorted(range(len(adj)),
                             key=lambda v: -adj[v].bit_count())
        self.best = 1 << 30
        self.seen = {}

    def solve(self, mask):
        adj = self.adj
        if not mask:
            return 0
        bip = bipartite_cover_size(adj, mask)
        if bip is not None:
            return bip
        cover_a = greedy_cover(adj, mask)
        cover_b = mask & ~greedy_independent(adj, mask)
        cover = cover_a if cover_a.bit_count() <= cover_b.bit_count() else cover_b
        cover = strip_redundant(adj, mask, cover)
        ub = cover.bit_count()
        lb = matching_lb(adj, mask, self.order)
        lb = max(lb, clique_cover_lb(adj, mask))
        if ub == lb:
            return ub
        if ub - lb > 1:
            cover = improve_cover(adj, mask, cover)
            ub = min(ub, cover.bit_count())
        if ub == lb:
            return ub
        self.best = ub
        self.branch(mask, 0)
        return self.best

    def branch(self, mask, cost):
        adj = self.adj
        # Kernelisation loop: isolated vertices drop out, a leaf forces
        # its neighbour into the cover, and a degree-2 vertex whose
        # neighbours are adjacent forces both neighbours in.
        while True:
            if not mask:
                if cost < self.best:
                    self.best = cost
                return
            if cost >= self.best:
                return
            isolated = 0
            leaf = -1
            leaf_nb = 0
            tri = -1
            tri_a = tri_b = 0
            max_v = -1
            max_d = -1
            deg_sum = 0
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                nb = adj[v] & mask
                d = nb.bit_count()
                deg_sum += d
                if d == 0:
                    isolated |= lsb
                elif d == 1 and leaf < 0:
                    leaf = v
                    leaf_nb = nb
                elif d == 2 and tri < 0:
                    a = (nb & -nb).bit_length() - 1
                    rest = nb ^ (1 << a)
                    b = (rest & -rest).bit_length() - 1
                    if (adj[a] >> b) & 1:
                        tri = v
                        tri_a = a
                        tri_b = b
                if d > max_d:
                    max_d = d
                    max_v = v
            if isolated:
                mask &= ~isolated
                continue
            if leaf >= 0:
                u = leaf_nb.bit_length() - 1
                cost += 1
                mask &= ~((1 << leaf) | (1 << u))
                continue
            if tri >= 0:
                cost += 2
                mask &= ~((1 << tri) | (1 << tri_a) | (1 << tri_b))
                continue
            break
        n = mask.bit_count()
        if max_d <= 2:
            # Disjoint cycles (kernelisation removed every leaf).
            total = cost
            for comp in split_components(adj, mask):
                total += (comp.bit_count() + 1) // 2
            if total < self.best:
                self.best = total
            return
        comps = split_components(adj, mask) if n <= 30 else [mask]
        if len(comps) > 1:
            total = cost
            for comp in comps:
                total += Solver(adj).solve(comp)
            if total < self.best:
                self.best = total
            return
        lb = matching_lb(adj, mask, self.order)
        if cost + lb >= self.best:
            return
        if deg_sum > n * (n - 1) // 3 or self.best - cost - lb <= 1:
            lb2 = clique_cover_lb(adj, mask)
            if cost + lb2 >= self.best:
                return
            if lb2 > lb:
                lb = lb2
        if deg_sum <= 3 * n and self.best - cost - lb <= 2:
            bip = bipartite_cover_size(adj, mask)
            if bip is not None:
                if cost + bip < self.best:
                    self.best = cost + bip
                return
        prev = self.seen.get(mask)
        if prev is not None and prev <= cost:
            return
        self.seen[mask] = cost
        # Branch on a highest-degree vertex: take it, or leave it out
        # and take all of its neighbours instead.
        v = max_v
        nb = adj[v] & mask
        self.branch(mask & ~(1 << v), cost + 1)
        self.branch(mask & ~((1 << v) | nb), cost + max_d)


def solve_component(adj, mask):
    verts = []
    mm = mask
    while mm:
        lsb = mm & -mm
        verts.append(lsb.bit_length() - 1)
        mm ^= lsb
    if len(verts) <= 1:
        return 0
    index = [-1] * len(adj)
    for i, v in enumerate(verts):
        index[v] = i
    local = [0] * len(verts)
    for i, v in enumerate(verts):
        nb = adj[v] & mask
        lm = 0
        while nb:
            lsb = nb & -nb
            lm |= 1 << index[lsb.bit_length() - 1]
            nb ^= lsb
        local[i] = lm
    return Solver(local).solve((1 << len(verts)) - 1)


def solve_graph(n, edges):
    if n <= 0:
        return 0
    adj = [0] * n
    forced = 0
    for u, v in edges:
        if u == v:
            forced |= 1 << u
        else:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    mask = ((1 << n) - 1) & ~forced
    total = forced.bit_count()
    for comp in split_components(adj, mask):
        total += solve_component(adj, comp)
    return total


def solve_text(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        raw = nums[idx:idx + 2 * m]
        idx += 2 * m
        # Vertices may be labelled 0..n-1 or 1..n. If no endpoint is 0,
        # shifting down by one gives an isomorphic graph either way.
        offset = 1 if raw and min(raw) >= 1 else 0
        edges = []
        for i in range(0, len(raw) - 1, 2):
            u = raw[i] - offset
            v = raw[i + 1] - offset
            if 0 <= u < n and 0 <= v < n:
                edges.append((u, v))
        out.append(str(solve_graph(n, edges)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = "/input"
    files = []
    if os.path.isdir(in_dir):
        names = sorted(os.listdir(in_dir))
        files = [f for f in names if f.endswith(".in")]
        if not files:
            files = [f for f in names
                     if os.path.isfile(os.path.join(in_dir, f))]
    if files:
        os.makedirs("/output", exist_ok=True)
        for name in files:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            stem = name[:-3] if name.endswith(".in") else name
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(solve_text(data))
    else:
        sys.stdout.write(solve_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
