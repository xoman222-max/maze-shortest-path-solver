"""Fastest Python 3.13 maze shortest-path solver (density-routed hybrid).

Reads the one input file in MAKEFUN_INPUT_DIR (default /input), which holds
several grid mazes separated by one empty line, and writes one answer line
per maze to the matching file in MAKEFUN_OUTPUT_DIR (default /output):
the number of moves in a shortest S->E path, or -1 when unreachable.

Strategy, chosen per maze from its wall density (all variants were timed
against each other on synthetic mazes of every kind the brief names):

* No walls at all: the answer is the Manhattan distance.
* Small mazes: plain level-by-level BFS over a flat byte grid. The grid
  keeps its newline bytes (stride = width + 1) so a step left/right off a
  row lands on a newline "wall", and one padding row of walls above and
  below stops vertical steps; the inner loop needs no bounds checks.
  Visited cells are overwritten with 0, open cells are '.' (46) and the
  exit is marked 47, so one comparison (byte > 40) finds steppable cells.
* Large mazes first get a capped BFS probe out of E: if E's whole
  reachable region is tiny (E shut in, dense walls), that alone decides
  the answer and saves a full search from S.
* Wall fraction under 0.42 (open grids, random walls, lattices, rooms,
  looped mazes with many openings): A* with the Manhattan heuristic and
  Dial buckets indexed by f = g + h. Neighbours are pushed in decreasing
  h order so the LIFO bucket pops the most E-ward cell first, which keeps
  the search on a narrow corridor in open space. A* is abandoned (and
  plain BFS takes over) when f runs far past the Manhattan distance or
  the pop count grows too large: that is the signature of serpentines,
  perfect mazes and wall lines, where the heuristic misleads.
* Wall fraction 0.42..0.475 (looped mazes with few openings): BFS one
  level at a time over a Python integer used as a bit set, one bit per
  cell, expanding the frontier with four shifts. Abandoned for plain BFS
  when the seen fraction after a few hundred levels projects to too
  many levels (long corridors make bit-set BFS quadratic).
* Denser mazes: bidirectional BFS expanding the smaller frontier, with
  signed distances stored per claimed cell. Abandoned for plain BFS
  when both frontiers stay tiny after a couple of thousand claimed
  cells (perfect mazes and one-wide serpentines, where the two balls
  end up covering the whole maze anyway and plain BFS is leaner).
"""

from os import environ, listdir

# Byte translation for the bit-set solver: open cells -> '1', walls and
# newlines -> '0', so int(..., 2) packs one bit per cell.
_BITS = bytes(49 if i not in (35, 10) else 48 for i in range(256))


def bfs(data, width):
    """Level-by-level BFS from S over a padded flat byte grid."""
    w = width + 1
    g = bytearray(b'#' * w + data + b'\n' + b'#' * w)
    s = data.find(83) + w
    e = data.find(69) + w
    g[s] = 0
    g[e] = 47
    frontier = [s]
    dist = 0
    while frontier:
        dist += 1
        nxt = []
        ap = nxt.append
        for i in frontier:
            j = i - 1
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
            j = i + 1
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
            j = i - w
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
            j = i + w
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
        frontier = nxt
    return -1


def probe_exit(data, width, cap=768):
    """Capped BFS out of E.

    Returns the answer if E's reachable region resolves within cap
    claimed cells (S reached, or the region exhausted with no S),
    else None.
    """
    w = width + 1
    g = bytearray(b'#' * w + data + b'\n' + b'#' * w)
    s = data.find(83) + w
    e = data.find(69) + w
    g[e] = 0
    g[s] = 47
    frontier = [e]
    claimed = 1
    dist = 0
    while frontier:
        dist += 1
        nxt = []
        ap = nxt.append
        for i in frontier:
            j = i - 1
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
            j = i + 1
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
            j = i - w
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
            j = i + w
            b = g[j]
            if b > 40:
                if b == 47:
                    return dist
                g[j] = 0
                ap(j)
        claimed += len(nxt)
        if claimed > cap:
            return None
        frontier = nxt
    return -1


def astar(data, width, manh, slack, pops_cap):
    """A* with Manhattan heuristic and Dial buckets; None when aborted."""
    w = width + 1
    rows = (len(data) + 1) // w
    g = bytearray(b'#' * w + data + b'\n' + b'#' * w)
    s = data.find(83) + w
    e = data.find(69) + w
    er, ec = divmod(e, w)
    # h(cell) = row_part[r] + col_part[c]; two small lookups per neighbour.
    row_part = [abs(r - er) for r in range(rows + 2)]
    col_part = [abs(c - ec) for c in range(w)]
    gdist = [0] * len(g)  # g + 1 per reached cell, 0 = unreached
    gdist[s] = 1
    g[s] = 0
    g[e] = 46
    buckets = [[] for _ in range(manh + 2)]
    buckets[manh].append(s)
    f = manh
    f_limit = manh + slack
    pops = 0
    while f < len(buckets):
        if f > f_limit:
            return None
        bucket = buckets[f]
        while bucket:
            i = bucket.pop()
            gi = gdist[i] - 1
            r, c = divmod(i, w)
            hr = row_part[r]
            if gi + hr + col_part[c] != f:
                continue  # stale entry, a shorter g was pushed later
            if i == e:
                return gi
            pops += 1
            if pops > pops_cap:
                return None
            ng = gi + 1
            ng1 = ng + 1
            cand = []
            j = i - 1
            if g[j] == 46:
                cand.append((hr + col_part[c - 1], j))
            j = i + 1
            if g[j] == 46:
                cand.append((hr + col_part[c + 1], j))
            j = i - w
            if g[j] == 46:
                cand.append((row_part[r - 1] + col_part[c], j))
            j = i + w
            if g[j] == 46:
                cand.append((row_part[r + 1] + col_part[c], j))
            # Push farthest-from-E first: the LIFO bucket then pops the
            # neighbour closest to E first, depth-first along the plateau
            # of equal f, which is what makes open grids nearly linear.
            cand.sort(reverse=True)
            for h, j in cand:
                old = gdist[j]
                if old == 0 or ng1 < old:
                    gdist[j] = ng1
                    nf = ng + h
                    while nf >= len(buckets):
                        buckets.append([])
                    buckets[nf].append(j)
            g[i] = 0  # closed
        f += 1
    return -1


def bitset_bfs(data, width, manh, open_count):
    """Level BFS over a bigint bit set; None when projected too slow."""
    w = width + 1
    open_mask = int(data.translate(_BITS)[::-1], 2)
    s = data.find(83)
    e = data.find(69)
    frontier = 1 << s
    unseen = open_mask ^ frontier
    exit_bit = 1 << e
    dist = 0
    while frontier:
        dist += 1
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << w) | (frontier >> w)) & unseen
        # Path length has the same parity as the Manhattan distance
        # (the grid is bipartite), so E can only appear every other level.
        if dist >= manh and (dist - manh) & 1 == 0 and frontier & exit_bit:
            return dist
        unseen ^= frontier
        if dist == 160 or dist == 640:
            seen = open_count - unseen.bit_count()
            # Linear projection of the total level count; bit-set work is
            # levels * grid size, so bail out to plain BFS when the
            # projection says the frontier is crawling (long corridors).
            if seen * 180 < open_count * dist:
                return None
    return -1


def bidirectional(data, width):
    """Bidirectional BFS, smaller frontier first; None when abandoned.

    Marks: 0 = claimed from S, 1 = claimed from E, 46 = open.
    dist holds +(level + 1) from S and -(level + 1) from E, so a step
    onto the other side's cell gives the full path length at once.
    The search stops once the two frontier levels can no longer beat
    the best meeting found.
    """
    w = width + 1
    g = bytearray(b'#' * w + data + b'\n' + b'#' * w)
    s = data.find(83) + w
    e = data.find(69) + w
    dist = [0] * len(g)
    dist[s] = 1
    dist[e] = -1
    g[s] = 0
    g[e] = 1
    front_a = [s]
    front_b = [e]
    da = db = 0
    best = -1
    claimed = 2
    probed = False
    while front_a and front_b:
        if best >= 0 and da + db + 1 >= best:
            return best
        if not probed and claimed > 2048:
            probed = True
            if len(front_a) + len(front_b) < 24:
                # Both balls are crawling through corridors; they will
                # cover the maze between them, so plain BFS is leaner.
                return None
        if len(front_a) <= len(front_b):
            da += 1
            nxt = []
            ap = nxt.append
            for i in front_a:
                j = i - 1
                b = g[j]
                if b == 46:
                    g[j] = 0
                    dist[j] = da + 1
                    ap(j)
                elif b == 1:
                    cand = da - dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
                j = i + 1
                b = g[j]
                if b == 46:
                    g[j] = 0
                    dist[j] = da + 1
                    ap(j)
                elif b == 1:
                    cand = da - dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
                j = i - w
                b = g[j]
                if b == 46:
                    g[j] = 0
                    dist[j] = da + 1
                    ap(j)
                elif b == 1:
                    cand = da - dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
                j = i + w
                b = g[j]
                if b == 46:
                    g[j] = 0
                    dist[j] = da + 1
                    ap(j)
                elif b == 1:
                    cand = da - dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
            claimed += len(nxt)
            front_a = nxt
        else:
            db += 1
            nxt = []
            ap = nxt.append
            for i in front_b:
                j = i - 1
                b = g[j]
                if b == 46:
                    g[j] = 1
                    dist[j] = -(db + 1)
                    ap(j)
                elif b == 0:
                    cand = db + dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
                j = i + 1
                b = g[j]
                if b == 46:
                    g[j] = 1
                    dist[j] = -(db + 1)
                    ap(j)
                elif b == 0:
                    cand = db + dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
                j = i - w
                b = g[j]
                if b == 46:
                    g[j] = 1
                    dist[j] = -(db + 1)
                    ap(j)
                elif b == 0:
                    cand = db + dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
                j = i + w
                b = g[j]
                if b == 46:
                    g[j] = 1
                    dist[j] = -(db + 1)
                    ap(j)
                elif b == 0:
                    cand = db + dist[j] - 1
                    if best < 0 or cand < best:
                        best = cand
            claimed += len(nxt)
            front_b = nxt
    return best


def solve(data):
    """Answer for one maze (rows joined by LF, no trailing LF)."""
    nl = data.find(b'\n')
    width = nl if nl >= 0 else len(data)
    w = width + 1
    rows = (len(data) + 1) // w
    cells = rows * width
    s = data.find(83)
    e = data.find(69)
    sr, sc = divmod(s, w)
    er, ec = divmod(e, w)
    manh = abs(sr - er) + abs(sc - ec)
    if manh == 1:
        return 1
    walls = data.count(35)
    if walls == 0:
        return manh
    if cells <= 8000:
        return bfs(data, width)
    answer = probe_exit(data, width)
    if answer is not None:
        return answer
    wall_frac = walls / cells
    if wall_frac < 0.42:
        slack = manh // 10
        if slack < 40:
            slack = 40
        answer = astar(data, width, manh, slack,
                       (cells - walls) // 4 + 4000)
        if answer is not None:
            return answer
        return bfs(data, width)
    if cells <= 40000:
        return bfs(data, width)
    if wall_frac < 0.475:
        answer = bitset_bfs(data, width, manh, cells - walls)
        if answer is not None:
            return answer
        return bfs(data, width)
    answer = bidirectional(data, width)
    if answer is not None:
        return answer
    return bfs(data, width)


def main():
    in_dir = environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = listdir(in_dir)[0]
    with open(in_dir + '/' + name, 'rb') as fh:
        data = fh.read()
    if data.endswith(b'\n'):
        data = data[:-1]
    answers = [str(solve(maze)) for maze in data.split(b'\n\n')]
    out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
    with open(out_dir + '/' + out_name, 'w') as fh:
        fh.write('\n'.join(answers) + '\n')


if __name__ == '__main__':
    main()
