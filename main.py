from os import environ, listdir

_BIT = bytes(49 if c in b".SE" else 48 for c in range(256))
_OPEN = bytes(46 if c in b".SE" else 35 for c in range(256))


def _bidir(grid, w, s, e):
    grid[s] = 1
    grid[e] = 2
    fa = [s]
    fb = [e]
    da = db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            tot = da + db
            nf = []
            ap = nf.append
            for p in fa:
                q = p - 1
                v = grid[q]
                if v == 46:
                    grid[q] = 1
                    ap(q)
                elif v == 2:
                    return tot
                q = p + 1
                v = grid[q]
                if v == 46:
                    grid[q] = 1
                    ap(q)
                elif v == 2:
                    return tot
                q = p - w
                v = grid[q]
                if v == 46:
                    grid[q] = 1
                    ap(q)
                elif v == 2:
                    return tot
                q = p + w
                v = grid[q]
                if v == 46:
                    grid[q] = 1
                    ap(q)
                elif v == 2:
                    return tot
            fa = nf
        else:
            db += 1
            tot = da + db
            nf = []
            ap = nf.append
            for p in fb:
                q = p - 1
                v = grid[q]
                if v == 46:
                    grid[q] = 2
                    ap(q)
                elif v == 1:
                    return tot
                q = p + 1
                v = grid[q]
                if v == 46:
                    grid[q] = 2
                    ap(q)
                elif v == 1:
                    return tot
                q = p - w
                v = grid[q]
                if v == 46:
                    grid[q] = 2
                    ap(q)
                elif v == 1:
                    return tot
                q = p + w
                v = grid[q]
                if v == 46:
                    grid[q] = 2
                    ap(q)
                elif v == 1:
                    return tot
            fb = nf
    return -1


def _bitset(raw, w, s, e, manh):
    n = len(raw)
    remaining = int(raw.translate(_BIT), 2)
    frontier = 1 << (n - 1 - s)
    emask = 1 << (n - 1 - e)
    remaining ^= frontier
    d = 0
    while frontier:
        d += 1
        frontier = ((frontier << 1) | (frontier >> 1) |
                    (frontier << w) | (frontier >> w)) & remaining
        if d >= manh and (d - manh) & 1 == 0 and frontier & emask:
            return d
        remaining ^= frontier
    return -1


def _solve(m):
    raw = m + b"\n"
    c = raw.find(10)
    w = c + 1
    r = len(raw) // w
    s0 = raw.find(83)
    e0 = raw.find(69)
    sr, sc = divmod(s0, w)
    er, ec = divmod(e0, w)
    manh = abs(sr - er) + abs(sc - ec)
    if manh == 1:
        return 1
    if r == 1 or c == 1:
        lo, hi = (s0, e0) if s0 < e0 else (e0, s0)
        return -1 if 35 in raw[lo:hi] else manh
    walls = raw.count(35)
    if walls == 0:
        return manh
    # A start or exit with no open neighbour can never connect
    # (they are not adjacent: manh > 1 here).
    for pos, pr, pc in ((s0, sr, sc), (e0, er, ec)):
        if not ((pc > 0 and raw[pos - 1] != 35) or
                (pc + 1 < c and raw[pos + 1] != 35) or
                (pr > 0 and raw[pos - w] != 35) or
                (pr + 1 < r and raw[pos + w] != 35)):
            return -1
    density = walls / (r * c)
    if density >= 0.30 and r * c > 5000:
        # A tiny exit component (dense walls, exit shut in) settles the
        # maze at once; a large one costs only this bounded flood.
        grid = bytearray(b"#" * w + raw + b"#" * w)
        e = e0 + w
        grid[e] = 2
        frontier = [e]
        seen = 1
        d = 0
        while frontier and seen <= 400:
            d += 1
            nf = []
            ap = nf.append
            for p in frontier:
                for q in (p - 1, p + 1, p - w, p + w):
                    v = grid[q]
                    if v == 46:
                        grid[q] = 2
                        ap(q)
                    elif v == 83:
                        return d
            seen += len(nf)
            frontier = nf
        if not frontier:
            return -1
    if density >= 0.42:
        grid = list(b"#" * w + raw + b"#" * w)
        return _bidir(grid, w, s0 + w, e0 + w)

    # A* with a bucket queue: f = g + h only ever takes values
    # manh, manh+2, manh+4, ... so bucket i holds f = manh + 2i.
    # Entries pack (position, h); g is recovered as f - h.
    grid = b"#" * w + raw.translate(_OPEN) + b"#" * w
    s = s0 + w
    e = e0 + w
    er += 1
    dist = [-1] * len(grid)
    dist[s] = 0
    buckets = [[(s << 13) | manh], []]
    idx = 0
    pops = 0
    next_check = 2000
    while idx < len(buckets):
        bucket = buckets[idx]
        if not bucket:
            idx += 1
            continue
        if idx + 1 >= len(buckets):
            buckets.append([])
        away = buckets[idx + 1]
        f = manh + 2 * idx
        while bucket:
            code = bucket.pop()
            p = code >> 13
            h = code & 8191
            g = f - h
            if dist[p] != g:
                continue
            if p == e:
                return g
            pops += 1
            if pops == next_check:
                next_check *= 2
                delta = f - manh
                if (delta > 120 or pops >= 32000 or
                        (pops >= 4000 and delta >= 10 and density >= 0.30) or
                        (pops >= 8000 and delta >= 6) or
                        (pops >= 16000 and delta >= 2)):
                    # The heuristic is misleading here (long corridors,
                    # near-percolation twists, a far detour): restart with
                    # the method that fits the structure instead.
                    if delta > 120 or density >= 0.30:
                        return _bidir(list(grid), w, s, e)
                    return _bitset(raw, w, s0, e0, manh)
            ng = g + 1
            pr, pc = divmod(p, w)
            if pr <= er:
                q = p - w
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        away.append((q << 13) | (h + 1))
            if pr >= er:
                q = p + w
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        away.append((q << 13) | (h + 1))
            if pc <= ec:
                q = p - 1
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        away.append((q << 13) | (h + 1))
            if pc >= ec:
                q = p + 1
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        away.append((q << 13) | (h + 1))
            if pr > er:
                q = p - w
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        bucket.append((q << 13) | (h - 1))
            if pr < er:
                q = p + w
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        bucket.append((q << 13) | (h - 1))
            if pc > ec:
                q = p - 1
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        bucket.append((q << 13) | (h - 1))
            if pc < ec:
                q = p + 1
                if grid[q] == 46:
                    dq = dist[q]
                    if dq < 0 or dq > ng:
                        dist[q] = ng
                        bucket.append((q << 13) | (h - 1))
        idx += 1
    return -1


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [n for n in listdir(in_dir) if n.endswith(".in")]
    name = names[0] if names else listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read()
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = [str(_solve(m)) for m in data.split(b"\n\n")]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode())


main()
