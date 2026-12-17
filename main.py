import os

_TRANS = tuple(b"0" * c + b"1" + b"0" * (255 - c) for c in range(49, 58))
_POW1 = [0] + [1 << i for i in range(160)]
_GEOM = {}


def _get_geom(R, C):
    S = C + 1
    L = R * S
    row_full = ((1 << C) - 1) << 1
    row_masks = [row_full << s for s in range(0, L, S)]
    all_mask = 0
    for rm in row_masks:
        all_mask |= rm
    col0 = 0
    for s in range(1, L, S):
        col0 |= 1 << s
    col_masks = [col0 << c for c in range(C)]
    border_mask = row_masks[0] | row_masks[-1] | col_masks[0] | col_masks[-1]
    cm0 = [0] + col_masks
    rc_of = [0] + [rm | cm for rm in row_masks for cm in cm0]
    g = (all_mask, border_mask, row_masks, col_masks, rc_of)
    _GEOM[(R, C)] = g
    return g


def _solve_1d(R, C, raw, S):
    buf = bytearray(raw)
    N = R * C
    if N == 1:
        return buf
    step = 1 if R == 1 else S
    digits = [buf[i * step] for i in range(N)]
    for s0 in (0, 1):
        for s1 in (0, 1):
            if N == 2 and s0 and s1:
                continue
            seen = set()
            ok = True
            for i in range(N):
                if (i == 0 and s0) or (i == N - 1 and s1):
                    continue
                d = digits[i]
                if d in seen:
                    ok = False
                    break
                seen.add(d)
            if ok:
                if s0:
                    buf[0] = 35
                if s1:
                    buf[(N - 1) * step] = 35
                return buf
    return buf


def solve_board(
    R, C, data, p0, _int=int, _trans=_TRANS, _pow1=_POW1, _geom=_GEOM
):
    S = C + 1
    L = R * S
    raw = data[p0 : p0 + L]
    if R < 2 or C < 2:
        return _solve_1d(R, C, raw, S)

    g = _geom.get((R, C))
    if g is None:
        g = _get_geom(R, C)
    all_mask, border_mask, row_masks, col_masks, rc_of = g
    if L >= len(_pow1):
        _pow1.extend(1 << i for i in range(len(_pow1) - 1, L + 1))

    Sp1 = S + 1
    Sm1 = S - 1
    tr = raw.translate
    dms = [_int(tr(t), 2) for t in _trans]
    dm = [0] * 49 + dms
    sh_q = 0
    wh_q = 0
    for m in dms:
        if m & (m - 1):
            wh_q |= ((m << 1) & (m >> 1)) | ((m << S) & (m >> S))
            hp = m & (m >> 1)
            while hp:
                idx = hp.bit_length()
                lsb = _pow1[idx]
                hp ^= lsb
                sh_q |= (m & row_masks[(idx - 1) // S]) ^ (lsb | (lsb << 1))
            vp = m & (m >> S)
            while vp:
                idx = vp.bit_length()
                lsb = _pow1[idx]
                vp ^= lsb
                sh_q |= (m & col_masks[((idx - 1) % S) - 1]) ^ (lsb | (lsb << S))
    wh_q &= all_mask

    if sh_q & wh_q:
        return bytearray(raw)

    raw_rev = b"\x00" + raw[::-1]
    sh = 0
    avail = all_mask
    wh = 0
    unk = all_mask ^ wh_q
    stack = []

    while True:
        ok = True
        prev_sh = -1
        while True:
            while sh_q or wh_q:
                if sh_q:
                    nb_all = (
                        (sh_q << 1) | (sh_q >> 1) | (sh_q << S) | (sh_q >> S)
                    ) & all_mask
                    if nb_all & (sh | sh_q):
                        ok = False
                        break
                    sh |= sh_q
                    avail ^= sh_q
                    unk ^= sh_q
                    sh_q = 0
                    nw = nb_all & unk
                    if nw:
                        wh_q |= nw
                        unk ^= nw
                if wh_q:
                    wh |= wh_q
                    while wh_q:
                        idx = wh_q.bit_length()
                        b = _pow1[idx]
                        wh_q ^= b
                        sh_q |= (dm[raw_rev[idx]] & rc_of[idx]) ^ b
                    sh_q &= avail
                    if sh_q & wh:
                        ok = False
                        break
            if not ok:
                break
            if not sh or sh == prev_sh:
                break
            prev_sh = sh

            # Theorem 6 & 8: Planar-dual Euler-Forest connectivity + seen2 cut vertices
            e1 = sh & (sh >> Sp1)
            e2 = sh & (sh >> Sm1)
            cB = sh & border_mask
            if not (e1 or e2):
                if cB and unk:
                    d1 = cB << Sp1
                    d2 = cB << Sm1
                    d3 = cB >> Sm1
                    d4 = cB >> Sp1
                    s1 = border_mask
                    s2 = s1 & d1
                    s1 |= d1
                    s2 |= s1 & d2
                    s1 |= d2
                    s2 |= s1 & d3
                    s1 |= d3
                    s2 |= s1 & d4
                    nw = s2 & unk
                    if nw:
                        wh_q = nw
                        unk ^= nw
                        continue
                break

            diag_deg = e1 | (e1 << Sp1) | e2 | (e2 << Sm1)
            edges = cB.bit_count() + e1.bit_count() + e2.bit_count()
            front = cB & diag_deg
            rem_d = diag_deg ^ front
            if front and rem_d:
                while True:
                    nxt = (
                        (front << Sp1)
                        | (front << Sm1)
                        | (front >> Sm1)
                        | (front >> Sp1)
                    ) & rem_d
                    if not nxt:
                        break
                    cB |= nxt
                    rem_d ^= nxt
                    if not rem_d:
                        break
                    front = nxt

            if not rem_d:
                if edges != cB.bit_count():
                    ok = False
                    break
                if unk and cB:
                    d1 = cB << Sp1
                    d2 = cB << Sm1
                    d3 = cB >> Sm1
                    d4 = cB >> Sp1
                    s1 = border_mask
                    s2 = s1 & d1
                    s1 |= d1
                    s2 |= s1 & d2
                    s1 |= d2
                    s2 |= s1 & d3
                    s1 |= d3
                    s2 |= s1 & d4
                    nw = s2 & unk
                    if nw:
                        wh_q = nw
                        unk ^= nw
                        continue
                break

            active_w = cB | rem_d
            k = 1
            big_int = None
            r_scan = rem_d
            while r_scan:
                k += 1
                ck = _pow1[r_scan.bit_length()]
                r_scan ^= ck
                front = ck
                while r_scan:
                    nxt = (
                        (front << Sp1)
                        | (front << Sm1)
                        | (front >> Sm1)
                        | (front >> Sp1)
                    ) & r_scan
                    if not nxt:
                        break
                    ck |= nxt
                    r_scan ^= nxt
                    front = nxt
                if unk:
                    t2 = ck & (ck - 1)
                    if t2 & (t2 - 1):
                        if big_int is None:
                            big_int = [ck]
                        else:
                            big_int.append(ck)

            if edges != active_w.bit_count() + 1 - k:
                ok = False
                break

            if unk:
                cut = 0
                if cB:
                    d1 = cB << Sp1
                    d2 = cB << Sm1
                    d3 = cB >> Sm1
                    d4 = cB >> Sp1
                    s1 = border_mask
                    s2 = s1 & d1
                    s1 |= d1
                    s2 |= s1 & d2
                    s1 |= d2
                    s2 |= s1 & d3
                    s1 |= d3
                    s2 |= s1 & d4
                    cut = s2
                if big_int is not None:
                    for ck in big_int:
                        d1 = ck << Sp1
                        d2 = ck << Sm1
                        d3 = ck >> Sm1
                        d4 = ck >> Sp1
                        s1 = d1
                        s2 = s1 & d2
                        s1 |= d2
                        s2 |= s1 & d3
                        s1 |= d3
                        s2 |= s1 & d4
                        cut |= s2
                nw = cut & unk
                if nw:
                    wh_q = nw
                    unk ^= nw
                    continue
            break

        if not ok:
            if not stack:
                return bytearray(raw)
            sh, avail, wh, unk, wh_q = stack.pop()
            sh_q = 0
            unk ^= wh_q
            continue

        best_b = 0
        t = unk
        while t:
            idx = t.bit_length()
            b = _pow1[idx]
            t ^= b
            rivals = ((dm[raw_rev[idx]] & rc_of[idx]) ^ b) & avail
            if not rivals:
                wh |= b
                unk ^= b
                continue
            if rivals & (rivals - 1):
                best_b = b
                break
            if not best_b:
                best_b = b

        if not best_b:
            buf = bytearray(raw)
            while sh:
                idx = sh.bit_length()
                sh ^= _pow1[idx]
                buf[L - idx] = 35
            return buf

        stack.append((sh, avail, wh, unk, best_b))
        sh_q = best_b
        wh_q = 0


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    fname = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            fname = name
            break

    obin = getattr(os, "O_BINARY", 0)
    fd = os.open(os.path.join(in_dir, fname), os.O_RDONLY | obin)
    chunks = []
    while True:
        chunk = os.read(fd, 65536)
        if not chunk:
            break
        chunks.append(chunk)
    os.close(fd)
    data = chunks[0] if len(chunks) == 1 else b"".join(chunks)

    if b"\r" in data:
        data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    if not data.endswith(b"\n"):
        data += b"\n"

    n = len(data)
    pos = 0
    out_parts = []
    solve = solve_board
    while pos < n:
        while pos < n and data[pos] == 10:
            pos += 1
        if pos >= n:
            break
        nl = data.find(10, pos)
        sp = data.find(32, pos, nl)
        R = int(data[pos:sp])
        C = int(data[sp + 1 : nl])
        p0 = nl + 1
        out_parts.append(solve(R, C, data, p0))
        pos = p0 + R * (C + 1)

    out_bytes = b"".join(out_parts)
    fd = os.open(
        os.path.join(out_dir, fname[:-3] + ".out"),
        os.O_WRONLY | os.O_CREAT | os.O_TRUNC | obin,
        0o644,
    )
    view = memoryview(out_bytes)
    written = 0
    total = len(out_bytes)
    while written < total:
        written += os.write(fd, view[written:])
    os.close(fd)
    os._exit(0)


if __name__ == "__main__":
    main()
