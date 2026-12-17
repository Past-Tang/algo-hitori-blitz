import os

_TRANS = tuple(
    bytes(49 if i == 48 + d else 48 for i in range(256)) for d in range(1, 10)
)
_GEOM = {}


def _get_geom(R, C):
    S = C + 1
    L = R * S
    row_full = ((1 << C) - 1) << 1
    row_masks = tuple(row_full << (r * S) for r in range(R))
    all_mask = 0
    for rm in row_masks:
        all_mask |= rm
    col0 = 0
    for r in range(R):
        col0 |= 1 << (r * S + 1)
    col_masks = tuple(col0 << c for c in range(C))
    border_mask = row_masks[0] | row_masks[R - 1] | col_masks[0] | col_masks[C - 1]

    nbr = [0] * (L + 1)
    diag = [0] * (L + 1)
    row_of = [0] * (L + 1)
    col_of = [0] * (L + 1)
    rc_of = [0] * (L + 1)
    Sp1 = S + 1
    Sm1 = S - 1

    for r in range(R):
        rm = row_masks[R - 1 - r]
        base = r * S
        for c in range(C):
            bit_i = L - 1 - (base + c)
            idx = bit_i + 1
            b = 1 << bit_i
            cm = col_masks[C - 1 - c]
            nbr[idx] = ((b << 1) | (b >> 1) | (b << S) | (b >> S)) & all_mask
            diag[idx] = ((b << Sp1) | (b << Sm1) | (b >> Sm1) | (b >> Sp1)) & all_mask
            row_of[idx] = rm
            col_of[idx] = cm
            rc_of[idx] = rm | cm

    g = (
        all_mask,
        border_mask,
        tuple(nbr),
        tuple(diag),
        tuple(row_of),
        tuple(col_of),
        tuple(rc_of),
    )
    _GEOM[(R, C)] = g
    return g


def _solve_1d(R, C, buf, S):
    N = R * C
    if N == 1:
        return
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
                return


def solve_board(R, C, data, p0, _int=int, _trans=_TRANS, _geom=_GEOM):
    S = C + 1
    L = R * S
    raw = data[p0 : p0 + L]
    buf = bytearray(raw)
    if R < 2 or C < 2:
        _solve_1d(R, C, buf, S)
        return buf

    g = _geom.get((R, C))
    if g is None:
        g = _get_geom(R, C)
    all_mask, border_mask, nbr, diag, row_of, col_of, rc_of = g

    tr = raw.translate
    dm = [0] * 58
    sh_q = 0
    wh_q = 0
    code = 49
    for t in _trans:
        m = _int(tr(t), 2)
        dm[code] = m
        code += 1
        if m & (m - 1):
            wh_q |= (((m << 1) & (m >> 1)) & all_mask) | ((m << S) & (m >> S))
            hp = m & (m >> 1)
            while hp:
                lsb = hp & -hp
                hp ^= lsb
                sh_q |= (m & row_of[lsb.bit_length()]) & ~(lsb | (lsb << 1))
            vp = m & (m >> S)
            while vp:
                lsb = vp & -vp
                vp ^= lsb
                sh_q |= (m & col_of[lsb.bit_length()]) & ~(lsb | (lsb << S))

    if sh_q & wh_q:
        return buf

    raw_rev = b"\x00" + raw[::-1]
    sh = 0
    avail = all_mask
    wh = 0
    unk = all_mask ^ wh_q
    cB = 0
    rB = border_mask
    int_sh = 0
    comps = []
    stack = []

    while True:
        ok = True
        while sh_q or wh_q:
            while sh_q:
                b = sh_q & -sh_q
                sh_q ^= b
                idx = b.bit_length()
                nb = nbr[idx]
                if nb & (sh | sh_q):
                    ok = False
                    break
                dnb = diag[idx]
                forced_w = nb
                if b & rB:
                    forced_w |= rB & dnb
                    nc = cB | b
                    nr = rB | dnb
                    if int_sh and (dnb & int_sh):
                        new_comps = []
                        for ck, rk in comps:
                            if dnb & ck:
                                forced_w |= nr & rk
                                nc |= ck
                                nr |= rk
                                int_sh ^= ck
                            else:
                                new_comps.append((ck, rk))
                        comps = new_comps
                    cB = nc
                    rB = nr
                elif int_sh and (dnb & int_sh):
                    nc = b
                    nr = dnb
                    new_comps = []
                    for ck, rk in comps:
                        if dnb & ck:
                            forced_w |= nr & rk
                            nc |= ck
                            nr |= rk
                        else:
                            new_comps.append((ck, rk))
                    new_comps.append((nc, nr))
                    comps = new_comps
                    int_sh |= b
                else:
                    comps.append((b, dnb))
                    int_sh |= b

                sh |= b
                avail ^= b
                unk ^= b
                nw = forced_w & unk
                if nw:
                    if nw & sh_q:
                        ok = False
                        break
                    wh_q |= nw
                    unk ^= nw
            if not ok:
                break

            if wh_q:
                wh |= wh_q
                while wh_q:
                    b = wh_q & -wh_q
                    wh_q ^= b
                    idx = b.bit_length()
                    ns = ((dm[raw_rev[idx]] & rc_of[idx]) ^ b) & avail
                    if ns:
                        if ns & wh:
                            ok = False
                            break
                        sh_q |= ns
                if not ok:
                    break

        if not ok:
            if not stack:
                return buf
            sh, avail, wh, unk, cB, rB, int_sh, comps, wh_q = stack.pop()
            sh_q = 0
            unk ^= wh_q
            continue

        best_b = 0
        t = unk
        while t:
            b = t & -t
            t ^= b
            idx = b.bit_length()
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
            while sh:
                lsb = sh & -sh
                buf[L - lsb.bit_length()] = 35
                sh ^= lsb
            return buf

        stack.append((sh, avail, wh, unk, cB, rB, int_sh, comps.copy(), best_b))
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
