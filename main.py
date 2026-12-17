import os


def _solve_1d(R, C, buf, S):
    # Exact solver for degenerate 1xC or Rx1 boards (R < 2 or C < 2)
    N = R * C
    step = 1 if R == 1 else S
    digits = [buf[i * step] for i in range(N)]
    if N == 1:
        return
    # Any interior cell (0 < i < N - 1) cannot be shaded (splits the 1D strip).
    # Only endpoints 0 and N-1 may be shaded (and not both if N == 2).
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


def solve_board(R, C, data, p0):
    S = C + 1
    buf = bytearray(data[p0 : p0 + R * S])
    if R < 2 or C < 2:
        _solve_1d(R, C, buf, S)
        return buf

    N_bits = R * S
    row_full = (1 << C) - 1
    row_masks = [row_full << (r * S) for r in range(R)]
    all_mask = 0
    for rm in row_masks:
        all_mask |= rm

    col0 = 0
    for r in range(R):
        col0 |= 1 << (r * S)
    col_masks = [col0 << c for c in range(C)]
    border_mask = row_masks[0] | row_masks[R - 1] | col_masks[0] | col_masks[C - 1]

    # Build per-digit bitmasks (digits '1'..'9' are ASCII 49..57)
    dmask = [0] * 10
    for r in range(R):
        base = r * S
        for c in range(C):
            i = base + c
            dmask[buf[i] - 48] |= 1 << i

    # Precompute neighbor, diagonal, and duplicate masks + initial static deductions
    sh_init = 0
    wh_init = 0
    active_mask = 0

    for d in range(1, 10):
        m = dmask[d]
        if not m:
            continue
        # Sandwich rule: A - X - A (horizontal and vertical)
        wh_init |= ((m << 1) & (m >> 1)) & all_mask
        wh_init |= (m << S) & (m >> S)

        # Horizontal adjacent pairs A - A ... A
        hp = m & (m >> 1)
        while hp:
            lsb = hp & -hp
            hp ^= lsb
            r = (lsb.bit_length() - 1) // S
            sh_init |= (m & row_masks[r]) & ~(lsb | (lsb << 1))

        # Vertical adjacent pairs A / A ... A
        vp = m & (m >> S)
        while vp:
            lsb = vp & -vp
            vp ^= lsb
            c = (lsb.bit_length() - 1) % S
            sh_init |= (m & col_masks[c]) & ~(lsb | (lsb << S))

        # Cells with duplicates in row or column
        act_d = 0
        for r in range(R):
            rm = m & row_masks[r]
            if rm & (rm - 1):
                act_d |= rm
        for c in range(C):
            cm = m & col_masks[c]
            if cm & (cm - 1):
                act_d |= cm
        active_mask |= act_d
        wh_init |= m ^ act_d

    # Fast exit if no duplicates at all
    if not active_mask:
        return buf

    nbr = [0] * N_bits
    diag = [0] * N_bits
    dup = [0] * N_bits
    Sp1 = S + 1
    Sm1 = S - 1

    for r in range(R):
        rm = row_masks[r]
        base = r * S
        for c in range(C):
            i = base + c
            b = 1 << i
            nbr[i] = ((b << 1) | (b >> 1) | (b << S) | (b >> S)) & all_mask
            diag[i] = ((b << Sp1) | (b << Sm1) | (b >> Sm1) | (b >> Sp1)) & all_mask
            if active_mask & b:
                dup[i] = (dmask[buf[i] - 48] & (rm | col_masks[c])) ^ b

    # Dual-wall propagation using Theorem 7 (incremental component-reach algebra)
    def propagate(sh, wh, cB, rB, comps, sh_q, wh_q):
        while sh_q or wh_q:
            while sh_q:
                b = sh_q & -sh_q
                sh_q ^= b
                if b & wh:
                    return None
                if b & sh:
                    continue
                idx = b.bit_length() - 1
                nb = nbr[idx]
                if nb & sh:
                    return None

                # Insert b into Dual Wall W(sh)
                dnb = diag[idx]
                is_b = b & border_mask
                nc = b
                nr = dnb
                forced_w = nb
                merged_B = False

                hB = dnb & cB
                if is_b:
                    if hB:
                        return None
                    forced_w |= rB & nr
                    nc |= cB
                    nr |= rB
                    merged_B = True
                elif hB:
                    if hB & (hB - 1):
                        return None
                    forced_w |= rB & nr
                    nc |= cB
                    nr |= rB
                    merged_B = True

                if comps and (dnb & (sh ^ cB)):
                    new_comps = []
                    for ck, rk in comps:
                        hk = dnb & ck
                        if hk:
                            if hk & (hk - 1):
                                return None
                            forced_w |= nr & rk
                            nc |= ck
                            nr |= rk
                        else:
                            new_comps.append((ck, rk))
                    comps = tuple(new_comps)

                if merged_B:
                    cB = nc
                    rB = nr
                else:
                    comps = comps + ((nc, nr),)

                sh |= b
                nw = forced_w & ~(sh | wh)
                if nw:
                    if nw & sh_q:
                        return None
                    wh_q |= nw

            while wh_q:
                b = wh_q & -wh_q
                wh_q ^= b
                if b & sh:
                    return None
                if b & wh:
                    continue
                wh |= b
                ns = dup[b.bit_length() - 1] & ~sh
                if ns:
                    if ns & wh:
                        return None
                    sh_q |= ns

        return (sh, wh, cB, rB, comps)

    root = propagate(0, 0, 0, border_mask, (), sh_init, wh_init)
    if root is None:
        return buf

    # Iterative DFS branching on active undecided cell with most remaining rivals (unshaded first)
    stack = [root]
    while stack:
        sh, wh, cB, rB, comps = stack.pop()
        avail = all_mask ^ sh
        unk = avail & ~wh & active_mask

        best_b = 0
        best_score = -1
        t = unk
        while t:
            b = t & -t
            t ^= b
            idx = b.bit_length() - 1
            rivals = dup[idx] & avail
            if not rivals:
                continue
            sc = (rivals.bit_count() << 3) + (nbr[idx] & unk).bit_count()
            if sc > best_score:
                best_score = sc
                best_b = b

        if not best_b:
            # Solved! All remaining undecided cells have no active rivals and avail is connected.
            while sh:
                lsb = sh & -sh
                buf[lsb.bit_length() - 1] = 35
                sh ^= lsb
            return buf

        # Push shaded branch first (tried second), unshaded branch second (tried first)
        res_sh = propagate(sh, wh, cB, rB, comps, best_b, 0)
        if res_sh is not None:
            stack.append(res_sh)
        res_wh = propagate(sh, wh, cB, rB, comps, 0, best_b)
        if res_wh is not None:
            stack.append(res_wh)

    return buf


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    fname = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            fname = name
            break

    in_path = os.path.join(in_dir, fname)
    fd = os.open(in_path, os.O_RDONLY)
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
        out_parts.append(solve_board(R, C, data, p0))
        pos = p0 + R * (C + 1)

    out_bytes = b"".join(out_parts)
    out_path = os.path.join(out_dir, fname[:-3] + ".out")
    fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    view = memoryview(out_bytes)
    written = 0
    total = len(out_bytes)
    while written < total:
        written += os.write(fd, view[written:])
    os.close(fd)
    os._exit(0)


if __name__ == "__main__":
    main()
