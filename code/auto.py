KINDS = ('X', 'Z_IZ', 'Z_XY', 'Y_IY', 'Y_XZ')
TAU_L = {
    'X':    (-1, ('Z_IZ', 'Z_XY')),
    'Z_IZ': (-1, ('Z_IZ', 'Z_XY')),
    'Z_XY': (-1, ('Z_IZ', 'Z_XY')),
    'Y_IY': (0,  ('Z_IZ',)),
    'Y_XZ': (+1, ('X', 'Y_IY', 'Y_XZ')),
}
TAU_R = {
    'X':    (+1, ('Z_IZ', 'Z_XY')),
    'Z_IZ': (+1, ('Z_IZ', 'Z_XY')),
    'Z_XY': (+1, ('Z_IZ', 'Z_XY')),
    'Y_IY': (0,  ('Z_IZ',)),
    'Y_XZ': (-1, ('X', 'Y_IY', 'Y_XZ')),
}
TINV_L = {
    'X':    (-1, ('Y_IY', 'Y_XZ')),
    'Y_IY': (-1, ('Y_IY', 'Y_XZ')),
    'Y_XZ': (-1, ('Y_IY', 'Y_XZ')),
    'Z_IZ': (0,  ('Y_IY',)),
    'Z_XY': (+1, ('X', 'Z_IZ', 'Z_XY')),
}
TINV_R = {
    'X':    (+1, ('Y_IY', 'Y_XZ')),
    'Y_IY': (+1, ('Y_IY', 'Y_XZ')),
    'Y_XZ': (+1, ('Y_IY', 'Y_XZ')),
    'Z_IZ': (0,  ('Y_IY',)),
    'Z_XY': (-1, ('X', 'Z_IZ', 'Z_XY')),
}


def get_lr_sig(k):
    d = dict(k)
    xs = sorted(d)
    l, r = xs[0], xs[-1]
    fl, fr = d[l], d[r]
    f2 = d.get(l + 1, 'I')
    r2 = d.get(r - 1, 'I')
    if fl == 'X':
        kL = 'X'
    elif fl == 'Z':
        kL = 'Z_IZ' if f2 in 'IZ' else 'Z_XY'
    else:
        kL = 'Y_IY' if f2 in 'IY' else 'Y_XZ'
    if fr == 'X':
        kR = 'X'
    elif fr == 'Z':
        kR = 'Z_IZ' if r2 in 'IZ' else 'Z_XY'
    else:
        kR = 'Y_IY' if r2 in 'IY' else 'Y_XZ'
    return l, kL, r, kR


def verify_edge_transition_rules():
    print("[1] Exhaustively verifying edge-transition rules on all Pauli strings of width 1..4...")
    tau, tinv = make_tau_num(1.1)
    checked = 0
    for w in range(1, 5):
        for st in itertools.product('IXYZ', repeat=w):
            if st[0] == 'I' or st[-1] == 'I':
                continue
            k = tuple((i, p) for i, p in enumerate(st) if p != 'I')
            l, kL, r, kR = get_lr_sig(k)
            for fname, fn, Ltbl, Rtbl in [('tau', tau, TAU_L, TAU_R), ('tinv', tinv, TINV_L, TINV_R)]:
                dl, kLs = Ltbl[kL]
                dr, kRs = Rtbl[kR]
                img = fn({k: 1.0})
                assert len(img) > 0
                for ki in img:
                    if not ki:
                        continue
                    li, kLi, ri, kRi = get_lr_sig(ki)
                    # Note: for width-shrinking collisions where both ends cancel completely
                    # (e.g., Y_0 Z_1 Y_2 under tau -> B_1), li == l+dl and ri == r+dr still hold,
                    # or width strictly shrinks if interior cancellations occur.
                    if dr - dl >= 0:
                        assert li == l + dl and kLi in kLs, f"Left mismatch {fname} on {k}: got ({li},{kLi})"
                        assert ri == r + dr and kRi in kRs, f"Right mismatch {fname} on {k}: got ({ri},{kRi})"
                    else:
                        assert (ri - li + 1) <= (r - l + 1) + (dr - dl), f"Width did not shrink for {fname} on {k}"
            checked += 1
    print(f"    PASSED ({checked} Pauli strings checked, 0 violations).")


# ---------------------------------------------------------------------------
# 2. Exact 3-stage all-width induction for n = 2 and n = 3
# ---------------------------------------------------------------------------
def run_all_width_induction(n, chlist=None, yshift=-1):
    all_sigs = [(b, aL, kL, aR, kR)
                for b in range(n) for aL in range(n) for kL in KINDS
                for aR in range(n) for kR in KINDS]
    sig2i = {s: i for i, s in enumerate(all_sigs)}
    M = len(all_sigs)
    ALL_MASK = (1 << M) - 1

    choice_mask = [[0, 0] for _ in range(2 * n * n)]
    for b in range(n):
        for a in range(n):
            idx0 = 2 * (n * b + a)
            idx1 = idx0 + 1
            for i, (sb, aL, kL, aR, kR) in enumerate(all_sigs):
                if sb != b:
                    continue
                if aL == a and kL in ('X', 'Y_IY', 'Y_XZ'):
                    choice_mask[idx0][0] |= (1 << i)
                if (aR == a and kR in ('X', 'Z_IZ', 'Z_XY')) or (aR == (a + yshift) % n and kR == 'Y_IY'):
                    choice_mask[idx0][1] |= (1 << i)
                if aR == a and kR in ('X', 'Y_IY', 'Y_XZ'):
                    choice_mask[idx1][0] |= (1 << i)
                if (aL == a and kL in ('X', 'Z_IZ', 'Z_XY')) or (aL == (a - 1) % n and kL == 'Y_IY'):
                    choice_mask[idx1][1] |= (1 << i)

    tau_mask = [0] * M; tau_dw = [0] * M; tau_dl = [0] * M; tau_dr = [0] * M
    tinv_mask = [0] * M; tinv_dw = [0] * M; tinv_dl = [0] * M; tinv_dr = [0] * M
    for i, (b, aL, kL, aR, kR) in enumerate(all_sigs):
        bp, bm = (b + 1) % n, (b - 1) % n
        dl, kLs = TAU_L[kL]; dr, kRs = TAU_R[kR]
        tau_dl[i], tau_dr[i], tau_dw[i] = dl, dr, dr - dl
        m = 0
        for nl in kLs:
            for nr in kRs:
                m |= (1 << sig2i[(bp, (aL + dl) % n, nl, (aR + dr) % n, nr)])
        tau_mask[i] = m
        dl, kLs = TINV_L[kL]; dr, kRs = TINV_R[kR]
        tinv_dl[i], tinv_dr[i], tinv_dw[i] = dl, dr, dr - dl
        m = 0
        for nl in kLs:
            for nr in kRs:
                m |= (1 << sig2i[(bm, (aL + dl) % n, nl, (aR + dr) % n, nr)])
        tinv_mask[i] = m

    dw_neg_mask = 0
    for i in range(M):
        if tau_dw[i] < 0 or tinv_dw[i] < 0:
            dw_neg_mask |= (1 << i)

    chiral_cand = []
    for is_tau, sh in [(True, -1), (True, 0), (True, +1), (False, -1), (False, 0), (False, +1)]:
        dw_arr = tau_dw if is_tau else tinv_dw
        dl_arr = tau_dl if is_tau else tinv_dl
        dr_arr = tau_dr if is_tau else tinv_dr
        img_arr = tau_mask if is_tau else tinv_mask
        cand = 0
        for i in range(M):
            if dw_arr[i] < 0 or (dw_arr[i] == 0 and dl_arr[i] == sh and dr_arr[i] == sh):
                cand |= (1 << i)
        chiral_cand.append((cand, dw_arr, img_arr))

    def shift_ch(ch, db, da):
        res = 0
        for b in range(n):
            nb = (b + db) % n
            for a in range(n):
                na = (a + da) % n
                res |= (((ch >> (2 * (n * b + a))) & 3) << (2 * (n * nb + na)))
        return res

    def check_ch(ch):
        killed = 0
        for bit_idx in range(2 * n * n):
            killed |= choice_mask[bit_idx][(ch >> bit_idx) & 1]
        # Stage 1: unconditional
        while True:
            alive = ALL_MASK ^ killed
            if not alive:
                return 1
            add_k = 0; x = alive
            while x:
                lsb = x & -x; i = lsb.bit_length() - 1; x ^= lsb
                if (tau_mask[i] & alive) == 0 or (tinv_mask[i] & alive) == 0:
                    add_k |= lsb
            if not add_k:
                break
            killed |= add_k
        # Stage 2: strict width shrinking + dw == 0
        killed |= dw_neg_mask
        while True:
            alive = ALL_MASK ^ killed
            if not alive:
                return 2
            add_k = 0; x = alive
            while x:
                lsb = x & -x; i = lsb.bit_length() - 1; x ^= lsb
                if (tau_dw[i] == 0 and (tau_mask[i] & alive) == 0) or (tinv_dw[i] == 0 and (tinv_mask[i] & alive) == 0):
                    add_k |= lsb
            if not add_k:
                break
            killed |= add_k
        # Stage 3: fixed-width chiral projection + no-local-glider
        while True:
            alive = ALL_MASK ^ killed
            if not alive:
                return 3
            changed = False
            for cand, dw_arr, img_arr in chiral_cand:
                S = alive & cand
                if not S:
                    continue
                while True:
                    drop = 0; x = S
                    while x:
                        lsb = x & -x; i = lsb.bit_length() - 1; x ^= lsb
                        if dw_arr[i] == 0 and ((img_arr[i] & alive) & (~S)):
                            drop |= lsb
                    if not drop:
                        break
                    S ^= drop
                if S:
                    killed |= S; alive = ALL_MASK ^ killed; changed = True
            if not alive:
                return 3
            add_k = 0; x = alive
            while x:
                lsb = x & -x; i = lsb.bit_length() - 1; x ^= lsb
                if (tau_dw[i] == 0 and (tau_mask[i] & alive) == 0) or (tinv_dw[i] == 0 and (tinv_mask[i] & alive) == 0):
                    add_k |= lsb
            if add_k:
                killed |= add_k; changed = True
            if not changed:
                break
        return 0

    if chlist is not None:
        return [(ch, check_ch(ch)) for ch in chlist]
    total = 1 << (2 * n * n)
    seen = bytearray(total)
    counts = {0: 0, 1: 0, 2: 0, 3: 0}
    surv_orbits = []
    for ch in range(total):
        if seen[ch]:
            continue
        orb = set()
        for db in range(n):
            for da in range(n):
                s = shift_ch(ch, db, da)
                seen[s] = 1
                orb.add(s)
        st = check_ch(ch)
        counts[st] += len(orb)
        if st == 0:
            surv_orbits.append((ch, len(orb)))
    return counts, surv_orbits


