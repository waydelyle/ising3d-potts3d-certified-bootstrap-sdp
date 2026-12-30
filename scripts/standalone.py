#!/usr/bin/env python3
"""Standalone 256-bit Arb checker for unpacked JSON.

This tool checks individual spin, gauge, Potts and Darboux proofs. Its
pressure dispatch uses a factor of three and tests coupling-ball overlap.
Use replay.py for the archive-specific dimension, target, side, path and
exact rational coupling checks. Only parsed rational fields reject floats.
The displayed values are diagnostic. The verified inequalities refer to
the exact claims in the input.
"""

import sys
import os
import json
import math
import functools
import itertools
import collections
from fractions import Fraction
from decimal import Decimal, getcontext

import flint
from flint import arb, ctx as flint_ctx

flint_ctx.prec = 256
getcontext().prec = 50


def require(cond, msg):
    if not cond:
        raise ValueError(f"VERIFICATION FAILED: {msg}")


def parse_exact_fraction(v):
    """Parse an exact integer or rational string 'p/q' or decimal string. Rejects floats!"""
    if isinstance(v, bool):
        raise ValueError("Boolean not allowed as exact rational")
    if isinstance(v, int):
        return Fraction(v)
    if isinstance(v, str):
        s = v.strip()
        require(len(s) > 0, "Empty rational string")
        return Fraction(s)
    raise ValueError(f"Floating-point or unsupported exact scalar type: {type(v).__name__}")


def frac_to_arb(fr):
    """Convert exact Fraction to 256-bit Arb enclosure."""
    return arb(fr.numerator) / arb(fr.denominator)


def parse_exact_arb(v):
    return frac_to_arb(parse_exact_fraction(v))


def arb_lower_str(x, digits=30):
    """Rigorous lower bound as exact Decimal from Arb ball [mid - rad, mid + rad]."""
    lo = x.lower()
    return Decimal(lo.str(digits, radius=False))


def arb_upper_str(x, digits=30):
    hi = x.upper()
    return Decimal(hi.str(digits, radius=False))


def check_arb_ge(lhs, rhs, msg):
    """Certify lhs >= rhs rigorously in Arb ball arithmetic (lhs.lower() >= rhs.upper())."""
    diff = lhs - rhs
    require(bool(diff >= 0) or (diff.lower() >= 0), f"{msg} (diff={diff})")


def check_arb_gt(lhs, rhs, msg):
    diff = lhs - rhs
    require(bool(diff > 0), f"{msg} (diff={diff})")


# ==============================================================================
# PSD CERTIFICATION (ZERO FLOATING-POINT TRUST)
# ==============================================================================

def verify_and_extract_psd_matrix(psd_spec, n):
    """
    Verify that the dual matrix Z (size n x n, symmetric) is rigorously PSD,
    and return a list of nonzero (i, j, arb_val) entries for i <= j (with off-diag
    returned as the symmetric matrix entry Z_{ij}, caller multiplies off-diag by 2
    or iterates full (i,j)).
    Here we return full dict {(i, j): arb_val} for all 0 <= i, j < n (symmetric).
    """
    require(isinstance(psd_spec, dict), "PSD spec must be dict")
    method = psd_spec.get("method")
    require(
        method in ("rank1_sum", "ldlt", "arb_cholesky", "arb_diag_shift_cholesky"),
        f"Unsupported PSD certification method: {method}",
    )

    if method == "rank1_sum":
        factors = psd_spec.get("factors")
        require(isinstance(factors, list), "rank1_sum requires 'factors' list")
        Z = collections.defaultdict(lambda: arb(0))
        for item in factors:
            require(isinstance(item, list) and len(item) == 2, "factor must be [weight, sparse_vec]")
            w_fr = parse_exact_fraction(item[0])
            require(w_fr > 0, f"rank1 weight must be strictly positive, got {w_fr}")
            w = frac_to_arb(w_fr)
            vec = item[1]
            require(isinstance(vec, list) and len(vec) > 0, "empty rank1 vector")
            entries = []
            seen_idx = set()
            for pair in vec:
                require(isinstance(pair, list) and len(pair) == 2, "sparse entry must be [idx, val]")
                idx, val = pair
                require(type(idx) is int and 0 <= idx < n, f"vector index out of range: {idx}")
                require(idx not in seen_idx, f"duplicate index {idx} in rank1 vector")
                seen_idx.add(idx)
                v_arb = parse_exact_arb(val)
                if v_arb != 0:
                    entries.append((idx, v_arb))
            for i, vi in entries:
                for j, vj in entries:
                    Z[(i, j)] = Z[(i, j)] + w * vi * vj
        return Z

    if method == "ldlt":
        # Exact rational L D L^T: L is lower triangular with 1s on diagonal, D_k >= 0.
        D_raw = psd_spec.get("D")
        L_raw = psd_spec.get("L")
        require(isinstance(D_raw, list) and len(D_raw) == n, "ldlt D length mismatch")
        require(isinstance(L_raw, list) and len(L_raw) == n, "ldlt L length mismatch")
        D_vals = []
        for k, d in enumerate(D_raw):
            df = parse_exact_fraction(d)
            require(df >= 0, f"ldlt negative pivot D[{k}] = {df}")
            D_vals.append(frac_to_arb(df))
        # L_raw[i] is list of entries for row i, columns 0..i (with L[i][i] == 1)
        # OR sparse list of [col, val] with col <= i
        L_cols = [[] for _ in range(n)]  # col k -> list of (row i >= k, L[i,k])
        for i in range(n):
            row = L_raw[i]
            require(isinstance(row, list), f"L[{i}] must be list")
            if len(row) == i + 1 and (len(row) == 0 or not isinstance(row[0], list)):
                require(parse_exact_fraction(row[i]) == 1, f"L[{i}][{i}] must be 1")
                for k in range(i + 1):
                    v = parse_exact_arb(row[k])
                    if v != 0:
                        L_cols[k].append((i, v))
            else:
                has_diag = False
                seen = set()
                for pair in row:
                    require(isinstance(pair, list) and len(pair) == 2, "sparse L entry must be [col, val]")
                    k, val = pair
                    require(type(k) is int and 0 <= k <= i and k not in seen, f"invalid L col {k} in row {i}")
                    seen.add(k)
                    vf = parse_exact_fraction(val)
                    if k == i:
                        require(vf == 1, f"L[{i}][{i}] must be 1")
                        has_diag = True
                    if vf != 0:
                        L_cols[k].append((i, frac_to_arb(vf)))
                require(has_diag, f"missing diagonal L[{i}][{i}]=1")
        Z = collections.defaultdict(lambda: arb(0))
        for k in range(n):
            dk = D_vals[k]
            if dk == 0:
                continue
            col = L_cols[k]
            for i, lik in col:
                for j, ljk in col:
                    Z[(i, j)] = Z[(i, j)] + dk * lik * ljk
        return Z

    if method in ("arb_cholesky", "arb_diag_shift_cholesky"):
        # Dense upper-triangular or full symmetric matrix given as exact rationals.
        # Format: "upper": list of n rows, row i has entries for j = i..n-1
        # OR "entries": list of [i, j, exact_val] with 0 <= i <= j < n
        mat = [[arb(0)] * n for _ in range(n)]
        if "upper" in psd_spec:
            upper = psd_spec["upper"]
            require(isinstance(upper, list) and len(upper) == n, "upper row count mismatch")
            for i in range(n):
                row = upper[i]
                require(isinstance(row, list) and len(row) == n - i, f"upper row {i} length mismatch")
                for off, val in enumerate(row):
                    j = i + off
                    a = parse_exact_arb(val)
                    mat[i][j] = a
                    mat[j][i] = a
        elif "entries" in psd_spec:
            seen = set()
            for item in psd_spec["entries"]:
                require(isinstance(item, list) and len(item) == 3, "entry must be [i, j, val]")
                i, j, val = item
                require(type(i) is int and type(j) is int and 0 <= i <= j < n, "entry indices invalid")
                require((i, j) not in seen, f"duplicate entry ({i},{j})")
                seen.add((i, j))
                a = parse_exact_arb(val)
                mat[i][j] = a
                mat[j][i] = a
        else:
            raise ValueError("arb_cholesky requires 'upper' or 'entries'")

        # Rigorous 256-bit Arb Cholesky factorization Z = L L^T.
        # If every pivot ball d_i satisfies d_i > 0 strictly in Arb interval arithmetic,
        # then by Sylvester's criterion / Cholesky theorem every real matrix in the ball
        # (in particular our exact rational matrix Z) is strictly positive definite!
        L = [[arb(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1):
                s = mat[i][j]
                for k in range(j):
                    s = s - L[i][k] * L[j][k]
                if i == j:
                    require(bool(s > 0), f"Arb Cholesky failed at pivot {i}: s = {s}")
                    L[i][j] = s.sqrt()
                else:
                    L[i][j] = s / L[j][j]

        Z = {}
        for i in range(n):
            for j in range(n):
                if mat[i][j] != 0:
                    Z[(i, j)] = mat[i][j]
        return Z


# ==============================================================================
# 1. ISING SPIN DUAL SDP VERIFIER (d = 1, 2, 3)
# ==============================================================================

def get_dim_perms(dim):
    return list(itertools.permutations(range(dim)))


def canonical_spin_orbit(points, dim):
    """Canonical orbit representative of a finite spin set in Z^dim under translations + B_dim."""
    if not points:
        return ()
    if len(points) == 2:
        diffs = tuple(sorted(abs(points[0][k] - points[1][k]) for k in range(dim)))
        return (tuple(0 for _ in range(dim)), diffs)
    perms = get_dim_perms(dim)
    choices = []
    for c in range(dim):
        col = tuple(p[c] for p in points)
        lo = min(col)
        hi = max(col)
        choices.append({tuple(x - lo for x in col), tuple(hi - x for x in col)})
    best = None
    for t in itertools.product(*choices):
        for pm in perms:
            cand = tuple(sorted(tuple(t[pm[k]][r] for k in range(dim)) for r in range(len(points))))
            if best is None or cand < best:
                best = cand
    return best


def parse_spin_set(A, dim, max_coord=30):
    require(isinstance(A, list), "spin set must be list of coordinate tuples")
    pts = []
    for x in A:
        require(isinstance(x, list) and len(x) == dim, f"site must have length {dim}")
        pt = tuple(x)
        for c in pt:
            require(type(c) is int and abs(c) <= max_coord, f"invalid coordinate {c}")
        pts.append(pt)
    require(len(set(pts)) == len(pts), "duplicate site in spin set")
    return tuple(sorted(pts))


def ising_walsh_coeffs(J_arb, dim):
    """
    Exact 256-bit Arb Walsh coefficients q_k for k in {1, 3, ..., 2*dim - 1}
    for single-site conditional expectation tanh(J * sum_{j in N(i)} s_j) on Z^dim.
    """
    deg = 2 * dim
    qs = {}
    for k in range(1, deg, 2):
        acc = arb(0)
        # Group by m negative spins out of deg; pair m with deg - m (odd function).
        for m in range(deg // 2):
            weight = 0
            for j in range(m + 1):
                if j <= k and (m - j) <= (deg - k):
                    weight += ((-1) ** j) * math.comb(k, j) * math.comb(deg - k, m - j)
            if weight != 0:
                acc = acc + arb(weight) * (arb(deg - 2 * m) * J_arb).tanh()
        qs[k] = acc / arb(2 ** (deg - 1))
    return qs


def verify_green_walk_3d(green_list, t_upper_arb):
    """
    Verify non-backtracking walk supersolution on 48^3 torus (ONLY valid when 5*t < 1).
    green_list stores 2925 exact rational/int upper bounds for 0 <= i <= j <= k <= 24
    scaled by green_scale (or exact rationals).
    Returns dict {(i,j,k): arb_upper_bound}.
    """
    require(bool(arb(5) * t_upper_arb < arb(1)), "Green walk requires 5 * tanh(J) < 1")
    g = {}
    idx = 0
    for i in range(25):
        for j in range(i, 25):
            for k in range(j, 25):
                require(idx < len(green_list), "Green list too short")
                v = parse_exact_arb(green_list[idx])
                require(bool(v >= 0), f"Negative Green entry at {(i,j,k)}")
                g[(i, j, k)] = v
                idx += 1
    require(idx == len(green_list), "Green list too long")
    f = t_upper_arb
    one_p_5f2 = arb(1) + arb(5) * f * f
    rhs0 = arb(1) - f * f
    for p, v in g.items():
        s = arb(0)
        for ax in range(3):
            for e in (-1, 1):
                a = list(p)
                h = (a[ax] + e) % 48
                a[ax] = min(h, 48 - h)
                s = s + g[tuple(sorted(a))]
        lhs = one_p_5f2 * v - f * s
        rhs = rhs0 if p == (0, 0, 0) else arb(0)
        check_arb_ge(lhs, rhs, f"Green walk supersolution violated at {p}")
    return g


def verify_ising_spin_dual_sdp(cert):
    dim = cert.get("dim", 3)
    require(dim in (1, 2, 3), f"dim must be 1, 2, or 3, got {dim}")

    # Parse coupling: either J_exact, or J_log_rational ("log(p/q)/r"), or K_exact (3D dual)
    coupling = cert.get("coupling")
    require(isinstance(coupling, dict), "missing coupling dict")
    if "J" in coupling:
        J_arb = parse_exact_arb(coupling["J"])
        require(bool(J_arb > 0), "J must be > 0")
        t_arb = J_arb.tanh()
    elif "J_exact_expr" in coupling:
        # Allowed exact analytic control expressions:
        # {"type": "half_log", "arg": "2"} -> J = log(2)/2
        # {"type": "onsager_2d_kc"} -> J = log(1 + sqrt(2))/2
        expr = coupling["J_exact_expr"]
        if expr == "half_log_2":
            J_arb = arb(2).log() / arb(2)
            t_arb = J_arb.tanh()
        elif expr == "onsager_2d_kc":
            J_arb = (arb(1) + arb(2).sqrt()).log() / arb(2)
            t_arb = J_arb.tanh()
        else:
            raise ValueError(f"Unknown exact J expression: {expr}")
    elif "K" in coupling:
        require(dim == 3, "Dual gauge coupling K only valid in dim=3")
        K_arb = parse_exact_arb(coupling["K"])
        require(bool(K_arb > 0), "K must be > 0")
        t_arb = (arb(-2) * K_arb).exp()
        J_arb = t_arb.atanh()
    else:
        raise ValueError("coupling must specify 'J', 'J_exact_expr', or 'K'")

    qs = ising_walsh_coeffs(J_arb, dim)

    # Optional Green walk supersolution (only when 5*t < 1 in dim=3)
    green_map = None
    if "green_walk" in cert and cert["green_walk"] is not None:
        require(dim == 3, "green_walk only supported for dim=3")
        green_map = verify_green_walk_3d(cert["green_walk"], arb(t_arb.upper()))

    # Parse target linear observable: list of [coeff, site_list]
    target_spec = cert.get("target")
    if target_spec is None:
        nn_pt = tuple(1 if k == dim - 1 else 0 for k in range(dim))
        zero_pt = tuple(0 for _ in range(dim))
        target_terms = [(arb(1), canonical_spin_orbit((zero_pt, nn_pt), dim))]
    else:
        require(isinstance(target_spec, list) and len(target_spec) > 0, "target must be non-empty list")
        target_terms = []
        for c_raw, sites_raw in target_spec:
            A = parse_spin_set(sites_raw, dim)
            require(len(A) % 2 == 0, "target spin set must have even cardinality")
            target_terms.append((parse_exact_arb(c_raw), canonical_spin_orbit(A, dim)))

    side = cert.get("side")
    require(side in ("lower", "upper"), "side must be 'lower' or 'upper'")
    sgn = arb(1) if side == "lower" else arb(-1)

    @functools.lru_cache(maxsize=200000)
    def norm_orbit(pts_tuple):
        return canonical_spin_orbit(pts_tuple, dim)

    # Build dual residual r(m) = sgn * Target - sum y_i L_i - sum Tr(Z_b M_b) - sum lam_k I_k
    rem = collections.defaultdict(lambda: arb(0))
    for c_arb, orb in target_terms:
        rem[orb] = rem[orb] + sgn * c_arb

    # 1. Single-site Schwinger-Dyson equations
    shell_offsets = []
    for ax in range(dim):
        for step in (-1, 1):
            v = [0] * dim
            v[ax] = step
            shell_offsets.append(tuple(v))

    sd_list = cert.get("sd", [])
    require(isinstance(sd_list, list), "sd must be list")
    for entry in sd_list:
        require(isinstance(entry, list) and len(entry) == 3, "SD entry must be [y, sites, pivot]")
        y_raw, sites_raw, pivot = entry
        y_arb = parse_exact_arb(y_raw)
        A = parse_spin_set(sites_raw, dim)
        require(len(A) >= 2 and len(A) % 2 == 0, "SD spin set must be non-empty even")
        require(type(pivot) is int and 0 <= pivot < len(A), "SD pivot out of range")
        if y_arb == 0:
            continue
        p = A[pivot]
        other = set(A) - {p}
        neighbors = [tuple(p[k] + off[k] for k in range(dim)) for off in shell_offsets]
        # L_i = m(A) - sum_{odd B subset N(p)} q_|B| m((A\{p}) symdiff B) = 0
        rem[norm_orbit(A)] = rem[norm_orbit(A)] - y_arb
        for k_sz in range(1, 2 * dim, 2):
            qk = qs[k_sz]
            for sub in itertools.combinations(neighbors, k_sz):
                B = tuple(sorted(other.symmetric_difference(sub)))
                rem[norm_orbit(B)] = rem[norm_orbit(B)] + y_arb * qk

    # 2. PSD Dual Blocks (SoS, Site RP, Link RP, Diagonal RP)
    blocks = cert.get("psd_blocks", [])
    require(isinstance(blocks, list), "psd_blocks must be list")
    for b_idx, blk in enumerate(blocks):
        require(isinstance(blk, dict), f"psd_block {b_idx} must be dict")
        kind = blk.get("kind")
        require(kind in ("sos", "rp_site", "rp_link", "rp_diag"), f"invalid block kind: {kind}")
        if kind == "rp_diag":
            require(dim >= 2, "rp_diag requires dim >= 2")
        basis_raw = blk.get("basis")
        require(isinstance(basis_raw, list) and len(basis_raw) > 0, f"empty basis in block {b_idx}")
        btype = blk.get("basis_type", "monomial")
        require(btype in ("monomial", "linear"), f"invalid basis_type: {btype}")
        # Normalize both monomial and linear bases to list of [(coeff_arb, set_of_pts, ref_set_of_pts)]
        lin_basis = []
        parities = set()
        for item in basis_raw:
            if btype == "monomial":
                terms_raw = [[1, item]]
            else:
                require(isinstance(item, list) and len(item) > 0, f"empty linear basis element in block {b_idx}")
                terms_raw = item
            lin_terms = []
            for pair in terms_raw:
                require(isinstance(pair, list) and len(pair) == 2, "linear basis term must be [coeff, spin_set]")
                c_arb = parse_exact_arb(pair[0])
                s = parse_spin_set(pair[1], dim)
                parities.add(len(s) % 2)
                if kind in ("rp_site", "rp_link"):
                    for pt in s:
                        require(pt[0] >= 0, f"block {b_idx} ({kind}) violates half-space x_0 >= 0 at {pt}")
                elif kind == "rp_diag":
                    for pt in s:
                        require(pt[0] >= pt[1], f"block {b_idx} (rp_diag) violates half-space x_0 >= x_1 at {pt}")
                s_set = set(s)
                if kind == "sos":
                    r_set = s_set
                elif kind == "rp_site":
                    r_set = {(-pt[0],) + pt[1:] for pt in s}
                elif kind == "rp_link":
                    r_set = {(-1 - pt[0],) + pt[1:] for pt in s}
                elif kind == "rp_diag":
                    r_set = {(pt[1], pt[0]) + pt[2:] for pt in s}
                if c_arb != 0:
                    lin_terms.append((c_arb, s_set, r_set))
            lin_basis.append(lin_terms)
        require(len(parities) == 1, f"block {b_idx} mixes even and odd spin sets")

        Z = verify_and_extract_psd_matrix(blk.get("psd"), len(lin_basis))

        for (i, j), zij in Z.items():
            if zij == 0:
                continue
            for ci, si, _ in lin_basis[i]:
                for cj, _, rj in lin_basis[j]:
                    symdiff = tuple(sorted(si.symmetric_difference(rj)))
                    rem[norm_orbit(symdiff)] = rem[norm_orbit(symdiff)] - zij * ci * cj

    # 3. Optional extra proved linear inequalities (each multiplied by lam >= 0)
    #    Supported types:
    #    - "gks2_pair_step": m(A) - t^d * m(A \ {x,y}) >= 0 for x,y in A, d = |x-y|_1
    #    - "lebowitz_4pt"  : sum_{y in A\{x}} U(x,y) m(A\{x,y}) - m(A) >= 0 (with U=1 or Green)
    extra_ineqs = cert.get("extra_ineqs", [])
    require(isinstance(extra_ineqs, list), "extra_ineqs must be list")
    for ineq in extra_ineqs:
        require(isinstance(ineq, dict), "extra_ineq must be dict")
        itype = ineq.get("type")
        lam_fr = parse_exact_fraction(ineq.get("lam"))
        require(lam_fr >= 0, f"extra_ineq multiplier must be >= 0, got {lam_fr}")
        if lam_fr == 0:
            continue
        lam = frac_to_arb(lam_fr)
        if itype == "gks2_pair_step":
            A = parse_spin_set(ineq["A"], dim)
            require(len(A) >= 2 and len(A) % 2 == 0, "gks2_pair_step requires even A")
            i1, i2 = ineq["pair_indices"]
            require(type(i1) is int and type(i2) is int and 0 <= i1 < i2 < len(A), "invalid pair_indices")
            d1 = sum(abs(A[i1][k] - A[i2][k]) for k in range(dim))
            rest = tuple(A[k] for k in range(len(A)) if k != i1 and k != i2)
            # m(A) - t^d1 * m(rest) >= 0
            rem[norm_orbit(A)] = rem[norm_orbit(A)] - lam
            rem[norm_orbit(rest)] = rem[norm_orbit(rest)] + lam * (t_arb ** d1)
        elif itype == "switching_upper":
            A = parse_spin_set(ineq["A"], dim)
            require(len(A) >= 4 and len(A) % 2 == 0, "switching_upper requires even |A| >= 4")
            x_idx = ineq.get("pivot", 0)
            require(type(x_idx) is int and 0 <= x_idx < len(A), "invalid pivot")
            x = A[x_idx]
            rest = [A[k] for k in range(len(A)) if k != x_idx]
            # sum_{y in rest} U(x,y) m(A\{x,y}) - m(A) >= 0
            rem[norm_orbit(A)] = rem[norm_orbit(A)] + lam
            for idx_y, y in enumerate(rest):
                if green_map is not None:
                    diff_pt = tuple(sorted(abs(x[k] - y[k]) for k in range(3)))
                    U_xy = min(arb(1), green_map[diff_pt]) if diff_pt in green_map else arb(1)
                else:
                    U_xy = arb(1)
                sub = tuple(sorted(rest[:idx_y] + rest[idx_y + 1 :]))
                rem[norm_orbit(sub)] = rem[norm_orbit(sub)] - lam * U_xy
        else:
            raise ValueError(f"Unsupported extra_ineq type: {itype}")

    # 4. Evaluate exact Arb scalar moment envelope for all remaining orbits
    @functools.lru_cache(maxsize=200000)
    def envelope(orb):
        if len(orb) == 0:
            return arb(1), arb(1)
        # GKS-I + |s_A|=1 gives [0, 1] always.
        # GKS-II shortest path gives pair lower bound t^|x-y|_1, recursively for even sets.
        if len(orb) == 2:
            d1 = sum(abs(orb[0][k] - orb[1][k]) for k in range(dim))
            lo = t_arb ** d1
            if green_map is not None:
                diff_pt = tuple(sorted(abs(orb[0][k] - orb[1][k]) for k in range(3)))
                hi = green_map[diff_pt] if diff_pt in green_map and bool(green_map[diff_pt] < arb(1)) else arb(1)
            else:
                hi = arb(1)
            return lo, hi
        # General even set: recursive pairing GKS-II lower bound and switching upper bound
        x = orb[0]
        rest = orb[1:]
        lo = arb(0)
        hi = arb(0)
        for idx_y, y in enumerate(rest):
            d1 = sum(abs(x[k] - y[k]) for k in range(dim))
            sub = norm_orbit(tuple(sorted(rest[:idx_y] + rest[idx_y + 1 :])))
            sub_lo, sub_hi = envelope(sub)
            cand_lo = (t_arb ** d1) * sub_lo
            if bool(cand_lo > lo):
                lo = cand_lo
            if green_map is not None:
                diff_pt = tuple(sorted(abs(x[k] - y[k]) for k in range(3)))
                u_xy = green_map[diff_pt] if diff_pt in green_map and bool(green_map[diff_pt] < arb(1)) else arb(1)
                hi = hi + u_xy * sub_hi
            else:
                hi = arb(1)
        if not bool(hi < arb(1)):
            hi = arb(1)
        return lo, hi

    total = arb(0)
    for orb, coeff in rem.items():
        if coeff == 0:
            continue
        require(len(orb) % 2 == 0, f"Odd spin orbit leaked into residual: {orb}")
        if len(orb) == 0:
            total = total + coeff
        else:
            lo_m, hi_m = envelope(orb)
            # Rigorous lower bound on coeff * m(orb) for m(orb) in [lo_m, hi_m]
            c_lo = arb(coeff.lower())
            c_hi = arb(coeff.upper())
            m_lo = arb(lo_m.lower())
            m_hi = arb(hi_m.upper())
            # Minimum of the 4 corners of [c_lo, c_hi] * [m_lo, m_hi]
            corners = [c_lo * m_lo, c_lo * m_hi, c_hi * m_lo, c_hi * m_hi]
            best_min = corners[0]
            for val in corners[1:]:
                if val.lower() < best_min.lower():
                    best_min = val
            total = total + arb(best_min.lower())

    # total is a certified lower bound on sgn * Target.
    # For lower bound (sgn=+1): Target >= total.lower()
    # For upper bound (sgn=-1): Target <= (-total).upper()
    claimed = parse_exact_arb(cert["claimed_bound"])
    if side == "lower":
        certified = arb(total.lower())
        check_arb_ge(certified, claimed, f"Claimed lower bound {claimed} exceeds certified {certified}")
        return ("lower", certified, claimed)
    else:
        certified = arb((-total).upper())
        check_arb_ge(claimed, certified, f"Claimed upper bound {claimed} is tighter than certified {certified}")
        return ("upper", certified, claimed)


# ==============================================================================
# 2. 3D Z2 LATTICE GAUGE THEORY DUAL SDP VERIFIER (KRAMERS-WANNIER DUAL)
# ==============================================================================

def parse_edge(e, max_coord=30):
    require(isinstance(e, list) and len(e) == 2, "edge must be [p1, p2]")
    p1 = tuple(e[0])
    p2 = tuple(e[1])
    require(len(p1) == 3 and len(p2) == 3, "3D edge endpoints required")
    for c in p1 + p2:
        require(type(c) is int and abs(c) <= max_coord, f"invalid edge coord {c}")
    d1 = sum(abs(p1[k] - p2[k]) for k in range(3))
    require(d1 == 1, f"edge endpoints must be nearest neighbors, got dist {d1}")
    return (p1, p2) if p1 < p2 else (p2, p1)


def parse_edge_set(edges_raw, max_coord=30):
    require(isinstance(edges_raw, list), "edge set must be list")
    es = [parse_edge(e, max_coord) for e in edges_raw]
    require(len(set(es)) == len(es), "duplicate edge in edge set")
    return tuple(sorted(es))


def edge_set_boundary(edges):
    deg = collections.Counter()
    for p1, p2 in edges:
        deg[p1] += 1
        deg[p2] += 1
    return frozenset(v for v, d in deg.items() if d % 2 == 1)


PERMS3 = list(itertools.permutations(range(3)))
SIGNS3 = list(itertools.product((-1, 1), repeat=3))


@functools.lru_cache(maxsize=200000)
def canonical_edge_orbit(edges):
    """Canonical orbit representative of a finite edge set in Z^3 under translations + O_h."""
    if not edges:
        return ()
    best = None
    for pm in PERMS3:
        for sg in SIGNS3:
            pts = []
            mapped = []
            for p1, p2 in edges:
                q1 = (p1[pm[0]] * sg[0], p1[pm[1]] * sg[1], p1[pm[2]] * sg[2])
                q2 = (p2[pm[0]] * sg[0], p2[pm[1]] * sg[1], p2[pm[2]] * sg[2])
                mapped.append((q1, q2))
                pts.append(q1)
                pts.append(q2)
            mx = min(p[0] for p in pts)
            my = min(p[1] for p in pts)
            mz = min(p[2] for p in pts)
            normed = []
            for q1, q2 in mapped:
                r1 = (q1[0] - mx, q1[1] - my, q1[2] - mz)
                r2 = (q2[0] - mx, q2[1] - my, q2[2] - mz)
                normed.append((r1, r2) if r1 < r2 else (r2, r1))
            cand = tuple(sorted(normed))
            if best is None or cand < best:
                best = cand
    return best


def plaquettes_sharing_edge(edge):
    """Return the 4 unit plaquettes (each as a frozenset of 4 edges) sharing the given edge."""
    p1, p2 = edge
    # Find axis of edge
    ax = [k for k in range(3) if p1[k] != p2[k]][0]
    other_axes = [k for k in range(3) if k != ax]
    plaqs = []
    for oax in other_axes:
        for step in (-1, 1):
            q1 = list(p1)
            q2 = list(p2)
            q1[oax] += step
            q2[oax] += step
            q1, q2 = tuple(q1), tuple(q2)
            def mk(a, b):
                return (a, b) if a < b else (b, a)
            plaqs.append(frozenset([mk(p1, p2), mk(p2, q2), mk(q2, q1), mk(q1, p1)]))
    return plaqs


def verify_ising3d_gauge_dual_sdp(cert):
    coupling = cert.get("coupling")
    require(isinstance(coupling, dict), "missing coupling dict")
    if "K" in coupling:
        K_arb = parse_exact_arb(coupling["K"])
        require(bool(K_arb > 0), "K must be > 0")
        J_arb = (arb(-2) * K_arb).exp().atanh()
    elif "J" in coupling:
        J_arb = parse_exact_arb(coupling["J"])
        require(bool(J_arb > 0), "J must be > 0")
        K_arb = -((J_arb.tanh()).log()) / arb(2)
    else:
        raise ValueError("gauge coupling must specify 'K' or 'J'")

    q1 = ((arb(4) * K_arb).tanh() + arb(2) * (arb(2) * K_arb).tanh()) / arb(8)
    q3 = ((arb(4) * K_arb).tanh() - arb(2) * (arb(2) * K_arb).tanh()) / arb(8)
    tanh_K = K_arb.tanh()

    # Standard plaquette observable u_P = W(unit square)
    unit_plaq = canonical_edge_orbit(parse_edge_set([
        [[0, 0, 0], [1, 0, 0]],
        [[1, 0, 0], [1, 1, 0]],
        [[1, 1, 0], [0, 1, 0]],
        [[0, 1, 0], [0, 0, 0]],
    ]))

    side = cert.get("side")
    require(side in ("lower", "upper"), "side must be 'lower' or 'upper' for u_P")
    sgn = arb(1) if side == "lower" else arb(-1)

    rem = collections.defaultdict(lambda: arb(0))
    rem[unit_plaq] = sgn

    # 1. Single-link Makeenko-Migdal SD equations
    sd_list = cert.get("sd", [])
    require(isinstance(sd_list, list), "sd must be list")
    for entry in sd_list:
        require(isinstance(entry, list) and len(entry) == 3, "gauge SD entry must be [y, edges, link_idx]")
        y_raw, edges_raw, link_idx = entry
        y_arb = parse_exact_arb(y_raw)
        C = parse_edge_set(edges_raw)
        require(len(C) >= 4 and len(edge_set_boundary(C)) == 0, "gauge SD loop must be non-empty closed")
        require(type(link_idx) is int and 0 <= link_idx < len(C), "link_idx out of range")
        if y_arb == 0:
            continue
        link = C[link_idx]
        C_set = set(C)
        plaqs = plaquettes_sharing_edge(link)
        rem[canonical_edge_orbit(C)] = rem[canonical_edge_orbit(C)] - y_arb
        for k_sz, qk in ((1, q1), (3, q3)):
            for sub in itertools.combinations(plaqs, k_sz):
                B = set(C_set)
                for pl in sub:
                    B.symmetric_difference_update(pl)
                B_tup = tuple(sorted(B))
                require(len(edge_set_boundary(B_tup)) == 0, "SD produced non-closed loop")
                rem[canonical_edge_orbit(B_tup)] = rem[canonical_edge_orbit(B_tup)] + y_arb * qk

    # 2. PSD Dual Blocks (sos, rp_plane, rp_midplane, rp_diag)
    blocks = cert.get("psd_blocks", [])
    require(isinstance(blocks, list), "psd_blocks must be list")
    for b_idx, blk in enumerate(blocks):
        require(isinstance(blk, dict), f"psd_block {b_idx} must be dict")
        kind = blk.get("kind")
        require(kind in ("sos", "rp_plane", "rp_midplane", "rp_diag"), f"invalid gauge block kind: {kind}")
        basis_raw = blk.get("basis")
        require(isinstance(basis_raw, list) and len(basis_raw) > 0, f"empty basis in block {b_idx}")
        btype = blk.get("basis_type", "monomial")
        require(btype in ("monomial", "linear"), f"invalid gauge basis_type: {btype}")

        def ref_pt(p):
            if kind == "sos":
                return p
            if kind == "rp_plane":
                return (-p[0], p[1], p[2])
            if kind == "rp_midplane":
                return (-1 - p[0], p[1], p[2])
            if kind == "rp_diag":
                return (p[1], p[0], p[2])

        def ref_edges(es):
            out = set()
            for p1, p2 in es:
                q1, q2 = ref_pt(p1), ref_pt(p2)
                out.add((q1, q2) if q1 < q2 else (q2, q1))
            return out

        lin_basis = []
        all_bnds = []
        for item in basis_raw:
            terms_raw = [[1, item]] if btype == "monomial" else item
            require(isinstance(terms_raw, list) and len(terms_raw) > 0, f"empty gauge basis element in block {b_idx}")
            lin_terms = []
            for pair in terms_raw:
                require(isinstance(pair, list) and len(pair) == 2, "linear gauge term must be [coeff, edge_set]")
                c_arb = parse_exact_arb(pair[0])
                es = parse_edge_set(pair[1])
                bnd = edge_set_boundary(es)
                all_bnds.append(bnd)
                if kind == "rp_plane":
                    for p1, p2 in es:
                        require(p1[0] >= 0 and p2[0] >= 0, f"gauge rp_plane block {b_idx} violates x>=0")
                elif kind == "rp_midplane":
                    require(len(bnd) == 0, f"gauge rp_midplane block {b_idx} requires closed loops")
                    for p1, p2 in es:
                        require(p1[0] >= 0 and p2[0] >= 0, f"gauge rp_midplane block {b_idx} violates x>=0")
                elif kind == "rp_diag":
                    for p1, p2 in es:
                        require(p1[0] >= p1[1] and p2[0] >= p2[1], f"gauge rp_diag block {b_idx} violates x>=y")
                if c_arb != 0:
                    lin_terms.append((c_arb, set(es), ref_edges(es)))
            lin_basis.append(lin_terms)

        require(all(b == all_bnds[0] for b in all_bnds), f"gauge block {b_idx} boundaries mismatch")
        if kind == "rp_plane":
            require(all(p[0] == 0 for p in all_bnds[0]), f"gauge rp_plane block {b_idx} boundary not in x=0")
        elif kind == "rp_diag":
            require(all(p[0] == p[1] for p in all_bnds[0]), f"gauge rp_diag block {b_idx} boundary not in x=y")

        Z = verify_and_extract_psd_matrix(blk.get("psd"), len(lin_basis))

        for (i, j), zij in Z.items():
            if zij == 0:
                continue
            for ci, si, _ in lin_basis[i]:
                for cj, _, rj in lin_basis[j]:
                    symdiff = tuple(sorted(si.symmetric_difference(rj)))
                    require(len(edge_set_boundary(symdiff)) == 0, "gauge block produced non-closed loop")
                    rem[canonical_edge_orbit(symdiff)] = rem[canonical_edge_orbit(symdiff)] - zij * ci * cj

    # 3. Evaluate exact Arb scalar envelope: 0 <= W(C) <= 1 (GKS-I + |W(C)| <= 1),
    #    and for single plaquette W(square) >= tanh(K) (GKS-II).
    total = arb(0)
    for orb, coeff in rem.items():
        if coeff == 0:
            continue
        if len(orb) == 0:
            total = total + coeff
        else:
            lo_m = tanh_K if orb == unit_plaq else arb(0)
            hi_m = arb(1)
            c_lo, c_hi = arb(coeff.lower()), arb(coeff.upper())
            m_lo, m_hi = arb(lo_m.lower()), arb(hi_m.upper())
            corners = [c_lo * m_lo, c_lo * m_hi, c_hi * m_lo, c_hi * m_hi]
            best_min = corners[0]
            for val in corners[1:]:
                if val.lower() < best_min.lower():
                    best_min = val
            total = total + arb(best_min.lower())

    claimed_uP = parse_exact_arb(cert["claimed_uP_bound"])
    if side == "lower":
        cert_uP = arb(total.lower())
        check_arb_ge(cert_uP, claimed_uP, f"Claimed uP lower {claimed_uP} > certified {cert_uP}")
        # Exact Kramers-Wannier dual: C_Ising(J) = cosh(2K) - sinh(2K) * u_P
        # Lower bound on u_P gives UPPER bound on C_Ising!
        c_ising_upper = ((arb(2) * K_arb).cosh() - (arb(2) * K_arb).sinh() * cert_uP).upper()
        return ("uP_lower->C_upper", cert_uP, arb(c_ising_upper))
    else:
        cert_uP = arb((-total).upper())
        check_arb_ge(claimed_uP, cert_uP, f"Claimed uP upper {claimed_uP} < certified {cert_uP}")
        # Upper bound on u_P gives LOWER bound on C_Ising!
        c_ising_lower = ((arb(2) * K_arb).cosh() - (arb(2) * K_arb).sinh() * cert_uP).lower()
        return ("uP_upper->C_lower", cert_uP, arb(c_ising_lower))


# ==============================================================================
# 3. 3-STATE POTTS (Z3) DUAL SDP VERIFIER (d = 1, 2, 3)
# ==============================================================================

def parse_potts_multiindex(items, dim, max_coord=20):
    """
    Parse a Z3 multi-index as list of [[x0,...], charge] with charge in {1, 2}.
    Returns canonical sorted tuple of ((coords), charge).
    """
    require(isinstance(items, list), "potts multi-index must be list")
    seen = set()
    out = []
    for pair in items:
        require(isinstance(pair, list) and len(pair) == 2, "potts entry must be [coords, charge]")
        coords, ch = pair
        require(isinstance(coords, list) and len(coords) == dim, f"potts coords dim != {dim}")
        pt = tuple(coords)
        for c in pt:
            require(type(c) is int and abs(c) <= max_coord, f"invalid potts coord {c}")
        require(ch in (1, 2) and type(ch) is int, f"potts charge must be 1 or 2, got {ch}")
        require(pt not in seen, f"duplicate potts site {pt}")
        seen.add(pt)
        out.append((pt, ch))
    return tuple(sorted(out))


def potts_add_sub(u, v, sub=False):
    """Compute u + v (mod 3) or u - v (mod 3) on sparse multi-indices."""
    acc = collections.defaultdict(int)
    for pt, ch in u:
        acc[pt] = (acc[pt] + ch) % 3
    for pt, ch in v:
        acc[pt] = (acc[pt] + (-ch if sub else ch)) % 3
    return tuple(sorted((pt, ch) for pt, ch in acc.items() if ch != 0))


def canonical_potts_orbit(mi, dim):
    """
    Canonical orbit representative of a Z3-neutral multi-index in Z^dim under:
      - translations
      - hypercubic symmetry B_dim
      - Z3 charge conjugation (charge c -> 3 - c mod 3)
    """
    if not mi:
        return ()
    perms = get_dim_perms(dim)
    signs = list(itertools.product((-1, 1), repeat=dim))
    best = None
    for pm in perms:
        for sg in signs:
            mapped_pts = [tuple(pt[pm[k]] * sg[k] for k in range(dim)) for pt, _ in mi]
            mins = [min(p[k] for p in mapped_pts) for k in range(dim)]
            norm_pts = [tuple(p[k] - mins[k] for k in range(dim)) for p in mapped_pts]
            for conj in (False, True):
                cand = tuple(
                    sorted(
                        (norm_pts[idx], (3 - ch) if conj else ch)
                        for idx, (_, ch) in enumerate(mi)
                    )
                )
                if best is None or cand < best:
                    best = cand
    return best


def potts_z3_sd_coeffs(J_arb, dim):
    """
    Exact 256-bit Arb Z3 Walsh/DFT coefficients c[u] for the single-site conditional
    expectation E[z_0 | neighbors] = sum_{u in {0,1,2}^(2d), sum u = 1 mod 3} c[u] prod_j z_j^{u_j},
    where H = -J sum_{<ij>} delta_{sigma_i, sigma_j}.
    Exploits permutation symmetry of the 2d neighbors: c[u] depends ONLY on the counts
    (n1, n2) of charges 1 and 2 in u (with n1 + 2*n2 == 1 mod 3)!
    """
    deg = 2 * dim
    eJ = J_arb.exp()
    # Precompute f(m0, m1, m2) = E[z_0 | neighbor counts (m0,m1,m2)]
    # = (e^{J m0} + w e^{J m1} + w^2 e^{J m2}) / (e^{J m0} + e^{J m1} + e^{J m2})
    # Note: Re(w) = -1/2, Im(w) = +sqrt(3)/2.
    # For real-symmetric c[u], by charge conjugation symmetry of the neighbor sum,
    # c[u] is strictly REAL! Let's verify imaginary part vanishes identically by exact DFT
    # over all 3^deg configurations!
    # To keep it ultra-fast and exact for deg=6 (729 configs), loop over all 3^deg configs.
    pow_eJ = [eJ ** k for k in range(deg + 1)]
    # cos(2*pi*r/3) for r mod 3: r=0 -> 1, r=1,2 -> -1/2
    cos_tab = [arb(1), arb(-1) / arb(2), arb(-1) / arb(2)]
    # sin(2*pi*r/3) for r mod 3: r=0 -> 0, r=1 -> +sqrt(3)/2, r=2 -> -sqrt(3)/2
    s3_2 = arb(3).sqrt() / arb(2)
    sin_tab = [arb(0), s3_2, -s3_2]

    # Collect unique (n1, n2) patterns with n1 + n2 <= deg and (n1 + 2*n2) % 3 == 1
    patterns = []
    for n1 in range(deg + 1):
        for n2 in range(deg + 1 - n1):
            if (n1 + 2 * n2) % 3 == 1:
                patterns.append((n1, n2))

    # Representative tuple u for each (n1, n2): first n1 are 1, next n2 are 2, rest 0.
    # Compute c[u] = (1/3^deg) * sum_{sigma in {0,1,2}^deg} E[z_0 | sigma] * prod_j w^{-u_j sigma_j}
    # Since c[u] is real, Re(E[z_0|sigma] * w^{-u.sigma}) = sum_{c=0}^2 P(c|sigma) cos(2pi(c - u.sigma)/3)
    # And we also check Im part == 0!
    coeffs = {}
    inv_3d = arb(1) / arb(3 ** deg)
    # Precompute P(c | sigma) for all 3^deg configs
    configs = list(itertools.product((0, 1, 2), repeat=deg))
    probs = []
    for cfg in configs:
        c0 = cfg.count(0)
        c1 = cfg.count(1)
        c2 = deg - c0 - c1
        w0, w1, w2 = pow_eJ[c0], pow_eJ[c1], pow_eJ[c2]
        Zloc = w0 + w1 + w2
        probs.append((w0 / Zloc, w1 / Zloc, w2 / Zloc))

    for n1, n2 in patterns:
        u = (1,) * n1 + (2,) * n2 + (0,) * (deg - n1 - n2)
        re_sum = arb(0)
        im_sum = arb(0)
        for cfg, (p0, p1, p2) in zip(configs, probs):
            dot = sum(ui * si for ui, si in zip(u, cfg)) % 3
            # c = 0, 1, 2: phase = (c - dot) mod 3
            r0 = (0 - dot) % 3
            r1 = (1 - dot) % 3
            r2 = (2 - dot) % 3
            re_sum = re_sum + p0 * cos_tab[r0] + p1 * cos_tab[r1] + p2 * cos_tab[r2]
            im_sum = im_sum + p0 * sin_tab[r0] + p1 * sin_tab[r1] + p2 * sin_tab[r2]
        im_val = im_sum * inv_3d
        require(im_val.contains(0), f"Potts SD imaginary residual non-zero: {im_val}")
        coeffs[(n1, n2)] = re_sum * inv_3d
    return coeffs


def verify_potts_z3_dual_sdp(cert):
    dim = cert.get("dim", 3)
    require(dim in (1, 2, 3), f"potts dim must be 1, 2, or 3, got {dim}")
    coupling = cert.get("coupling")
    require(isinstance(coupling, dict) and "J" in coupling, "potts coupling requires 'J'")
    J_arb = parse_exact_arb(coupling["J"])
    require(bool(J_arb > 0), "potts J must be > 0")

    sd_coeffs = potts_z3_sd_coeffs(J_arb, dim)

    # Nearest-neighbor Z3 correlation m_nn = E[z_0 z_{e1}^2] = P_FK(0 <-> e1) in [0, 1]
    # Bond energy: e_nn = E[delta_{sigma_0, sigma_{e1}}] = (1 + 2 * m_nn) / 3
    zero_pt = tuple(0 for _ in range(dim))
    nn_pt = tuple(1 if k == dim - 1 else 0 for k in range(dim))
    nn_orbit = canonical_potts_orbit(((zero_pt, 1), (nn_pt, 2)), dim)

    side = cert.get("side")
    require(side in ("lower", "upper"), "side must be 'lower' or 'upper'")
    sgn = arb(1) if side == "lower" else arb(-1)

    @functools.lru_cache(maxsize=200000)
    def norm_orbit(mi):
        return canonical_potts_orbit(mi, dim)

    rem = collections.defaultdict(lambda: arb(0))
    rem[nn_orbit] = sgn

    shell_offsets = []
    for ax in range(dim):
        for step in (-1, 1):
            v = [0] * dim
            v[ax] = step
            shell_offsets.append(tuple(v))
    deg = 2 * dim

    # Precompute all valid neighbor multi-index patterns u in {0,1,2}^deg with sum u = 1 mod 3
    u_list_charge1 = []
    for u in itertools.product((0, 1, 2), repeat=deg):
        if sum(u) % 3 == 1:
            n1 = u.count(1)
            n2 = u.count(2)
            u_list_charge1.append((u, sd_coeffs[(n1, n2)]))

    # 1. Single-site Schwinger-Dyson equations
    sd_list = cert.get("sd", [])
    require(isinstance(sd_list, list), "sd must be list")
    for entry in sd_list:
        require(isinstance(entry, list) and len(entry) == 3, "potts SD entry must be [y, multiindex, pivot]")
        y_raw, mi_raw, pivot = entry
        y_arb = parse_exact_arb(y_raw)
        mi = parse_potts_multiindex(mi_raw, dim)
        require(len(mi) >= 2 and sum(ch for _, ch in mi) % 3 == 0, "potts SD multiindex must be neutral")
        require(type(pivot) is int and 0 <= pivot < len(mi), "potts SD pivot out of range")
        if y_arb == 0:
            continue
        p, p_ch = mi[pivot]
        # By charge conjugation, if p_ch == 2, conjugate the whole multiindex first so p_ch == 1
        if p_ch == 2:
            mi = tuple((pt, 3 - ch) for pt, ch in mi)
        other = tuple(item for idx, item in enumerate(mi) if idx != pivot)
        neighbors = [tuple(p[k] + off[k] for k in range(dim)) for off in shell_offsets]
        rem[norm_orbit(mi)] = rem[norm_orbit(mi)] - y_arb
        for u, cu in u_list_charge1:
            nbr_mi = tuple((neighbors[j], u[j]) for j in range(deg) if u[j] != 0)
            combined = potts_add_sub(other, nbr_mi, sub=False)
            rem[norm_orbit(combined)] = rem[norm_orbit(combined)] + y_arb * cu

    # 2. PSD Dual Blocks (sos, rp_site, rp_link, rp_diag)
    blocks = cert.get("psd_blocks", [])
    require(isinstance(blocks, list), "psd_blocks must be list")
    for b_idx, blk in enumerate(blocks):
        require(isinstance(blk, dict), f"potts psd_block {b_idx} must be dict")
        kind = blk.get("kind")
        require(kind in ("sos", "rp_site", "rp_link", "rp_diag"), f"invalid potts block kind: {kind}")
        if kind == "rp_diag":
            require(dim >= 2, "rp_diag requires dim >= 2")
        basis_raw = blk.get("basis")
        require(isinstance(basis_raw, list) and len(basis_raw) > 0, f"empty basis in block {b_idx}")
        btype = blk.get("basis_type", "monomial")
        require(btype in ("monomial", "linear"), f"invalid potts basis_type: {btype}")

        def ref_mi(u):
            if kind == "sos":
                return u
            if kind == "rp_site":
                return tuple(sorted(((-pt[0],) + pt[1:], ch) for pt, ch in u))
            if kind == "rp_link":
                return tuple(sorted(((-1 - pt[0],) + pt[1:], ch) for pt, ch in u))
            if kind == "rp_diag":
                return tuple(sorted(((pt[1], pt[0]) + pt[2:], ch) for pt, ch in u))

        lin_basis = []
        charges = set()
        for item in basis_raw:
            terms_raw = [[1, item]] if btype == "monomial" else item
            require(isinstance(terms_raw, list) and len(terms_raw) > 0, f"empty potts basis element in block {b_idx}")
            lin_terms = []
            for pair in terms_raw:
                require(isinstance(pair, list) and len(pair) == 2, "linear potts term must be [coeff, multiindex]")
                c_arb = parse_exact_arb(pair[0])
                u = parse_potts_multiindex(pair[1], dim)
                charges.add(sum(ch for _, ch in u) % 3)
                if kind in ("rp_site", "rp_link"):
                    for pt, _ in u:
                        require(pt[0] >= 0, f"potts block {b_idx} ({kind}) violates x_0 >= 0")
                elif kind == "rp_diag":
                    for pt, _ in u:
                        require(pt[0] >= pt[1], f"potts block {b_idx} (rp_diag) violates x_0 >= x_1")
                if c_arb != 0:
                    lin_terms.append((c_arb, u, ref_mi(u)))
            lin_basis.append(lin_terms)
        require(len(charges) == 1, f"potts block {b_idx} mixes Z3 charge sectors")

        Z = verify_and_extract_psd_matrix(blk.get("psd"), len(lin_basis))

        for (i, j), zij in Z.items():
            if zij == 0:
                continue
            for ci, ui, _ in lin_basis[i]:
                for cj, _, rj in lin_basis[j]:
                    diff_mi = potts_add_sub(ui, rj, sub=True)
                    rem[norm_orbit(diff_mi)] = rem[norm_orbit(diff_mi)] - zij * ci * cj

    # 3. Exact Edwards-Sokal / FKG bounds: 0 <= m(v) <= 1 for EVERY neutral multi-index v!
    #    For 2-site pair {x:1, y:2}, single-path FK bound gives m >= ((e^J - 1)/(e^J + 2))^d1!
    p_bond = (J_arb.exp() - arb(1)) / (J_arb.exp() + arb(2))
    total = arb(0)
    for orb, coeff in rem.items():
        if coeff == 0:
            continue
        require(sum(ch for _, ch in orb) % 3 == 0, f"non-neutral Potts orbit leaked: {orb}")
        if len(orb) == 0:
            total = total + coeff
        else:
            if len(orb) == 2:
                d1 = sum(abs(orb[0][0][k] - orb[1][0][k]) for k in range(dim))
                lo_m = p_bond ** d1
            else:
                lo_m = arb(0)
            hi_m = arb(1)
            c_lo, c_hi = arb(coeff.lower()), arb(coeff.upper())
            m_lo, m_hi = arb(lo_m.lower()), arb(hi_m.upper())
            corners = [c_lo * m_lo, c_lo * m_hi, c_hi * m_lo, c_hi * m_hi]
            best_min = corners[0]
            for val in corners[1:]:
                if val.lower() < best_min.lower():
                    best_min = val
            total = total + arb(best_min.lower())

    claimed_m = parse_exact_arb(cert["claimed_m_nn_bound"])
    if side == "lower":
        cert_m = arb(total.lower())
        check_arb_ge(cert_m, claimed_m, f"Claimed potts m_nn lower {claimed_m} > certified {cert_m}")
        cert_e = ((arb(1) + arb(2) * cert_m) / arb(3)).lower()
        return ("potts_lower", cert_m, arb(cert_e))
    else:
        cert_m = arb((-total).upper())
        check_arb_ge(claimed_m, cert_m, f"Claimed potts m_nn upper {claimed_m} < certified {cert_m}")
        cert_e = ((arb(1) + arb(2) * cert_m) / arb(3)).upper()
        return ("potts_upper", cert_m, arb(cert_e))


# ==============================================================================
# 4. CERTIFIED FREE ENERGY VIA DARBOUX MONOTONICITY (GKS-II / FKG)
# ==============================================================================

def verify_free_energy_darboux(cert, base_dir):
    """
    Certify f(J_max) = ln(q) + dim * integral_0^{J_max} O(u) du
    using GKS-II / FKG monotonicity (O'(u) >= 0) on a partition 0 = J_0 < J_1 < ... < J_m,
    independently verifying every referenced lower/upper certificate file!
    """
    model = cert.get("model")
    require(model in ("ising3d", "potts3d"), f"unsupported free-energy model: {model}")
    points = cert.get("grid")
    require(isinstance(points, list) and len(points) >= 1, "grid must be non-empty")

    prev_J = arb(0)
    prev_lo = arb(0) if model == "ising3d" else arb(1) / arb(3)
    prev_hi = prev_lo
    f_lo = arb(2).log() if model == "ising3d" else arb(3).log()
    f_hi = f_lo

    for item in points:
        J_cur = parse_exact_arb(item["J"])
        check_arb_gt(J_cur, prev_J, "Free energy grid must be strictly increasing in J")
        # Verify lower and upper certificates at J_cur
        lo_path = os.path.join(base_dir, item["lower_cert"])
        hi_path = os.path.join(base_dir, item["upper_cert"])
        with open(lo_path) as f:
            lo_c = json.load(f)
        with open(hi_path) as f:
            hi_c = json.load(f)
        lo_res = dispatch_verify(lo_c, os.path.dirname(lo_path))
        hi_res = dispatch_verify(hi_c, os.path.dirname(hi_path))

        # Extract certified scalar observable value at J_cur
        if model == "ising3d":
            if lo_res[0] == "lower":
                cur_lo = lo_res[1]
            elif lo_res[0] == "uP_upper->C_lower":
                cur_lo = lo_res[2]
            else:
                raise ValueError(f"Invalid lower cert kind for ising3d free energy: {lo_res[0]}")
            if hi_res[0] == "upper":
                cur_hi = hi_res[1]
            elif hi_res[0] == "uP_lower->C_upper":
                cur_hi = hi_res[2]
            else:
                raise ValueError(f"Invalid upper cert kind for ising3d free energy: {hi_res[0]}")
            # Verify J matches certificate coupling!
            for c_obj in (lo_c, hi_c):
                if "J" in c_obj["coupling"]:
                    cJ = parse_exact_arb(c_obj["coupling"]["J"])
                else:
                    cK = parse_exact_arb(c_obj["coupling"]["K"])
                    cJ = (arb(-2) * cK).exp().atanh()
                require((cJ - J_cur).contains(0), f"Grid J {J_cur} mismatches cert coupling {cJ}")
        else:
            require(lo_res[0] == "potts_lower" and hi_res[0] == "potts_upper", "invalid potts certs")
            cur_lo = lo_res[2]
            cur_hi = hi_res[2]
            for c_obj in (lo_c, hi_c):
                cJ = parse_exact_arb(c_obj["coupling"]["J"])
                require((cJ - J_cur).contains(0), f"Grid J {J_cur} mismatches potts cert {cJ}")

        # Monotonicity: on [prev_J, J_cur], prev_lo <= O(u) <= cur_hi
        dJ = J_cur - prev_J
        f_lo = f_lo + arb(3) * dJ * prev_lo
        f_hi = f_hi + arb(3) * dJ * cur_hi
        prev_J = J_cur
        prev_lo = cur_lo if bool(cur_lo > prev_lo) else prev_lo
        prev_hi = cur_hi

    claimed_lo = parse_exact_arb(cert["claimed_f_lower"])
    claimed_hi = parse_exact_arb(cert["claimed_f_upper"])
    cert_lo = arb(f_lo.lower())
    cert_hi = arb(f_hi.upper())
    check_arb_ge(cert_lo, claimed_lo, f"Claimed f_lower {claimed_lo} > certified {cert_lo}")
    check_arb_ge(claimed_hi, cert_hi, f"Claimed f_upper {claimed_hi} < certified {cert_hi}")
    return ("free_energy", cert_lo, cert_hi)


# ==============================================================================
# DISPATCHER
# ==============================================================================

def dispatch_verify(cert, base_dir="."):
    require(isinstance(cert, dict), "certificate must be JSON object")
    ctype = cert.get("type")
    if ctype == "ising_spin_dual_sdp":
        return verify_ising_spin_dual_sdp(cert)
    elif ctype == "ising3d_gauge_dual_sdp":
        return verify_ising3d_gauge_dual_sdp(cert)
    elif ctype == "potts_z3_dual_sdp":
        return verify_potts_z3_dual_sdp(cert)
    elif ctype == "free_energy_darboux":
        return verify_free_energy_darboux(cert, base_dir)
    else:
        raise ValueError(f"Unknown certificate type: {ctype}")


def main():
    if len(sys.argv) < 2:
        print("Usage: standalone.py <cert1.json> [cert2.json ...]")
        sys.exit(2)
    for fn in sys.argv[1:]:
        with open(fn) as f:
            cert = json.load(f)
        res = dispatch_verify(cert, os.path.dirname(os.path.abspath(fn)))
        tag = res[0]
        vals = " ".join(str(arb_lower_str(x, 22)) if i == 1 else str(arb_upper_str(x, 22)) for i, x in enumerate(res[1:], 1))
        print(f"PASS {os.path.basename(fn)} [{tag}] {vals}", flush=True)


if __name__ == "__main__":
    main()
