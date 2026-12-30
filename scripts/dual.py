"""Reconstruct each signed dual objective using exact integers and 320-bit Arb."""

import collections, json

if not __debug__:
    raise SystemExit("Assertions must be enabled")

from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations_with_replacement
from flint import arb as B, ctx, fmpz_mat
import ctypes as ct, math

ctx.prec = 320


def load_geometry(path):
    global g
    g = ct.CDLL(str(path))
    g.canon.restype = None
    g.canon.argtypes = [ct.c_char_p, ct.c_int, ct.c_int, ct.c_void_p]


def num(x):
    assert type(x) in (int, str)
    f = Q(x)
    return B(f.numerator) / f.denominator


def decode(data):
    def nope(x):
        raise ValueError("float")

    def unique(d):
        assert len(d) == len(dict(d))
        return dict(d)

    return json.loads(
        data, parse_float=nope, parse_constant=nope, object_pairs_hook=unique
    )


def parse(x, q):
    a = []
    for z in x:
        p, c = (z, 1) if q == 2 else z
        assert (
            type(c) == int
            and 0 < c < q
            and len(p) == 3
            and all(type(i) == int and abs(i) <= 30 for i in p)
        )
        a.append((*p, c))
    assert len({s[:3] for s in a}) == len(a)
    return tuple(sorted(a))


def norm(a, q):
    if not a:
        return b""
    assert len(a) <= 32 and all(-64 <= x < 192 for p in a for x in p[:3])
    buf = ct.create_string_buffer(4 * len(a))
    g.canon(
        bytes(j + 64 if i < 3 else j for s in a for i, j in enumerate(s)),
        len(a),
        q,
        buf,
    )
    return buf.raw


def combine(a, b, q):
    d = {(x, y, z): v for x, y, z, v in a}
    for x, y, z, v in b:
        d[x, y, z] = (d.get((x, y, z), 0) + v) % q
    return norm([(*p, v) for p, v in d.items() if v], q)


def reflect(a, k, q):
    o = []
    for x, y, z, v in a:
        if k in ("rp_site", "rp_link"):
            assert x >= 0
            x = -x - (k == "rp_link")
        elif k == "rp_diag":
            assert x >= y
            x, y = y, x
        else:
            assert k == "sos"
        o.append((x, y, z, q - v))
    return tuple(o)


@cache
def terms(a, b, q):
    d = collections.Counter()
    for w, u in a:
        for z, v in b:
            d[combine(u, v, q)] += w * z
    return tuple((o, k) for o, k in d.items() if k)


def matrix(b, q):
    n = len(b["basis"])
    p = b["psd"]
    assert n > 0 and b["basis_type"] == "linear"
    if q == 3:
        assert p["method"] == "arb_cholesky" and len(p["upper"]) == n
        for j, row in enumerate(p["upper"]):
            assert len(row) == n - j
        v = [i for row in p["upper"] for i in row]
        assert all(type(i) == int and abs(i) < 2**63 for i in v)
        # The upper triangle, transposed, is overwritten by the Cholesky factor.
        L = [[B(p["upper"][j][i - j]) for j in range(i + 1)] for i in range(n)]
        for i, row in enumerate(L):
            for j in range(i + 1):
                y = row[j]
                for k in range(j):
                    y -= row[k] * L[j][k]
                if i == j:
                    assert y > 0, "nonpositive Cholesky pivot"
                    row[j] = y.sqrt()
                else:
                    row[j] = y / L[j][j]
        return v
    assert p["method"] == "rank1_sum"
    u = []
    v = []
    for w, f in p["factors"]:
        assert w.endswith("e-39") and int(w[:-4]) >= 0, "rank"
        a = [0] * n
        for j, h in f:
            assert 0 <= j < n and not a[j] and type(h) == int
            a[j] = h
        u.append(a)
        v.append([int(w[:-4]) * h for h in a])
    m = (fmpz_mat(u).transpose() * fmpz_mat(v)).tolist()
    return [int(z) for i, row in enumerate(m) for z in row[i:]]


def blocks(a, q):
    d = collections.defaultdict(int)
    for b in a["psd_blocks"]:
        v = iter(matrix(b, q))
        rows = []
        rev = []
        charge = set()
        for row in b["basis"]:
            u = []
            t = []
            for w, s in row:
                assert w in ((1, -1) if q == 2 else ("1e-6", "-1e-6"))
                h = w if q == 2 else (1 if w[0] == "1" else -1)
                m = parse(s, q)
                charge.add(sum(i[3] for i in m) % q)
                u.append((h, m))
                t.append((h, reflect(m, b["kind"], q)))
            rows.append(tuple(u))
            rev.append(tuple(t))
        assert len(charge) == 1
        for i, u in enumerate(rows):
            for j in range(i, len(rows)):
                z = next(v) * (1 if i == j else 2)
                if z:
                    for o, k in terms(u, rev[j], q):
                        d[o] += z * k
    return d


@cache
def patterns(q):
    return [
        (u, (u.count(1), u.count(2)))
        for u in product(range(q), repeat=6)
        if sum(u) % q == 1
    ]


@cache
def counts(u):
    d = collections.Counter()
    for x in product(range(3), repeat=6):
        dot = sum(a * b for a, b in zip(u, x))
        h = tuple(x.count(j) for j in range(3))
        for j in range(3):
            d[tuple(sorted(h)), h[j]] += 2 if (j - dot) % 3 == 0 else -1
    return d


def coeff(J, q):
    out = {}
    if q == 2:
        s = [(k * J).tanh() for k in range(7)]
        for k in (1, 3, 5):
            val = B(0)
            for x in product((-1, 1), repeat=6):
                if sum(x) > 0:
                    val += s[sum(x)] * math.prod(x[:k])
            out[k, 0] = val / 32
    else:
        e = [(J * i).exp() for i in range(7)]
        for u, k in patterns(3):
            if k not in out:
                out[k] = (
                    sum(
                        w * e[m] / sum(e[j] for j in h)
                        for (h, m), w in counts(u).items()
                    )
                    / 1458
                )
    return out


@cache
def sdgeometry(m, i, q):
    """Expand a single pivot conditional mean, grouping equivalent shell terms."""
    x, y, z, c = m[i]
    other = tuple(
        (a - x, b - y, d - z, (h * c) % q) for j, (a, b, d, h) in enumerate(m) if i != j
    )
    shell = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    co = collections.Counter(
        (k, combine(other, [(*p, v) for p, v in zip(shell, u) if v], q))
        for u, k in patterns(q)
    )
    return norm(m, q), tuple((k, o, n) for (k, o), n in co.items())


def sd(a, q, J):
    cs = coeff(J, q)
    r = collections.defaultdict(B)
    for w, s, i in a["sd"]:
        m = parse(s, q)
        assert type(i) == int and 0 <= i < len(m) and sum(j[3] for j in m) % q == 0, (
            "pivot or charge"
        )
        o, ids = sdgeometry(m, i, q)
        y = num(w)
        r[o] -= y
        vals = {k: z * y for k, z in cs.items()}
        for k, o, n in ids:
            r[o] += vals[k] * n
    return r


def fold(x):
    return tuple(sorted(min(h % 48, -h % 48) for h in x))


tor = list(combinations_with_replacement(range(25), 3))
edges = {
    x: [
        fold([v + s * (j == i) for j, v in enumerate(x)])
        for i in range(3)
        for s in (-1, 1)
    ]
    for x in tor
}


def green(a, t):
    """Check the supersolution at each orbit of the 48-cubed torus."""
    if "green_walk" not in a:
        return {}
    assert 5 * t < 1 and len(a["green_walk"]) == len(tor), "guard"
    u = dict(zip(tor, map(num, a["green_walk"])))
    for x in tor:
        assert u[x] >= 0 and (1 + 5 * t * t) * u[x] - t * sum(
            u[y] for y in edges[x]
        ) >= (1 - t * t if x == tor[0] else 0), "stencil"
    return u


@cache
def match(o):
    """Minimum pairing length and all first-pair splits for switching."""
    if not o:
        return (0, ())
    pts = list(zip(*[iter(o)] * 4))
    d = []
    for i in range(1, len(pts)):
        sub = norm(pts[1:i] + pts[i + 1 :], 2)
        delta = tuple(sorted(abs(x - y) for x, y in zip(pts[0][:3], pts[i][:3])))
        d.append((delta, sub))
    return min(sum(x) + match(y)[0] for x, y in d), tuple(d)


def check(a):
    """Subtract SD identities and positive blocks, then enclose each residual."""
    assert a["dim"] == 3 and not a.get("extra_ineqs"), "dim/extra"
    q = {"ising_spin_dual_sdp": 2, "potts_z3_dual_sdp": 3}[a["type"]]
    ((param, val),) = a["coupling"].items()
    assert param == "J" or (q == 2 and param == "K")
    J = num(val) if param == "J" else (-2 * num(val)).exp().atanh()
    assert J > 0
    if q == 3:
        assert set(a) == {
            "type",
            "dim",
            "coupling",
            "side",
            "sd",
            "psd_blocks",
            "claimed_m_nn_bound",
        }
    h = {"lower": 1, "upper": -1}[a["side"]]
    obs = norm(((0, 0, 0, 1), (0, 0, 1, q - 1)), q)
    target = "nn"
    if q == 2:
        ((unit, sp),) = a["target"]
        assert unit == 1
        A = parse(sp, q)
        obs = norm(A, 2)
        target = {
            norm(((0, 0, 0, 1), (0, 0, 1, 1)), 2): "nn",
            norm(((0, 0, 0, 1), (0, 1, 1, 1)), 2): "nnn",
            norm(((0, 0, 0, 1), (1, 1, 1, 1)), 2): "diag",
            norm([(x, y, 0, 1) for x, y in product(range(2), repeat=2)], 2): "plaq",
        }[obs]
    t = J.tanh() if q == 2 else (J.exp() - 1) / (J.exp() + 2)
    greenmap = green(a, t)
    mat = blocks(a, q)
    r = sd(a, q, J)
    r[obs] += h
    scale = 10 ** (39 if q == 2 else 12)
    for o, n in mat.items():
        if n:
            r[o] -= B(n) / scale

    @cache
    def upper(o):
        if not o or not greenmap:
            return B(1)
        s = sum(
            min(B(1), greenmap[fold(delta)].upper()) * upper(sub)
            for delta, sub in match(o)[1]
        )
        return min(B(1), s.upper())

    @cache
    def power(n):
        return (t**n).lower()

    score = r.pop(b"", B(0))
    for o, b in r.items():
        assert sum(o[3::4]) % q == 0
        c = b.lower()
        if c < 0:
            score += c * (upper(o) if q == 2 else 1)
        elif q == 2:
            score += c * power(match(o)[0])
        elif len(o) == 8:
            score += c * power(sum(o[4:7]))
    upper.cache_clear()
    claim = a["claimed_bound" if q == 2 else "claimed_m_nn_bound"]
    gap = score - h * num(claim)
    assert gap >= 0, (score, claim, gap)
    # store dyadic enclosure in exact integer units of 2^-300
    z = int((score.lower() * 2**300).floor().unique_fmpz()) * h
    return (q, param, val, target, a["side"], claim, z)
