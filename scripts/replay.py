"""Replay the complete archive offline. A failed check exits nonzero."""

import argparse
import csv
import hashlib
import lzma
import os
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from dual import B, Q, check, decode, load_geometry, num, ctx
from controls import controls
from simulations import simulations

root = Path(__file__).resolve().parents[1]
I, P = root / "ising3d", root / "potts3d"
sides = ("lower", "upper")
receipts = {}


def rows(path, delimiter=","):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def raw(path):
    data = path.read_bytes()
    return decode(lzma.decompress(data) if path.suffix == ".xz" else data)


def verify(item):
    k, (archive, payload) = item
    b = (root / k).read_bytes()
    assert hashlib.sha256(b).hexdigest() == archive, k
    data = lzma.decompress(b)
    assert hashlib.sha256(data).hexdigest() == payload, k
    doc = decode(data)
    if doc["type"] == "free_energy_darboux":
        assert k.startswith("ising3d/certs/energy_")
        return k, None
    assert ctx.prec == 320
    return k, check(doc)


def fetch(k, q, param, x, obj, s):
    a, b, c, t, h, w, z = receipts[k]
    assert (a, b, Q(c), t, h) == (q, param, Q(x), obj, s), "child identity"
    return Q(w), Q(z, 2**300)


def inputs(p):
    doc = raw(p)
    if p.suffix == ".xz":
        assert doc["model"] == "ising3d"
        paths = [
            "ising3d/certs/" + a[s + "_cert"] + ".xz"
            for a in doc["grid"]
            for s in sides
        ]
    else:
        assert doc["model"] == "potts3d"
        meta = raw(p.with_suffix(".manifest.json"))
        paths = []
        for i, v in enumerate(meta["children"]):
            k = v["archive"]
            paths.append(k)
            assert (
                k.startswith("potts3d/") and v["dim"] == 3 and v["side"] == sides[i % 2]
            )
            assert Q(v["J"]) == Q(doc["grid"][i // 2]["J"])
            assert digests[k] == (v["sha256_archive"], v["sha256_json"])
    assert len(paths) == len(doc["grid"]) * 2
    return doc, paths


def integrate(doc, paths, n, last):
    q = {"ising3d": 2, "potts3d": 3}[doc["model"]]
    assert doc["type"] == "free_energy_darboux"
    prev = Q(0)
    lower = Q(0)
    upper = Q(0)
    l = Q(0) if q == 2 else Q(1, 3)
    assert len(doc["grid"]) == n, "nodes"
    for i, node in enumerate(doc["grid"]):
        x = Q(node["J"])
        assert x > prev, "order"
        vals = []
        for j, s in enumerate(("lower", "upper")):
            k = paths[2 * i + j]
            assert k.endswith("/" + node[s + "_cert"] + ".xz"), "file"
            _, y = fetch(k, q, "J", x, "nn", s)
            vals.append(y if q == 2 else (1 + 2 * y) / 3)
        assert l <= vals[1] and vals[0] <= vals[1]
        lower += 3 * (x - prev) * l
        upper += 3 * (x - prev) * vals[1]
        prev = x
        l = max(l, vals[0])
    assert prev == Q(last), "target"
    lo = B(q).log() + num(str(lower))
    hi = B(q).log() + num(str(upper))
    assert lo >= num(doc["claimed_f_lower"]) and hi <= num(doc["claimed_f_upper"]), (
        "containment"
    )
    return lo, hi


def pressures():
    expected = [
        ("1/5", 82),
        ("1108273/5000000", 97),
        ("1/4", 103),
        ("3/10", 113),
        ("1/5", 16),
        ("1/2", 40),
        ("11/20", 44),
        ("1", 60),
    ]
    targets = rows(I / "ising3d_free_energy.csv") + rows(P / "potts3d_free_energy.csv")
    parents = set()
    for i, (v, (last, n)) in enumerate(zip(targets, expected, strict=True)):
        path = (
            I / v["certificate"]
            if i < 4
            else P / "darboux" / ("f_J" + v["J"] + ".json")
        )
        assert int(v.get("nodes", v.get("points"))) == n and Q(v["J"]) == Q(last)
        parents.add(path)
        doc, paths = inputs(path)
        integrate(doc, paths, n, last)
        for s in sides:
            assert doc["claimed_f_" + s] == v.get(s, v.get("f_" + s))
        assert Q(v["width"]) == Q(doc["claimed_f_upper"]) - Q(doc["claimed_f_lower"])
        print(
            doc["model"],
            v["J"],
            n,
            "knots",
            doc["claimed_f_lower"],
            doc["claimed_f_upper"],
        )
    assert parents == set(I.glob("certs/energy*.xz")) | {
        p for p in P.glob("darboux/f_*.json") if not p.name.endswith(".manifest.json")
    }
    # Restrict one Potts sublattice to a single color, sum over the other.
    assert 3 + (1 + 2 * B(-6).exp()).log() / 2 > num("3.002472")
    print("PASS 8/8 Darboux enclosures and elementary Potts lower check")


def tables():
    seen = set()
    for v in rows(I / "endpoints.csv"):
        k = "ising3d/" + v["certificate"]
        assert k not in seen
        seen.add(k)
        w, _ = fetch(k, 2, v["point"][0], v["exact"], v["target"], v["side"])
        assert w == Q(v["claim"])
    assert len(seen) == 346
    nn = rows(I / "ising3d_nn_summary.csv")
    higher = rows(I / "ising3d_higher_correlators.csv")
    assert len(nn) == 45 and all(v["target"] == "nn" for v in nn)
    assert len(higher) == 15 and {(r["point"], r["target"]) for r in higher} == {
        (p, t)
        for p in ["J20", "J22", "Jstar", "J25", "J30"]
        for t in ["nnn", "diag", "plaq"]
    }
    for v in nn + higher:
        for s in sides:
            w, _ = fetch(
                "ising3d/" + v[s + "_cert"],
                2,
                v["parameter"],
                v["exact"],
                v["target"],
                s,
            )
            assert w == Q(v[s])
        assert Q(v["upper"]) - Q(v["lower"]) == Q(v["width"])
        if v["point"] == "Jstar":
            assert Q(v["exact"]) == Q(1108273, 5000000)
    for line in (P / "manifest.tsv").read_text().splitlines():
        name, j, s, c, x, y = line.split()
        k = "potts3d/" + name
        assert (
            k not in seen
            and digests[k] == (x, y)
            and fetch(k, 3, "J", j, "nn", s)[0] == Q(c)
        )
        seen.add(k)
    assert seen == set(receipts)
    for path, count in [("potts3d_summary.csv", 20), ("potts3d_grid_extra.csv", 56)]:
        data = rows(P / path)
        assert len(data) == count
        for v in data:
            for s in sides:
                folder = "certs" if count == 20 else "certs_grid"
                k = f"potts3d/{folder}/J{v['J']}_mnn_{s}.json.xz"
                assert digests[k][0] == v["sha256_xz_" + s] and v["dim"] == "3"
                w, _ = fetch(k, 3, "J", v["J"], "nn", s)
                for name, b in [("m_", w), ("e_", (1 + 2 * w) / 3)]:
                    assert Q(v[name + s]) <= b if s == "lower" else Q(v[name + s]) >= b
            for name in ("m_", "e_"):
                assert Q(v[name + "upper"]) - Q(v[name + "lower"]) == Q(
                    v[name + "width"]
                )


def reference_data(source):
    """Reconstruct both digitizations from measured vector coordinates."""
    coords = rows(I / "coordinates.csv")
    assert len(coords) == len(source) and {r["point"] for r in coords} == set(source)
    for r in coords:
        ref = source[r["point"]]
        p = Q(ref["param_val"])
        x, y, z = (Q(r[k]) for k in ("x", "y1", "y2"))
        if ref["param_type"] == "J":
            assert abs(x - 34 - p / Q(".60") * (Q("1225.191406") - 34)) < 1
            zero, one = Q("787.535156"), Q("81.40625")
            values = [num(str((zero - t) / (zero - one))) for t in (y, z)]
        else:
            assert abs(x - Q("55.613281") - p * (Q("482.890625") - Q("55.613281"))) < Q(
                ".01"
            )
            zero, one = Q("343.210938"), Q("18.265625")
            u = num(str(2 * p))
            values = [
                u.cosh() - u.sinh() * num(str((zero - t) / (zero - one)))
                for t in (y, z)
            ]
        for v, side in zip(sorted(values), sides):
            assert abs(v - num(ref[side + "_approx"])) < num("5e-9")
    seed = {}
    for r in rows(I / "unpublished_seed.csv"):
        l, h = seed.get(r["point"], (0, 1))
        seed[r["point"]] = max(l, Q(r["lower"])), min(h, Q(r["upper"]))
    assert len(seed) == 13
    return seed


def benchmarks():
    source = {v["point"]: v for v in rows(I / "published_benchmarks_full.csv")}
    counts = Counter()
    outcomes = Counter()
    used = set()
    assert len(source) == 52
    seed = reference_data(source)
    for v in rows(I / "ising3d_nn_summary.csv"):
        name = v["point"]
        if name == "Jstar":
            continue
        ref = source[name]
        assert (
            name not in used
            and Q(ref["param_val"]) == Q(v["exact"])
            and ref["param_type"] == v["parameter"]
        )
        used.add(name)
        a, b, w = map(Q, [v["lower"], v["upper"], v["width"]])
        for pr in ("figure", "seed"):
            if pr == "seed" and not v["seed_lower"]:
                continue
            group = v["parameter"] if pr == "figure" else "seed"
            l, h = Q(v[pr + "_lower"]), Q(v[pr + "_upper"])
            eps = Q(v["allowance"]) if pr == "figure" else Q(0)
            if pr == "figure":
                assert (l, h, eps) == tuple(
                    Q(ref[k])
                    for k in ("lower_approx", "upper_approx", "display_allowance")
                )
                assert eps == Q("0.00075" if group == "J" else "0.00015")
            else:
                assert seed[name] == (l, h)
            counts[group] += 1
            for key, gap, t in [
                ("lower", a - l, eps),
                ("upper", h - b, eps),
                ("width", h - l - w, 2 * eps),
            ]:
                result = "win" if gap > t else ("loss" if gap < -t else "tie")
                assert v[pr + "_" + key + "_result"] == result
                outcomes[group, key, result] += 1
            assert (
                Q(v[pr + "_ratio_min"])
                <= max(0, h - l - 2 * eps) / w
                <= (h - l + 2 * eps) / w
                <= Q(v[pr + "_ratio_max"])
            )
    assert counts == {"J": 27, "K": 17, "seed": 13}
    assert set(source) - used == {
        "K400",
        "K425",
        "K450",
        "K475",
        "K500",
        "K525",
        "K975",
        "K1000",
    }
    for g, wins in [("J", [26, 14, 26]), ("K", [17, 12, 17]), ("seed", [13, 13, 13])]:
        for k, n in zip(("lower", "upper", "width"), wins):
            assert outcomes[g, k, "win"] == n and outcomes[g, k, "loss"] == 0
    print("PASS 57/57 benchmarks (44 digitized, 13 unpublished seed)")


digests = {}


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    for model in (I, P):
        for row in rows(model / "payloads.tsv", "\t"):
            k = row["archive"]
            assert k not in digests
            digests[k] = row["sha256_archive"], row["sha256_json"]
    assert len(digests) == 502 and set(digests) == {
        p.relative_to(root).as_posix() for m in (I, P) for p in m.rglob("*.json.xz")
    }
    with TemporaryDirectory() as tmp:
        lib = Path(tmp) / "orbits.so"
        flag = "-dynamiclib" if sys.platform == "darwin" else "-shared"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fPIC",
                flag,
                str(root / "scripts/orbits.cpp"),
                "-o",
                str(lib),
            ],
            check=True,
        )
        with ProcessPoolExecutor(
            args.workers, initializer=load_geometry, initargs=(lib,)
        ) as pool:
            for k, value in pool.map(verify, digests.items()):
                if value is not None:
                    receipts[k] = value
        assert Counter(v[0] for v in receipts.values()) == {2: 346, 3: 152}
        print("PASS 498/498 dual certificates at 320 bits")
        tables()
        pressures()
        load_geometry(lib)
        controls([root / k for k in digests], raw, inputs, integrate, I, P)
        print("PASS 23/23 hostile controls rejected")
        benchmarks()
        simulations(rows, P)
    print("PASS 506/506 certificates at 320 bits")


if __name__ == "__main__":
    run()
