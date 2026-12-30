"""Recompute statistical diagnostics from archived simulation bins."""

from collections import defaultdict, Counter
from dual import Q, num


def simulations(rows, P):
    ref = rows(P / "potts3d_mc_reference.csv")
    chains = {z["seed"]: z for z in ref if z["kind"] == "chain"}
    groups = defaultdict(list)
    seen = set()
    record = []
    bounds = {
        Q(x["J"]): (Q(x["m_lower"]), Q(x["m_upper"]))
        for x in rows(P / "potts3d_summary.csv")
    }

    def rawdata(s):
        for line in (P / "mc" / s).read_text().splitlines():
            if line.startswith("algo="):
                yield dict(t.split("=") for t in line.split())

    for v in rawdata("mc_raw.txt"):
        seed = v["seed"]
        x = chains[seed]
        assert seed not in seen
        seen.add(seed)
        j = Q(v["J"])
        N = int(v["nmeas"])
        counts = list(map(int, v["bin_counts"].split(",")))
        b = list(map(Q, v["bins"].split(",")))
        assert (
            len(b) == len(counts) == int(v["nbins"])
            and sum(counts) == N
            and min(counts) > 0
        )
        e = Q(v["e"])
        assert abs(sum(w * y for w, y in zip(counts, b)) / N - e) <= Q("1e-8")
        se = max(Q(v["err_bin"]), Q(v["err_tau"]))
        assert (
            Q(x["e_err"]) == se
            and Q(x["e"]) == e
            and x["algorithm"] == v["algo"]
            and Q(x["J"]) == j
            and x["L"] == v["L"]
            and x["start"] == v["start"]
        )
        groups[j, x["L"], x["start"] if j == Q(".55") else "all"].append((e, se))

    def compare(x, e, se):
        j = Q(x["J"])
        lo, hi = bounds[j]
        assert (Q(x["certified_lower"]), Q(x["certified_upper"])) == (lo, hi)
        m = (3 * e - 1) / 2
        sm = se * 3 / 2
        z = max(0, lo - m, m - hi)
        assert abs(m - Q(x["m"])) <= Q("5.01e-9") and abs(sm - num(x["m_err"])) < num(
            "5.01e-9"
        )
        assert abs(num(str(z)) / sm - num(x["sigma_outside"])) < num(".00501")
        assert str(z == 0) == x["inside"]
        record.append((x["kind"], j, num(str(z)) / sm, x["start"]))

    for x in ref:
        if x["kind"] == "chain":
            compare(x, Q(x["e"]), num(x["e_err"]))
            continue
        v = groups[Q(x["J"]), x["L"], x["start"]]
        den = sum(1 / t**2 for y, t in v)
        a = sum(y / t**2 for y, t in v) / den
        err = max(1, sum(((y - a) / t) ** 2 for y, t in v) / (len(v) - 1)) / den
        compare(x, a, num(str(err)).sqrt())
    assert len(seen) == len(chains) == 94
    assert len(groups) == 21 and Counter(x["algorithm"] for x in chains.values()) == {
        "hb": 52,
        "sw": 42,
    }
    for t in ("chain", "pooled"):
        data = [(z, j, k) for kind, j, z, k in record if kind == t]
        assert len(data) == (94 if t == "chain" else 21)
        inside = sum(z == 0 for z, j, k in data)
        assert inside == (52 if t == "chain" else 14)
        print(
            f"PASS {t}: {inside}/{len(data)} inside, maximum distance {float(max(data)[0]):.5f} standard errors"
        )
    for v in rawdata("mc_transient.txt"):
        print(v["J"], v["start"], v["bins"].split(",")[-2:])
