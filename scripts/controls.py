"""Challenge valid witnesses and pressure parents with one change at a time."""

from copy import deepcopy
from operator import setitem as put
from dual import check


def controls(files, raw, inputs, integrate, I, P):
    rejected = []

    def sample(name):
        return raw(next(p for p in files if name in p.name))

    i = sample("cheap_J0025_nn_lower")
    p = sample("J0.05_mnn_lower")
    ii, ip = inputs(I / "certs/energy_J20.json.xz")
    pp, pj = inputs(P / "darboux/f_J0.20.json")

    def invoke(a):
        if "grid" not in a:
            return check(a)
        if a["model"] == "ising3d":
            return integrate(a, ip, 82, "1/5")
        return integrate(a, pj, 16, "1/5")

    for v in i, p, ii, pp:
        invoke(v)

    def test(x, a, m):
        doc = deepcopy(a)
        m(doc)
        try:
            invoke(doc)
        except (AssertionError, ValueError):
            rejected.append(x)
            return
        raise RuntimeError(x)

    def first(a):
        return a["psd_blocks"][0]

    def psd(a):
        return first(a)["psd"]

    def sd1(a):
        return a["sd"][0]

    def gg(a):
        return a["grid"]

    test("dimension", i, lambda a: put(a, "dim", 2))
    test("Potts dimension", p, lambda a: put(a, "dim", 2))
    test("negative rank weight", i, lambda a: put(psd(a)["factors"][0], 0, "-1e-39"))
    test("negative pivot", p, lambda a: put(psd(a)["upper"][0], 0, -1))
    test("off diagonal indefiniteness", p, lambda a: put(psd(a)["upper"][0], 1, 10**12))
    test("Ising multiplier", i, lambda a: put(sd1(a), 0, "12"))
    test("Potts multiplier sign", p, lambda a: put(sd1(a), 0, "-" + sd1(a)[0]))
    test("Potts charge", p, lambda a: put(sd1(a)[1][0], 1, 2))
    test("wrong pivot", i, lambda a: put(sd1(a), 2, 9))
    test("wrong J", i, lambda a: put(a["coupling"], "J", "1/500"))
    test("guard", i, lambda a: put(a["coupling"], "J", "1/4"))
    test("stencil", i, lambda a: put(a["green_walk"], 0, "0"))
    test("support", i, lambda a: put(first(a)["basis"][0][0][1][0], 0, -1))
    test("float", i, lambda a: put(sd1(a), 0, 0.5))
    test("claim", i, lambda a: put(a, "claimed_bound", "0.002500027"))
    test("side", p, lambda a: put(a, "side", "upper"))
    test("drop grid point", pp, lambda a: gg(a).pop(2))
    test("duplicate knot", ii, lambda a: put(gg(a)[1], "J", gg(a)[0]["J"]))
    test("reverse step", pp, lambda a: put(gg(a)[1], "J", "1/160"))
    test(
        "child swap", pp, lambda a: put(gg(a)[1], "lower_cert", gg(a)[1]["upper_cert"])
    )
    test("wrong child coupling", ii, lambda a: put(gg(a)[1], "J", "1/201"))
    test("inward lower", ii, lambda a: put(a, "claimed_f_lower", "0.758461"))
    test("inward upper", pp, lambda a: put(a, "claimed_f_upper", "1.313247"))
    assert len(set(rejected)) == 23
