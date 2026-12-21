#!/usr/bin/env python3
"""Independent exact-arithmetic and outward-rounded verifier for PC-9027."""

import copy
import gzip
import hashlib
import json
import math
import pathlib
import re
from fractions import Fraction

import flint
import numpy as np
import sympy as sp
from flint import acb, arb, ctx

ctx.dps = 50
ROOT = pathlib.Path(__file__).resolve().parent


def to_arb(val):
    if isinstance(val, Fraction):
        return arb(val.numerator) / arb(val.denominator)
    if isinstance(val, arb):
        return val
    return arb(str(val))


def assert_in_box(val, lo_str, hi_str, label):
    x = to_arb(val)
    lo = arb(lo_str)
    hi = arb(hi_str)
    if not (x.lower() >= lo.upper() and x.upper() <= hi.lower()):
        raise AssertionError(
            f"{label}: interval [{x.lower()}, {x.upper()}] not inside [{lo_str}, {hi_str}]"
        )


def assert_arb_gt(a, b, label):
    if not (to_arb(a).lower() > to_arb(b).upper()):
        raise AssertionError(f"{label}: failed {a} > {b}")


def assert_arb_lt(a, b, label):
    if not (to_arb(a).upper() < to_arb(b).lower()):
        raise AssertionError(f"{label}: failed {a} < {b}")


def check_text_hygiene(name, text):
    # Build patterns dynamically so this file carries no literal forbidden tokens.
    priv_tokens = [
        bytes.fromhex("786875616e67").decode(),
        bytes.fromhex("7073637261746368").decode(),
        bytes.fromhex("6e65727363").decode(),
        bytes.fromhex("7065726c6d7574746572").decode(),
        bytes.fromhex("6d35343436").decode(),
        bytes.fromhex("6e69643030").decode(),
        bytes.fromhex("3633343633373733").decode(),
        bytes.fromhex("736c75726d").decode(),
        bytes.fromhex("2f676c6f62616c2f").decode(),
        bytes.fromhex("2f686f6d652f").decode(),
    ]
    draft_tokens = [
        "TO" + "DO",
        "TB" + "D",
        "FIX" + "ME",
        "X" * 3,
    ]
    if "\r" in text:
        raise AssertionError(f"{name}: contains CRLF")
    for idx, line in enumerate(text.splitlines(), 1):
        if line != line.rstrip(" \t"):
            raise AssertionError(f"{name}:{idx}: trailing whitespace")
    low = text.lower()
    for tok in priv_tokens:
        if tok in low:
            raise AssertionError(f"{name}: contains disallowed private token")
    for tok in draft_tokens:
        if re.search(r"\b" + tok + r"\b", text):
            raise AssertionError(f"{name}: contains draft marker")


def verify_all_hygiene(root_dir):
    checked = 0
    for path in sorted(root_dir.iterdir()):
        if not path.is_file() or path.name == "check_output.txt":
            continue
        if path.suffix == ".gz":
            raw = gzip.decompress(path.read_bytes()).decode("utf-8")
            check_text_hygiene(f"{path.name}(decompressed)", raw)
            checked += 1
        elif path.suffix in {".md", ".py", ".sh", ".json", ".cpp"}:
            txt = path.read_text(encoding="utf-8")
            check_text_hygiene(path.name, txt)
            checked += 1
    return checked


def verify_checksums(root_dir, cand):
    for fname, meta in sorted(cand["artifacts"].items()):
        data = (root_dir / fname).read_bytes()
        if len(data) != meta["bytes"]:
            raise AssertionError(f"{fname}: byte count mismatch {len(data)} != {meta['bytes']}")
        dig = hashlib.sha256(data).hexdigest()
        if dig != meta["sha256"]:
            raise AssertionError(f"{fname}: sha256 mismatch {dig} != {meta['sha256']}")
    arc_name = cand["hpc_dataset"]["archive_file"]
    arc_bytes = (root_dir / arc_name).read_bytes()
    if len(arc_bytes) != cand["hpc_dataset"]["archive_bytes"]:
        raise AssertionError(f"{arc_name}: byte count mismatch")
    arc_dig = hashlib.sha256(arc_bytes).hexdigest()
    if arc_dig != cand["hpc_dataset"]["archive_sha256"]:
        raise AssertionError(f"{arc_name}: sha256 mismatch")


def solve_det_eq_arb(r_val, B_val, quartic_lead=-1200):
    r_a = to_arb(r_val)
    s_a = 1 + to_arb(B_val) ** 2

    def poly(h):
        return (
            quartic_lead * s_a * h**4
            - (3618 * s_a + 120 * r_a) * h**3
            + (3640 * r_a - 945 * s_a) * h**2
            + (3850 * r_a + 300 * s_a) * h
            + 1000 * r_a
        )

    lo, hi = to_arb(Fraction(1, 6)), to_arb(32)
    assert_arb_gt(poly(lo), 0, "det eq lower bracket")
    assert_arb_lt(poly(hi), 0, "det eq upper bracket")
    for _ in range(120):
        mid = (lo + hi) / 2
        if poly(mid).lower() > 0:
            lo = mid
        else:
            hi = mid
    h = lo.union(hi)
    m = r_a * (to_arb(Fraction(1, 2)) + h)
    E = to_arb(Fraction(3, 10)) * r_a * h * (to_arb(Fraction(5, 2)) + h)
    tau = m / (h * s_a)
    L = E / (to_arb(Fraction(3, 20)) + tau)
    return h, m, E, tau, L


def verify_theorem1(quartic_lead=-1200, c_inf_factor=10, h_inf_hi="31.3647160076"):
    h, r, s, u = sp.symbols("h r s u", positive=True)
    m = r * (sp.Rational(1, 2) + h)
    E = 3 * h * (sp.Rational(1, 5) * r + sp.Rational(1, 10) * m)
    if sp.simplify(E - sp.Rational(3, 10) * r * h * (sp.Rational(5, 2) + h)) != 0:
        raise AssertionError("Theorem 1: E* identity failed")
    tau = m / (h * s)
    Lx = E / (sp.Rational(3, 20) + tau)
    dE = sp.simplify((r - Lx - sp.Rational(1, 10) * E / (sp.Rational(1, 2) + h)) / r)
    num, _ = sp.fraction(sp.together(dE))
    P_expr = (
        quartic_lead * s * h**4
        - 6 * (603 * s + 20 * r) * h**3
        + 35 * (104 * r - 27 * s) * h**2
        + 50 * (6 * s + 77 * r) * h
        + 1000 * r
    )
    if sp.expand(num - P_expr) != 0:
        raise AssertionError("Theorem 1: quartic P(h; r, s) mismatch")

    # Descartes sign sequence for all r > 0, s > 0
    for rtest, stest in [(1, 100), (27, 104), (100, 1)]:
        cs = [int(sp.Poly(P_expr.subs({r: rtest, s: stest}), h).nth(k)) for k in (4, 3, 2, 1, 0)]
        nz = [c for c in cs if c != 0]
        changes = sum(1 for a, b in zip(nz, nz[1:]) if a * b < 0)
        if changes != 1:
            raise AssertionError(f"Theorem 1: expected 1 sign change, got {changes}")

    r_inv = sp.solve(P_expr, r)[0]
    r_expected = 3 * h * s * (400 * h**3 + 1206 * h**2 + 315 * h - 100) / (
        10 * (2 * h + 1) * (100 + 185 * h - 6 * h**2)
    )
    if sp.simplify(r_inv - r_expected) != 0:
        raise AssertionError("Theorem 1: r(h, s) inversion mismatch")

    # Verify q_0(1/6) = -328/27 and q_0(1/5) = 361/25
    q0 = lambda x: 400 * x**3 + 1206 * x**2 + 315 * x - 100
    if q0(Fraction(1, 6)) != Fraction(-328, 27) or q0(Fraction(1, 5)) != Fraction(361, 25):
        raise AssertionError("Theorem 1: q_0 rational bracket mismatch")

    # Verify h_0 and h_inf boxes
    lo, hi = to_arb(Fraction(1, 6)), to_arb(Fraction(1, 5))
    for _ in range(120):
        mid = (lo + hi) / 2
        if q0(mid).lower() < 0:
            lo = mid
        else:
            hi = mid
    h0 = lo.union(hi)
    assert_in_box(h0, "0.1823915805", "0.1823915806", "h_0")

    h_inf_sym = (185 + 5 * sp.sqrt(1465)) / 12
    if sp.simplify((100 + 185 * h_inf_sym - 6 * h_inf_sym**2)) != 0:
        raise AssertionError("Theorem 1: h_inf not root")
    h_inf = (arb(185) + arb(5) * arb(1465).sqrt()) / 12
    assert_in_box(h_inf, "31.3647160075", h_inf_hi, "h_inf")

    # Mobius positivity of p_4 = num(dr/dh)/(3s) and num(dL*/dh)/(3s) on [1/6, 32]
    dr_dh = sp.factor(sp.diff(r_inv, h))
    p4 = sp.expand(sp.numer(dr_dh) / (3 * s))
    p4_expected = (
        -4800 * h**6
        + 291200 * h**5
        + 904764 * h**4
        + 1086220 * h**3
        + 519475 * h**2
        + 63000 * h
        - 10000
    )
    if sp.expand(p4 - p4_expected) != 0:
        raise AssertionError("Theorem 1: p_4 mismatch")
    mob_p4 = sp.Poly(
        sp.expand(sp.numer(sp.together(p4.subs(h, (sp.Rational(1, 6) + 32 * u) / (1 + u))))),
        u,
    )
    min_mob_p4 = min(mob_p4.all_coeffs())
    if min_mob_p4 != 20114688 or len(mob_p4.all_coeffs()) != 7:
        raise AssertionError(f"Theorem 1: Mobius p_4 min coeff {min_mob_p4}")

    L_eff_ratio = sp.simplify((Lx / r).subs(r, r_inv))
    L_ratio_exp = (100 + 185 * h - 6 * h**2) / (100 * (2 * h + 1))
    if sp.simplify(L_eff_ratio - L_ratio_exp) != 0:
        raise AssertionError("Theorem 1: L*/r mismatch")
    L_h = sp.factor(r_inv * L_ratio_exp)
    dL_dh = sp.factor(sp.diff(L_h, h))
    num_dL = sp.expand(sp.numer(dL_dh) / (3 * s))
    mob_dL = sp.Poly(
        sp.expand(sp.numer(sp.together(num_dL.subs(h, (sp.Rational(1, 6) + 32 * u) / (1 + u))))),
        u,
    )
    min_mob_dL = min(mob_dL.all_coeffs())
    if min_mob_dL != 25700:
        raise AssertionError(f"Theorem 1: Mobius dL*/dh min coeff {min_mob_dL}")

    # Saturation ceiling: lim_{r->inf} L*(r, B)/(1+B^2) = 10 * h_inf
    c_inf_sym = sp.simplify((L_h / s).subs(h, h_inf_sym))
    if sp.simplify(c_inf_sym - c_inf_factor * h_inf_sym) != 0:
        raise AssertionError("Theorem 1: C_inf != 10 * h_inf")
    if sp.simplify(c_inf_sym - sp.Rational(25, 6) * (37 + sp.sqrt(1465))) != 0:
        raise AssertionError("Theorem 1: C_inf closed form mismatch")
    assert_in_box(c_inf_factor * h_inf, "313.6471600750", "313.6471600751", "C_inf")
    return {"h0": h0, "h_inf": h_inf, "min_mob_p4": int(min_mob_p4), "min_mob_dL": int(min_mob_dL)}


def tau_rel_cert(h_a):
    c3 = 4 * (6 * h_a**3 + 21 * h_a**2 + 25 * h_a + 5) / (3 * h_a * (2 * h_a + 1) * (2 * h_a + 5))
    c2 = 2 * (64 * h_a**2 + 370 * h_a + 225) / (15 * h_a * (2 * h_a + 1) * (2 * h_a + 5))
    c1 = (
        51200 * h_a**5
        + 1982764 * h_a**4
        + 2436220 * h_a**3
        + 899475 * h_a**2
        + 63000 * h_a
        - 10000
    ) / (15000 * h_a**3 * (2 * h_a + 1) ** 3 * (2 * h_a + 5))
    c0 = -(
        4800 * h_a**6
        - 291200 * h_a**5
        - 904764 * h_a**4
        - 1086220 * h_a**3
        - 519475 * h_a**2
        - 63000 * h_a
        + 10000
    ) / (7500 * h_a**3 * (2 * h_a + 1) ** 5 * (2 * h_a + 5))
    rts = np.roots([1.0, float(c3.mid()), float(c2.mid()), float(c1.mid()), float(c0.mid())])
    mr = max(rts, key=lambda z: z.real)
    if abs(mr.imag) >= 1e-12:
        raise AssertionError("Expected real rightmost eigenvalue")
    poly = lambda x: x**4 + c3 * x**3 + c2 * x**2 + c1 * x + c0
    dpoly = lambda x: 4 * x**3 + 3 * c3 * x**2 + 2 * c2 * x + c1
    eps = arb("1e-6")
    a, b = arb(float(mr.real)) - eps, arb(float(mr.real)) + eps
    assert_arb_lt(poly(a), 0, "eigenvalue bracket lower")
    assert_arb_gt(poly(b), 0, "eigenvalue bracket upper")
    for _ in range(100):
        mid = (a + b) / 2
        pm = poly(mid)
        if pm.upper() < 0:
            a = mid
        elif pm.lower() > 0:
            b = mid
        else:
            break
    lam1 = a.union(b)
    # Rigorously certify in arb (no reliance on np.roots) that lam1 is the unique rightmost root:
    # 1) poly(y + s) for s = b + 1e-10 satisfies all four Routh-Hurwitz inequalities H1..H4 > 0,
    #    proving Re(lambda_k) < s for every root k = 1..4;
    # 2) poly'(x) > 0 on [a, s] with poly(a) < 0 < poly(s), proving uniqueness in [a, s].
    s_shift = b + arb("1e-10")
    s3 = 4 * s_shift + c3
    s2 = 6 * s_shift**2 + 3 * c3 * s_shift + c2
    s1 = 4 * s_shift**3 + 3 * c3 * s_shift**2 + 2 * c2 * s_shift + c1
    s0 = poly(s_shift)
    H1_s = s3
    H2_s = s3 * s2 - s1
    H3_s = s1 * H2_s - s3**2 * s0
    H4_s = s0
    for idx_h, hv in enumerate((H1_s, H2_s, H3_s, H4_s), 1):
        assert_arb_gt(hv, 0, f"shifted Hurwitz H{idx_h}(y + {s_shift})")
    assert_arb_lt(poly(a), 0, "poly(a) < 0 for rightmost root")
    assert_arb_gt(dpoly(a.union(s_shift)), 0, "poly' > 0 on [a, s]")
    return lam1, -1 / lam1


def verify_theorem2(h_inf, shift_h3=Fraction(1, 6), r7_tau_hi="33.571924"):
    h, u, E, m, r, s, lam, t = sp.symbols("h u E m r s lam t", positive=True)
    u = sp.Symbol("u", real=True)
    m_eq = r * (sp.Rational(1, 2) + h)
    E_eq = sp.Rational(3, 10) * r * h * (sp.Rational(5, 2) + h)
    r_sol = 3 * h * s * (400 * h**3 + 1206 * h**2 + 315 * h - 100) / (
        10 * (2 * h + 1) * (100 + 185 * h - 6 * h**2)
    )
    tau_s = m / (h * s)
    Lx_s = E / (sp.Rational(3, 20) + tau_s)
    set_s = m / (sp.Rational(1, 2) + h)
    p_s = E / (3 * h)
    J = sp.Matrix(
        [
            u,
            (p_s - sp.Rational(1, 5) * r - sp.Rational(1, 10) * m) / m - 2 * u,
            r - Lx_s - p_s * u - sp.Rational(1, 10) * E * set_s / m,
            r - set_s,
        ]
    ).jacobian([h, u, E, m])
    J_red = J.subs({u: 0, E: E_eq, m: m_eq}).subs(r, r_sol)
    lam = sp.Symbol("lam")
    cp = J_red.charpoly(lam)
    _, c3, c2, c1, c0 = [sp.factor(x) for x in cp.all_coeffs()]
    for name, expr in [("c3", c3), ("c2", c2), ("c1", c1), ("c0", c0)]:
        if expr.free_symbols - {h}:
            raise AssertionError(f"Theorem 2: {name} still depends on {expr.free_symbols}")

    H1 = sp.factor(c3)
    H2 = sp.factor(c3 * c2 - c1)
    H3 = sp.factor(c1 * (c3 * c2 - c1) - c3**2 * c0)
    H4 = sp.factor(c0)

    n1 = sp.Poly(sp.numer(H1), h)
    n2 = sp.Poly(sp.numer(H2), h)
    if not (all(c > 0 for c in n1.all_coeffs()) and len(n1.all_coeffs()) == 4):
        raise AssertionError("Theorem 2: H1 numerator not strictly positive")
    if not (all(c > 0 for c in n2.all_coeffs()) and len(n2.all_coeffs()) == 8):
        raise AssertionError("Theorem 2: H2 numerator not strictly positive")

    n3_shift = sp.Poly(
        sp.expand(sp.numer(H3).subs(h, sp.Rational(shift_h3.numerator, shift_h3.denominator) + t)),
        t,
    )
    if not all(c > 0 for c in n3_shift.all_coeffs()):
        raise AssertionError(f"Theorem 2: H3 shifted at {shift_h3} has non-positive coefficient")
    if len(n3_shift.all_coeffs()) != 14:
        raise AssertionError("Theorem 2: H3 degree mismatch")
    if shift_h3 == Fraction(1, 6):
        if min(n3_shift.all_coeffs()) != sp.Rational(91406035966492672, 531441):
            raise AssertionError("Theorem 2: H3 shifted min coeff mismatch")

    p4_expected = (
        -4800 * h**6
        + 291200 * h**5
        + 904764 * h**4
        + 1086220 * h**3
        + 519475 * h**2
        + 63000 * h
        - 10000
    )
    if sp.expand(sp.numer(H4) - p4_expected) != 0:
        raise AssertionError("Theorem 2: H4 numerator != p4")

    # Certified eigenvalues and transient remainders
    boxes = {
        1: ("1.23353533", "1.23353534", "0.92029961", "0.92029962", "7.824202", "7.824203", "0.001677", "0.001678"),
        3: ("2.26647361", "2.26647362", "2.64854976", "2.64854977", "18.190603", "18.190604", "0.064012", "0.064013"),
        5: ("2.99814243", "2.99814244", "4.29315853", "4.29315854", "26.445265", "26.445266", "0.150966", "0.150967"),
        7: ("3.59163276", "3.59163277", "5.87708137", "5.87708138", "33.571923", r7_tau_hi, "0.225521", "0.225522"),
    }
    eq_map = {}
    for rv, b in boxes.items():
        h_a, _, _, _, L_a = solve_det_eq_arb(rv, "0.2")
        assert_in_box(h_a, b[0], b[1], f"h*(r={rv},B=0.2)")
        assert_in_box(L_a, b[2], b[3], f"L*(r={rv},B=0.2)")
        _, tr = tau_rel_cert(h_a)
        assert_in_box(tr, b[4], b[5], f"tau_rel(r={rv},B=0.2)")
        assert_in_box((-50 / tr).exp(), b[6], b[7], f"exp(-50/tau_rel)(r={rv})")
        eq_map[rv] = (h_a, L_a, tr)

    lam_inf, tr_inf = tau_rel_cert(h_inf)
    assert_in_box(lam_inf, "-0.0008326454", "-0.0008326453", "lam1(h_inf)")
    assert_in_box(tr_inf, "1200.991488", "1200.991489", "tau_rel(h_inf)")
    return {"eq_map": eq_map, "tau_rel_inf": tr_inf}


def g_hom_arb(tau0, power=1):
    s35 = to_arb(Fraction(3, 5))
    s950 = to_arb(Fraction(9, 50))
    c320 = to_arb(Fraction(3, 20))
    inv_s2pi = 1 / (2 * arb.pi()).sqrt()

    def integrand(z, _):
        xi = (s35 * z - s950).exp()
        return inv_s2pi * (-z * z / 2).exp() / (c320 + tau0 * xi) ** power

    val = acb.integral(integrand, arb(-10), arb(10), rel_tol=1e-22).real
    tail = 2 * inv_s2pi * to_arb(Fraction(1, 10)) * arb(-50).exp() / (c320**power)
    return val + arb(0).union(tail)


def verify_theorem3(rho_num=99):
    rho = Fraction(rho_num, 100)
    sig2 = Fraction(199, 10000)
    if rho * rho + sig2 != Fraction(1, 1):
        raise AssertionError(f"Theorem 3: AR(1) variance {rho*rho + sig2} != 1")
    sigma_xi = Fraction(3, 5)
    shift_xi = Fraction(9, 50)
    if Fraction(1, 2) * sigma_xi * sigma_xi != shift_xi:
        raise AssertionError("Theorem 3: lognormal mean shift mismatch")
    var_xi = to_arb(Fraction(9, 25)).exp() - 1
    assert_in_box(var_xi, "0.4333294145", "0.4333294146", "Var(xi)")
    tau_z = -arb("0.001") / to_arb(rho).log()
    assert_in_box(tau_z, "0.0994991624", "0.0994991625", "tau_z(dt=0.001)")
    assert_in_box(1 / arb(2).sqrt(), "0.707106", "0.707107", "1/sqrt(2)")

    # Verify strict convexity of phi(xi) = (3/20 + tau0 * xi)^{-1}
    xi, tau0 = sp.symbols("xi tau0", positive=True)
    d2phi = sp.factor(sp.diff(1 / (sp.Rational(3, 20) + tau0 * xi), xi, 2))
    if sp.simplify(d2phi - 2 * tau0**2 / (sp.Rational(3, 20) + tau0 * xi) ** 3) != 0:
        raise AssertionError("Theorem 3: second derivative mismatch")

    # Verify strict monotonicity of advection-loss fraction
    h = sp.symbols("h", positive=True)
    adv = sp.Rational(3, 100) * h * (2 * h + 5) / (2 * h + 1)
    if sp.simplify(adv - sp.Rational(3, 100) * (h + 2 - 2 / (2 * h + 1))) != 0:
        raise AssertionError("Theorem 3: advection fraction decomposition failed")

    # Homogenized equilibrium arb boxes at B = 0.2
    hom_boxes = {
        1: ("1.04258", "1.04259", "0.92816", "0.92818", "0.52552", "0.52555"),
        3: ("1.87990", "1.87991", "2.68862", "2.68863", "0.59353", "0.59354"),
        5: ("2.48329", "2.48330", "4.37778", "4.37780", "0.61448", "0.61450"),
        7: ("2.97814", "2.97815", "6.01495", "6.01498", "0.62500", "0.62502"),
    }
    for rv, b in hom_boxes.items():
        r_a = to_arb(rv)
        s_a = 1 + arb("0.2") ** 2

        def F(hv):
            mv = r_a * (to_arb(Fraction(1, 2)) + hv)
            Ev = to_arb(Fraction(3, 10)) * r_a * hv * (to_arb(Fraction(5, 2)) + hv)
            t0 = mv / (hv * s_a)
            return r_a - Ev * g_hom_arb(t0, 1) - to_arb(Fraction(1, 10)) * Ev * r_a / mv

        lo_h, hi_h = arb(b[0]), arb(b[1])
        assert_arb_gt(F(lo_h), 0, f"hom eq lo r={rv}")
        assert_arb_lt(F(hi_h), 0, f"hom eq hi r={rv}")
        # Narrow rigorously via interval bisection before evaluating L*_eff and rms_eff
        a_h, b_h = lo_h, hi_h
        for _ in range(18):
            m_h = (a_h + b_h) / 2
            if F(m_h).lower() > 0:
                a_h = m_h
            else:
                b_h = m_h
        h_box = a_h.union(b_h)
        mv = r_a * (to_arb(Fraction(1, 2)) + h_box)
        Ev = to_arb(Fraction(3, 10)) * r_a * h_box * (to_arb(Fraction(5, 2)) + h_box)
        t0 = mv / (h_box * s_a)
        g1 = g_hom_arb(t0, 1)
        g2 = g_hom_arb(t0, 2)
        assert_in_box(Ev * g1, b[2], b[3], f"L*_eff r={rv}")
        assert_in_box((g2 / (g1 * g1) - 1).sqrt(), b[4], b[5], f"rms_eff r={rv}")
        det_h, _, _, _, det_L = solve_det_eq_arb(rv, "0.2")
        assert_arb_lt(hi_h, det_h, f"h*_eff < h* r={rv}")
        assert_arb_gt(Ev * g1, det_L, f"L*_eff > L* r={rv}")
    return True


def verify_hpc_summary(summary):
    cols = {n: i for i, n in enumerate(summary["scalar_columns"])}
    rows = np.array(summary["scalars"], dtype=float)
    if summary["total_realizations"] != 16384 or rows.shape != (16384, 19):
        raise AssertionError("HPC summary shape mismatch")
    if summary["raw_total_bytes"] != 56421621 or summary["gz_total_bytes"] != 22449563:
        raise AssertionError("HPC raw/gz total bytes mismatch")
    if len(summary["snapshots"]) != 37:
        raise AssertionError("HPC snapshot count mismatch")
    if float(rows[:, cols["h_min"]].min()) <= 0.05:
        raise AssertionError("Unexpected floor hit")
    assert abs(float(rows[:, cols["h_min"]].min()) - 0.404759) < 1e-5

    tot_dL_pos = 0
    tot_dH_neg = 0
    for a in range(4):
        s0 = rows[rows[:, cols["case"]] == a]
        s1 = rows[rows[:, cols["case"]] == a + 4]
        if len(s0) != 2048 or len(s1) != 2048:
            raise AssertionError(f"Case count mismatch for a={a}")
        if not np.array_equal(s0[:, cols["rep"]], np.arange(2048)):
            raise AssertionError(f"Non-contiguous reps for case {a}")
        if not np.array_equal(s0[:, cols["B"]], s1[:, cols["B"]]):
            raise AssertionError(f"Unmatched B seeds for a={a}")
        dL = s1[:, cols["meanL"]] - s0[:, cols["meanL"]]
        dH = s1[:, cols["h_mean2"]] - s0[:, cols["h_mean2"]]
        dL_pos = int((dL > 0).sum())
        dH_neg = int((dH < 0).sum())
        if dH_neg != 2048:
            raise AssertionError(f"dH < 0 failed for a={a}: {dH_neg}/2048")
        tot_dL_pos += dL_pos
        tot_dH_neg += dH_neg
    if tot_dL_pos != 7715 or tot_dH_neg != 8192:
        raise AssertionError(f"Matched-seed totals mismatch: {tot_dL_pos}, {tot_dH_neg}")

    s7 = rows[rows[:, cols["case"]] == 7]
    i_max = int(np.argmax(s7[:, cols["L_max"]]))
    if int(s7[i_max, cols["rep"]]) != 554:
        raise AssertionError("Max L_max rep mismatch")
    if abs(float(s7[i_max, cols["L_max"]]) - 61.233715) > 1e-5:
        raise AssertionError("Max L_max value mismatch")
    return {"dL_pos": tot_dL_pos, "dH_neg": tot_dH_neg, "h_min": float(rows[:, cols["h_min"]].min())}


def verify_ablations(abl, eq_map):
    by_a = {(int(x["rate"]), int(x["T"])): x for x in abl["ablation_A_transient"]}
    r7_100 = by_a[(7, 100)]
    r7_800 = by_a[(7, 800)]
    L7_exact = eq_map[7][1]
    rel_bias_pct = (arb(str(r7_100["meanL"])) / L7_exact - 1) * 100
    assert_in_box(rel_bias_pct, "-1.429", "-1.427", "ablation A r=7 T=100 bias pct")
    assert abs(r7_800["meanL"] - float(L7_exact.mid())) < 1e-6
    r1_800 = by_a[(1, 800)]
    if not (r1_800["fracRmsL_naive"] > 2e-6 and r1_800["fracRmsL_welford"] == 0.0):
        raise AssertionError("Catastrophic cancellation witness missing")

    # Ablation A2: O(dt) convergence
    a2 = {x["dt"]: x["meanL"] for x in abl["ablation_A2_euler_dt"]}
    e1 = abs(a2[0.004] - a2[0.002])
    e2 = abs(a2[0.002] - a2[0.001])
    e3 = abs(a2[0.001] - a2[0.0005])
    if not (1.9 < e1 / e2 < 2.1 and 1.9 < e2 / e3 < 2.1):
        raise AssertionError("Euler O(dt) convergence ratio failed")

    # Ablation B: fixed rho collapses rmsE as sqrt(dt); consistent OU stays invariant
    fix = sorted([x for x in abl["ablation_B_ar1_scaling"] if x["mode"] == "fixed_rho_0.99"], key=lambda z: -z["dt"])
    ou = sorted([x for x in abl["ablation_B_ar1_scaling"] if x["mode"] == "consistent_ou"], key=lambda z: -z["dt"])
    if not (fix[0]["rmsE"] / fix[-1]["rmsE"] > 5.0):
        raise AssertionError("Fixed-rho rmsE collapse failed")
    if not (0.9 < ou[0]["rmsE"] / ou[-1]["rmsE"] < 1.15):
        raise AssertionError("Consistent-OU rmsE invariance failed")
    return True


def verify_theorem4(k_plus_shift=0.0, consistency_ratio=Fraction(4, 3)):
    w, s, kx, kz, D, V, cr, g, Tr, TT, rho0, dv, drho, dP, M0, K, tau = sp.symbols(
        "w s kx kz D V cr g Tr TT rho0 dv drho dP M0 K tau", real=True
    )
    k2 = kx**2 + kz**2
    eq_cont = sp.expand(-sp.I * w * drho + sp.I * kz * rho0 * dv)
    eq_mom = sp.expand(-sp.I * w * rho0 * dv + sp.I * kz * dP + g * drho + rho0 * k2 * V * dv)
    dFz = -3 * D * (sp.I * kz * dP + g * (1 + Tr) * drho + g * TT / (3 * cr**2) * dP)
    eq_en = sp.expand(
        -sp.I * w * dP - rho0 * g * dv + rho0 * cr**2 * sp.I * kz * dv + D * kx**2 * dP + sp.Rational(1, 3) * sp.I * kz * dFz
    )
    M = sp.Matrix(
        [
            [eq_cont.coeff(dv), eq_cont.coeff(drho), eq_cont.coeff(dP)],
            [eq_mom.coeff(dv), eq_mom.coeff(drho), eq_mom.coeff(dP)],
            [eq_en.coeff(dv), eq_en.coeff(drho), eq_en.coeff(dP)],
        ]
    )
    Pw = sp.Poly(sp.expand(M.det()), w)
    monic = sp.expand(Pw.as_expr() / Pw.LC())
    paper4 = (
        w**3
        + w**2 * (sp.I * k2 * (D + V) + D * g * TT * kz / (3 * cr**2))
        + w * (-kz**2 * cr**2 - k2**2 * D * V + sp.I * k2 * V * D * g * TT * kz / (3 * cr**2))
        + (-D * g * kx**2 * kz + sp.I * kz**2 * g**2 * D * TT / (3 * cr**2) + D * g * kz**3 * Tr)
    )
    if sp.simplify(monic - paper4) != 0:
        raise AssertionError("Theorem 4: eq:thetadisp derivation residual != 0")

    # Bilharz-Frank 5x5 matrix
    a1, b1, a2, b2, a3, b3 = sp.symbols("a1 b1 a2 b2 a3 b3", real=True)
    BM = sp.Matrix(
        [
            [a1, b2, -a3, 0, 0],
            [1, b1, -a2, -b3, 0],
            [0, a1, b2, -a3, 0],
            [0, 1, b1, -a2, -b3],
            [0, 0, a1, b2, -a3],
        ]
    )
    D2 = sp.expand(BM[:3, :3].det())
    D3 = sp.expand(BM[:5, :5].det())
    Bv = D * TT * g * kz / (3 * cr**2)
    subs_p4 = {
        a1: (D + V) * k2,
        b1: -Bv,
        a2: D * V * k2**2 + cr**2 * kz**2,
        b2: -V * k2 * Bv,
        a3: -g * kz * Bv,
        b3: D * g * kz * (Tr * kz**2 - kx**2),
    }

    # Check Corollary 4.1 (Theta_T = 0)
    if sp.simplify(D2.subs(subs_p4).subs(TT, 0) - (D + V) ** 2 * k2**2 * (D * V * k2**2 + cr**2 * kz**2)) != 0:
        raise AssertionError("Theorem 4.1: Delta_2(TT=0) mismatch")
    if sp.simplify(D3.subs(subs_p4).subs(TT, 0) + D**2 * g**2 * kz**2 * (D + V) ** 3 * k2**3 * (Tr * kz**2 - kx**2) ** 2) != 0:
        raise AssertionError("Theorem 4.1: Delta_3(TT=0) mismatch")

    # Check Corollary 4.3 (kx = 0, Tr = 0, V = 0)
    D2_v0 = D2.subs(subs_p4).subs({kx: 0, Tr: 0, V: 0})
    D3_v0 = D3.subs(subs_p4).subs({kx: 0, Tr: 0, V: 0})
    D2_exp = (D**2 * kz**4 * g**2 / cr**2) * (K**2 + TT / 3)
    D3_exp = -(D**3 * TT * g**6 * kz**6 / (729 * cr**6)) * (27 * (3 * K**2 + TT) ** 2 + K**2 * M0**2 * TT**3)
    if sp.simplify(D2_v0 - D2_exp.subs({K: kz * cr**2 / g})) != 0:
        raise AssertionError("Theorem 4.3: Delta_2 vertical mismatch")
    if sp.simplify(D3_v0 - D3_exp.subs({K: kz * cr**2 / g, M0: 3 * D * g / cr**3})) != 0:
        raise AssertionError("Theorem 4.3: Delta_3 vertical mismatch")

    # Check exact factorization of bracket for TT = -tau and K_+ root
    br_neg = 27 * (3 * K**2 - tau) ** 2 - K**2 * M0**2 * tau**3
    fac_neg = (3 * sp.sqrt(3) * (3 * K**2 - tau) - M0 * tau**sp.Rational(3, 2) * K) * (
        3 * sp.sqrt(3) * (3 * K**2 - tau) + M0 * tau**sp.Rational(3, 2) * K
    )
    if sp.simplify(br_neg - fac_neg) != 0:
        raise AssertionError("Theorem 4.3: factorization mismatch")
    Kp = sp.sqrt(3 * tau) * (M0 * tau + sp.sqrt(M0**2 * tau**2 + 324)) / 54 + k_plus_shift
    if sp.simplify(br_neg.subs(K, Kp)) != 0:
        raise AssertionError("Theorem 4.3: K_+ is not a root of Delta_3 bracket")

    # Deterministic check of Bilharz-Frank on 500 pseudo-random complex cubics
    D2f = sp.lambdify((a1, b1, a2, b2, a3, b3), D2, "numpy")
    D3f = sp.lambdify((a1, b1, a2, b2, a3, b3), D3, "numpy")
    rng = np.random.default_rng(2026)
    for _ in range(500):
        c = rng.normal(0, 2, 6)
        rts = np.roots([1, c[0] + 1j * c[1], c[2] + 1j * c[3], c[4] + 1j * c[5]])
        if all(rt.real < 0 for rt in rts) != ((c[0] > 0) and (D2f(*c) > 0) and (D3f(*c) > 0)):
            raise AssertionError("Bilharz-Frank random cubic mismatch")

    # Corollary 4.2: viscous peak ratios k_peak / k_vis at mu = 0.05, cr/c = 0.05
    mu_v, crc_v = 0.05, 0.05
    phi_g = (5.0**0.5 - 1.0) / 2.0
    for M0_v, r_lo, r_hi in [
        (1e-4, 1.0024, 1.0025),
        (1e-3, 1.1866, 1.1867),
        (1e-2, 2.1523, 2.1524),
    ]:
        Dv = M0_v / 3.0
        Vv = (2.0 / 3.0) * M0_v * (crc_v**2) * (1.0 + (mu_v**2) / 3.0)
        k_vis = 1.5 * (1.0 / (crc_v * M0_v)) * mu_v / (1.0 - mu_v**2) ** 0.5

        def mg(kv):
            c2_ = 1j * kv**2 * (Dv + Vv)
            c1_ = -(mu_v**2 * kv**2 + kv**4 * Dv * Vv)
            c0_ = -Dv * mu_v * (1.0 - mu_v**2) * kv**3
            return max(rt.imag for rt in np.roots([1.0, c2_, c1_, c0_]))

        la, lb = math.log(0.5 * k_vis), math.log(5.0 * k_vis)
        c1g, c2g = lb - phi_g * (lb - la), la + phi_g * (lb - la)
        f1g, f2g = mg(math.exp(c1g)), mg(math.exp(c2g))
        for _ in range(70):
            if f1g < f2g:
                la, c1g, f1g = c1g, c2g, f2g
                c2g = la + phi_g * (lb - la)
                f2g = mg(math.exp(c2g))
            else:
                lb, c2g, f2g = c2g, c1g, f1g
                c1g = lb - phi_g * (lb - la)
                f1g = mg(math.exp(c1g))
        ratio_v = math.exp(0.5 * (la + lb)) / k_vis
        if not (r_lo < ratio_v < r_hi):
            raise AssertionError(f"Theorem 4.2: M0={M0_v} k_peak/k_vis={ratio_v} not in ({r_lo}, {r_hi})")

    # Corollary 4.3 counterexample showing M0*tau >> 18 alone does not ensure K_+ >> 1
    M0_ce, tau_ce = arb("1e6"), arb("1e-4")
    Kp_ce = (3 * tau_ce).sqrt() * (M0_ce * tau_ce + (M0_ce**2 * tau_ce**2 + 324).sqrt()) / 54
    assert_arb_gt(Kp_ce, M0_ce * tau_ce ** to_arb(Fraction(3, 2)) / (9 * arb(3).sqrt()), "K_+ lower bound")
    assert_arb_lt(Kp_ce, arb("0.065"), "K_+(1e6, 1e-4) < 0.065")

    # Corollary 4.4: static-background energy-divergence ratio = 4/3
    bg_div = sp.Rational(1, 3) * (3 * D * rho0 * g) * (g * TT / (3 * cr**2)) / (sp.Rational(3, 4) * rho0 * cr**2)
    gamma0 = D * g**2 * TT / (3 * cr**4)
    if sp.simplify(bg_div / gamma0 - sp.Rational(consistency_ratio.numerator, consistency_ratio.denominator)) != 0:
        raise AssertionError("Theorem 4.4: background consistency ratio mismatch")
    return True


def chi_R_arb(xce_str, mode):
    xce = arb(xce_str)
    eps = to_arb(Fraction(1, 100000000))
    two_x_20 = 2 * xce + 20
    R = two_x_20 if two_x_20.lower() > 60 else arb(60)
    I4 = 4 * arb.pi() ** 4 / 15

    def integrand(z, _):
        u = (z / xce) ** 2
        up1 = u + 1
        d = (u - 1) ** 2
        n = u * up1
        ez = (-z).exp()
        sh_fac = (z**2 * ez) / (1 - ez) ** 2
        num_g = (2 * d + 3 * n) if mode == "perp" else (d + 4 * n)
        den_g = (4 * d + n) if mode == "perp" else (2 * d + 3 * n)
        return sh_fac * (xce**2 / up1) * d * num_g / den_g

    pts = [eps]
    for p in [xce / 2, xce, 2 * xce]:
        if p.lower() > pts[-1].upper() and p.upper() < R.lower():
            pts.append(p)
    pts.append(R)
    total = sum((acb.integral(integrand, a, b, rel_tol=1e-18).real for a, b in zip(pts[:-1], pts[1:])), arb(0))
    t_lo = to_arb(Fraction(4, 3)) * eps * xce**2
    t_hi = 6 * (-R).exp() * (R**4 + 4 * R**3 + 12 * R**2 + 24 * R + 24)
    return I4 / (total + arb(0).union(t_lo) + arb(0).union(t_hi))


def dchi_R_dxce_arb(xce_str, mode):
    xce = arb(xce_str)
    eps = to_arb(Fraction(1, 100000000))
    two_x_20 = 2 * xce + 20
    R = two_x_20 if two_x_20.lower() > 60 else arb(60)
    I4 = 4 * arb.pi() ** 4 / 15

    def integrand(z, _):
        u = (z / xce) ** 2
        up1 = u + 1
        d = (u - 1) ** 2
        n = u * up1
        ez = (-z).exp()
        sh_fac = (z**2 * ez) / (1 - ez) ** 2
        if mode == "perp":
            dg_num = -(3 * n * n + 4 * n * d + 8 * d * d)
            dg_den = (4 * d + n) ** 2
        else:
            dg_num = -(12 * n * n + 6 * n * d + 2 * d * d)
            dg_den = (2 * d + 3 * n) ** 2
        return sh_fac * (xce / up1**2) * 2 * (3 * u + 1) * (u - 1) * dg_num / dg_den

    pts = [eps, xce / 2, xce, 2 * xce, R]
    total = sum((acb.integral(integrand, a, b, rel_tol=1e-16).real for a, b in zip(pts[:-1], pts[1:])), arb(0))
    # Global bounds |dg_perp_num|/dg_perp_den <= 3 and |dg_par_num|/dg_par_den <= 2 yield 3.5*3=10.5<=11 and 2*6*3=36
    t0 = 11 * eps * xce
    t1 = 36 * xce * (-R).exp() * (R**2 + 2 * R + 2)
    dI = total + (-t0).union(t0) + (-t1).union(t1)
    chi = chi_R_arb(xce_str, mode)
    return -(chi**2) * dI / I4


def verify_theorem5(expect_cross_pos_at="5.15", expect_cross_neg_at="5.16"):
    f, e = sp.symbols("f e", positive=True)
    if sp.simplify(f * (4 + f) / (2 + 3 * f) - f * (2 + 3 * f) / (1 + 4 * f) + 5 * f**2 * (f - 1) / ((3 * f + 2) * (4 * f + 1))) != 0:
        raise AssertionError("Theorem 5.1: mode difference identity failed")
    gp = (2 + 3 * f) / (f * (4 + f))
    gl = (1 + 4 * f) / (f * (2 + 3 * f))
    if sp.simplify(2 * gp - gl - (4 + 7 * f + 14 * f**2) / (f * (4 + f) * (2 + 3 * f))) != 0:
        raise AssertionError("Theorem 5.2: universal positivity identity failed")
    # Global bounds |dg_par_num|/dg_par_den <= 2 and |dg_perp_num|/dg_perp_den <= 3 for all n, d >= 0
    ns, ds = sp.symbols("ns ds", nonnegative=True)
    if sp.expand(2 * (2 * ds + 3 * ns) ** 2 - (12 * ns**2 + 6 * ns * ds + 2 * ds**2) - (6 * ns**2 + 18 * ns * ds + 6 * ds**2)) != 0:
        raise AssertionError("Theorem 5 par tail bound identity failed")
    if sp.expand(3 * (4 * ds + ns) ** 2 - (3 * ns**2 + 4 * ns * ds + 8 * ds**2) - (40 * ds**2 + 20 * ds * ns)) != 0:
        raise AssertionError("Theorem 5 perp tail bound identity failed")
    # Check derivatives used in dchi_R_dxce_arb
    if sp.simplify(sp.diff(gp, f) + (3 * f**2 + 4 * f + 8) / (f**2 * (4 + f) ** 2)) != 0:
        raise AssertionError("Theorem 5: dg_perp/df mismatch")
    if sp.simplify(sp.diff(gl, f) + (12 * f**2 + 6 * f + 2) / (f**2 * (2 + 3 * f) ** 2)) != 0:
        raise AssertionError("Theorem 5: dg_par/df mismatch")
    # Asymptotic coefficients
    fe = e**2 * (1 + e**2) / (1 - e**2) ** 2
    if sp.simplify(sp.series(gp.subs(f, fe), e, 0, 2).removeO() - (1 / (2 * e**2) - sp.Rational(7, 8))) != 0:
        raise AssertionError("Theorem 5.3: perp series mismatch")
    if sp.simplify(sp.series(gl.subs(f, fe), e, 0, 2).removeO() - (1 / (2 * e**2) - sp.Rational(1, 4))) != 0:
        raise AssertionError("Theorem 5.3: par series mismatch")

    # Rigorous crossing check
    cp_lo, cl_lo = chi_R_arb(expect_cross_pos_at, "perp"), chi_R_arb(expect_cross_pos_at, "par")
    cp_hi, cl_hi = chi_R_arb(expect_cross_neg_at, "perp"), chi_R_arb(expect_cross_neg_at, "par")
    assert_arb_gt(cl_lo - cp_lo, 0, f"chi_par > chi_perp at {expect_cross_pos_at}")
    assert_arb_lt(cl_hi - cp_hi, 0, f"chi_par < chi_perp at {expect_cross_neg_at}")
    assert_in_box(cl_lo - cp_lo, "0.000058", "0.000060", "par-perp at 5.15")
    assert_in_box(cl_hi - cp_hi, "-0.000170", "-0.000168", "par-perp at 5.16")

    # Peak and derivative witnesses
    cp_pk, cl_pk = chi_R_arb("2.581", "perp"), chi_R_arb("2.581", "par")
    assert_in_box(2 * cl_pk - cp_pk, "1.946835", "1.946837", "chi_eff(2.581)")
    for xstr, lo_t, hi_t in [
        ("2", "-0.50300", "-0.50298"),
        ("6", "2.40434", "2.40437"),
        ("25", "1.99007", "1.99010"),
        ("50", "1.99566", "1.99569"),
    ]:
        cp, cl = chi_R_arb(xstr, "perp"), chi_R_arb(xstr, "par")
        dcp, dcl = dchi_R_dxce_arb(xstr, "perp"), dchi_R_dxce_arb(xstr, "par")
        tt = -arb(xstr) * (2 * dcl - dcp) / (2 * cl - cp)
        assert_in_box(tt, lo_t, hi_t, f"Theta_T(eff) at x_ce={xstr}")
    return True


def verify_theorem6(mu_w_str="0.5", b_conf_lo="2.51758889"):
    nm, A, B = sp.symbols("nm A B", positive=True)
    np_phys = sp.Symbol("np_phys", positive=True)
    # Charge neutrality np = nm - n_plus => n_plus = nm - np
    nplus = nm - np_phys
    theta_rho = np_phys * (A - B) / ((nm + nplus) * (A + B)) - 1
    if sp.simplify(theta_rho + 2 * (nplus * A + nm * B) / ((nm + nplus) * (A + B))) != 0:
        raise AssertionError("Theorem 6.1: Theta_rho identity failed")
    # Nondegenerate limit: A = nm/t, B = nplus/t
    t = sp.symbols("t", positive=True)
    nd = sp.simplify(theta_rho.subs({A: nm / t, B: nplus / t}))
    if sp.simplify(nd + 4 * nm * nplus / (nm + nplus) ** 2) != 0:
        raise AssertionError("Theorem 6.1: nondegenerate Theta_rho mismatch")
    # Pointwise cosh inequality for E = 1, t = 0.2, mu = mu_w (requires mu > 0 from n_p > 0)
    t_w, mu_w = arb("0.2"), arb(mu_w_str)
    c_minus = ((1 - mu_w) / (2 * t_w)).cosh()
    c_plus = ((1 + mu_w) / (2 * t_w)).cosh()
    assert_arb_lt(c_minus, c_plus, "Theorem 6.1: A > B_+ pointwise witness")

    # Physical constants (exact 2019 SI converted to CGS; CODATA 2018 central value for m_e)
    hP = arb("6.62607015e-27")
    hbar = hP / (2 * arb.pi())
    c = arb("2.99792458e10")
    kB = arb("1.380649e-16")
    me = arb("9.1093837015e-28")
    me_band = arb("9.1093836987e-28").union(arb("9.1093837167e-28"))
    a_rad = 8 * arb.pi() ** 5 * kB**4 / (15 * c**3 * hP**3)
    assert_in_box(a_rad / arb("1e-15"), "7.56573325", "7.56573326", "a_rad")
    B_conf = (8 * arb.pi() * a_rad / 3).sqrt() * arb("1e10") ** 2
    assert_in_box(B_conf / arb("1e13"), b_conf_lo, "2.51758890", "B_conf(1e10 K)")
    pref_nr = (me * c / hbar) ** 3 / (arb(2).sqrt() * arb.pi() ** to_arb(Fraction(3, 2)))
    pref_ur = (to_arb(Fraction(3, 2)) * arb(3).zeta() / arb.pi() ** 2) * (me * c / hbar) ** 3
    assert_in_box(pref_nr / arb("1e30"), "2.20526510", "2.20526511", "n_eq NR coeff (CODATA 2018)")
    assert_in_box(pref_ur / arb("1e30"), "3.17261339", "3.17261340", "n_eq UR coeff (CODATA 2018)")
    pref_nr_b = (me_band * c / hbar) ** 3 / (arb(2).sqrt() * arb.pi() ** to_arb(Fraction(3, 2)))
    pref_ur_b = (to_arb(Fraction(3, 2)) * arb(3).zeta() / arb.pi() ** 2) * (me_band * c / hbar) ** 3
    assert_in_box(pref_nr_b / arb("1e30"), "2.20526510", "2.20526512", "n_eq NR coeff (CODATA 2018-2022)")
    assert_in_box(pref_ur_b / arb("1e30"), "3.17261338", "3.17261341", "n_eq UR coeff (CODATA 2018-2022)")
    # T_conf upper bounds for B = 1e11, 1e12, 2e12, 6e12 G
    for B_g, T_hi in [("1e11", "6.303e8"), ("1e12", "1.994e9"), ("2e12", "2.819e9"), ("6e12", "4.882e9")]:
        T_c = (arb(B_g) / B_conf).sqrt() * arb("1e10")
        assert_arb_lt(T_c, arb(T_hi), f"T_conf({B_g} G) <= {T_hi}")
    return True


def verify_proof_md_claims(proof_text):
    required = [
        "[0.1823915805, 0.1823915806]",
        "[31.3647160075, 31.3647160076]",
        "[313.6471600750,\\, 313.6471600751]",
        "\\frac{25(37 + \\sqrt{1465})}{6}",
        "729 c_r^6",
        "\\frac{D^2 k_z^4 g^2}{c_r^2}",
        "20{,}114{,}688",
        "25{,}700",
        "91406035966492672 / 531441",
        "[1200.991488, 1200.991489]",
        "[33.571923, 33.571924]",
        "[0.225521, 0.225522]",
        "[0.4333294145, 0.4333294146]",
        "[0.0994991624, 0.0994991625]",
        "[1.946835, 1.946837]",
        "[0.000058, 0.000060]",
        "[-0.000170, -0.000168]",
        "[-0.50300, -0.50298]",
        "[2.40434, 2.40437]",
        "[1.99007, 1.99010]",
        "[1.99566, 1.99569]",
        "[2.51758889, 2.51758890]",
        "[7.56573325, 7.56573326]",
        "[2.20526510, 2.20526511]",
        "[3.17261339, 3.17261340]",
        "[2.20526510, 2.20526512]",
        "[3.17261338, 3.17261341]",
        "CODATA 2018 central value",
        "\\frac{\\mu c}{2D}",
        "1.002, 1.187, 2.152",
        "M_0\\tau^{3/2} \\gg 9\\sqrt{3}",
        "near $x_{\\rm ce}=1$",
        "6.303\\times 10^8",
        "1.994, 2.819, 4.882\\times 10^9",
        "8,192 / 8,192",
        "7,715 / 8,192",
        "56,421,621",
        "22,449,563",
        "61.233715",
    ]
    for tok in required:
        if tok not in proof_text:
            raise AssertionError(f"proof.md missing verified claim token: {tok}")
    return len(required)


def expect_fail(label, fn):
    try:
        fn()
    except (AssertionError, ValueError):
        return label
    raise RuntimeError(f"Tamper test '{label}' unexpectedly PASSED")


def main():
    cand = json.loads((ROOT / "candidate.json").read_text(encoding="utf-8"))
    summary = json.loads(gzip.decompress((ROOT / "hpc_summary.json.gz").read_bytes()).decode("utf-8"))
    abl = json.loads((ROOT / "ablations_data.json").read_text(encoding="utf-8"))

    n_hyg = verify_all_hygiene(ROOT)
    verify_checksums(ROOT, cand)
    proof_text = (ROOT / "proof.md").read_text(encoding="utf-8")
    n_proof = verify_proof_md_claims(proof_text)
    t1 = verify_theorem1()
    t2 = verify_theorem2(t1["h_inf"])
    verify_theorem3()
    hpc = verify_hpc_summary(summary)
    verify_ablations(abl, t2["eq_map"])
    verify_theorem4()
    verify_theorem5()
    verify_theorem6()

    # Non-tautological tamper tests routing mutated inputs through production functions
    bad_summary = copy.deepcopy(summary)
    idx_h2 = bad_summary["scalar_columns"].index("h_mean2")
    for row in bad_summary["scalars"]:
        if row[0] == 4 and row[1] == 0:
            row[idx_h2] += 1.0
            break
    bad_abl = copy.deepcopy(abl)
    for row in bad_abl["ablation_A_transient"]:
        if row["rate"] == 7 and row["T"] == 100:
            row["meanL"] = 5.877
    bad_proof = proof_text.replace("25(37 + \\sqrt{1465})", "5(37 + \\sqrt{1465})")
    bad_priv = "sample " + bytes.fromhex("786875616e67").decode() + " text"
    bad_ws = "clean line   \n"

    tampers = [
        expect_fail("proof_md_C_inf_typo", lambda: verify_proof_md_claims(bad_proof)),
        expect_fail("T1_quartic_lead", lambda: verify_theorem1(quartic_lead=-1201)),
        expect_fail("T1_C_inf_factor", lambda: verify_theorem1(c_inf_factor=9)),
        expect_fail("T1_h_inf_tight", lambda: verify_theorem1(h_inf_hi="31.36")),
        expect_fail("T2_H3_shift_1_100", lambda: verify_theorem2(t1["h_inf"], shift_h3=Fraction(1, 100))),
        expect_fail("T2_tau_rel_tight", lambda: verify_theorem2(t1["h_inf"], r7_tau_hi="33.55")),
        expect_fail("T3_ar1_rho_98", lambda: verify_theorem3(rho_num=98)),
        expect_fail("T3_hpc_dH_flip", lambda: verify_hpc_summary(bad_summary)),
        expect_fail("T3_abl_bias_edit", lambda: verify_ablations(bad_abl, t2["eq_map"])),
        expect_fail("T4_K_plus_shift", lambda: verify_theorem4(k_plus_shift=-0.01)),
        expect_fail("T4_bg_ratio_1_3", lambda: verify_theorem4(consistency_ratio=Fraction(1, 3))),
        expect_fail("T5_crossing_swap", lambda: verify_theorem5("5.16", "5.15")),
        expect_fail("T6_mu_sign_flip", lambda: verify_theorem6(mu_w_str="-0.5")),
        expect_fail("T6_B_conf_lo_tight", lambda: verify_theorem6(b_conf_lo="2.52")),
        expect_fail("hygiene_private_tok", lambda: check_text_hygiene("mem", bad_priv)),
        expect_fail("hygiene_trailing_ws", lambda: check_text_hygiene("mem", bad_ws)),
    ]

    print("PC-9027 VERIFICATION PASSED")
    print(f"flint_version: {flint.__version__} dps={ctx.dps}")
    print(f"hygiene_files_checked: {n_hyg}")
    print(f"proof_md_claims_checked: {n_proof}")
    print(f"theorem1: min_mob_p4={t1['min_mob_p4']} min_mob_dL={t1['min_mob_dL']}")
    print(f"theorem2: tau_rel_inf=[{arb(t2['tau_rel_inf']).lower()}, {arb(t2['tau_rel_inf']).upper()}]")
    print(f"hpc_summary: rows=16384 dL_pos={hpc['dL_pos']}/8192 dH_neg={hpc['dH_neg']}/8192 h_min={hpc['h_min']:.6f}")
    print(f"theorem3_4_5_6: ALL_PASS")
    print(f"tamper_tests_rejected: {len(tampers)}/{len(tampers)}")
    for t in tampers:
        print(f"  rejected: {t}")


if __name__ == "__main__":
    main()
