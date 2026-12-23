"""Standalone deterministic verifier for PC-6156 (PC-006156) partial result."""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import math
import pathlib
import re
import sys
import tempfile

import flint
import numpy as np
import scipy.special as ssp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"

# Published ARCB22 (arXiv:2204.01030v2) Supp. Tables III & IV (8-decimal rounded)
ARCB22_R_EX = {
    182: -0.18156344,
    280: -0.19296926,
    408: -0.20292569,
    570: -0.21176023,
    770: -0.21970057,
    1012: -0.22691143,
    1300: -0.23351580,
    1638: -0.23960797,
    2030: -0.24526180,
}
ARCB22_R_LDA = {
    182: 0.05394465,
    280: 0.05682234,
    408: 0.05934382,
    570: 0.06158899,
    770: 0.06361357,
    1012: 0.06545792,
    1300: 0.06715218,
    1638: 0.06871947,
    2030: 0.07017791,
}

# Irreversible SHA-256 prefixes (first 16 hex chars) of lowercased private/scheduler tokens
FORBIDDEN_TOKEN_HASHES = {
    "8c539ae423530aad",
    "b38a2e299618bbe5",
    "2c39f415bd606dce",
    "a4085f1c07d01a99",
    "57a4674dc1e77229",
    "7d8f4efd71c08133",
    "2ca9126fd53aff23",
    "d185a63d4ca9a1d4",
    "32119eab4ae12e0d",
    "b92abc18874ffa7b",
}
TOKEN_RE = re.compile(r"[a-zA-Z0-9_]+")
STRUCT_PRIV_RE = re.compile(
    r"/(?:pscr" + r"atch|glo" + r"bal|ho" + r"me)/|"
    r"\bnid\d+|\blogin\d+|@[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}|"
    r"(?<![0-9.])63\d{6}|"
    r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}",
    re.I,
)
DRAFT_RE = re.compile(
    r"\b(?:TO" + r"DO|FIX" + r"ME|TB" + r"D|XX" + r"X)\b|<COMMIT_" + r"SHA>|<TRACE_" + r"ROWS>"
)


def find_privacy_hits(txt: str) -> list[str]:
    hits = [m.group(0) for m in STRUCT_PRIV_RE.finditer(txt)]
    for tok in TOKEN_RE.findall(txt):
        if hashlib.sha256(tok.lower().encode("utf-8")).hexdigest()[:16] in FORBIDDEN_TOKEN_HASHES:
            hits.append(f"<redacted:{len(tok)}>")
    return hits


def shell_end(n: int) -> int:
    return n * (n + 1) * (2 * n + 1) // 3


def shell_start(n: int) -> int:
    return shell_end(n - 1)


def arb_interval_str(x: flint.arb, digits: int = 10) -> str:
    """Return a strictly outward-rounded decimal enclosure [lo, hi] certified by arb."""
    scale = flint.arb(10) ** digits
    xs = x * scale
    lo_int = int(xs.lower().floor().unique_fmpz()) if xs.lower().floor().is_integer() else math.floor(float(xs.lower()))
    hi_int = int(xs.upper().ceil().unique_fmpz()) if xs.upper().ceil().is_integer() else math.ceil(float(xs.upper()))
    while not (flint.arb(lo_int) / scale <= x):
        lo_int -= 1
    while not (x <= flint.arb(hi_int) / scale):
        hi_int += 1
    def fmt(k: int) -> str:
        sign = "-" if k < 0 else ""
        ak = abs(k)
        return f"{sign}{ak // (10**digits)}.{ak % (10**digits):0{digits}d}"
    return f"[{fmt(lo_int)}, {fmt(hi_int)}]"


def check_bump_moments() -> dict[str, flint.arb]:
    flint.ctx.dps = 80
    eps = flint.arb(1) / 300
    mid = flint.acb("1.5")

    def moment(alpha: flint.arb, logpow: int = 0) -> flint.arb:
        a_fl = flint.acb(alpha)

        def f(t, _):
            val = (-1 / ((t - 1) * (2 - t))).exp() * (t**a_fl)
            if logpow:
                val *= t.log() ** logpow
            return val

        val = (
            flint.acb.integral(f, 1 + eps, mid, rel_tol=1e-70, abs_tol=1e-75)
            + flint.acb.integral(f, mid, 2 - eps, rel_tol=1e-70, abs_tol=1e-75)
        ).real
        # Rigorous uniform bound on (1, 1+eps] union [2-eps, 2)
        wmax = (-1 / (eps * (1 - eps))).exp()
        tmax = flint.arb(2) ** max(alpha, flint.arb(0))
        lmax = (flint.arb(2).log()) ** logpow if logpow else flint.arb(1)
        tail = 2 * eps * wmax * tmax * lmax
        return val + flint.arb(0, tail.upper())

    I0 = moment(flint.arb(0))
    I1 = moment(flint.arb(1))
    I43 = moment(flint.arb(4) / 3)
    I53 = moment(flint.arb(5) / 3)
    J1 = moment(flint.arb(1), 1)
    assert (I1 / I0).contains(flint.arb(3) / 2), "Symmetry I1/I0 = 3/2 failed"
    return {"I0": I0, "I1": I1, "I43": I43, "I53": I53, "J1": J1}


def runge_lenz_z1_residuals(zr_sign: int = 1) -> tuple[sp.Expr, sp.Expr]:
    r1, r2, s, N, U, V = sp.symbols("r1 r2 s N U V", positive=True)
    gu, gpu, gv, gpv = sp.symbols("gu gpu gv gpv")
    Du = lambda e: sp.diff(e, U) + sp.diff(e, gu) * gpu + sp.diff(e, gpu) * (sp.Rational(1, 4) - N / U) * gu
    Dv = lambda e: sp.diff(e, V) + sp.diff(e, gv) * gpv + sp.diff(e, gpv) * (sp.Rational(1, 4) - N / V) * gv
    G = (gu * gpv - gpu * gv) / (U - V)
    Gu, Gv = Du(G), Dv(G)
    Guu, Gvv, Guv = Du(Gu), Dv(Gv), Dv(Gu)
    Gr1 = (Gu + Gv) / N
    Gr2 = Gr1
    Gs = (Gu - Gv) / N
    Gr1r1 = (Guu + 2 * Guv + Gvv) / N**2
    Gr2r2 = Gr1r1
    Gss = (Guu - 2 * Guv + Gvv) / N**2
    Gr1s = (Guu - Gvv) / N**2
    Gr2s = Gr1s
    r2_sub = N * (U + V) / 2 - r1
    s_sub = N * (U - V) / 2
    p1 = (r1**2 + s**2 - r2**2) / 2
    p2 = (r2**2 + s**2 - r1**2) / 2
    # A_z = z Delta - (r.grad) d_z - d_z + zr_sign * (z/r); with Delta G = G/N^2 - 2G/r,
    # Delta G + zr_sign * G/r = G/N^2 + (zr_sign - 2) * G/r
    A1_z1 = (G / N**2 + (zr_sign - 2) * G / r1) - (r1 * Gr1r1 + p1 / s * Gr1s + Gr1) / r1 - (r1 * Gr1s + p1 / s * Gss + Gs) / s - Gs / s + Gs * p1 / s**3
    A1_z2 = (r1 * Gr1s + p1 / s * Gss + Gs) / s - Gs * p1 / s**3
    A2_z2 = (G / N**2 + (zr_sign - 2) * G / r2) - (r2 * Gr2r2 + p2 / s * Gr2s + Gr2) / r2 - (r2 * Gr2s + p2 / s * Gss + Gs) / s - Gs / s + Gs * p2 / s**3
    A2_z1 = (r2 * Gr2s + p2 / s * Gss + Gs) / s - Gs * p2 / s**3
    return (
        sp.simplify((A1_z1 - A2_z1).subs({r2: r2_sub, s: s_sub})),
        sp.simplify((A1_z2 - A2_z2).subs({r2: r2_sub, s: s_sub})),
    )


def compute_c2_exact_sympy(n: int) -> sp.Rational:
    u, v = sp.symbols("u v", positive=True)
    g = lambda z, nn=n: z * sp.exp(-z / 2) * sp.assoc_laguerre(nn - 1, 1, z)
    norm2 = sp.integrate(g(u) ** 2, (u, 0, sp.oo))
    assert norm2 == 2 * n**2
    W = sp.simplify(g(u) * sp.diff(g(v), v) - sp.diff(g(u), u) * g(v))
    ig = sp.simplify((u**2 + 4 * u * v + v**2) * W**2 / (u - v))
    return sp.simplify(-sp.integrate(sp.integrate(ig, (v, 0, u)), (u, 0, sp.oo)) / (12 * n**5))


def verify_c2_exact_values(expected: dict[int, sp.Rational]) -> dict[str, str]:
    out = {}
    for n, exp_val in expected.items():
        got = compute_c2_exact_sympy(n)
        assert got == exp_val, f"c2({n}) = {got} != {exp_val}"
        out[f"N={n}"] = str(got)
    return out


def verify_arcb22_ratio(factor: sp.Rational, b_gea: sp.Expr, b_o_gea: sp.Expr) -> None:
    assert sp.simplify(factor * b_gea - 1 / (4 * sp.pi**2)) == 0
    assert sp.simplify(factor * b_o_gea - 1 / (3 * sp.pi**2)) == 0


def check_sympy_theorems() -> dict[str, str]:
    # Theorem 1: exact second-order extraction annihilator
    M, A, B, C, I43, I1, J1 = sp.symbols("M A B C I43 I1 J1", positive=True)
    gt = lambda m: A * (I43 / I1) * m ** sp.Rational(1, 3) + B * (sp.log(m) + J1 / I1) + C
    ann = sp.simplify(gt(4 * M) - (1 + 2 ** sp.Rational(1, 3)) * gt(2 * M) + 2 ** sp.Rational(1, 3) * gt(M))
    assert sp.simplify(ann - B * (1 - 2 ** sp.Rational(1, 3)) * sp.log(2)) == 0

    # Theorem 2: exact PDE and Laplace-Runge-Lenz invariance of K_N
    r1, r2, s, N, U, V = sp.symbols("r1 r2 s N U V", positive=True)
    gu, gpu, gv, gpv = sp.symbols("gu gpu gv gpv")
    Du = lambda e: sp.diff(e, U) + sp.diff(e, gu) * gpu + sp.diff(e, gpu) * (sp.Rational(1, 4) - N / U) * gu
    Dv = lambda e: sp.diff(e, V) + sp.diff(e, gv) * gpv + sp.diff(e, gpv) * (sp.Rational(1, 4) - N / V) * gv
    G = (gu * gpv - gpu * gv) / (U - V)
    Gu, Gv = Du(G), Dv(G)
    Guu, Gvv, Guv = Du(Gu), Dv(Gv), Dv(Gu)
    Gr1 = (Gu + Gv) / N
    Gs = (Gu - Gv) / N
    Gr1r1 = (Guu + 2 * Guv + Gvv) / N**2
    Gss = (Guu - 2 * Guv + Gvv) / N**2
    Gr1s = (Guu - Gvv) / N**2
    r2_sub = N * (U + V) / 2 - r1
    s_sub = N * (U - V) / 2
    lap = Gr1r1 + 2 / r1 * Gr1 + Gss + 2 / s_sub * Gs + (r1**2 + s_sub**2 - r2_sub**2) / (r1 * s_sub) * Gr1s
    assert sp.simplify(-sp.Rational(1, 2) * lap - G / r1 + G / (2 * N**2)) == 0

    rl_z1, rl_z2 = runge_lenz_z1_residuals(zr_sign=1)
    assert rl_z1 == 0 and rl_z2 == 0

    # Theorem 2: exact 2D Laguerre-Wronskian integrals for N=1,2,3
    exact_c2 = verify_c2_exact_values({1: sp.Rational(-5, 8), 2: sp.Rational(-125, 128), 3: sp.Rational(-305, 256)})

    # Theorem 3: exact closed-form WKB constant C_vv = C_diag + C_out
    x = sp.symbols("x", positive=True)
    c_diag = sp.simplify(
        -(16 / sp.pi**2) * (sp.Rational(1, 3) * (sp.EulerGamma + 2 * sp.log(2)) + sp.integrate(x**2 * sp.log(1 - x), (x, 0, 1)))
    )
    assert sp.simplify(c_diag - 8 * (11 - 6 * sp.EulerGamma - 12 * sp.log(2)) / (9 * sp.pi**2)) == 0

    w, uu = sp.symbols("w uu", positive=True)
    ig_rat = (
        (uu - 1)
        * (w**2 * uu**4 - 4 * w**2 * uu**3 - 4 * w**2 * uu**2 - 4 * w**2 * uu + w**2 + 6 * w * uu**2 + 6 * w + 6)
        / ((w + 1) ** 3 * (uu + 1) * (w * uu**2 + 1) ** 3)
    )
    assert sp.simplify(sp.residue(ig_rat, w, -1) + sp.residue(ig_rat, w, -1 / uu**2)) == 0
    inner_w = sp.Integer(0)
    for a in (sp.Integer(1), 1 / uu**2):
        gg = sp.simplify((w + a) ** 3 * ig_rat)
        c0 = gg.subs(w, -a)
        c1 = sp.diff(gg, w).subs(w, -a)
        c2 = sp.diff(gg, w, 2).subs(w, -a) / 2
        inner_w += sp.simplify(c0 / (2 * a**2) + c1 / a - c2 * sp.log(a))
    inner_w = sp.simplify(inner_w)
    i_out = sp.simplify(sp.integrate(inner_w, (uu, 1, sp.oo)))
    assert sp.simplify(i_out - (4 * sp.log(2) - sp.Rational(5, 6))) == 0
    c_vv = sp.simplify(c_diag - sp.Rational(8, 3) * i_out / sp.pi**2)
    assert sp.simplify(c_vv - 4 * (9 - 4 * sp.EulerGamma - 16 * sp.log(2)) / (3 * sp.pi**2)) == 0

    # Theorem 4: exact Bohr TF normalization, LDA concavity bump, and N^-1 ln N coefficient
    Z, r, xx, ff, tau = sp.symbols("Z r xx ff tau", positive=True)
    ax = sp.Rational(3, 4) * (3 / sp.pi) ** sp.Rational(1, 3)
    n_c = (2 / r - 1 / N**2) ** sp.Rational(3, 2) / (3 * sp.pi**2)
    n_v = (2 / r - 1 / N**2) ** sp.Rational(1, 2) / (sp.pi**2 * N**3)
    assert sp.simplify(sp.integrate(4 * sp.pi * r**2 * n_v, (r, 0, 2 * N**2)) - 2 * N**2) == 0
    bump_density = sp.simplify(sp.Rational(2, 9) * ax * 4 * sp.pi * r**2 * n_c ** (-sp.Rational(2, 3)) * n_v**2)
    assert sp.simplify(sp.integrate(bump_density, (r, 0, 2 * N**2)) - 16 / (3 * sp.pi**2)) == 0
    # Verify exact cubic Taylor term -(32/(3 pi^2)) f(1-f)(1+f) x^3 / (N (1-x)) for x in (0, 1)
    phi_ser = sp.series((1 - ff) + ff * (1 + tau) ** sp.Rational(4, 3) - (1 + ff * tau) ** sp.Rational(4, 3), tau, 0, 4).removeO()
    c3_tau = sp.simplify(phi_ser.coeff(tau, 3))
    assert sp.simplify(c3_tau + sp.Rational(4, 81) * ff * (1 - ff) * (1 + ff)) == 0
    pref_x = 8 * N**2 * (1 - xx) ** 2 / sp.pi**2
    t3_x = sp.simplify(pref_x * c3_tau * (3 * xx / (N * (1 - xx))) ** 3)
    assert sp.simplify(t3_x + 32 * ff * (1 - ff) * (1 + ff) * xx**3 / (3 * sp.pi**2 * N * (1 - xx))) == 0

    # Theorem 5: exact Hydrogen 1s, GEA2 core, IBP invariance, HL95 core, Bohr TF leading
    nH = sp.exp(-2 * r) / sp.pi
    ex_lda_H = sp.simplify(-ax * sp.integrate(4 * sp.pi * r**2 * nH ** sp.Rational(4, 3), (r, 0, sp.oo)))
    assert sp.simplify(ex_lda_H + sp.Rational(81, 256) * (3 / sp.pi**2) ** sp.Rational(1, 3)) == 0

    nTF = (2 * Z / r) ** sp.Rational(3, 2) / (3 * sp.pi**2)
    kF = (3 * sp.pi**2 * nTF) ** sp.Rational(1, 3)
    dn = sp.diff(nTF, r)
    s2 = sp.simplify(dn**2 / (4 * kF**2 * nTF**2))
    q = sp.simplify((sp.diff(r**2 * dn, r) / r**2) / (4 * kF**2 * nTF))
    assert sp.simplify(s2 - 9 / (32 * Z * r)) == 0
    assert sp.simplify(q / s2 - sp.Rational(1, 3)) == 0
    b_gea = sp.simplify(-4 * sp.pi * r**2 * (-sp.Rational(10, 81) * ax * nTF ** sp.Rational(4, 3) * s2) / (Z / r) * sp.Rational(2, 3))
    assert sp.simplify(b_gea - 5 / (54 * sp.pi**2)) == 0
    b_gea_sham = sp.simplify(b_gea * sp.Rational(7, 10))
    assert sp.simplify(b_gea_sham - 7 / (108 * sp.pi**2)) == 0
    b_o_gea = sp.simplify(b_gea * sp.Rational(4, 3))
    assert sp.simplify(b_o_gea - 10 / (81 * sp.pi**2)) == 0
    verify_arcb22_ratio(sp.Rational(27, 10), b_gea, b_o_gea)

    b_lda_in = sp.simplify(-4 * sp.pi * r**2 * (-ax * sp.Rational(4, 3) * nTF ** sp.Rational(4, 3) * (-1 / (64 * Z * r))) / (Z / r) * sp.Rational(2, 3))
    assert sp.simplify(b_lda_in + 1 / (18 * sp.pi**2)) == 0
    assert sp.simplify(b_lda_in * sp.Rational(4, 3) + 2 / (27 * sp.pi**2)) == 0

    # Bohr TF leading constant Abar_o = 4 * 18^(1/3) / (3 pi^2)
    t = sp.symbols("t", positive=True)
    abar = sp.simplify(
        ax * 4 * sp.pi * (sp.sqrt(8) / (3 * sp.pi**2)) ** sp.Rational(4, 3) * sp.Integer(18) ** sp.Rational(1, 3) * sp.integrate(t**2 * ((1 - t) / t) ** 2, (t, 0, 1))
    )
    assert sp.simplify(abar - 4 * sp.Integer(18) ** sp.Rational(1, 3) / (3 * sp.pi**2)) == 0

    return exact_c2


def verify_manifest_and_load(data_dir: pathlib.Path) -> tuple[dict, dict[int, dict[int, dict]]]:
    manifest = json.loads((data_dir / "manifest.json").read_text(encoding="utf-8"))
    if manifest["total_shards"] != 8 or len(manifest["shards"]) != 8:
        raise ValueError("Expected exactly 8 shards in manifest")
    rows_by_s: dict[int, dict[int, dict]] = {1024: {}, 4096: {}}
    raw_sum = gz_sum = row_sum = 0
    for entry in manifest["shards"]:
        gz_path = data_dir.parent / entry["file"]
        gz_bytes = gz_path.read_bytes()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"gz_bytes mismatch for {entry['file']}")
        if hashlib.sha256(gz_bytes).hexdigest() != entry["gz_sha256"]:
            raise ValueError(f"gz_sha256 mismatch for {entry['file']}")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"]:
            raise ValueError(f"raw_bytes mismatch for {entry['file']}")
        if hashlib.sha256(raw_bytes).hexdigest() != entry["raw_sha256"]:
            raise ValueError(f"raw_sha256 mismatch for {entry['file']}")
        d = json.loads(raw_bytes.decode("utf-8"))
        if d["pc"] != 6156 or d["task"] != entry["task"] or d["target"] != entry["target"]:
            raise ValueError(f"Header mismatch in {entry['file']}")
        samples = d["samples"]
        if len(samples) != entry["n_samples"] or len(samples) != entry["target"]:
            raise ValueError(f"Sample count mismatch in {entry['file']}")
        M = entry["M"]
        s = entry["s"]
        Zs = sorted(r["Z"] for r in samples.values())
        if Zs != list(range(M + 1, 2 * M)):
            raise ValueError(f"Incomplete Z range in {entry['file']}")
        for r in samples.values():
            if not (math.isfinite(r["ex"]) and math.isfinite(r["lda"]) and math.isfinite(r["weight"]) and math.isfinite(r["remainder_over_Z"])):
                raise ValueError(f"Non-finite entry at Z={r['Z']}, s={s}")
            if r["M"] != M or r["s"] != s:
                raise ValueError(f"M/s mismatch at Z={r['Z']}")
            a = r["Z"] / M
            w_exp = math.exp(-1.0 / ((a - 1.0) * (2.0 - a)))
            if abs(r["weight"] - w_exp) > 1e-14:
                raise ValueError(f"Weight mismatch at Z={r['Z']}")
            rem_exp = (r["ex"] - r["lda"]) / r["Z"]
            if abs(r["remainder_over_Z"] - rem_exp) > 1e-14:
                raise ValueError(f"remainder_over_Z mismatch at Z={r['Z']}")
            rows_by_s[s][r["Z"]] = r
        raw_sum += len(raw_bytes)
        gz_sum += len(gz_bytes)
        row_sum += len(samples)
    if raw_sum != manifest["total_raw_bytes"] or gz_sum != manifest["total_gz_bytes"] or row_sum != manifest["total_samples"]:
        raise ValueError("Manifest totals mismatch")
    return manifest, rows_by_s


def verify_rho_N_formula(n_max: int = 4) -> float:
    def R_nl(n: int, l: int, r: float) -> float:
        z = 2.0 * r / n
        return (
            2.0
            / (n * n)
            * math.exp(0.5 * (ssp.gammaln(n - l) - ssp.gammaln(n + l + 1)))
            * math.exp(-0.5 * z)
            * (z**l)
            * ssp.eval_genlaguerre(n - l - 1, 2 * l + 1, z)
        )

    max_rel = 0.0
    pts = [(0.7, 1.9, 0.25), (0.4, 2.8, -0.55), (2.2, 2.2, 0.85)]
    for n in range(1, n_max + 1):
        g = lambda z, nn=n: z * math.exp(-0.5 * z) * ssp.eval_genlaguerre(nn - 1, 1, z)
        gp = lambda z, nn=n: math.exp(-0.5 * z) * (
            (1.0 - 0.5 * z) * ssp.eval_genlaguerre(nn - 1, 1, z)
            - (z * ssp.eval_genlaguerre(nn - 2, 2, z) if nn >= 2 else 0.0)
        )
        for r1, r2, ct in pts:
            sv = math.sqrt(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * ct)
            u, v = (r1 + r2 + sv) / n, (r1 + r2 - sv) / n
            rho_w = (g(u) * gp(v) - gp(u) * g(v)) / (math.pi * (n**5) * (u - v))
            rho_o = sum((2 * l + 1) / (4.0 * math.pi) * ssp.eval_legendre(l, ct) * R_nl(n, l, r1) * R_nl(n, l, r2) for l in range(n))
            rel = abs(rho_w - rho_o) / max(abs(rho_o), 1e-15)
            max_rel = max(max_rel, rel)
    assert max_rel < 1e-12, f"rho_N mismatch: {max_rel}"
    return max_rel


def verify_lda_peano_bound() -> float:
    max_viol = 0.0
    rng = np.random.default_rng(6156)
    for _ in range(200):
        a = float(10.0 ** rng.uniform(-3, 2))
        b = float(10.0 ** rng.uniform(-3, 2))
        f = float(rng.uniform(0.01, 0.99))
        val = (1 - f) * a ** (4 / 3) + f * (a + b) ** (4 / 3) - (a + f * b) ** (4 / 3)
        lo = (2 / 9) * f * (1 - f) * b * b / (a + b) ** (2 / 3)
        hi = min((2 / 9) * f * (1 - f) * b * b / a ** (2 / 3), (f - f ** (4 / 3)) * b ** (4 / 3))
        max_viol = max(max_viol, lo - val, val - hi)
    assert max_viol <= 1e-12, f"Peano bound violated by {max_viol}"
    return max_viol


def analyze_shards(rows_by_s: dict[int, dict[int, dict]]) -> dict:
    abar = (2.0 / 3.0) ** (1.0 / 3.0) * (4.0 / math.pi**2)
    ratios = []
    max_rich_err = 0.0
    min_rich_err = float("inf")
    max_lda_err = 0.0
    for Z in sorted(ARCB22_R_EX):
        r1, r2 = rows_by_s[1024][Z], rows_by_s[4096][Z]
        e1 = (r1["ex"] + abar * Z ** (5 / 3)) / Z - ARCB22_R_EX[Z]
        e2 = (r2["ex"] + abar * Z ** (5 / 3)) / Z - ARCB22_R_EX[Z]
        er = ((16 * r2["ex"] - r1["ex"]) / 15 + abar * Z ** (5 / 3)) / Z - ARCB22_R_EX[Z]
        el = (r2["lda"] + abar * Z ** (5 / 3)) / Z - ARCB22_R_LDA[Z]
        ratios.append(e1 / e2)
        max_rich_err = max(max_rich_err, abs(er))
        min_rich_err = min(min_rich_err, abs(er))
        max_lda_err = max(max_lda_err, abs(el))
    assert all(15.99 <= q <= 16.01 for q in ratios), f"Convergence ratios out of range: {ratios}"
    assert max_rich_err < 1e-7 and max_lda_err < 1e-8

    # Exact quadratic fit of c2(N) for N=6..14 and comparison with Theorem 3 WKB closed form
    flint.ctx.dps = 80
    pi = flint.arb.pi()
    c_vv = float(4 * (9 - 4 * flint.arb.const_euler() - 16 * flint.arb(2).log()) / (3 * pi**2))
    a_vv = float(-16 / (3 * pi**2))
    max_quad_res = 0.0
    c2_map = {}
    for n in range(6, 16):
        z0, z1 = shell_start(n), shell_end(n)
        zs = [z for z in range(z0 + 1, z1 + 1) if z in rows_by_s[4096]]
        fs = np.array([(z - z0) / (2 * n * n) for z in zs])
        es = np.array([((16 * rows_by_s[4096][z]["ex"] - rows_by_s[1024][z]["ex"]) / 15) / z for z in zs])
        coeff = np.polyfit(fs, es, 2)
        max_quad_res = max(max_quad_res, float(np.max(np.abs(np.polyval(coeff, fs) - es))))
        c2_map[n] = float(coeff[0])
    assert max_quad_res < 1e-11
    c2_n14_rem = c2_map[14] - (a_vv * math.log(14) + c_vv)
    assert abs(c2_n14_rem) < 2e-4

    # Decompose weighted sums for M=128,256,512,1024
    decomp = []
    for M in (128, 256, 512, 1024):
        zs = list(range(M + 1, 2 * M))
        ws = np.array([rows_by_s[4096][z]["weight"] for z in zs])
        sz = float(np.sum(ws * zs))
        ex_r = np.array([(16 * rows_by_s[4096][z]["ex"] - rows_by_s[1024][z]["ex"]) / 15 for z in zs])
        lda = np.array([rows_by_s[4096][z]["lda"] for z in zs])
        w_f1mf = 0.0
        w_ghost = 0.0
        for z, w in zip(zs, ws):
            n = rows_by_s[4096][z]["N"]
            f = (z - shell_start(n)) / (2 * n * n)
            w_f1mf += w * z * f * (1 - f)
            w_ghost += w * z * (-c2_map[n]) * f * (1 - f)
        hf_lda = float(np.sum(ws * (ex_r - lda))) / sz
        ghost = w_ghost / sz
        decomp.append((M, w_f1mf / sz, hf_lda, ghost, hf_lda - ghost))
    max_norm_1024 = max(r["norm_error"] for r in rows_by_s[1024].values())
    max_norm_4096 = max(r["norm_error"] for r in rows_by_s[4096].values())
    return {
        "ratio_min": min(ratios),
        "ratio_max": max(ratios),
        "min_rich_err": min_rich_err,
        "max_rich_err": max_rich_err,
        "max_lda_err": max_lda_err,
        "max_quad_res": max_quad_res,
        "c2_n14": c2_map[14],
        "c2_n14_rem": c2_n14_rem,
        "c2_n14_n2rem": 196 * c2_n14_rem,
        "decomp": decomp,
        "max_norm_1024": max_norm_1024,
        "max_norm_4096": max_norm_4096,
    }


def check_hygiene(root: pathlib.Path) -> None:
    for p in sorted(root.rglob("*")):
        rel_parts = p.relative_to(root).parts
        if ".git" in rel_parts or "trace" in rel_parts or "__pycache__" in rel_parts:
            continue
        if not p.is_file():
            continue
        if p.suffix == ".gz":
            raw = gzip.decompress(p.read_bytes()).decode("utf-8")
            m = find_privacy_hits(raw)
            if m:
                raise ValueError(f"Privacy leak in {p.name}: {len(m)} match(es)")
            continue
        raw_bytes = p.read_bytes()
        if b"\r\n" in raw_bytes:
            raise ValueError(f"CRLF found in {p.name}")
        txt = raw_bytes.decode("utf-8")
        for i, line in enumerate(txt.splitlines(), 1):
            if line != line.rstrip(" \t"):
                raise ValueError(f"Trailing whitespace in {p.name}:{i}")
        m = find_privacy_hits(txt)
        if m:
            raise ValueError(f"Privacy leak in {p.name}: {len(m)} match(es)")
        dm = DRAFT_RE.findall(txt)
        if dm:
            raise ValueError(f"Draft marker in {p.name}: {len(dm)} match(es)")


def run_tamper_tests() -> int:
    passed = 0

    def expect_fail(name: str, fn) -> None:
        nonlocal passed
        try:
            fn()
        except Exception:
            passed += 1
            return
        raise AssertionError(f"Tamper test did not fail closed: {name}")

    # 1. Tampered gz byte -> SHA-256 failure
    def t1():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "data").mkdir()
            for f in DATA.iterdir():
                (tdp / "data" / f.name).write_bytes(f.read_bytes())
            b = bytearray((tdp / "data" / "results_0.json.gz").read_bytes())
            b[-1] ^= 0xFF
            (tdp / "data" / "results_0.json.gz").write_bytes(bytes(b))
            verify_manifest_and_load(tdp / "data")

    expect_fail("corrupt_gz_sha256", t1)

    # 2. Tampered manifest raw_sha256 -> digest failure
    def t2():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "data").mkdir()
            for f in DATA.iterdir():
                (tdp / "data" / f.name).write_bytes(f.read_bytes())
            m = json.loads((tdp / "data" / "manifest.json").read_text())
            m["shards"][0]["raw_sha256"] = "0" * 64
            (tdp / "data" / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(tdp / "data")

    expect_fail("corrupt_manifest_raw_sha256", t2)

    # 3. Dropped shard in manifest -> count failure
    def t3():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "data").mkdir()
            for f in DATA.iterdir():
                (tdp / "data" / f.name).write_bytes(f.read_bytes())
            m = json.loads((tdp / "data" / "manifest.json").read_text())
            m["shards"] = m["shards"][:-1]
            (tdp / "data" / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(tdp / "data")

    expect_fail("dropped_shard", t3)

    # 4. Tampered weight inside shard -> recomputed weight mismatch
    def t4():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "data").mkdir()
            for f in DATA.iterdir():
                (tdp / "data" / f.name).write_bytes(f.read_bytes())
            raw = gzip.decompress((tdp / "data" / "results_0.json.gz").read_bytes())
            d = json.loads(raw.decode())
            first_k = next(iter(d["samples"]))
            d["samples"][first_k]["weight"] += 1e-6
            new_raw = json.dumps(d).encode()
            new_gz = gzip.compress(new_raw, compresslevel=9, mtime=0)
            (tdp / "data" / "results_0.json.gz").write_bytes(new_gz)
            m = json.loads((tdp / "data" / "manifest.json").read_text())
            m["shards"][0].update(raw_bytes=len(new_raw), raw_sha256=hashlib.sha256(new_raw).hexdigest(), gz_bytes=len(new_gz), gz_sha256=hashlib.sha256(new_gz).hexdigest())
            m["total_raw_bytes"] = sum(e["raw_bytes"] for e in m["shards"])
            m["total_gz_bytes"] = sum(e["gz_bytes"] for e in m["shards"])
            (tdp / "data" / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(tdp / "data")

    expect_fail("tampered_bump_weight", t4)

    # 5. Tampered remainder_over_Z -> identity mismatch
    def t5():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "data").mkdir()
            for f in DATA.iterdir():
                (tdp / "data" / f.name).write_bytes(f.read_bytes())
            raw = gzip.decompress((tdp / "data" / "results_0.json.gz").read_bytes())
            d = json.loads(raw.decode())
            first_k = next(iter(d["samples"]))
            d["samples"][first_k]["remainder_over_Z"] += 1e-5
            new_raw = json.dumps(d).encode()
            new_gz = gzip.compress(new_raw, compresslevel=9, mtime=0)
            (tdp / "data" / "results_0.json.gz").write_bytes(new_gz)
            m = json.loads((tdp / "data" / "manifest.json").read_text())
            m["shards"][0].update(raw_bytes=len(new_raw), raw_sha256=hashlib.sha256(new_raw).hexdigest(), gz_bytes=len(new_gz), gz_sha256=hashlib.sha256(new_gz).hexdigest())
            m["total_raw_bytes"] = sum(e["raw_bytes"] for e in m["shards"])
            m["total_gz_bytes"] = sum(e["gz_bytes"] for e in m["shards"])
            (tdp / "data" / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(tdp / "data")

    expect_fail("tampered_remainder_over_Z", t5)

    # 6. NaN injection -> finiteness failure
    def t6():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "data").mkdir()
            for f in DATA.iterdir():
                (tdp / "data" / f.name).write_bytes(f.read_bytes())
            raw = gzip.decompress((tdp / "data" / "results_0.json.gz").read_bytes())
            d = json.loads(raw.decode())
            first_k = next(iter(d["samples"]))
            d["samples"][first_k]["ex"] = float("nan")
            new_raw = json.dumps(d).encode()
            new_gz = gzip.compress(new_raw, compresslevel=9, mtime=0)
            (tdp / "data" / "results_0.json.gz").write_bytes(new_gz)
            m = json.loads((tdp / "data" / "manifest.json").read_text())
            m["shards"][0].update(raw_bytes=len(new_raw), raw_sha256=hashlib.sha256(new_raw).hexdigest(), gz_bytes=len(new_gz), gz_sha256=hashlib.sha256(new_gz).hexdigest())
            m["total_raw_bytes"] = sum(e["raw_bytes"] for e in m["shards"])
            m["total_gz_bytes"] = sum(e["gz_bytes"] for e in m["shards"])
            (tdp / "data" / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(tdp / "data")

    expect_fail("nan_injection", t6)

    # 7. Sign flip in Theorem 2 c2(1) tested through real symbolic verifier path
    def t7():
        verify_c2_exact_values({1: sp.Rational(5, 8)})

    expect_fail("wrong_c2_sign", t7)

    # 8. Wrong Runge-Lenz z/r sign breaks (A_1z - A_2z) K_N = 0 through real helper
    def t8():
        rl_z1, rl_z2 = runge_lenz_z1_residuals(zr_sign=-1)
        assert rl_z1 == 0 and rl_z2 == 0

    expect_fail("runge_lenz_wrong_sign", t8)

    # 9. Wrong ARCB22 factor (13/5 instead of 27/10) fails through real helper
    def t9():
        verify_arcb22_ratio(sp.Rational(13, 5), 5 / (54 * sp.pi**2), 10 / (81 * sp.pi**2))

    expect_fail("wrong_arcb22_ratio", t9)

    # 10. Privacy leak detection catches synthetic job ID and hostname
    def t10():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "note.md").write_text("run 63" + "000001 on log" + "in01\n", encoding="utf-8")
            check_hygiene(tdp)

    expect_fail("privacy_jobid_leak", t10)

    # 11. Draft marker detection catches placeholder
    def t11():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "proof.md").write_text("pinned at <COMMIT_" + "SHA>\n", encoding="utf-8")
            check_hygiene(tdp)

    expect_fail("draft_marker_leak", t11)

    # 12. CRLF detection catches Windows line endings
    def t12():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "clean.txt").write_bytes(b"line1\r\nline2\n")
            check_hygiene(tdp)

    expect_fail("crlf_line_ending", t12)

    return passed


def main() -> int:
    moments = check_bump_moments()
    exact_c2 = check_sympy_theorems()
    max_rho_rel = verify_rho_N_formula(4)
    max_peano_viol = verify_lda_peano_bound()
    manifest, rows_by_s = verify_manifest_and_load(DATA)
    stats = analyze_shards(rows_by_s)

    flint.ctx.dps = 80
    pi = flint.arb.pi()
    c_vv = 4 * (9 - 4 * flint.arb.const_euler() - 16 * flint.arb(2).log()) / (3 * pi**2)
    a_vv = -flint.arb(16) / (3 * pi**2)
    ghost_b = flint.arb(8) / (27 * pi**2)
    ghost_c = -c_vv / 6 - ghost_b * (flint.arb(2) / 3).log()
    b_gea = flint.arb(5) / (54 * pi**2)
    b_o_gea = flint.arb(10) / (81 * pi**2)
    b_sham = flint.arb(7) / (108 * pi**2)
    b_lda_in = -flint.arb(1) / (18 * pi**2)
    b_o_lda = -flint.arb(2) / (27 * pi**2)
    abar = 4 * flint.arb(18) ** (flint.arb(1) / 3) / (3 * pi**2)

    n_tamper = run_tamper_tests()
    check_hygiene(ROOT)

    print("PC-6156 LARGE-Z SEMICLASSICAL PARTIAL RESULT VERIFIED")
    print("flint_dps: 80")
    print(f"bump_I0: {arb_interval_str(moments['I0'], 12)}")
    print(f"bump_I1: {arb_interval_str(moments['I1'], 12)}")
    print(f"bump_I1_over_I0: {arb_interval_str(moments['I1']/moments['I0'], 12)} (exact 3/2)")
    print(f"bump_I43_over_I1: {arb_interval_str(moments['I43']/moments['I1'], 12)}")
    print(f"bump_I53_over_I1: {arb_interval_str(moments['I53']/moments['I1'], 12)}")
    print(f"bump_J1_over_I1: {arb_interval_str(moments['J1']/moments['I1'], 12)}")
    print("sympy_exact_checks: PASS (Thm1 annihilator, Thm2 PDE + Runge-Lenz + c2(1..3), Thm3 C_vv closed form, Thm4 16/(3pi^2), Thm5 GEA2/HL95/H1s/Abar_o)")
    print(f"theorem2_exact_c2: N=1:{exact_c2['N=1']}, N=2:{exact_c2['N=2']}, N=3:{exact_c2['N=3']}")
    print(f"theorem2_rho_N_check_N1_4: PASS (max_rel_err={max_rho_rel:.2e})")
    print(f"theorem3_c2_wkb_log: {arb_interval_str(a_vv, 10)} (-16/(3*pi^2))")
    print(f"theorem3_c2_wkb_const: {arb_interval_str(c_vv, 10)} (4*(9-4*gamma-16*ln2)/(3*pi^2))")
    print(f"theorem3_c2_N14: shard={stats['c2_n14']:.10f}, rem={stats['c2_n14_rem']:+.6e}, N^2*rem={stats['c2_n14_n2rem']:+.6f}")
    print(f"corollary3_1_ghost: log={arb_interval_str(ghost_b, 10)} (8/(27*pi^2)), const={arb_interval_str(ghost_c, 10)}")
    print(f"theorem4_lda_bump: coeff=16/(3*pi^2), mid={arb_interval_str(flint.arb(4)/(3*pi**2), 10)}, avg={arb_interval_str(flint.arb(8)/(9*pi**2), 10)}, peano_max_viol={max_peano_viol:.2e}")
    print(f"theorem5_gea2: neutral={arb_interval_str(b_gea, 10)}, bohr={arb_interval_str(b_o_gea, 10)}, sham={arb_interval_str(b_sham, 10)}")
    print(f"theorem5_hl95_and_abar: lda_in={arb_interval_str(b_lda_in, 10)}, bohr_lda={arb_interval_str(b_o_lda, 10)}, Abar_o={arb_interval_str(abar, 10)}")
    prefixes = " ".join(f"{e['raw_file']}={e['gz_sha256'][:12]}" for e in manifest["shards"])
    print(f"data_bundle: shards=8 samples={manifest['total_samples']} raw_bytes={manifest['total_raw_bytes']} gz_bytes={manifest['total_gz_bytes']}")
    print(f"gz_sha256_prefix: {prefixes}")
    print(f"shard_norm_err_max: s1024={stats['max_norm_1024']:.3e}, s4096={stats['max_norm_4096']:.3e}")
    print(f"arcb22_closed_shells_N6_14: ratio=[{stats['ratio_min']:.4f}, {stats['ratio_max']:.4f}], rich_err=[{stats['min_rich_err']:.2e}, {stats['max_rich_err']:.2e}], lda_err_max={stats['max_lda_err']:.2e}")
    print(f"shell_quadratic_max_res: {stats['max_quad_res']:.2e}")
    for M, f1mf, hf_lda, ghost, ens_lda in stats["decomp"]:
        print(f"decomp_M{M:04d}: f1mf={f1mf:.6f} hf_lda={hf_lda:+.6f} ghost={ghost:+.6f} ens_lda={ens_lda:+.6f}")
    print(f"tamper_tests: {n_tamper}/{n_tamper} PASSED")
    print("privacy_and_hygiene: PASS (0 CRLF, 0 trailing ws, 0 draft markers, 0 private matches)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
