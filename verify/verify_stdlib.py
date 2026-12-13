#!/usr/bin/env python3
"""
Minimal Pure-Stdlib Outward-Rounded Interval Verifier for C_20c (KLS Constant)
and Universal Isotropic Log-Concave Poincare Constant C_P^iso.

ZERO third-party dependencies: uses ONLY Python 3 standard library
(argparse, decimal, fractions, json, pathlib, sys, time).

Soundness guarantees:
  - All arithmetic operations (+, -, *, /, sqrt) use IEEE-754/Decimal
    directed rounding (ROUND_FLOOR / ROUND_CEILING, prec = 55).
  - Transcendentals pi and exp(-T) are enclosed by alternating Taylor/Machin
    series with explicit rigorous remainder terms (no black-box libm calls).
"""

import argparse
import decimal
import json
import sys
import time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

CTX_DN = decimal.Context(prec=55, rounding=decimal.ROUND_FLOOR)
CTX_UP = decimal.Context(prec=55, rounding=decimal.ROUND_CEILING)
CTX_EXACT = decimal.Context(prec=120)


def _sqrt_dn(x: Decimal) -> Decimal:
    """Strictly outward lower bound r <= sqrt(x) for x >= 0, verified by exact squaring."""
    if x == 0:
        return Decimal(0)
    r = CTX_DN.sqrt(x)
    while CTX_EXACT.multiply(r, r) > x:
        r = CTX_DN.next_minus(r)
    if r < 0 or CTX_EXACT.multiply(r, r) > x:
        raise VerificationError("Internal", f"sqrt_dn invariant violated for {x}")
    return r


def _sqrt_up(x: Decimal) -> Decimal:
    """Strictly outward upper bound r >= sqrt(x) for x >= 0, verified by exact squaring."""
    if x == 0:
        return Decimal(0)
    r = CTX_UP.sqrt(x)
    while CTX_EXACT.multiply(r, r) < x:
        r = CTX_UP.next_plus(r)
    if CTX_EXACT.multiply(r, r) < x:
        raise VerificationError("Internal", f"sqrt_up invariant violated for {x}")
    return r


def fmt_iv_outward(val: "IV", places: int = 20) -> str:
    """Format [lo, hi] with strict outward directed rounding to `places` decimal digits."""
    q = Decimal(10) ** (-places)
    lo_d = val.lo.quantize(q, rounding=decimal.ROUND_FLOOR)
    hi_d = val.hi.quantize(q, rounding=decimal.ROUND_CEILING)
    if lo_d > val.lo or hi_d < val.hi or lo_d > hi_d:
        raise VerificationError("Internal", f"Outward formatting invariant violated for [{val.lo}, {val.hi}]")
    return f"[{lo_d}, {hi_d}]"


class VerificationError(RuntimeError):
    def __init__(self, stage: str, detail: str):
        super().__init__(f"[{stage}] {detail}")
        self.stage = stage
        self.detail = detail


class IV:
    """Outward-rounded closed interval [lo, hi] using 55-digit Decimal."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Decimal, hi: Decimal | None = None):
        if hi is None:
            hi = lo
        if lo > hi:
            raise VerificationError("Internal", f"Empty interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n: int) -> "IV":
        d = Decimal(n)
        return cls(CTX_DN.plus(d), CTX_UP.plus(d))

    @classmethod
    def from_frac(cls, q: Fraction) -> "IV":
        a = Decimal(q.numerator)
        b = Decimal(q.denominator)
        return cls(CTX_DN.divide(a, b), CTX_UP.divide(a, b))

    def __add__(self, o: "IV") -> "IV":
        return IV(CTX_DN.add(self.lo, o.lo), CTX_UP.add(self.hi, o.hi))

    def __sub__(self, o: "IV") -> "IV":
        return IV(CTX_DN.subtract(self.lo, o.hi), CTX_UP.subtract(self.hi, o.lo))

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, o: "IV") -> "IV":
        prods_dn = (
            CTX_DN.multiply(self.lo, o.lo),
            CTX_DN.multiply(self.lo, o.hi),
            CTX_DN.multiply(self.hi, o.lo),
            CTX_DN.multiply(self.hi, o.hi),
        )
        prods_up = (
            CTX_UP.multiply(self.lo, o.lo),
            CTX_UP.multiply(self.lo, o.hi),
            CTX_UP.multiply(self.hi, o.lo),
            CTX_UP.multiply(self.hi, o.hi),
        )
        return IV(min(prods_dn), max(prods_up))

    def __truediv__(self, o: "IV") -> "IV":
        if o.lo <= 0 <= o.hi:
            raise VerificationError("Internal", f"Division by interval containing 0: [{o.lo}, {o.hi}]")
        inv = IV(CTX_DN.divide(Decimal(1), o.hi), CTX_UP.divide(Decimal(1), o.lo))
        return self * inv

    def sqr(self) -> "IV":
        if self.lo >= 0:
            return IV(CTX_DN.multiply(self.lo, self.lo), CTX_UP.multiply(self.hi, self.hi))
        if self.hi <= 0:
            return IV(CTX_DN.multiply(self.hi, self.hi), CTX_UP.multiply(self.lo, self.lo))
        m = max(CTX_UP.multiply(self.lo, self.lo), CTX_UP.multiply(self.hi, self.hi))
        return IV(Decimal(0), m)

    def sqrt(self) -> "IV":
        if self.hi < 0:
            raise VerificationError("Internal", f"sqrt of negative interval [{self.lo}, {self.hi}]")
        lo = Decimal(0) if self.lo <= 0 else _sqrt_dn(self.lo)
        hi = Decimal(0) if self.hi == 0 else _sqrt_up(self.hi)
        return IV(lo, hi)

    def pow_int(self, n: int) -> "IV":
        if n == 0:
            return IV.from_int(1)
        if n < 0:
            return IV.from_int(1) / self.pow_int(-n)
        res = IV.from_int(1)
        base = self
        k = n
        while k:
            if k & 1:
                res = res * base
            k >>= 1
            if k:
                base = base.sqr()
        return res


def iv_max(a: IV, b: IV) -> IV:
    return IV(max(a.lo, b.lo), max(a.hi, b.hi))


def iv_min(a: IV, b: IV) -> IV:
    return IV(min(a.lo, b.lo), min(a.hi, b.hi))


def iv_pi() -> IV:
    """Rigorous enclosure of pi via Machin's alternating series: pi/4 = 4*atan(1/5) - atan(1/239)."""
    def atan_inv(m: int, terms: int) -> IV:
        s_lo = Decimal(0)
        s_hi = Decimal(0)
        m2 = m * m
        denom_pow = m
        for k in range(terms):
            term = IV.from_frac(Fraction(1, (2 * k + 1) * denom_pow))
            if k % 2 == 0:
                s_lo = CTX_DN.add(s_lo, term.lo)
                s_hi = CTX_UP.add(s_hi, term.hi)
            else:
                s_lo = CTX_DN.subtract(s_lo, term.hi)
                s_hi = CTX_UP.subtract(s_hi, term.lo)
            denom_pow *= m2
        rem = IV.from_frac(Fraction(1, (2 * terms + 1) * denom_pow))
        if terms % 2 == 0:
            s_hi = CTX_UP.add(s_hi, rem.hi)
        else:
            s_lo = CTX_DN.subtract(s_lo, rem.hi)
        return IV(s_lo, s_hi)

    return IV.from_int(4) * (IV.from_int(4) * atan_inv(5, 42) - atan_inv(239, 15))


def iv_exp_neg(t: Fraction) -> IV:
    """Rigorous enclosure of exp(-t) for rational t > 0 via scaling + alternating Taylor series."""
    # Scale by 2^k so u = t / 2^k <= 1/2, then square k times.
    k = 0
    u = t
    while u > Fraction(1, 2):
        u /= 2
        k += 1
    # Alternating Taylor series: sum_{n=0}^{N-1} (-1)^n u^n / n!
    N = 45
    acc = IV.from_int(0)
    term = Fraction(1, 1)
    for n in range(N):
        ti = IV.from_frac(term)
        acc = acc + ti if n % 2 == 0 else acc - ti
        term = term * u / (n + 1)
    rem = IV.from_frac(term)
    if N % 2 == 0:
        acc = IV(acc.lo, CTX_UP.add(acc.hi, rem.hi))
    else:
        acc = IV(CTX_DN.subtract(acc.lo, rem.hi), acc.hi)
    for _ in range(k):
        acc = acc.sqr()
    return acc


def scan_no_floats(obj, loc: str = "$") -> None:
    if type(obj) is float:
        raise VerificationError("Gate 0", f"Raw float value at {loc}: {obj}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            scan_no_floats(v, f"{loc}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            scan_no_floats(v, f"{loc}[{i}]")


def read_rat(val, name: str) -> Fraction:
    if not isinstance(val, str) or "/" not in val:
        raise VerificationError("Gate 0", f"{name} must be exact rational string 'num/den', got {val!r}")
    parts = val.split("/")
    if len(parts) != 2:
        raise VerificationError("Gate 0", f"{name} malformed rational: {val!r}")
    num_s, den_s = parts
    if num_s.startswith("-"):
        if len(num_s) == 1 or not num_s[1:].isdigit():
            raise VerificationError("Gate 0", f"{name} invalid numerator: {val!r}")
    elif not num_s.isdigit():
        raise VerificationError("Gate 0", f"{name} invalid numerator: {val!r}")
    if not den_s.isdigit() or den_s.startswith("0"):
        raise VerificationError("Gate 0", f"{name} invalid denominator: {val!r}")
    return Fraction(int(num_s), int(den_s))


def read_int(val, name: str) -> int:
    if type(val) is not int:
        raise VerificationError("Gate 0", f"{name} must be int, got {val!r}")
    return val


def verify_certificate(cert_path: Path) -> dict:
    t0 = time.perf_counter()

    def forbid_float(tok: str):
        raise VerificationError("Gate 0", f"Disallowed JSON float token: {tok}")

    def forbid_constant(tok: str):
        raise VerificationError("Gate 0", f"Disallowed JSON non-finite constant: {tok}")

    def forbid_dup_keys(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise VerificationError("Gate 0", f"Duplicate JSON object key: {k!r}")
            out[k] = v
        return out

    with cert_path.open("r", encoding="utf-8") as fh:
        doc = json.load(
            fh,
            parse_float=forbid_float,
            parse_constant=forbid_constant,
            object_pairs_hook=forbid_dup_keys,
        )

    # --- Gate 0: Schema & Exact Rational Enforcement ---
    if not isinstance(doc, dict):
        raise VerificationError("Gate 0", "Top-level JSON must be an object")
    scan_no_floats(doc)
    if doc.get("schema_version") != "c20c_kls_constant_v1_exact_rational":
        raise VerificationError("Gate 0", f"Unsupported schema_version: {doc.get('schema_version')!r}")
    for key in (
        "claimed_bounds",
        "stage1_barriers",
        "diagonal_budget",
        "terminal_boosts",
        "operator_completion_dual",
        "buser_bridge",
    ):
        if key not in doc:
            raise VerificationError("Gate 0", f"Missing section {key!r}")

    U0_q = read_rat(doc["claimed_bounds"]["U0_upper"], "claimed_bounds.U0_upper")
    CP_q = read_rat(doc["claimed_bounds"]["C_P_upper"], "claimed_bounds.C_P_upper")
    C20c_q = read_rat(doc["claimed_bounds"]["C_20c_upper"], "claimed_bounds.C_20c_upper")

    # --- Gate 1: Stage-1 Concave Barriers (d = 3..8) ---
    B_q: dict[int, Fraction] = {1: Fraction(1), 2: Fraction(2)}
    B_iv: dict[int, IV] = {1: IV.from_int(1), 2: IV.from_int(2)}
    ONE, TWO, THREE, FOUR = IV.from_int(1), IV.from_int(2), IV.from_int(3), IV.from_int(4)
    ZERO = IV.from_int(0)

    for d in range(3, 9):
        entry = doc["stage1_barriers"][str(d)]
        Bd_q = read_rat(entry["B_d"], f"stage1_barriers.{d}.B_d")
        y1_q = read_rat(entry["y1"], f"stage1_barriers.{d}.y1")
        coeffs_q = [read_rat(c, f"stage1_barriers.{d}.coeffs[{i}]") for i, c in enumerate(entry["coeffs"])]
        N = read_int(entry["n_subintervals"], f"stage1_barriers.{d}.n_subintervals")
        if Bd_q <= 0 or not (0 < y1_q < 1) or len(coeffs_q) != 5 or N <= 0:
            raise VerificationError("Gate 1", f"Invalid barrier parameters at d={d}")
        if coeffs_q[0] <= 0 or any(c < 0 for c in coeffs_q[1:]) or sum(coeffs_q) != 1:
            raise VerificationError("Gate 1", f"Barrier polynomial invalid at d={d} (sum={sum(coeffs_q)})")

        B_q[d] = Bd_q
        B_iv[d] = IV.from_frac(Bd_q)
        k = d - 1
        R_iv = IV.from_frac(Bd_q / B_q[k])
        y1_iv = IV.from_frac(y1_q)
        om_y1 = IV.from_frac(1 - y1_q)
        c_iv = [IV.from_frac(c) for c in coeffs_q]

        dk_norm = ZERO
        for m in range(2, k):
            dk_norm = dk_norm + IV.from_int(2 * (k - m + 1)) * IV.from_frac(B_q[m] * B_q[k - m + 1] / B_q[k]).sqrt()
        dd_norm = ZERO
        for m in range(3, d):
            dd_norm = dd_norm + IV.from_int(2 * (d - m + 1)) * IV.from_frac(B_q[m] * B_q[d - m + 1] / Bd_q).sqrt()

        for idx in range(N):
            za_q = Fraction(idx * idx, N * N)
            zb_q = Fraction((idx + 1) * (idx + 1), N * N)
            za, zb = IV.from_frac(za_q), IV.from_frac(zb_q)

            ya = y1_iv + om_y1 * za
            yb = y1_iv + om_y1 * zb
            y_iv = IV(ya.lo, yb.hi)

            # P(y) = 1 - sum c_p z^p (strictly decreasing in z)
            sa, sb = ZERO, ZERO
            pza, pzb = za, zb
            dpa, dpb = ZERO, ZERO
            pza_m1, pzb_m1 = ONE, ONE
            for p_idx in range(5):
                cp = c_iv[p_idx]
                sa = sa + cp * pza
                sb = sb + cp * pzb
                dpa = dpa + IV.from_int(p_idx + 1) * cp * pza_m1
                dpb = dpb + IV.from_int(p_idx + 1) * cp * pzb_m1
                pza_m1, pzb_m1 = pza, pzb
                pza, pzb = pza * za, pzb * zb

            u_lo = max(Decimal(0), (ONE - sb).lo)
            u_hi = min(Decimal(1), (ONE - sa).hi)
            u_iv = IV(u_lo, u_hi)
            # m = (1 - y1) / sum(p c_p z^{p-1}), decreasing in z
            m_iv = IV((om_y1 / dpb).lo, (om_y1 / dpa).hi)

            # Midpoint float heuristic for explicit rational s in (0, 1]
            ym = float((y_iv.lo + y_iv.hi) / 2)
            um = float((u_iv.lo + u_iv.hi) / 2)
            mm = float((m_iv.lo + m_iv.hi) / 2)
            if d == 3:
                g2m = 1.0 + 1.0 / (3.0 * float(Bd_q) * mm)
                s_f = min(1.0, max(1e-6, ((64.0 * g2m * g2m / 3.0) * um / (4.5 * float(Bd_q) * ym)) ** 0.5))
                s_iv = IV.from_frac(Fraction(int(round(s_f * 10**9)), 10**9))
                g2 = ONE + ONE / (THREE * B_iv[3] * m_iv)
                g2sq = g2.sqr()
                br1 = IV.from_int(16) * g2sq / s_iv - IV.from_int(9)
                br2 = IV.from_int(64) * g2sq / (THREE * s_iv) - IV.from_int(17)
                lhs = (m_iv / y_iv) * (IV.from_frac(Fraction(9, 2)) * B_iv[3] * y_iv * (ONE - s_iv) - iv_max(br1, br2) * u_iv)
                if not (lhs.lo > Decimal(16)):
                    raise VerificationError("Gate 1", f"d=3 barrier failed on subinterval {idx}: lo={lhs.lo}")
            else:
                Rf = float(Bd_q / B_q[k])
                gkm = 1.0 + 1.0 / (2.0 * d * Rf * mm)
                s_f = min(1.0, max(1e-6, (4.0 * gkm * gkm * (k * k + k) * um / (Rf * d * d * ym)) ** 0.5))
                s_iv = IV.from_frac(Fraction(int(round(s_f * 10**9)), 10**9))
                gk = ONE + ONE / (IV.from_int(2 * d) * R_iv * m_iv)
                Q_iv = (FOUR * gk.sqr() / s_iv - TWO) * IV.from_int(k * k + k) - IV.from_int(3 * k - 1)
                lhs = (m_iv / y_iv) * (R_iv * IV.from_int(d * d) * y_iv * (ONE - s_iv) - Q_iv * u_iv - dk_norm * u_iv.sqrt())
                rhs = IV.from_int(2 * d * d - d + 1) + dd_norm / y_iv.sqrt()
                if not (lhs.lo > rhs.hi):
                    raise VerificationError("Gate 1", f"d={d} barrier failed on subinterval {idx}: lhs.lo={lhs.lo} <= rhs.hi={rhs.hi}")

    # --- Gate 2A: Simultaneous All-Degree Budget Core (j = 3..M_core) ---
    db = doc["diagonal_budget"]
    K_tail_q = read_rat(db["K_tail"], "diagonal_budget.K_tail")
    J0 = read_int(db["J0"], "diagonal_budget.J0")
    M_core = read_int(db["M_core"], "diagonal_budget.M_core")
    beta_tail_q = read_rat(db["beta_tail"], "diagonal_budget.beta_tail")
    u2_q = read_rat(db["u2"], "diagonal_budget.u2")
    alpha_t_q = read_rat(db["alpha_t"], "diagonal_budget.alpha_t")
    rs_free = [read_rat(x, f"rs_free[{i}]") for i, x in enumerate(db["rs_free"])]
    betas_free = [read_rat(x, f"betas_free[{i}]") for i, x in enumerate(db["betas_free"])]
    lambdas_free = [read_rat(x, f"lambdas_free[{i}]") for i, x in enumerate(db["lambdas_free"])]

    if not (0 < u2_q < Fraction(1, 2)):
        raise VerificationError("Gate 2A", f"u2={u2_q} must lie in (0, 1/2)")
    if J0 < 23 or M_core < 2 * J0 + 2:
        raise VerificationError("Gate 2A", f"Invalid J0={J0} or M_core={M_core}")
    if len(rs_free) != J0 - 2 or len(betas_free) != J0 - 1 or len(lambdas_free) != J0 - 1:
        raise VerificationError("Gate 2A", "Free parameter array length mismatch")
    if K_tail_q <= 0 or not (0 < beta_tail_q < 1) or alpha_t_q <= 0:
        raise VerificationError("Gate 2A", "Invalid tail parameters")

    r_iv: dict[int, IV] = {}
    beta_iv: dict[int, IV] = {}
    lam_iv: dict[int, IV] = {}
    u_iv_map: dict[int, IV] = {2: IV.from_frac(u2_q)}
    K_tail = IV.from_frac(K_tail_q)
    beta_tail = IV.from_frac(beta_tail_q)
    alpha_t = IV.from_frac(alpha_t_q)
    u2 = IV.from_frac(u2_q)

    for j in range(2, M_core + 2):
        if j >= 3:
            rj = IV.from_frac(rs_free[j - 3]) if j <= J0 else K_tail
            if rj.lo <= 0:
                raise VerificationError("Gate 2A", f"r_{j} <= 0")
            r_iv[j] = rj
            if j <= M_core:
                u_iv_map[j] = u_iv_map[j - 1] / rj
        if j <= J0:
            bj = IV.from_frac(betas_free[j - 2])
            lj = IV.from_frac(lambdas_free[j - 2])
        else:
            bj = beta_tail
            lj = alpha_t * IV.from_int(j).sqrt() * IV.from_int(j)
        if not (bj.lo > 0 and bj.hi < 1) or lj.lo <= 0:
            raise VerificationError("Gate 2A", f"Invalid beta/lambda at j={j}")
        beta_iv[j] = bj
        lam_iv[j] = lj

    # j = 2 threshold req_D
    g2_d = ONE + ONE / (IV.from_int(6) * r_iv[3])
    delta2 = lam_iv[2] * u2 / IV.from_int(8)
    v2 = g2_d.sqr() / (ONE - beta_iv[2])
    cD = TWO + delta2 - (FOUR / THREE) * v2
    cC1 = ONE - (IV.from_int(8) / THREE) * v2
    if not (cC1.hi < 0):
        raise VerificationError("Gate 2A", f"c_C1 not < 0: {cC1.hi}")
    L2 = TWO - iv_min(ZERO, iv_min(FOUR * (cD + cC1), IV.from_int(8) * cD + FOUR * cC1))
    req_D = (TWO * u2 / (ONE - TWO * u2)) * (L2 + ONE + lam_iv[2] / TWO)

    cD0 = TWO - (FOUR / THREE) * v2
    L2_0 = TWO - iv_min(ZERO, iv_min(FOUR * (cD0 + cC1), IV.from_int(8) * cD0 + FOUR * cC1))
    req_D_M3 = (TWO * u2 / (ONE - TWO * u2)) * (L2_0 + ONE)
    if not (req_D_M3.hi < req_D.lo):
        raise VerificationError("Gate 2A", "M=3 boundary check req_D_M3 < req_D failed")

    Sigma_map: dict[int, IV] = {}
    for j in range(3, M_core + 1):
        gj = ONE + ONE / (IV.from_int(2 * (j + 1)) * r_iv[j + 1])
        etaj = gj.sqr() / (ONE - beta_iv[j]) - IV.from_frac(Fraction(1, 2))
        if not (etaj.lo > Decimal("0.5")):
            raise VerificationError("Gate 2A", f"eta_{j} <= 1/2")
        Aj = FOUR * etaj
        savej = iv_min(lam_iv[j] * u2, IV.from_int(8 * j) * (etaj - IV.from_frac(Fraction(1, 2))))
        sig = ZERO
        for r in range(2, j - 1):
            sig = sig + (IV.from_int(2 * r * r) / lam_iv[r]) * (u_iv_map[j] / (u_iv_map[r] * u_iv_map[j - r + 1]))
        Sigma_map[j] = sig
        Dj = r_iv[j] * IV.from_int(j * j) * beta_iv[j - 1] - (Aj * IV.from_int(j * j) + (Aj - THREE) * IV.from_int(j) + ONE) - lam_iv[j] / TWO + savej - sig
        if not (Dj.lo > req_D.hi):
            raise VerificationError("Gate 2A", f"Core j={j} failed: D_j.lo={Dj.lo} <= req_D.hi={req_D.hi}")

    # --- Gate 2B: Analytic Infinite Tail (j >= M_core + 1) ---
    j1 = M_core + 1
    s0 = IV.from_int(j1).sqrt()
    c_tail = u_iv_map[J0] * K_tail.pow_int(J0)
    g_tail = ONE + ONE / (IV.from_int(2 * (j1 + 1)) * K_tail)
    A_tail = FOUR * g_tail.sqr() / (ONE - beta_tail) - TWO
    c2 = K_tail * beta_tail - A_tail
    c32 = alpha_t / TWO + (FOUR * K_tail) / (THREE * c_tail * alpha_t)
    c1 = A_tail - THREE
    c12_sum = ZERO
    for m in range(3, J0 + 2):
        c12_sum = c12_sum + ONE / (K_tail.pow_int(m - 1) * u_iv_map[m])
    c12 = (TWO / alpha_t) * c12_sum
    c0_sum = ZERO
    for r in range(2, J0 + 1):
        c0_sum = c0_sum + IV.from_int(2 * r * r) / (lam_iv[r] * u_iv_map[r] * K_tail.pow_int(r - 1))
    c0 = ONE + req_D + c0_sum
    for cname, cval in (("c2", c2), ("c32", c32), ("c1", c1), ("c12", c12), ("c0", c0)):
        if not (cval.lo > 0):
            raise VerificationError("Gate 2B", f"Tail coeff {cname} not > 0: lo={cval.lo}")
    quartic = c2 * s0.pow_int(4) - c32 * s0.pow_int(3) - c1 * s0.sqr() - c12 * s0 - c0
    if not (quartic.lo > 0):
        raise VerificationError("Gate 2B", f"Tail quartic at j1={j1} failed: lo={quartic.lo}")

    # --- Gate 3: Terminal Boosts (m = 9..22) ---
    for m in range(9, 23):
        rho_q = read_rat(doc["terminal_boosts"][str(m)], f"terminal_boosts.{m}")
        if rho_q < 1:
            raise VerificationError("Gate 3", f"rho_{m} < 1")
        rho = IV.from_frac(rho_q)
        gtilde = ONE + rho / (IV.from_int(2 * m) * r_iv[m])
        Atilde = FOUR * gtilde.sqr() / (ONE - beta_iv[m - 1]) - TWO
        D_boost = r_iv[m - 1] * IV.from_int((m - 1) ** 2) * beta_iv[m - 2] - (Atilde * IV.from_int((m - 1) ** 2) + (Atilde - THREE) * IV.from_int(m - 1) + ONE) - Sigma_map[m - 1]
        D_term = (r_iv[m] * IV.from_int(m * m) * beta_iv[m - 1]) / rho - IV.from_int(2 * m * m - m + 1) - rho * Sigma_map[m]
        if not (D_boost.lo > req_D.hi):
            raise VerificationError("Gate 3", f"Boost penultimate failed at m={m}: lo={D_boost.lo}")
        if not (D_term.lo > req_D.hi):
            raise VerificationError("Gate 3", f"Boost terminal failed at m={m}: lo={D_term.lo}")
        B_iv[m] = ONE / (rho * u_iv_map[m])

    # --- Gate 4: Dual Fractional Knapsack Operator Completion ---
    op = doc["operator_completion_dual"]
    L_cap = read_int(op["L_cap"], "operator_completion_dual.L_cap")
    t_tail_q = read_rat(op["t_tail"], "operator_completion_dual.t_tail")
    t_steps_q = [read_rat(x, f"t_steps[{i}]") for i, x in enumerate(op["t_steps"])]
    dlam_q = [read_rat(x, f"dual_lambdas[{i}]") for i, x in enumerate(op["dual_lambdas"])]

    if CP_q < 1 + U0_q:
        raise VerificationError("Gate 4", f"C_P_upper {CP_q} < 1 + U0_upper {1 + U0_q}")
    if t_tail_q < K_tail_q:
        raise VerificationError("Gate 4", f"t_tail {t_tail_q} < K_tail {K_tail_q}")
    if L_cap != 21 or len(t_steps_q) != L_cap - 1 or len(dlam_q) != L_cap:
        raise VerificationError("Gate 4", "Invalid L_cap or dual array lengths")
    if any(t < t_tail_q for t in t_steps_q) or any(l < 0 for l in dlam_q):
        raise VerificationError("Gate 4", "Invalid t_steps or negative dual_lambdas")

    U0_iv = IV.from_frac(U0_q)
    t_tail_iv = IV.from_frac(t_tail_q)
    T_iv: dict[int, IV] = {0: ONE, 1: U0_iv}
    for k in range(2, L_cap + 1):
        T_iv[k] = T_iv[k - 1] * IV.from_frac(t_steps_q[k - 2])
    for k in range(L_cap + 1, J0 + 1):
        T_iv[k] = T_iv[k - 1] * t_tail_iv

    for m in range(1, L_cap):
        lm = IV.from_frac(dlam_q[m - 1])
        pen = lm
        for k in range(1, m + 1):
            pen = pen + iv_max(ZERO, ONE / T_iv[k] - lm * u_iv_map[k + 1]) * B_iv[k + 1]
        if not ((U0_iv - pen).lo > IV.from_frac(t_steps_q[m - 1]).hi):
            raise VerificationError("Gate 4", f"Knapsack step m={m} failed")

    linf = IV.from_frac(dlam_q[L_cap - 1])
    for k in range(L_cap + 1, J0 + 1):
        if not ((linf * u_iv_map[k + 1] * T_iv[k]).lo >= Decimal(1)):
            raise VerificationError("Gate 4", f"Tail domination failed at k={k}")
    pen_inf = linf
    for k in range(1, L_cap + 1):
        pen_inf = pen_inf + iv_max(ZERO, ONE / T_iv[k] - linf * u_iv_map[k + 1]) * B_iv[k + 1]
    if not ((U0_iv - pen_inf).lo > t_tail_iv.hi):
        raise VerificationError("Gate 4", "Knapsack infinite-tail step failed")

    # --- Gate 5: Bakry-Ledoux / De Ponti-Mondino K=0 Buser Bridge ---
    T_star_q = read_rat(doc["buser_bridge"]["T_star"], "buser_bridge.T_star")
    if T_star_q <= 0:
        raise VerificationError("Gate 5", "T_star must be > 0")
    pi_iv = iv_pi()
    exp_neg_T = iv_exp_neg(T_star_q)
    kappa_iv = (TWO / pi_iv.sqrt()) * (IV.from_frac(T_star_q).sqrt() / (ONE - exp_neg_T))
    psi_iv = kappa_iv * IV.from_frac(CP_q).sqrt()
    C20c_iv = IV.from_frac(C20c_q)
    if not (psi_iv.hi < C20c_iv.lo):
        raise VerificationError("Gate 5", f"Buser bound {psi_iv.hi} not < claimed {C20c_iv.lo}")

    elapsed = time.perf_counter() - t0
    return {
        "elapsed_s": elapsed,
        "U0_upper": str(U0_q),
        "C_P_upper": str(CP_q),
        "C_20c_upper": str(C20c_q),
        "buser_bound_enclosure": fmt_iv_outward(psi_iv, places=20),
        "buser_bound_lo_full": str(psi_iv.lo),
        "buser_bound_hi_full": str(psi_iv.hi),
        "kappa_enclosure": fmt_iv_outward(kappa_iv, places=20),
    }


def main():
    parser = argparse.ArgumentParser(description="Pure-stdlib outward-rounded verifier for C_20c.")
    default_cert = Path(__file__).resolve().parent.parent / "certificate" / "cert_exact.json"
    parser.add_argument("--cert", type=Path, default=default_cert, help="Path to cert_exact.json")
    parser.add_argument("--no-write", action="store_true", help="Read-only mode (always read-only)")
    args = parser.parse_args()
    try:
        res = verify_certificate(args.cert)
    except VerificationError as exc:
        print(f"FAIL {exc}", file=sys.stderr)
        sys.exit(1)
    print(
        f"PASS [stdlib-Decimal-55] Gates 0-5 numerical certificate passed "
        f"(U0={res['U0_upper']}, 1+U0={res['C_P_upper']}, "
        f"Buser_bound_expr in {res['buser_bound_enclosure']} < {res['C_20c_upper']}; "
        f"universal C_P^iso and C_20c bounds conditional on analytic reductions in PROOF.md, "
        f"{res['elapsed_s']:.2f}s)"
    )


if __name__ == "__main__":
    main()
