# Quantitative Upper Bound on the KLS Constant ($C_{20c} \le 34023/5000$)

This package provides a self-contained analytic proof (`PROOF.md`), an exact
rational certificate (`certificate/cert_exact.json`), and a standalone
Python-stdlib outward-rounded interval verifier (`verify/verify_stdlib.py`)
for the upper bounds

$$C_P^{\mathrm{iso}} := \sup_{n \ge 1}\sup_{\mu \in \mathsf{C}_n} C_P(\mu) \le \frac{29619}{2000} = 14.8095,$$

$$C_{20c} := \sup_{n \ge 1}\sup_{\mu \in \mathsf{C}_n} \frac{1}{h_\mu} \le \frac{34023}{5000} = 6.8046,$$

where $\mathsf{C}_n$ is the class of isotropic log-concave probability
measures on $\mathbb{R}^n$ and $h_\mu$ is the Cheeger isoperimetric constant
with respect to the outer Minkowski boundary measure $\mu^+(A)$, matching the
definition in `teorth/optimizationproblems` (`constants/20c.md`).

## Context and Prior Work

This quantitative refinement builds directly on the 2026 breakthroughs
resolving the dimension-free KLS conjecture and developing the deterministic
variational Appell-tensor and moment-measure framework:

- **Bizeul, Klartag, and Lehec** (`arXiv:2610.05474`) and **Song and Zhang**
  (`arXiv:2610.01447`), who established the dimension-free KLS bound
  $C_{20c} < \infty$;
- **Chen and Klartag** (`arXiv:2607.23307`, for $M = I_n$) and **Letwin**
  (`arXiv:2607.24164`, for general real symmetric matrices
  $M \in \mathsf{E}_2 := \mathrm{Sym}^2(\mathbb{R}^n)$), who established the
  sharp moment-measure quadratic variance bound
  $\operatorname{Var}_\mu(X^\top M X) \le 8\operatorname{Tr}(M^2)$;
- **Balasubramanian and Kasiviswanathan** (`arXiv:2610.07728v3`), who introduced
  the deterministic joint variational Appell barrier and weighted
  Helmholtz--Hodge operator completion framework yielding $C_P^{\mathrm{iso}} \le 25$
  (and hence $C_{20c} \le 5\sqrt{\pi} \approx 8.86227$ via Klartag 2023, as
  recorded on `constants/20c.md`);
- **Hongru Zhao**, *Dimension-free KLS bounds in Lean: Poincaré constant 15*,
  Version 2.0 (9 Oct 2026), DOI `10.5281/zenodo.23272815`
  (`https://doi.org/10.5281/zenodo.23272815`, repository
  `https://github.com/HongruZhao/KLS15`, directory `lean_15/`), who formally
  established $C_P^{\mathrm{iso}} \le 14.9963 < 15$ in Lean 4; note also that
  Zhao's subsequent Version 3.0.0 in the same repository (`lean_14/`) further
  tightens the Lean 4 Poincaré bound to
  $C_P^{\mathrm{iso}} \le 13810833/1000000 = 13.810833 < 14$. Notably,
  Proposition 6.1 of `PROOF.md` is an independent reusable Buser lemma with
  factor $\kappa_{\mathrm{DPM}}(T_*) \approx 1.76810$ (improving the classical
  $\sqrt{\pi} \approx 1.77245$ factor by about $0.25\%$); applying it at the
  same time parameter $T_* = 1256431209/10^9$ to Zhao's v3.0.0 universal
  Poincaré bound immediately yields a stronger Cheeger bound
  $\kappa_{\mathrm{DPM}}(T_*)\sqrt{13.810833} \approx 6.57093 < 6.571$.
  Accordingly, this package makes no claim of optimality over or superiority
  to Zhao's v3.0.0 update; it maintains and certifies the self-contained
  analytic chain and pure-stdlib interval certificate matching the archived
  `6.8046` entry
  ($C_P^{\mathrm{iso}} \le 29619/2000 = 14.8095 \Rightarrow C_{20c} \le 34023/5000 = 6.8046$);

together with classical foundations including Borell (1975), Brascamp--Lieb
(1976), Bakry--Ledoux (1996), Anshelevich (2004), Klartag (2014, 2023),
Cordero-Erausquin--Klartag (2015), Fathi (2019), Barthe--Klartag (2020), and
De Ponti--Mondino (2021).

Building on this framework, `PROOF.md` combines six quantitative sharpenings
(exact centered-variance heat-flow drift, all-degree $a=2$ cumulant absorption,
cubic $\operatorname{Sym}_3$ projection at degree 2, an infinite-$M$
simultaneous all-degree Appell budget with analytic tail ratio
$K_{\mathrm{tail}} = 249/20$, inverse-degree-5 concave barriers with terminal
boosts, and a dual fractional knapsack operator completion) with a smooth-to-Minkowski
Buser bridge at $T_* = 1256431209/1000000000$.

## Verification Scope (`*` Certificate Status)

This deliverable is a **human-readable analytic proof paired with an
outward-rounded rational interval certificate** (corresponding to the `*`
notation in `teorth/optimizationproblems`), not a kernel-checked Lean 4
formalization:

- **Numerical certificate checked by `verify/verify_stdlib.py` (Gates 0--5):**
  strict JSON schema checks (exact `num/den` rationals, zero floating-point
  literals, duplicate keys, or non-finite constants), continuum Stage-1 concave
  barrier inequalities on $[0, 1]$ ($B_3, \dots, B_8$ over 2048 graded
  subintervals), finite-core ($3 \le j \le 300$) and analytic-tail ($j \ge 301$)
  simultaneous Appell budget inequalities, terminal boosts ($B_9, \dots, B_{22}$),
  the numerical hypotheses of the dual fractional knapsack theorem
  (Gate 4, `PROOF.md` Theorem 5.2, for $U_0 = 27619/2000$ and
  $1 + U_0 = 29619/2000$), and the numerical Buser upper-bound expression
  (Gate 5, $\kappa_{\mathrm{DPM}}(T_*)\sqrt{29619/2000} \in [6.80435627009353191083, 6.80435627009353191084] < 34023/5000$)
  using 55-digit Python `decimal` directed rounding (`ROUND_FLOOR` / `ROUND_CEILING`),
  with exact-squaring outward-rounded square roots (`lo^2 <= x <= hi^2` checked
  at 120-digit exact precision to avoid `Decimal.sqrt`'s round-to-nearest
  default), explicit Machin $\pi$ and Taylor $e^{-T_*}$ remainder bounds, and
  strictly outward-rounded endpoint display. (In Gate 1, a machine-float
  midpoint heuristic chooses a candidate $s$ on each subinterval and rounds it
  to an exact rational with denominator $10^9$; the entire subinterval bound is
  then verified purely in exact 55-digit directed `Decimal` arithmetic with
  that fixed rational $s$, so floating-point arithmetic is never trusted for
  soundness.)
- **Analytic reductions required for the universal theorem conclusions (human
  prose in `PROOF.md`):** applying the passed Gate 0--5 numerical checks to
  conclude $C_P^{\mathrm{iso}} \le 29619/2000$ and $C_{20c} \le 34023/5000$
  for every isotropic log-concave probability measure relies on the analytic
  reductions in `PROOF.md`: moment-measure elliptic seeds (§1), Appell tilt
  identities (§2), variational barrier and simultaneous budget theorems
  (§3--§4), weighted Helmholtz--Hodge operator completion (§5), and
  smooth-to-Minkowski Buser passage (§6).

## Contents

| Path | Description |
| :--- | :--- |
| `PROOF.md` | Self-contained analytic proof (§1--§6) and certificate mapping |
| `certificate/cert_exact.json` | Exact rational witness (zero raw JSON floats) |
| `verify/verify_stdlib.py` | Standalone Python 3 stdlib outward-rounded interval verifier |
| `SHA256SUMS.txt` | SHA-256 manifest for all package files |
| `LICENSE` | CC-BY-NC-SA-4.0 license |

## Reproduction

Requires only Python 3.10+ (standard library, zero third-party packages):

```bash
python3 verify/verify_stdlib.py
```

Expected output (in roughly 2--4 seconds):

```text
PASS [stdlib-Decimal-55] Gates 0-5 numerical certificate passed (U0=27619/2000, 1+U0=29619/2000, Buser_bound_expr in [6.80435627009353191083, 6.80435627009353191084] < 34023/5000; universal C_P^iso and C_20c bounds conditional on analytic reductions in PROOF.md, ...)
```

## Scope & Workflow

Offline numerical optimization produced the rational barrier, budget, and dual
knapsack witness parameters in `certificate/cert_exact.json`; Gates 0--5 are
mechanically checked by `verify/verify_stdlib.py`. The analytic reductions in
`PROOF.md` (§§1--6) are unrefereed exposition (no independent third-party
referee report or Lean 4 formalization accompanies this package).

## AI Assistance

Prepared with AI assistance.

## License

This work is licensed under [CC-BY-NC-SA-4.0](LICENSE).
