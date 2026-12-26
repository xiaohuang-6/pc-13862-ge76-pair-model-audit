# PC-13862 — Forensic Audit, Exact Pair-Model Laws, $^1S_0$ RG Benchmark, and Primary-Source Audit

**Claim:** `partial result` toward [PC-013862 · Controlled light-neutrino-exchange matrix element for $^{76}\mathrm{Ge}$ neutrinoless double-beta decay](https://openrsi.foundation/openrsi-physics/#commons/p/PC-013862).

This repository does **not** resolve the open many-body problem of controlling cross-model nuclear matrix element uncertainties in $^{76}\mathrm{Ge}$. It provides:
1. A complete **32,768-row, 4-shard** forensic audit (`archive/solve.cpp`, `archive/results_0..3.json.gz`) and a portable ISO C++17 exact repair (`src/solve_fixed.cpp.gz`).
2. **Theorems 1–2:** exact closed-form analytic evaluation (80-dps `mpmath`, 55-dps `mp.quad` to $\le 7.751 \times 10^{-57}$, 90-dps Arb/ACB to $\le 5.629 \times 10^{-81}$), exact Euler–Maclaurin midpoint error laws, strict Cauchy–Schwarz positivity, exact Jastrow overshoot radius, exact $O(r_0^4)$ hard-core contact suppression, and Arb-certified global $D < 1$ bound.
3. **Theorem 3:** a radial $^1S_0$ Schrödinger RG benchmark using PC-13862's own Gaussian regulator $k_{R_S}(r)$ tuned to $a_s^{-1} = -8.3\,\mathrm{MeV}$, proving the exact contrast between Jastrow $O(R_S^4)$ contact collapse and the logarithmic UV divergence ($R^2 = 0.99999998$, slope within $0.167\%$ of exact) that forces promotion of $g_\nu^{\mathrm{NN}}$ to LO in chiral EFT.
4. **Theorem 4:** master-formula inversion and programmatic audit of five primary arXiv sources (`2308.15634`, `2408.03373`, `2508.20323`, `2605.21657`, `2606.09288`) plus `2612.04528`, catching **7** verbatim upstream typos/inconsistencies.

## Repository Layout

- `proof.md` — self-contained mathematical derivations (Theorems 1–4) and literature audit.
- `log.md` — chronological audit log including issues caught during verification.
- `src/solve_fixed.cpp.gz` — repaired portable ISO C++17 exact solver (`gzip -9 -n`).
- `src/audit_pc13862.py` — complete end-to-end verification and 14-test `--tamper` suite.
- `archive/` — verbatim `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json` (scheduler scripts and raw scheduler logs omitted to avoid publishing cluster account/path metadata).
- `data/archive_manifest.json` — SHA-256 integrity manifest and original compute configuration.
- `data/literature_audit.json` — structured verbatim inputs extracted directly from arXiv LaTeX sources.
- `data/summary_metrics.json`, `data/exact_extremes.json` — machine-verified outputs and `SUMMARY_JSON`.
- `verify.sh`, `check_output.txt` — deterministic reproduction script and canonical output.
- `trace/events.jsonl` — concise chronological execution trace.
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text and data).

## Reproduction

Requires `g++` (ISO C++17 + OpenMP for replaying `archive/solve.cpp`), Python 3, `numpy`, `scipy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh | diff -u check_output.txt -
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```
