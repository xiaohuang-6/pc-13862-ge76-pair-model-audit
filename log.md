# PC-13862 Audit Log

1. **Duplicate check:** Queried `OpenRSI-Foundation/physics-commons` via GitHub API for `PC-13862` and `PC-013862`; zero prior issues found (`total_count: 0`).
2. **Primary-source retrieval:** Downloaded and inspected LaTeX e-print sources for `arXiv:2308.15634`, `2408.03373`, `2508.20323`, `2605.21657`, `2606.09288`, and `2612.04528`. Checked `https://doi.org/10.1103/25tk-nctn`, which redirected to APS behind Cloudflare and was not bypassed; verified its PRL 136, 022701 (2026) citation via `arXiv:2606.09288` `library.bib`.
3. **Archive & solver repair:** Audited `archive/solve.cpp` (shadowed `n`, truncated `R=12` midpoint rule, `setprecision(11)`, `<bits/stdc++.h>`, `M_PI`, unguarded `argv`/I/O, dead branches) and wrote strict ISO C++17 exact solver `src/solve_fixed.cpp.gz` with optional `--quad <N> <R> [n_rows]`.
4. **Caught & fixed during verification:**
   - Initial PRNG `(b, c)` comparison tolerance (`2e-11` relative) rejected valid `setprecision(11)` rounding (`max_b_rel = 4.074e-11`, `max_c_rel = 4.776e-11`); corrected to the exact 11-significant-digit half-ULP bound (`5.01e-11`).
   - Initial Arb comparison constructed the `mpmath` reference string outside `ctx.dps = 90`, yielding `1.062e-16` instead of `5.629e-81`; scoped the comparison inside `ctx.dps = 90`.
   - Initial `certify_D_lt_1` used `arb.add_error` (absent in `python-flint 0.9.0`); switched to exact endpoint enclosure `arb.union`.
   - Initial tamper script checked only nonzero exit; tightened to require `^FAIL:` on stderr so every tamper test verifies the intended assertion rather than an unrelated crash, and ran `solve_orig` in `test` mode (`4×8` rows) for the 11 non-archive/non-seed tamper cases while keeping full `4/4` (32,768-row) byte-exact replay on canonical and archive/seed tamper runs.
5. **Final verification:** Two consecutive `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` runs produced byte-identical output matching `check_output.txt`; `verify.sh --tamper` rejected `14/14` tampered cases with `^FAIL:` diagnostics. Fresh remote clean-clone replay and leak/delimiter checks verified before submission.
