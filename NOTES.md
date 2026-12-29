# Research Notes and Prior-Art Log (Erdős Problem #607)

## 1. Candidate Screening (29 December 2026)

Four assigned 3-point prize candidates were screened via `ops/mm.py`, `ops/status.py`, `COUNTED.md`, `ops/rev.py`, Formal Conjectures (`google-deepmind/formal-conjectures`), and `erdosproblemaday.com`:

- **#95 ($500, squared distance multiplicities):**
  - `ops/mm.py 95`: open for partials, 1 counted partial (`omsb6k`, 2026-12-28, VERIFIED — 1D collinear second gap $M - E \in \{0, 2(n-2)\}$ or $\ge 4(n-3)$).
  - `ops/status.py 95`: solved (Guth–Katz $O(n^3 \log n)$).
  - Discarded in favor of #607 (which has 0 partials and yielded a clean, exact all-$d$, all-$k$ exponent theorem).
- **#94 (£25, squared distance multiplicities in convex polygons):**
  - `ops/mm.py 94`: open for partials, 1 counted partial (`6ftxsh`, 2026-12-28, VERIFIED — non-regular concyclic bound $2E \le n(n-1)^2$ and equality test; also cites Yi Yu, Zenodo 24767540, 3 Dec 2026).
  - `ops/status.py 94`: solved (Lefmann–Thiele 1995, $E \le \frac{3}{4} n^2(n-1)$ for no-3-collinear; Erdős–Fishburn regular $n$-gon conjecture remains open).
  - Investigated two concentric circles and isosceles-triangle bounds: Dumitrescu (2006) already proves $T(P) \le \frac{11n^2-18n}{12}$, so plugging into Lefmann–Thiele would be a trivial corollary; two concentric circles at $n = 6$ yield a non-regular strictly convex $D_3$-symmetric hexagon (radii $1$ and $(\sqrt{3}+1)/2$) tying $E(R_6) = 81$. Discarded in favor of #607's deeper all-dimension theorem.
- **#588 ($100, $k$-rich lines with no $k+1$ collinear):**
  - `ops/mm.py 588`: open for partials, 0 counted partials, 1 set aside (`qc25gk`, 2026-12-24, replay of Lean proof of $f_k(n) = o(n^2)$).
  - Higher-dimensional generalization reduces immediately to $\mathbb{R}^2$ via generic projection ($f_k^{(d)}(n) = f_k^{(2)}(n)$), so not a strong standalone target. Discarded.
- **#607 ($250, distinct sets of line sizes):**
  - `ops/mm.py 607`: open for partials, **0 counted partials**, 0 set aside.
  - `ops/status.py 607`: solved (Szemerédi–Trotter 1983 for planar lines $d=2, k=1$).
  - Planar $(d=2, k=1)$ refinements already exist in late 2026: OEIS A401948 / A401947 (Seiichi Manyama, `manman4/OEIS_04`), Kotesovec's sharp asymptotic proved in `1337isnot1337/solved-conjectures` (`results/erdos-607-line-sizes/PROOF.md`), strict upper bound $F(n) < \exp(2\sqrt{An})$ in Lean 4 by C. M. Hong (`OrchestrationAI/erdos-607`, Zenodo `10.5281/zenodo.25678747`, Hexagon `2612.09131`), and earlier Lean formalizations (`firesh/erdos607-lean`, `Svyable/erdos-607`, `raphaeldelors-code/palomar-erdos607`, `plby/lean-proofs`, `chiewoscar/jsp-000494-multiplicity-spectra`, Ducay Hexagon `2610.00170`).
  - **Gap identified:** Every existing paper and repository treats exclusively planar lines ($k = 1, d = 2$). The higher-dimensional $k$-flat and hyperplane generalization ($1 \le k < d$) was completely untouched and exhibits a striking phase transition from $n^{1/2}$ ($k=1$) to the exact dyadic exponent $n^{1 - 2^{-k}}$ for all $k \ge 1$ ($n^{3/4}$ for planes in $\mathbb{R}^3$, $n^{7/8}$ for 3-flats in $\mathbb{R}^4$, etc.) for both $M_{d, k}(n)$ and $\log F_{d, k}(n)$.

---

## 2. Prior-Art Search Log (Before and After Proving the Result)

All queries executed on 29 December 2026:

1. `python3 ops/mm.py 607` -> `607 | open for partials | counted partials: 0 | set aside: 0`.
2. `python3 ops/status.py 607` -> `607 | status: solved | claim: proved | updated 2026-10-08 | claims 1: 1983_09_01_szemeredi_trotter`.
3. `COUNTED.md` grep for `^607:` -> no entries.
4. `curl https://erdosproblemaday.com/problem/607` and `/report/607` -> OEIS A401948, A401947; no attempts submitted; `/report/607` Not found.
5. `curl https://oeis.org/search?q=id:A401948&fmt=text` and `A401947` -> Manyama's planar formula and Kotesovec's planar asymptotic (planar $d=2, k=1$ only).
6. `python3 ops/ghtree.py 607` -> `grandchallenge/MATH-PROGRAMME` (`0607.md`), `1337isnot1337/solved-conjectures` (`erdos-607-line-sizes`), `rjwalters/lean-genius` (`Erdos607Problem.lean`), `plby/lean-proofs` (`Erdos607.lean`). All planar lines only.
7. `sh ops/ghprior.sh 607` -> `OrchestrationAI/erdos-607`, `Svyable/erdos-607`, `firesh/erdos607-lean`, `raphaeldelors-code/palomar-erdos607`, `chiewoscar/jsp-000494-multiplicity-spectra`, `manman4/OEIS_04`, `1337isnot1337/solved-conjectures`. Branches checked via `gh api` (`OrchestrationAI/erdos-607`, `Svyable/erdos-607`, `firesh/erdos607-lean`): only `main`.
8. `python3 -I ops/hexagrep.py` for `'607'`, `'line size'`, `'hyperplane size'`, `'plane size'`, `'flat size'`, `'multiplicity set'` -> only planar 607 papers (`2612.09131` C. M. Hong, `2610.00170` R. Ducay); 0 matches for hyperplane/plane size sets.
9. `grep -iE '\b(94|95|607|588)\b' ops/nistal.txt` -> 0 matches for 607.
10. `python3 -I ops/prior.py 'Erdős Problem 607' 'distinct sets of line sizes' 'A401948' 'Szemeredi Trotter line sizes'` -> returned C. M. Hong (`10.5281/zenodo.25678744`, `25678747`) for planar #607; no higher-dimensional flat-size results.
11. `python3 -I ops/prior.py 'distinct hyperplane sizes' 'distinct plane sizes' 'k-flat sizes' 'hyperplane size sets'` -> 0 relevant mathematical results on hyperplane/plane/$k$-flat size sets.
12. `python3 -I ops/dcs.py 'descriptions.description:"plane sizes"' 'descriptions.description:"hyperplane sizes"' 'descriptions.description:"k-flat"' 'descriptions.description:"line sizes" AND descriptions.description:"607"'` -> 0 hits for `"hyperplane sizes"` and `"line sizes" AND "607"`; unrelated results for `"plane sizes"` and `"k-flat"`.
13. `sh ops/ghname.sh 'A401948' 'Kotesovec line' 'Erdos 607' '607 line sizes' 'hyperplane sizes' 'plane sizes' 'flat sizes' 'Manyama 607' 'Szemeredi Trotter 607' 'Colbourn Phelps Rodl'` -> only planar #607 repositories; 0 higher-dimensional flat-size-set repositories.
14. `gh api -X GET search/issues` for `'erdos 607'`, `'repo:1337isnot1337/solved-conjectures 607'`, `'plane sizes hyperplanes'` -> only planar #607 PRs/issues (`JSP-000494`, `formal-conjectures#6345`, `solved-conjectures` line-size verification PRs #1165/#1167).
15. Web searches for `"distinct plane sizes" / "distinct hyperplane sizes" / "n^{3/4}" / "1 - 2^{-k}" / "Erdős Purdy plane sizes"` -> 0 hits matching our theorem or construction.

---

## 3. Mathematical Design Notes, Pitfalls Caught, and Doubts

- **Pitfall 1 (Naïve upper bound with $\log n$ loss):** Bounding $F_{3, 2}(n) \le \binom{n}{\le M_{3,2}(n)}$ loses a factor of $\log n$ in $\log F_{3, 2}(n)$. Partitioning $(n^{\beta_k}, n]$ into dyadic intervals $I_j = (S_j, 2 S_j]$, applying binomial tails $(e M_j^* / K_j^*)^{K_j^*}$ at $r = k$ (where $n^{\beta_k}$ cancels inside the logarithm!) and applying the inductive bound on $F_{k+1-r, k-r}(m)$ per $(r, j)$-rich flat for $1 \le r \le k - 1$ removes the $\log n$ completely.
- **Pitfall 2 (Small-case edge check at $k = 1, n = 3$):** Using $m = \lfloor (\sqrt{8n+1} - 1)/2 \rfloor$ ensures $\sum_{i=2}^m i = \frac{m(m+1)}{2} - 1 \le n - 1$ for all $n \ge 3$ (whereas $\lfloor \sqrt{2(n-1)} \rfloor$ can exceed the budget at $n = 19$). Also at $n = 3$, $M_{2, 1}(3) = 1 < m = 2$ because $S = \{2\}$ puts all $3$ points on one ray (no $2$-point line), while $M_{2, 1}(n) \ge m$ holds for all $n \ge 4$.
- **Pitfall 3 (Mixed-radix carry overflow and parity collisions for $k \ge 3$):** At $k = 2$, $M = 2$ and $R_1 = a_1$ suffice because a non-target $1$-flat with $t = 1$ contains only $k - 1 = 1$ point of $X$. For general $k \ge 3$, $t = 3$ would collide with $t = 1$ modulo $2$, and $k - 1$ weights from $X_1 \cup \dots \cup X_{s-1}$ could carry into block $X_s$ without radix padding. Setting $M = k + 1$ and $R_r = k a_r R_{r-1}$ eliminates both obstructions simultaneously, verified exhaustively in `verify_all.py` (with explicit negative controls demonstrating the failures when either guard is dropped).
- **Pitfall 4 (Circuit argument for $Z_S$ placement in $H_1$):** Avoiding only $(k-1)$-flats other than $L_{\mathbf{i}}$ is insufficient at $k \ge 3$ if earlier points could lie in a lower-dimensional flat; requiring $z_{\mathbf{i}}$ to avoid all proper affine subspaces $F \cap L_{\mathbf{i}}$ spanned by earlier points (for all $\dim F \le k - 1$, $F \ne L_{\mathbf{i}}$) makes the minimal-circuit proof airtight for all $k \ge 2$.
- **Weakest point / remaining open problem:** Our constants $A_k, B_k$ and lower-bound constants $c_k$ are non-optimal (for $k = 2$, $M_{3, 2}(n)/n^{3/4} \in [1.043, 37]$ and $\log F_{3, 2}(n)/n^{3/4} \in [0.430, 133]$). Determining the exact asymptotic leading constants for $k \ge 2$ and an exact combinatorial characterization of realizable $\Pi_{3, 2}(P)$ remain open.
