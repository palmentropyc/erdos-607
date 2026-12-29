# Higher-Dimensional $k$-Flat and Hyperplane Size Sets (Erdős Problem #607)

## 1. Statement and Context

For integers $d \ge 2$ and $1 \le k \le d - 1$, let $P \subset \mathbb{R}^d$ be a finite set of $n \ge 1$ distinct points. A $k$-dimensional affine subspace $H \subset \mathbb{R}^d$ (a **$k$-flat**) is **spanned by $P$** if $\operatorname{aff}(H \cap P) = H$, equivalently if $H \cap P$ contains $k + 1$ affinely independent points. Define the **$k$-flat size set** (or **$k$-flat multiplicity profile**) of $P$ by
$$\Pi_{d, k}(P) := \bigl\{\, |H \cap P| : H \subset \mathbb{R}^d \text{ is a } k\text{-flat spanned by } P \,\bigr\} \subseteq \{k+1, k+2, \dots, n\}.$$
(If $P$ lies inside a $(k-1)$-flat, in particular whenever $n \le k$, then $\Pi_{d, k}(P) = \emptyset$.)

We study the two extremal functions
$$M_{d, k}(n) := \max_{\substack{P \subset \mathbb{R}^d \\ |P| = n}} |\Pi_{d, k}(P)|, \qquad F_{d, k}(n) := \bigl|\bigl\{\, \Pi_{d, k}(P) : P \subset \mathbb{R}^d,\ |P| = n \,\bigr\}\bigr|.$$

The planar case $(d, k) = (2, 1)$ is **Erdős Problem #607**, which asks whether the number $F_{2, 1}(n)$ of distinct line-size sets determined by $n$ points in $\mathbb{R}^2$ satisfies $F_{2, 1}(n) \le \exp(O(\sqrt{n}))$.

### What Was Already Known

The original planar question $(d, k) = (2, 1)$ was answered affirmatively:
- Szemerédi and Trotter (1983), *Extremal problems in discrete geometry*, Combinatorica 3, 381–392, established $F_{2, 1}(n) \le \exp(O(\sqrt{n}))$.
- Seiichi Manyama (OEIS [A401948](https://oeis.org/A401948) and [A401947](https://oeis.org/A401947), November 2026; `manman4/OEIS_04`) gave the exact combinatorial characterization of realizable planar line-size sets, yielding $M_{2, 1}(n) = \lfloor \sqrt{4n+3} \rfloor - 2$ for $n \ge 1$.
- Václav Kotesovec (OEIS A401948, November 2026) conjectured the sharp asymptotic $F_{2, 1}(n) \sim c \cdot d^{\sqrt{n}} / n^{1/4}$ with $d = \exp(\sqrt{\pi^2/3 + 2(\log 2)^2})$, which was subsequently proved in the Solved Conjectures project (`1337isnot1337/solved-conjectures`, `results/erdos-607-line-sizes/PROOF.md`).
- C. M. Hong (December 2026, `OrchestrationAI/erdos-607`, Zenodo `10.5281/zenodo.25678747`, Hexagon `2612.09131`) formalized a strict all-$n$ upper bound $F_{2, 1}(n) < \exp(2\sqrt{An})$ with $A = \pi^2/12 + (\log 2)^2/2$ in Lean 4; earlier Lean formalizations of the $\exp(O(\sqrt{n}))$ bound include `firesh/erdos607-lean`, `raphaeldelors-code/palomar-erdos607`, `Svyable/erdos-607`, `plby/lean-proofs`, and Ducay (Hexagon `2610.00170`).

All of these works treat exclusively lines ($k = 1$) in the plane ($d = 2$). No prior submission for Problem #607 is listed in the MathMining counted-submissions tracker as of 29 December 2026.

---

## 2. Main Results

We determine the exact order of magnitude of both $M_{d, k}(n)$ and $\log F_{d, k}(n)$ for **every** pair of integers $1 \le k < d$, completely resolving the higher-dimensional $k$-flat and hyperplane generalization of Erdős Problem #607 with zero logarithmic loss and completely elementary, self-contained proofs (requiring neither the Szemerédi–Trotter theorem nor higher-dimensional incidence theorems).

**Theorem 1 (Dimension Collapse — proved by hand).**
For all integers $1 \le k < d$ and every $n \ge 1$, the family of realizable $k$-flat size sets in $\mathbb{R}^d$ coincides identically with the family of realizable hyperplane size sets in $\mathbb{R}^{k+1}$:
$$\bigl\{\Pi_{d, k}(P) : P \subset \mathbb{R}^d,\ |P| = n\bigr\} = \bigl\{\Pi_{k+1, k}(P) : P \subset \mathbb{R}^{k+1},\ |P| = n\bigr\}.$$
In particular,
$$M_{d, k}(n) = M_{k+1, k}(n) \qquad \text{and} \qquad F_{d, k}(n) = F_{k+1, k}(n)$$
for all $d \ge k + 1$ and all $n \ge 1$. For lines ($k = 1$), the Erdős #607 count $F_{d, 1}(n) = F_{2, 1}(n)$ is independent of the ambient dimension $d \ge 2$.

**Theorem 2 (Exact Dyadic Exponent for All $k$-Flats — proved by hand).**
Fix an integer $k \ge 1$ and set $\beta_k := 1 - 2^{-k}$. For every ambient dimension $d \ge k + 1$:
$$M_{d, k}(n) = \Theta_k\!\left(n^{1 - 2^{-k}}\right) \qquad \text{and} \qquad \log F_{d, k}(n) = \Theta_k\!\left(n^{1 - 2^{-k}}\right).$$
More explicitly, define positive constants recursively by $A_1 := 3$, $B_1 := 4$, and for $k \ge 2$,
$$A_k := 1 + 2(k+1)^k + 2(k+1) A_{k-1} + \sum_{r=2}^{k-1} \frac{2(k+1)^{r+1}}{r+1} A_{k-r},$$
$$B_k := 1 + 4(k+1) + (k+6)(k+1)^k + 2(k+1)(B_{k-1} + 4) + \sum_{r=2}^{k-1} \frac{2(k+1)^{r+1}}{r+1}(B_{k-r} + 4).$$
Then:
1. *(Universal upper bounds.)* For every $k \ge 1$, every $d \ge k + 1$, and every $n \ge 1$,
   $$M_{d, k}(n) \le A_k\, n^{1 - 2^{-k}} \qquad \text{and} \qquad \log F_{d, k}(n) \le B_k\, n^{1 - 2^{-k}}.$$
   In particular, for planes in $\mathbb{R}^d$ ($k = 2$, $d \ge 3$), $M_{d, 2}(n) \le 37\, n^{3/4}$ and $\log F_{d, 2}(n) \le 133\, n^{3/4}$ for all $n \ge 1$.
2. *(Explicit lower bounds.)*
   - For $k = 1$, setting $m := \lfloor (\sqrt{8n+1} - 1)/2 \rfloor$, we have $\log_2 F_{d, 1}(n) \ge m - 1$ for all $n \ge 3$ and $M_{d, 1}(n) \ge m$ for all $n \ge 4$ (while $M_{d, 1}(3) = 1$).
   - For $k = 2$ (planes in $\mathbb{R}^3$ and higher),
     $$M_{d, 2}(n) \ge \left(\left(\frac{32}{27}\right)^{1/4} - o(1)\right) n^{3/4} \approx 1.0434\, n^{3/4}, \qquad \log_2 F_{d, 2}(n) \ge \left(\left(\frac{4}{27}\right)^{1/4} - o(1)\right) n^{3/4} \approx 0.6204\, n^{3/4}.$$
     Moreover, at $n = 25$, an explicit 25-point set in $\mathbb{Z}^3$ achieves $|\Pi_{3, 2}(P)| = 12 > 8 = M_{2, 1}(25)$, and at $n = 29$, explicit integer point sets achieve all $16$ subsets of a $4$-element signal set.
   - For every $k \ge 2$ and all $n \ge 1 + k(k+2)(2k)^{2^k}$, letting $B := \frac{n-1}{k(k+2)}$,
     $$M_{d, k}(n) \ge \frac{B^{1 - 2^{-k}}}{3^k\, k^{k - 2 + 2^{-(k-1)}}} \qquad \text{and} \qquad \log_2 F_{d, k}(n) \ge \frac{B^{1 - 2^{-k}}}{3^k\, k^{k - 2 + 2^{-(k-1)}}}.$$

---

## 3. Proof of Theorem 1 (Dimension Collapse)

Fix $1 \le k < d$ and $n \ge 1$.

**Inclusion $\supseteq$.** The coordinate embedding $\iota: \mathbb{R}^{k+1} \hookrightarrow \mathbb{R}^d$, $(x_1, \dots, x_{k+1}) \mapsto (x_1, \dots, x_{k+1}, 0, \dots, 0)$, preserves affine independence and spanned $k$-flats identically. Hence $\Pi_{d, k}(\iota(P)) = \Pi_{k+1, k}(P)$ for every $n$-point set $P \subset \mathbb{R}^{k+1}$.

**Inclusion $\subseteq$.** Assume $d > k + 1$ and fix an $n$-point set $P \subset \mathbb{R}^d$. Let $\mathcal{A}$ be the finite collection of all affinely independent subsets $A \subseteq P$ of cardinality $2 \le |A| \le k + 2$. For each $A = \{p_0, p_1, \dots, p_m\} \in \mathcal{A}$ (so $1 \le m \le k + 1$), the vectors $v_1 = p_1 - p_0, \dots, v_m = p_m - p_0 \in \mathbb{R}^d$ are linearly independent. Let $V_A \in \mathbb{R}^{d \times m}$ be the matrix with columns $v_1, \dots, v_m$.

For a variable matrix $L \in \mathbb{R}^{(k+1) \times d}$, define the polynomial $p_A(L)$ to be the determinant of the top $m \times m$ submatrix of $L V_A \in \mathbb{R}^{(k+1) \times m}$. Because $V_A$ has full column rank $m \le k + 1$, there exists a linear map $L_0: \mathbb{R}^d \to \mathbb{R}^{k+1}$ mapping $v_1, \dots, v_m$ to the first $m$ standard basis vectors of $\mathbb{R}^{k+1}$, for which $p_A(L_0) = 1 \ne 0$. Thus each $p_A$ is a non-identically-zero polynomial on $\mathbb{R}^{(k+1)d}$, and hence the finite product $Q(L) := \prod_{A \in \mathcal{A}} p_A(L)$ is a nonzero real polynomial on $\mathbb{R}^{(k+1)d}$.

Since a nonzero real polynomial in finitely many variables cannot vanish identically on $\mathbb{R}^N$ (by induction on $N$, using that a nonzero univariate polynomial of degree $D$ has at most $D$ roots), there exists a matrix $L \in \mathbb{R}^{(k+1) \times d}$ with $Q(L) \ne 0$. Set $\pi(x) := L x$.

1. For every pair of distinct points $p, q \in P$, $\{p, q\} \in \mathcal{A}$ (with $m = 1$), so $p_{\{p,q\}}(L) \ne 0$ implies $\pi(p) \ne \pi(q)$. Thus $\pi$ is injective on $P$ and $|\pi(P)| = n$.
2. For every $A \in \mathcal{A}$, the top $m \times m$ minor of $L V_A$ is nonzero, so $\pi(A)$ is affinely independent in $\mathbb{R}^{k+1}$.
3. Let $H \subset \mathbb{R}^d$ be any $k$-flat spanned by $P$, and choose $k + 1$ affinely independent points $A = \{a_0, \dots, a_k\} \subseteq H \cap P$. By (2), $\pi(A)$ is affinely independent and spans the $k$-flat $H' := \pi(H) \subset \mathbb{R}^{k+1}$. Clearly $\pi(H \cap P) \subseteq H' \cap \pi(P)$. If $p \in P \setminus H$, then $A \cup \{p\} \in \mathcal{A}$ has $k + 2$ affinely independent points; by (2), $\pi(A \cup \{p\})$ is affinely independent, so $\pi(p) \notin \operatorname{aff}(\pi(A)) = H'$. Hence $H' \cap \pi(P) = \pi(H \cap P)$, and by injectivity $|H' \cap \pi(P)| = |H \cap P|$.
4. Conversely, let $H' \subset \mathbb{R}^{k+1}$ be any $k$-flat spanned by $\pi(P)$, say by $\pi(a_0), \dots, \pi(a_k)$ with $a_0, \dots, a_k \in P$. Since $\pi$ is linear, $a_0, \dots, a_k$ must be affinely independent in $\mathbb{R}^d$, so they span a $k$-flat $H$ of $P$ with $\pi(H) = H'$, and by (3) we have $|H' \cap \pi(P)| = |H \cap P|$.

Therefore $\Pi_{k+1, k}(\pi(P)) = \Pi_{d, k}(P)$, completing the proof of Theorem 1. $\square$

---

## 4. Proof of the Upper Bounds in Theorem 2

By Theorem 1, it suffices to prove $M_{k+1, k}(n) \le A_k n^{\beta_k}$ and $\log F_{k+1, k}(n) \le B_k n^{\beta_k}$ for all $k \ge 1$ and all $n \ge 1$, where $\beta_k = 1 - 2^{-k}$. We proceed by induction on $k \ge 1$.

### 4.1. Base Case $k = 1$ (Lines in $\mathbb{R}^2$)

Let $P \subset \mathbb{R}^2$ have $|P| = n \ge 1$, and let the distinct line sizes $\ge 3$ in $\Pi_{2, 1}(P)$ be $s_1 > s_2 > \dots > s_r \ge 3$ (with $r = 0$ if none exist). For each $i \in \{1, \dots, r\}$, choose one line $L_i$ with $|L_i \cap P| = s_i$. Since any two distinct lines meet in at most one point, $|L_i \cap (L_1 \cup \dots \cup L_{i-1})| \le i - 1$. The sets $L_i \setminus (L_1 \cup \dots \cup L_{i-1})$ are pairwise disjoint subsets of $P$, giving the basic budget inequality
$$\sum_{i=1}^r \max(0, s_i - i + 1) \le n. \tag{1}$$

**Bound on $M_{2, 1}(n)$.** Since $s_1 > \dots > s_r \ge 3$, we have $s_i \ge r - i + 3$ for $1 \le i \le r$, so $s_i - i + 1 \ge r - 2i + 4$. Put $m := \lceil r / 2 \rceil$. For $1 \le i \le m$, $r - 2i + 4 \ge 2$, and hence by (1),
$$n \ge \sum_{i=1}^m (r - 2i + 4) = m(r + 3 - m).$$
If $r = 2t \ge 2$, $m(r + 3 - m) = t(t + 3) > r^2/4$; if $r = 2t - 1 \ge 1$, $m(r + 3 - m) = t(t + 2) = (r+1)(r+5)/4 > r^2/4$. In all cases $r < 2\sqrt{n}$. Adding at most $1$ for the possible line size $2$ gives $|\Pi_{2, 1}(P)| \le r + 1 \le 2\sqrt{n} + 1 \le 3 n^{1/2}$ for every $n \ge 1$ (checking $n = 1$ directly: $|\Pi_{2,1}(P)| = 0 \le 3$). Thus $A_1 = 3$.

**Bound on $F_{2, 1}(n)$.** Let $t \in \{0, 1, \dots, r\}$ be the largest index with $s_t - t + 1 \ge 1$ ($t = 0$ if $r = 0$), and define $y_i := s_i - i + 1$ for $1 \le i \le t$. Because $s_i - s_{i+1} \ge 1$, we have $y_i - y_{i+1} \ge 2$, so $y_1 > y_2 > \dots > y_t \ge 1$ with $y_i \ge 2(t - i) + 1$. Thus
$$t^2 = \sum_{j=1}^t (2j - 1) \le \sum_{i=1}^t y_i \le n \implies t \le \sqrt{n}.$$
Moreover, $(y_1, \dots, y_t)$ is a partition of some integer $m \in \{0, 1, \dots, n\}$ into distinct positive parts. Let $q(m)$ be the number of partitions of $m$ into distinct positive parts ($q(0) = 1$) and $Q(n) := \sum_{m=0}^n q(m)$. For any $x = e^{-\lambda} \in (0, 1)$ ($\lambda > 0$), since $x^m \ge x^n$ for $0 \le m \le n$, $\log(1 + u) \le u$ for $u > 0$, and $e^\lambda - 1 > \lambda$:
$$Q(n) \le x^{-n} \sum_{m=0}^\infty q(m) x^m = x^{-n} \prod_{j=1}^\infty (1 + x^j) \le \exp\!\left(n\lambda + \sum_{j=1}^\infty x^j\right) = \exp\!\left(n\lambda + \frac{1}{e^\lambda - 1}\right) < \exp\!\left(n\lambda + \frac{1}{\lambda}\right).$$
Choosing $\lambda = n^{-1/2}$ yields $\log Q(n) \le 2\sqrt{n}$ for every $n \ge 1$.

Now $(y_1, \dots, y_t)$ uniquely determines $s_1, \dots, s_t$ via $s_i = y_i + i - 1$. By maximality of $t$, any remaining sizes $s_{t+1} > \dots > s_r \ge 3$ satisfy $s_{t+1} \le t$, so $\{s_{t+1}, \dots, s_r\} \subseteq \{3, \dots, t\}$ has at most $2^t \le 2^{\sqrt{n}}$ possibilities. Finally, there are at most $2$ choices for whether $2 \in \Pi_{2, 1}(P)$. Hence for every $n \ge 1$,
$$F_{2, 1}(n) \le 2 \cdot Q(n) \cdot 2^{\sqrt{n}} \le 2^{2\sqrt{n}} e^{2\sqrt{n}} = \exp\bigl((2 + 2\log 2)\sqrt{n}\bigr) < \exp(4\sqrt{n}),$$
since $1 + \sqrt{n} \le 2\sqrt{n}$ for all $n \ge 1$ and $2 + 2\log 2 \approx 3.386 < 4$. Thus $B_1 = 4$.

### 4.2. Structural Lemmas for the Inductive Step ($k \ge 2$)

Fix $k \ge 2$ and assume that for all $1 \le j \le k - 1$ and all $m \ge 1$,
$$M_{j+1, j}(m) \le A_j m^{\beta_j} \qquad \text{and} \qquad \log F_{j+1, j}(m) \le B_j m^{\beta_j}. \tag{IH}$$

Let $P \subset \mathbb{R}^{k+1}$ have $|P| = n$. We first handle small $n < (k+1)^4$: since $k \ge 2$ gives $4 \cdot 2^{-k} \le 1$, we have $n^{2^{-k}} < (k+1)^{4 \cdot 2^{-k}} \le k + 1$, whence
$$M_{k+1, k}(n) \le n = n^{2^{-k}} n^{\beta_k} \le (k+1) n^{\beta_k} < A_k n^{\beta_k},$$
$$\log F_{k+1, k}(n) \le n \log 2 < (k+1) n^{\beta_k} < B_k n^{\beta_k}.$$
Henceforth assume **$n \ge (k+1)^4$**.

Set $T := n^{\beta_k} = n^{1 - 2^{-k}}$. Let $J := \max\{j \ge 0 : 2^j T < n\}$, and define the dyadic scales $S_j := 2^j T$ and intervals $I_j := (S_j, 2 S_j] \cap \mathbb{Z}$ for $0 \le j \le J$, which are pairwise disjoint and cover $(T, n] \cap \mathbb{Z}$.

For any $1 \le r \le k$ and $0 \le j \le J$, call an $r$-flat $F \subset \mathbb{R}^{k+1}$ **$(r, j)$-rich** (for $P$) if:
1. $|F \cap P| > \frac{r+1}{k+1} S_j$, and
2. every $(r-1)$-flat $G \subset F$ satisfies $|G \cap P| \le \frac{r}{r+1} |F \cap P|$.

Let $\mathcal{F}_{r, j}(P)$ be the set of all $(r, j)$-rich $r$-flats of $P$. Note that every $F \in \mathcal{F}_{r, j}(P)$ is spanned by $F \cap P$: since $n \ge (k+1)^4$ and $\beta_k \ge 3/4$, we have $S_j \ge (k+1)^3$, so $|F \cap P| > \frac{2}{k+1} (k+1)^3 = 2(k+1)^2 \ge 18 > 2$; for $r = 1$ this immediately gives two points on the line $F$, and for $r \ge 2$ condition (2) prevents $F \cap P$ from lying in any $(r-1)$-flat.

**Lemma 1 (Telescoping Decomposition).**
For every $0 \le j \le J$ and every spanned $k$-flat $H$ of $P$ with $|H \cap P| \in I_j$, there exists $r \in \{1, \dots, k\}$ and an $r$-flat $F \in \mathcal{F}_{r, j}(P)$ with $F \subseteq H$.

*Proof.* Set $F_k := H$, and recursively for $t = k, k-1, \dots, 1$, choose a $(t-1)$-flat $F_{t-1} \subset F_t$ maximizing $|F_{t-1} \cap P|$. Notice $|F_0 \cap P| = 1$. Let $r \in \{1, \dots, k\}$ be the largest index such that $|F_{r-1} \cap P| \le \frac{r}{r+1} |F_r \cap P|$. Such an index exists: if $|F_{t-1} \cap P| > \frac{t}{t+1} |F_t \cap P|$ held for all $t = k, \dots, 2$, then telescoping would give
$$|F_1 \cap P| > \frac{2}{3} \cdot \frac{3}{4} \cdots \frac{k}{k+1} |H \cap P| = \frac{2}{k+1} |H \cap P| > \frac{2}{k+1} S_j \ge 2(k+1)^2 > 2,$$
whence $|F_0 \cap P| = 1 \le \frac{1}{2} |F_1 \cap P|$, so $r = 1$ qualifies. By maximality of $r$, $|F_{t-1} \cap P| > \frac{t}{t+1} |F_t \cap P|$ for every $t \in \{r+1, \dots, k\}$, so telescoping yields
$$|F_r \cap P| \ge \frac{r+1}{k+1} |H \cap P| > \frac{r+1}{k+1} S_j.$$
By choice of $F_{r-1}$ as a maximum-size $(r-1)$-flat in $F_r$, every $(r-1)$-flat $G \subset F_r$ has $|G \cap P| \le |F_{r-1} \cap P| \le \frac{r}{r+1} |F_r \cap P|$. Thus $F_r \in \mathcal{F}_{r, j}(P)$ and $F_r \subseteq H$. $\square$

**Lemma 2 (Counting Rich $r$-Flats).**
For all $n \ge (k+1)^4$ and all $0 \le j \le J$:
1. For $r = 1$: $|\mathcal{F}_{1, j}(P)| < (k+1) \frac{n}{S_j} = (k+1) 2^{-j} n^{2^{-k}}$.
2. For $2 \le r \le k$: $|\mathcal{F}_{r, j}(P)| < \frac{(k+1)^{r+1}}{r+1} \left(\frac{n}{S_j}\right)^{r+1} = \frac{(k+1)^{r+1}}{r+1} 2^{-(r+1)j} n^{(r+1) 2^{-k}}$.

*Proof.*
(1) Put $m := \frac{2}{k+1} S_j$. Since $n \ge (k+1)^4$ and $\beta_k \ge 3/4$, we have $m \ge \frac{2}{k+1} n^{3/4} \ge 2\sqrt{n}$. Let $K := \lceil 2n / m \rceil$. Then $K - 1 < 2n/m \le \sqrt{n} \le m/2$, so $m - \frac{K-1}{2} > \frac{3}{4} m$. If $|\mathcal{F}_{1, j}(P)| \ge K$, pick $K$ distinct lines $L_1, \dots, L_K \in \mathcal{F}_{1, j}(P)$. Each contains $> m$ points of $P$ and any two meet in at most one point, so by Bonferroni's inequality,
$$n \ge \left|\bigcup_{i=1}^K (L_i \cap P)\right| \ge \sum_{i=1}^K |L_i \cap P| - \binom{K}{2} > K\left(m - \frac{K-1}{2}\right) > \frac{2n}{m} \cdot \frac{3}{4} m = \frac{3}{2} n,$$
a contradiction. Thus $|\mathcal{F}_{1, j}(P)| \le K - 1 < \frac{2n}{m} = (k+1) \frac{n}{S_j}$.

(2) Fix $F \in \mathcal{F}_{r, j}(P)$ with $m_F := |F \cap P| > \frac{r+1}{k+1} S_j$. We count ordered affinely independent $(r+1)$-tuples $(p_0, \dots, p_r)$ in $F \cap P$: there are $m_F$ choices for $p_0$, and for each $1 \le i \le r$, the previously chosen $i \le r$ points lie in some $(r-1)$-flat inside $F$, which by condition (2) contains at most $\frac{r}{r+1} m_F$ points of $F \cap P$, leaving at least $\frac{1}{r+1} m_F$ choices for $p_i$. Dividing by $(r+1)!$ for unordered sets, $F$ contains at least $\frac{m_F^{r+1}}{(r+1)!(r+1)^r}$ affinely independent $(r+1)$-subsets of $P$. Since every affinely independent $(r+1)$-subset spans a unique $r$-flat, these collections are pairwise disjoint across $F \in \mathcal{F}_{r, j}(P)$. Because $P$ has $\binom{n}{r+1} \le \frac{n^{r+1}}{(r+1)!}$ subsets of size $r + 1$,
$$|\mathcal{F}_{r, j}(P)| \cdot \frac{1}{(r+1)!(r+1)^r} \left(\frac{r+1}{k+1} S_j\right)^{r+1} < \frac{n^{r+1}}{(r+1)!},$$
and canceling $(r+1)!$ gives $|\mathcal{F}_{r, j}(P)| < \frac{(k+1)^{r+1}}{r+1} (n / S_j)^{r+1}$. $\square$

**Lemma 3 (Quotient Projection for a Fixed Spanned $r$-Flat).**
Fix $1 \le r \le k - 1$. For any $n$-point set $P \subset \mathbb{R}^{k+1}$ and any $r$-flat $F \subset \mathbb{R}^{k+1}$ spanned by $P$, define
$$\mathcal{S}(P, F) := \bigl\{\, |H \cap P| : H \text{ is a spanned } k\text{-flat of } P \text{ with } F \subseteq H \,\bigr\}.$$
Then:
1. $|\mathcal{S}(P, F)| \le M_{k+1-r,\, k-r}(n) \le A_{k-r} n^{\beta_{k-r}}$;
2. As $(P, F)$ ranges over all $n$-point sets $P \subset \mathbb{R}^{k+1}$ and all spanned $r$-flats $F$ of $P$, the number of distinct sets $\mathcal{S}(P, F)$ is at most
   $$2 n^2 \max_{1 \le m \le n} F_{k+1-r,\, k-r}(m) \le 2 n^2 \exp\bigl(B_{k-r} n^{\beta_{k-r}}\bigr).$$

*Proof.* Let $V \subset \mathbb{R}^{k+1}$ be a $(k + 1 - r)$-dimensional affine subspace meeting $F$ transversely at a single point $O = F \cap V$ (so $V \cong \mathbb{R}^{k+1-r}$), and let $\pi: \mathbb{R}^{k+1} \to V$ be the projection parallel to the direction $\operatorname{dir}(F)$, so $\pi(F) = \{O\}$. For each line $L \subset V$ passing through $O$, let $w(L) := |\pi^{-1}(L \setminus \{O\}) \cap P|$. Note $\sum_L w(L) = |P \setminus F| = n - |F \cap P|$.

Construct a point set $Q \subset V \cong \mathbb{R}^{k+1-r}$ of cardinality $m := 1 + |P \setminus F| \le n$ (since $|F \cap P| \ge r + 1 \ge 2$) as follows: put $O \in Q$, and then iterate over all lines $L \subset V$ with $w(L) > 0$, placing $w(L)$ points one by one on $L \setminus \{O\}$. When placing a point $q \in L \setminus \{O\}$, require $q$ to avoid every $t$-flat $G \subset V$ ($0 \le t \le k - r$) with $O \notin G$ spanned by $t + 1$ previously placed points of $Q$. Because any flat $G$ with $O \notin G$ cannot contain two points of the line $L$ (else $L \subset G$ and $O \in G$), each such $G$ meets $L$ in at most one point; hence only finitely many points of $L \setminus \{O\}$ are forbidden, and $q$ exists.

We examine all $(k - r)$-flats $H' \subset V$ spanned by $Q$:
- **Case $O \notin H'$.** We claim $|H' \cap Q| = k - r + 1$. Otherwise, $H' \cap Q$ contains a minimal affinely dependent subset $D$ of size $|D| \le k - r + 2$. Let $q \in D$ be the last point of $D$ placed during the construction. By minimality of $D$, $D \setminus \{q\}$ is affinely independent and spans a flat $G = \operatorname{aff}(D \setminus \{q\}) \subseteq H'$ of dimension $|D| - 2 \le k - r$ with $O \notin G$ and $q \in G$, contradicting our choice of $q$. Thus every spanned $(k-r)$-flat $H' \subset V$ with $O \notin H'$ has size exactly $k - r + 1$.
- **Case $O \in H'$.** We claim the map $H \mapsto \pi(H)$ is a bijection between spanned $k$-flats $H \supseteq F$ of $P$ and spanned $(k-r)$-flats $H' \ni O$ of $Q$, satisfying $|H \cap P| = |F \cap P| - 1 + |H' \cap Q|$. Indeed, if $H \supseteq F$ is spanned by $P$, then $H \cap P$ contains $k + 1$ affinely independent points, at most $r + 1$ of which lie in $F$, so at least $k - r$ points lie in $(H \setminus F) \cap P$ and project to points whose spans with $O$ generate $\pi(H)$ (giving $k - r + 1$ affinely independent points of $Q$ in $\pi(H)$). Conversely, if $H' \ni O$ is spanned by $O$ together with $k - r$ points of $Q \setminus \{O\}$ on lines $L_1, \dots, L_{k-r}$ with $w(L_i) > 0$, then picking $p_i \in \pi^{-1}(L_i \setminus \{O\}) \cap P$ together with $r + 1$ affinely independent points of $F \cap P$ yields $(r + 1) + (k - r) = k + 1$ affinely independent points of $P$ spanning $H = \pi^{-1}(H') \supseteq F$. Moreover,
  $$|H \cap P| = |F \cap P| + \sum_{L \subset H',\, O \in L} w(L) = |F \cap P| - 1 + |H' \cap Q|.$$

Writing $s_0 := |F \cap P| - 1$, it follows that $\mathcal{S}(P, F) - s_0 \subseteq \Pi_{k+1-r,\, k-r}(Q)$, so $|\mathcal{S}(P, F)| \le M_{k+1-r,\, k-r}(m) \le M_{k+1-r,\, k-r}(n)$ (adding $n - m$ generic points preserves existing flat sizes) and $|\mathcal{S}(P, F)| \le A_{k-r} m^{\beta_{k-r}} \le A_{k-r} n^{\beta_{k-r}}$ by (IH). Furthermore, the two sets $\mathcal{S}(P, F) - s_0$ and $\Pi_{k+1-r,\, k-r}(Q)$ can differ only at the single integer $k - r + 1$ (from Case $O \notin H'$). Therefore $\mathcal{S}(P, F)$ is completely determined by $|F \cap P| \in \{1, \dots, n\}$, $m \in \{1, \dots, n\}$, the set $\Pi_{k+1-r,\, k-r}(Q)$ (at most $F_{k+1-r,\, k-r}(m)$ choices), and the single bit recording whether $|F \cap P| + k - r \in \mathcal{S}(P, F)$. Multiplying these counts gives (2) by (IH). $\square$

### 4.3. Completing the Inductive Step for $M_{k+1, k}(n)$ and $F_{k+1, k}(n)$

By Lemma 1, for each $0 \le j \le J$,
$$\Pi_{k+1, k}(P) \cap I_j = U_{k, j} \cup \bigcup_{r=1}^{k-1} U_{r, j}, \tag{2}$$
where $U_{k, j} := \{|H \cap P| : H \in \mathcal{F}_{k, j}(P)\} \cap I_j$ and $U_{r, j} := \bigcup_{F \in \mathcal{F}_{r, j}(P)} (\mathcal{S}(P, F) \cap I_j)$ for $1 \le r \le k - 1$ (the reverse inclusion holds because every $H \in \mathcal{F}_{k, j}(P)$ is spanned by $P$ and every element of $\mathcal{S}(P, F)$ arises from a spanned $k$-flat of $P$).

Observe the key **dyadic exponent inequalities** (using $1 - \beta_k = 2^{-k}$):
- For $r = 1$: $2^{-k} + \beta_{k-1} = 2^{-k} + (1 - 2^{-(k-1)}) = 1 - 2^{-k} = \beta_k$.
- For $2 \le r \le k - 1$: $(r+1) 2^{-k} + \beta_{k-r} = 1 + 2^{-k}((r+1) - 2^r) \le 1 - 2^{-k} = \beta_k$, because $2^r \ge r + 2$ for all $r \ge 2$ (with equality at $r = 2$).
- For $r = k$: $(k+1) 2^{-k} \le 1 - 2^{-k} = \beta_k$, because $k + 2 \le 2^k$ for all $k \ge 2$ (with equality at $k = 2$).

**Inductive bound on $M_{k+1, k}(n)$.**
The elements of $\Pi_{k+1, k}(P)$ in $[1, T]$ number at most $\lfloor T \rfloor \le n^{\beta_k}$. Summing (2) over $0 \le j \le J$ and applying Lemmas 2 and 3 together with the exponent inequalities above and $\sum_{j=0}^\infty 2^{-j} = 2$, $\sum_{j=0}^\infty 2^{-(r+1)j} < 2$:
$$\begin{aligned}
|\Pi_{k+1, k}(P)| &\le n^{\beta_k} + \sum_{j=0}^J |U_{k, j}| + \sum_{r=1}^{k-1} \sum_{j=0}^J |\mathcal{F}_{r, j}(P)| \cdot A_{k-r} n^{\beta_{k-r}} \\
&\le \left(1 + 2(k+1)^k + 2(k+1) A_{k-1} + \sum_{r=2}^{k-1} \frac{2(k+1)^{r+1}}{r+1} A_{k-r}\right) n^{\beta_k} = A_k n^{\beta_k}.
\end{aligned}$$

**Inductive bound on $\log F_{k+1, k}(n)$.**
We bound the number of possible choices for $\Pi_{k+1, k}(P) \cap [1, T]$ and for each $U_{r, j}$ ($1 \le r \le k$, $0 \le j \le J$):

1. *Small sizes $\le T$:* $\Pi_{k+1, k}(P) \cap [1, T]$ has at most $2^{\lfloor T \rfloor} \le \exp(n^{\beta_k})$ choices.

2. *Top-level non-degenerate flats ($r = k$):* Fix $0 \le j \le J$. Put $M_j := |I_j| \le S_j + 1 \le 2 S_j = 2^{j+1} n^{\beta_k} =: M_j^*$, and let $K_j := \lfloor (k+1)^k 2^{-(k+1)j} n^{(k+1) 2^{-k}} \rfloor$ and $K_j^* := (k+1)^k 2^{-(k+1)j} n^{\beta_k}$. Since $(k+1) 2^{-k} \le \beta_k$, we have $K_j \le K_j^*$, and by Lemma 2, $|U_{k, j}| \le K_j$.
   Set $j_0 := \max\bigl(0, \lceil \frac{k \log_2(k+1) - 1}{k+2} \rceil\bigr)$. Notice $j_0 \le \frac{k \log_2(k+1) - 1}{k+2} + 1 < 1 + \log_2(k+1)$, so $2^{j_0 + 1} < 4(k+1)$.
   - For $0 \le j < j_0$: the number of subsets $U_{k, j} \subseteq I_j$ is at most $2^{M_j} \le 2^{M_j^*} = \exp(2^{j+1} (\log 2) n^{\beta_k})$. Summing over $0 \le j < j_0$ contributes at most $2^{j_0 + 1} (\log 2) n^{\beta_k} < 4(k+1) n^{\beta_k}$ to $\log F_{k+1, k}(n)$.
   - For $j \ge j_0$: by definition of $j_0$, $K_j^* \le M_j^*$. We use the elementary binomial-tail bound: for any integers $M \ge 1$ and $1 \le K \le M$, setting $x = K/M \in (0, 1]$ gives
     $$\sum_{i=0}^K \binom{M}{i} \le x^{-K} (1 + x)^M \le x^{-K} e^{Mx} = \left(\frac{e M}{K}\right)^K.$$
     Note that $x \mapsto x \log(e M_j^* / x)$ is increasing on $(0, M_j^*]$ (its derivative is $\log(M_j^*/x) \ge 0$). If $K_j = 0$ or $M_j = 0$, the number of choices for $U_{k, j}$ is $1$ ($\log 1 = 0$). If $1 \le K_j \le M_j$, then $\log \sum_{i=0}^{K_j} \binom{M_j}{i} \le K_j \log(e M_j^* / K_j) \le K_j^* \log(e M_j^* / K_j^*)$. If $M_j < K_j$, then $\log \sum_{i=0}^{M_j} \binom{M_j}{i} = M_j \log 2 < M_j \log(e M_j^* / M_j) \le K_j^* \log(e M_j^* / K_j^*)$ because $M_j < K_j \le K_j^* \le M_j^*$. Hence in all cases,
     $$\log\bigl(\text{\# choices for } U_{k, j}\bigr) \le K_j^* \log\!\left(\frac{e M_j^*}{K_j^*}\right) = (k+1)^k n^{\beta_k} \cdot 2^{-(k+1)j} \Bigl(1 + \bigl((k+2)j + 1\bigr)\log 2 - k\log(k+1)\Bigr).$$
     Notice the factor $n^{\beta_k}$ cancels inside the logarithm! Dropping $-k\log(k+1) < 0$ and using $\sum_{j=0}^\infty 2^{-(k+1)j} \le 2$ and $\sum_{j=0}^\infty j \cdot 2^{-(k+1)j} = \frac{2^{k+1}}{(2^{k+1}-1)^2} < 1$ (for $k \ge 2$), the sum over all $j \ge j_0$ is at most
     $$(k+1)^k n^{\beta_k} \bigl(2(1 + \log 2) + (k+2)\log 2\bigr) < (k+6)(k+1)^k n^{\beta_k}.$$

3. *Degenerate flats ($1 \le r \le k - 1$):* Fix $1 \le r \le k - 1$ and $0 \le j \le J$, and let $N_{r, j}$ be the upper bound on $|\mathcal{F}_{r, j}(P)|$ from Lemma 2. By Lemma 3(2), each $F \in \mathcal{F}_{r, j}(P)$ yields one of at most $L_r := 2 n^2 \exp(B_{k-r} n^{\beta_{k-r}})$ possible sets $\mathcal{S}(P, F)$. Including the empty set as one additional option per slot, the union $U_{r, j}$ has at most $(L_r + 1)^{\lfloor N_{r, j} \rfloor} \le \bigl(3 n^2 \exp(B_{k-r} n^{\beta_{k-r}})\bigr)^{N_{r, j}}$ possibilities. For every $n \ge 1$, $\log(3 n^2) \le 4 n^{1/2} \le 4 n^{\beta_{k-r}}$ (at $n = 1$, $\log 3 < 4$; for $n \ge 1$, $\frac{d}{dn}(4\sqrt{n} - \log 3 - 2\log n) = \frac{2}{\sqrt{n}} - \frac{2}{n} \ge 0$). Thus
   $$\log\bigl(\text{\# choices for } U_{r, j}\bigr) \le N_{r, j} (B_{k-r} + 4) n^{\beta_{k-r}}.$$
   By Lemma 2 and the dyadic exponent inequalities, summing over $0 \le j \le J$ contributes at most $2(k+1)(B_{k-1} + 4) n^{\beta_k}$ for $r = 1$ and at most $\frac{2(k+1)^{r+1}}{r+1}(B_{k-r} + 4) n^{\beta_k}$ for $2 \le r \le k - 1$.

Summing the log-counts from (1), (2), and (3) yields $\log F_{k+1, k}(n) \le B_k n^{\beta_k}$. This completes the induction and the proof of the upper bounds in Theorem 2. $\square$

---

## 5. Proof of the Lower Bounds in Theorem 2

By Theorem 1, it suffices to construct point sets in $\mathbb{R}^{k+1}$.

### 5.1. The Case $k = 1$ (Lines in $\mathbb{R}^2$)

For $n \ge 3$, set $m := \lfloor (\sqrt{8n+1} - 1)/2 \rfloor$. Then $m \ge 2$ and $m(m+1)/2 \le n$, so $\sum_{i=2}^m i = \frac{m(m+1)}{2} - 1 \le n - 1$. Place $O = (0, 0) \in \mathbb{R}^2$. For any subset $S \subseteq \{2, 3, \dots, m\}$, place $i$ points on a distinct open ray $R_i$ from $O$ in the upper half-plane $\{y > 0\}$ for each $i \in S$, and $q := n - 1 - \sum_{i \in S} i \ge 0$ points on $q$ additional distinct open rays in $\{y > 0\}$ (so all rays lie on pairwise distinct lines through $O$), choosing distances along the rays sequentially so that each new point avoids all lines not through $O$ spanned by earlier points. Then every line not through $O$ has size $2$, while the lines through $O$ of size $\ge 3$ are precisely the rays $R_i$ ($i \in S$) of size $i + 1$. Thus $\Pi_{2, 1}(P_S) \cap \{3, \dots, m+1\} = \{i + 1 : i \in S\}$ for every $S \subseteq \{2, \dots, m\}$ (including the edge case $n = 3, S = \{2\}$ where all $3$ points lie on $R_2$ and $\Pi_{2, 1}(P_{\{2\}}) = \{3\}$). Hence all $2^{m - 1}$ subsets $S$ yield distinct line-size sets, giving $F_{2, 1}(n) \ge 2^{m - 1}$ for all $n \ge 3$. Moreover, for all $n \ge 4$, taking $S = \{2, \dots, m\}$ produces at least two distinct rays (either $m \ge 3$ gives $|S| \ge 2$, or $n \in \{4, 5\}$ gives $m = 2$ and $q = n - 3 \ge 1$), so a $2$-point line exists and $\Pi_{2, 1}(P_S) = \{2, 3, \dots, m + 1\}$, yielding $M_{2, 1}(n) \ge m$ for all $n \ge 4$ (while $M_{2, 1}(3) = 1$).

### 5.2. The General Mixed-Radix Star Construction for All $k \ge 2$

Fix $k \ge 2$ and integers $a_1, \dots, a_k \ge 2$. Set $M := k + 1$, $R_0 := 1$, and $R_r := k a_r R_{r-1}$ for $1 \le r \le k - 1$ (so $R_r = k^r \prod_{j=1}^r a_j$). Define the index box
$$\mathcal{I} := \{1, \dots, a_1 - 1\} \times \{1, \dots, a_2 - 1\} \times \dots \times \{1, \dots, a_{k-1} - 1\} \times \{1, \dots, a_k\},$$
of cardinality $|\mathcal{I}| = a_k \prod_{r=1}^{k-1} (a_r - 1)$. Suppose $n$ satisfies the point-budget inequality
$$N_{\max} := 1 + \sum_{r=1}^{k-1} \sum_{i=1}^{a_r - 1} M i R_{r-1} + \sum_{i=1}^{a_k} M i R_{k-1} + |\mathcal{I}| \le n. \tag{3}$$

We construct, for EVERY subset $S \subseteq \mathcal{I}$, an $n$-point set $P_S \subset \mathbb{R}^{k+1}$ whose hyperplane-size set $\Pi_{k+1, k}(P_S)$ recovers $S$ uniquely.

**Step 1 (Weighted base configuration in $\{x_{k+1} = 1\} \cong \mathbb{R}^k$).**
Choose $N_X := a_k + \sum_{r=1}^{k-1}(a_r - 1)$ distinct points on the moment curve $\{(t, t^2, \dots, t^k, 1) : t \in \mathbb{R}\}$ in the affine hyperplane $H_1 := \{x_{k+1} = 1\} \cong \mathbb{R}^k$. By the Vandermonde determinant, these points are in general position in $\mathbb{R}^k$ (every subset of size $\le k + 1$ is affinely independent). Partition them into $k$ blocks $X_1, \dots, X_k$ with $|X_r| = a_r - 1$ ($1 \le r \le k - 1$) and $|X_k| = a_k$, and assign weights
$$w(x_{r, i}) := M \cdot i \cdot R_{r-1} \qquad (x_{r, i} \in X_r).$$
Write $X := X_1 \cup \dots \cup X_k$. For each tuple $\mathbf{i} = (i_1, \dots, i_k) \in \mathcal{I}$, the $k$ points $\{x_{1, i_1}, \dots, x_{k, i_k}\}$ span a unique $(k-1)$-flat $L_{\mathbf{i}} \subset H_1$ with $L_{\mathbf{i}} \cap X = \{x_{1, i_1}, \dots, x_{k, i_k}\}$.

**Step 2 (Signal points $Z_S$ and leftover points $Q'$ in $H_1$).**
Order $S$ arbitrarily. For each $\mathbf{i} \in S$ in turn, choose a point $z_{\mathbf{i}} \in L_{\mathbf{i}}$ avoiding every proper affine subspace $F \cap L_{\mathbf{i}}$ where $F \subset H_1$ is a flat of dimension $\le k - 1$ spanned by previously placed points of $X \cup Z_{\text{prev}}$ with $F \ne L_{\mathbf{i}}$. (Each such $F \cap L_{\mathbf{i}}$ has dimension $\le k - 2$, and a real $(k-1)$-flat cannot be covered by finitely many proper affine subspaces.) Assign weight $w(z_{\mathbf{i}}) := 1$.

Let $q := n - 1 - \sum_{x \in X} w(x) - |S| \ge 0$ (by (3)). Choose $q$ further points $Q' = \{q_1, \dots, q_q\} \subset H_1$ sequentially so that each $q_t$ avoids every flat of dimension $\le k - 1$ spanned by previously placed points of $X \cup Z_S \cup Q'_{\text{prev}}$, and assign weight $w(q_t) := 1$.

**Claim (Circuit Classification in $H_1$).**
*Every $(k-1)$-flat $L \subset H_1$ spanned by $V := X \cup Z_S \cup Q'$ either equals $L_{\mathbf{i}}$ for some $\mathbf{i} \in S$ (in which case $L \cap V = \{x_{1, i_1}, \dots, x_{k, i_k}, z_{\mathbf{i}}\}$), or satisfies $|L \cap V| = k$.*

*Proof of Claim.* Let $D \subseteq V$ be any minimal affinely dependent subset (circuit) of size $|D| \le k + 1$. Since $X$ is in general position, $D \not\subseteq X$. Let $v^*$ be the last point of $D$ in the placement order ($X$, then $Z_S$, then $Q'$). By minimality of $D$, $D \setminus \{v^*\}$ is affinely independent and spans a flat $F := \operatorname{aff}(D \setminus \{v^*\}) \subset H_1$ of dimension $|D| - 2 \le k - 1$ containing $v^*$. If $v^* \in Q'$, this contradicts the choice of $v^*$ avoiding all flats of dimension $\le k - 1$ spanned by earlier points. Hence $v^* = z_{\mathbf{i}} \in Z_S$ for some $\mathbf{i} \in S$. By the choice of $z_{\mathbf{i}}$, $z_{\mathbf{i}} \in F$ forces $F = L_{\mathbf{i}}$, which requires $\dim F = k - 1$, hence $|D| = k + 1$, and $D \setminus \{z_{\mathbf{i}}\} \subseteq L_{\mathbf{i}} \cap (X \cup Z_{\text{prev}}) = \{x_{1, i_1}, \dots, x_{k, i_k}\}$, so $D = \{x_{1, i_1}, \dots, x_{k, i_k}, z_{\mathbf{i}}\}$. Consequently, no flat $L \notin \{L_{\mathbf{i}} : \mathbf{i} \in S\}$ can contain $k + 1$ points of $V$, and no $L_{\mathbf{i}}$ ($\mathbf{i} \in S$) can contain any point of $V$ outside $\{x_{1, i_1}, \dots, x_{k, i_k}, z_{\mathbf{i}}\}$. $\square$

**Step 3 (Generic lift from $H_1$ to $P_S \subset \mathbb{R}^{k+1}$).**
Put $O = (0, \dots, 0) \in P_S$. For each $v \in V \subset H_1$, place $w(v)$ distinct points sequentially on the open ray $R(v) = \{t v : t > 0\} \subset \mathbb{R}^{k+1}$, choosing each point to avoid every flat $G \subset \mathbb{R}^{k+1}$ of dimension $\le k$ with $O \notin G$ spanned by previously placed points of $P_S$. (Since $O \notin G$, $G \cap R(v)$ has at most one point.) Then $|P_S| = 1 + \sum_{v \in V} w(v) = n$. By the same minimal-circuit argument as in Lemma 3, every spanned $k$-flat $H$ of $P_S$ with $O \notin H$ satisfies $|H \cap P_S| = k + 1$. Meanwhile, every spanned $k$-flat $H$ of $P_S$ with $O \in H$ corresponds to a $(k-1)$-flat $L = H \cap H_1$ spanned by $V$, with $|H \cap P_S| = 1 + \sum_{v \in L \cap V} w(v)$.

**Step 4 (Zero-collision mixed-radix separation).**
For each $\mathbf{i} = (i_1, \dots, i_k) \in \mathcal{I}$, define the **signal size**
$$\Sigma(\mathbf{i}) := 2 + M \sum_{r=1}^k i_r R_{r-1}.$$
Because $1 \le i_r < a_r < k a_r = R_r / R_{r-1}$ for $1 \le r \le k - 1$, the map $\mathbf{i} \mapsto \Sigma(\mathbf{i})$ is injective on $\mathcal{I}$.
- If $\mathbf{i} \in S$, the hyperplane $H_{\mathbf{i}} := \operatorname{span}(O, L_{\mathbf{i}})$ contains $O$, $z_{\mathbf{i}}$, and $\{x_{1, i_1}, \dots, x_{k, i_k}\}$, so $|H_{\mathbf{i}} \cap P_S| = 1 + 1 + M \sum_{r=1}^k i_r R_{r-1} = \Sigma(\mathbf{i}) \in \Pi_{k+1, k}(P_S)$.
- Conversely, suppose some spanned $k$-flat $H$ of $P_S$ satisfies $|H \cap P_S| = \Sigma(\mathbf{i})$ for some $\mathbf{i} \in \mathcal{I}$. We prove $\mathbf{i} \in S$:
  1. If $O \notin H$, then $|H \cap P_S| = k + 1 = M \equiv 0 \pmod M$, whereas $\Sigma(\mathbf{i}) \equiv 2 \pmod M$ and $M = k + 1 \ge 3$, a contradiction.
  2. Thus $O \in H$ and $L := H \cap H_1$ is spanned by $V$. If $L = L_{\mathbf{j}}$ for some $\mathbf{j} \in S$, then $\Sigma(\mathbf{j}) = |H \cap P_S| = \Sigma(\mathbf{i})$, so $\mathbf{i} = \mathbf{j} \in S$ by injectivity of $\Sigma$.
  3. Otherwise, by the Claim, $|L \cap V| = k$. Let $t := |L \cap (Z_S \cup Q')| \in \{0, 1, \dots, k\}$. Then $L \cap X$ has $k - t$ points, and
     $$|H \cap P_S| = 1 + t + \sum_{x \in L \cap X} w(x) \equiv 1 + t \pmod M.$$
     Since $|H \cap P_S| = \Sigma(\mathbf{i}) \equiv 2 \pmod{k+1}$ and $0 \le t \le k$, we must have $t = 1$. Thus $|L \cap X| = k - 1$ and
     $$\sum_{x \in L \cap X} \frac{w(x)}{M} = \sum_{r=1}^k i_r R_{r-1}. \tag{4}$$
  4. Since $|L \cap X| = k - 1$ and there are $k$ disjoint blocks $X_1, \dots, X_k$, by the pigeonhole principle there exists $r^* \in \{1, \dots, k\}$ such that $L \cap X_{r^*} = \emptyset$. Observe that for every $2 \le s \le k$, every weight $w(x)/M$ with $x \in X_1 \cup \dots \cup X_{s-1}$ is at most $(a_{s-1} - 1) R_{s-2}$ (since $(a_j - 1) R_{j-1} < k a_j R_{j-1} = R_j \le (a_{j+1} - 1) R_j$ for $a_{j+1} \ge 2$). Hence the total contribution of any $\le k - 1$ points from $X_1 \cup \dots \cup X_{s-1}$ to the left-hand side of (4) is at most
     $$(k - 1)(a_{s-1} - 1) R_{s-2} < k a_{s-1} R_{s-2} = R_{s-1}. \tag{5}$$
     - If $r^* = k$: all $k - 1$ points of $L \cap X$ lie in $X_1 \cup \dots \cup X_{k-1}$, so by (5) the LHS of (4) is $< R_{k-1}$, whereas the RHS is $\ge i_k R_{k-1} \ge R_{k-1}$, a contradiction.
     - If $r^* = 1$: every term on the LHS of (4) is a multiple of $R_1$, whereas the RHS satisfies $\text{RHS} \equiv i_1 \in \{1, \dots, a_1 - 1\} \not\equiv 0 \pmod{R_1}$ (since $R_1 = k a_1 > a_1 - 1$), a contradiction.
     - If $2 \le r^* \le k - 1$: reducing (4) modulo $R_{r^*}$, all terms from $X_{r^*+1}, \dots, X_k$ vanish and $L \cap X_{r^*} = \emptyset$, so by (5) the remainder of the LHS modulo $R_{r^*}$ lies in $[0, R_{r^*-1} - 1]$. On the RHS, $\sum_{r=1}^{r^*} i_r R_{r-1} \ge i_{r^*} R_{r^*-1} \ge R_{r^*-1}$, while $\sum_{r=1}^{r^*} i_r R_{r-1} < a_{r^*} R_{r^*-1} < k a_{r^*} R_{r^*-1} = R_{r^*}$, so the remainder of the RHS modulo $R_{r^*}$ lies in $[R_{r^*-1}, R_{r^*} - 1]$, a contradiction!

Therefore $\Pi_{k+1, k}(P_S) \cap \Sigma(\mathcal{I}) = \Sigma(S)$ for EVERY $S \subseteq \mathcal{I}$. Thus $F_{k+1, k}(n) \ge 2^{|\mathcal{I}|}$ and (taking $S = \mathcal{I}$) $M_{k+1, k}(n) \ge |\mathcal{I}|$.

**Step 5 (Explicit choice of $a_1, \dots, a_k$).**
Using $\sum_{i=1}^{a_r - 1} i \le a_r^2 / 2$, $\sum_{i=1}^{a_k} i = a_k(a_k + 1)/2 \le a_k^2$, and $|\mathcal{I}| \le a_1 \cdots a_{k-1} a_k^2 \le k^{k-1} a_1 \cdots a_{k-1} a_k^2$:
$$N_{\max} \le 1 + \frac{k+1}{2} \sum_{r=1}^{k-1} k^{r-1} a_1 \cdots a_{r-1} a_r^2 + (k + 2) k^{k-1} a_1 \cdots a_{k-1} a_k^2.$$
Set $B := \frac{n - 1}{k(k+2)}$, and define
$$x_r := \frac{B^{2^{-r}}}{k^{1 - 2^{-(r-1)}}}, \qquad a_r := \lfloor x_r \rfloor \qquad (1 \le r \le k).$$
Direct exponent arithmetic verifies the exact identity $k^{r-1} x_1 \cdots x_{r-1} x_r^2 = B$ for every $1 \le r \le k$:
- The exponent of $B$ is $\sum_{j=1}^{r-1} 2^{-j} + 2 \cdot 2^{-r} = (1 - 2^{-(r-1)}) + 2^{-(r-1)} = 1$.
- The exponent of $k$ is $(r-1) - \sum_{j=1}^{r-1}(1 - 2^{-(j-1)}) - 2(1 - 2^{-(r-1)}) = \sum_{j=0}^{r-2} 2^{-j} - 2 + 2^{-(r-2)} = 0$.

Since $a_r \le x_r$, we have $k^{r-1} a_1 \cdots a_{r-1} a_r^2 \le B$ for every $r = 1, \dots, k$, and therefore
$$N_{\max} \le 1 + \left(\frac{k+1}{2}(k-1) + (k+1) + 1\right) B = 1 + \frac{k^2 + 2k + 3}{2} B \le 1 + k(k+2) B = n$$
(as $k^2 + 2k + 3 \le 2k^2 + 4k$ for all $k \ge 1$).

Whenever $B \ge (2k)^{2^k}$ (i.e., $n \ge 1 + k(k+2)(2k)^{2^k}$), we have $x_r \ge B^{2^{-k}} / k \ge 2$ for every $1 \le r \le k$, so $a_r \ge 2$. Moreover, for any real $x \ge 2$, $\lfloor x \rfloor - 1 \ge x / 3$ (for $2 \le x < 3$, $\lfloor x \rfloor - 1 = 1 > x/3$; for $x \ge 3$, $\lfloor x \rfloor - 1 > x - 2 \ge x/3$) and $\lfloor x \rfloor > x/3$. Hence
$$|\mathcal{I}| = a_k \prod_{r=1}^{k-1} (a_r - 1) \ge 3^{-k} \prod_{r=1}^k x_r = \frac{B^{1 - 2^{-k}}}{3^k\, k^{k - 2 + 2^{-(k-1)}}}.$$

### 5.3. Sharpened Constants for Planes in $\mathbb{R}^3$ ($k = 2$)

For $k = 2$ (planes in $\mathbb{R}^3$), the general construction simplifies further:
1. **For $F_{3, 2}(n)$:** Setting $M = 2$ and $R_1 = a_1$ (no extra padding factor $k = 2$ is needed because in Step 4 with $t = 1$, $L \cap X$ contains only $k - 1 = 1$ point!) suffices. Indeed, any non-origin plane has size $3$ (odd); any non-target plane through $O$ has $t \in \{0, 1, 2\}$ points of $Z_S \cup Q'$: $t = 0$ gives $1 + \text{even}$ (odd), $t = 2$ gives $1 + 2 = 3$ (odd), and $t = 1$ gives either $2 + 2i \le 2a_1 < 2a_1 + 4$ (from $X_1$) or $2 + 2j a_1 \equiv 2 \pmod{2a_1}$ (from $X_2$), whereas every signal size $\Sigma(i, j) = 2 + 2i + 2j a_1$ ($1 \le i \le a_1 - 1$, $1 \le j \le a_2$) is even, $\ge 2a_1 + 4$, and $\not\equiv 2 \pmod{2a_1}$. The exact point budget is
   $$N_{\max}(a_1, a_2) = 1 + (a_1 - 1) a_1 + a_1 a_2 (a_2 + 1) + (a_1 - 1) a_2.$$
   Choosing $a_1 \sim \sqrt{n / 3}$ and $a_2 \sim (4n / 3)^{1/4}$ gives $a_1^2 + a_1 a_2^2 \sim n/3 + 2n/3 = n$ and
   $$|\mathcal{I}| = (a_1 - 1) a_2 = \left(\left(\frac{4}{27}\right)^{1/4} - o(1)\right) n^{3/4} \approx 0.620403\, n^{3/4}.$$
   At $(a_1, a_2) = (3, 2)$, $N_{\max} = 29$ and $|\mathcal{I}| = 4$, giving $16$ explicit integer point sets in $\mathbb{Z}^3$ with pairwise distinct plane-size sets.
2. **For $M_{3, 2}(n)$:** We need no signal points $Z_S$ or parity factor $M = 2$: place weights $1, 2, \dots, a_1$ and $a_1, 2a_1, \dots, a_2 a_1$ on $a_1 + a_2$ general-position rays through $O$ in $\mathbb{R}^3$. The pairwise sums include every integer in $[a_1 + 1, a_1(a_2 + 1)]$, giving at least $a_1 a_2$ distinct plane sizes on $1 + \frac{a_1(a_1+1)}{2} + a_1 \frac{a_2(a_2+1)}{2}$ points. Choosing $a_1 \sim \sqrt{2n/3}$ and $a_2 \sim (8n/3)^{1/4}$ uses $n/3 + 2n/3 + O(n^{3/4})$ points and produces
   $$M_{3, 2}(n) \ge \left(\left(\frac{32}{27}\right)^{1/4} - o(1)\right) n^{3/4} \approx 1.043404\, n^{3/4}.$$
   At $(a_1, a_2) = (3, 3)$, this uses $n = 25$ points and produces $12$ distinct plane sizes $\{3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16\}$, strictly exceeding the planar line-size maximum $M_{2, 1}(25) = \lfloor \sqrt{103} \rfloor - 2 = 8$. $\square$

---

## 6. Computational Verification

All proofs of Theorems 1 and 2 are complete hand proofs for all $n$ and all $1 \le k < d$; nothing in the theorems depends on computation. Two independent pure-Python standard-library scripts (`verify_all.py` using exact Bareiss determinants and canonical integer normal vectors; `verify_independent.py` using exact `fractions.Fraction` Gaussian elimination and nullspace computation) check:
1. Exact integer and rational $\mathbb{Z}^3$ / $\mathbb{Q}^3$ realizations of all $16$ subsets $S \subseteq \mathcal{I}$ at $k = 2$, $(a_1, a_2) = (3, 2)$, $n = 29$ (and $5$ representative subsets at $(4, 2)$, $n = 43$), confirming every non-origin plane has size $3$ and $\Pi_{3, 2}(P_S) \cap \Sigma(\mathcal{I}) = \Sigma(S)$.
2. Exact integer $\mathbb{Z}^4$ generic-lift check for $k = 3$ on $14$ points.
3. Exhaustive mixed-radix zero-collision check for $k = 2, 3, 4, 5$.
4. Exact integer verification of Dimension Collapse ($\mathbb{R}^3 \to \mathbb{R}^2$ for $k = 1$; $\mathbb{R}^4 \to \mathbb{R}^3$ for $k = 2$) and the Lemma 3 quotient-projection bijection ($k = 2, r = 1$).
5. Exact $25$-point $\mathbb{Z}^3$ and $\mathbb{Q}^3$ verification of $M_{3, 2}(25) \ge 12 > 8 = M_{2, 1}(25)$.
6. Positive controls against OEIS A401948 ($1 \le n \le 20$), exact $Q(n) \le e^{2\sqrt{n}}$ ($n \le 500$), all analytic inequalities, and exact recursive constants $A_k, B_k$.
7. Negative controls: dropping the radix guard causes an explicit collision; reducing $M$ to $2$ at $k = 3$ fails to isolate $t = 1$; a non-generic injective projection $\mathbb{R}^4 \to \mathbb{R}^3$ distorts $\Pi_{4, 2}(P)$; perturbing a signal point off $L_{1, 1}$ removes $\Sigma(1, 1)$ from $\Pi_{3, 2}(P)$; and testing a false sub-optimal exponent $0.74 < 3/4$ diverges as $n$ grows to $10^{12}$.

---

## 7. Open Questions and Limits

- **Exact leading constants:** Our proof establishes the exact dyadic exponent $\beta_k = 1 - 2^{-k}$ for both $M_{d, k}(n)$ and $\log F_{d, k}(n)$ for every $1 \le k < d$, but leaves open the exact leading constants $\lim_{n \to \infty} M_{k+1, k}(n) / n^{1 - 2^{-k}}$ and $\lim_{n \to \infty} (\log F_{k+1, k}(n)) / n^{1 - 2^{-k}}$ for $k \ge 2$ (for $k = 2$, our bounds bracket $M_{3, 2}(n) / n^{3/4} \in [1.043, 37]$ and $\log F_{3, 2}(n) / n^{3/4} \in [0.430, 133]$).
- **Exact realizability criterion for $k \ge 2$:** Unlike $k = 1$ (where Manyama's inequality $\sum (s_i - i + 1)_+ \le n$ characterizes realizable sets), an exact necessary-and-sufficient combinatorial characterization of realizable plane-size sets $\Pi_{3, 2}(P)$ remains open.
- **No human review:** This proof and its verification scripts were drafted by Google Gemini in Antigravity at Daniel Seijo's request and have not been reviewed by a human mathematician.
