# Erdős Problem #607: Higher-Dimensional $k$-Flat and Hyperplane Size Sets

This repository contains a complete, self-contained hand proof and two independent pure-Python verification suites resolving the higher-dimensional $k$-flat and hyperplane generalization of Erdős Problem #607.

## Main Results
For $1 \le k < d$ and $n$-point sets $P \subset \mathbb{R}^d$, let $\Pi_{d, k}(P)$ be the set of cardinalities $|H \cap P|$ of all spanned $k$-flats $H$ of $P$, $M_{d, k}(n) = \max_{|P|=n} |\Pi_{d, k}(P)|$, and $F_{d, k}(n) = |\{\Pi_{d, k}(P) : |P| = n\}|$.
- **Theorem 1 (Dimension Collapse):** $M_{d, k}(n) = M_{k+1, k}(n)$ and $F_{d, k}(n) = F_{k+1, k}(n)$ for all $d \ge k + 1$ and all $n \ge 1$.
- **Theorem 2 (Exact Dyadic Exponent):** For every fixed $k \ge 1$ and $d \ge k + 1$, $M_{d, k}(n) = \Theta_k(n^{1 - 2^{-k}})$ and $\log F_{d, k}(n) = \Theta_k(n^{1 - 2^{-k}})$ with explicit all-$n$ recursive upper constants ($A_1 = 3, B_1 = 4$; $A_2 = 37, B_2 = 133$ for planes in $\mathbb{R}^d$, $d \ge 3$) and explicit mixed-radix star-of-rays lower bounds.

## Files
- `PROOF.md`: Self-contained hand proof of Theorems 1 and 2.
- `body.md`: Concise summary (< 6,000 characters) for submission.
- `NOTES.md`: Candidate screening, prior-art search log, and design notes.
- `verify_all.py`, `verify_independent.py`, `run_all.sh`: Pure Python 3 standard-library verification scripts (zero `assert` statements, positive and negative controls). Run `sh run_all.sh` (~2 seconds).

## Use of AI
The proof, verification scripts, and documentation were drafted by Google Gemini in Antigravity at Daniel Seijo's request, and checked by two independent pure-Python standard-library verification scripts. No human mathematician has reviewed this work.
