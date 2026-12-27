# How Much Faster Can Independent Walks Cover a Graph?

**Sharp Universal Bounds for Finite Reversible Chains**

**Author:** Tuomas Peronvuo (Independent Researcher)
**Date:** 26 December 2026

This repository contains the publication-ready LaTeX manuscript, compiled 18-page PDF, Hexagon submission source bundle, and deterministic verification archive.

---

## Main Results

* **Theorems 1–2 (Alon et al. Conjectures 10 & 11):** Proves $c\log(1+k) \le S_k \le C k$ for all finite irreducible reversible Markov chains ($1 \le k \le n$; upper bound for all $k \ge 1$) via the stronger vertex-dependent inequality $t_* \sum_x \pi_x \sup_{j \ge 1} \Pr_{x^j}(C_j \le T)/j \le C T$.
* **Theorem 3 (Hermon–Sousi Conjectures 1.9 & 1.10):** Proves $k u_k \le C j u_j$, $m \mathbb{E} N_m \asymp m + F_m$ (correcting display (1.5) with a 2-state counterexample), $\mathbb{E} N_{1+\lceil u_k \rceil} \le C k$, and two-sided quantile bounds.
* **Theorems 10–11 & Prop. 12 (Rivera–Sauerwald–Sylvester):** Proves cycle extremality among regular graphs across all $k \ge 1$, determines the extremal order across all connected simple graphs, and proves $\mathbb{E}_{x^k} C_k \gtrsim (n/k)\log n$ from every common start.

---

## Reproducible Verification

```bash
bash replay/replay.sh   # Standard Python 3.10+ (91 networks, 200,711 prefixes, 30 graph types)
```

---

## AI-Assistance Disclosure

Proof exploration, manuscript drafting, multi-role internal mathematical auditing, verification scripting, and LaTeX typesetting were conducted with AI assistance (OpenAI Astra 6.3). All theorems and proofs in this paper are unconditional and do not rely on numerical or symbolic computation; the accompanying verification archive is provided solely as an independent sanity check on finite identities and instances. Independent human peer review and formal historical priority remain unestablished.

---

## Release SHA-256 Digests

* `paper/How_Much_Faster_Can_Independent_Walks_Cover_a_Graph.pdf`: `783e6d696f225da88a8e41aaa0d021ba3b20d51b8090a586e2d8a73f70aafa63`
* `paper/How_Much_Faster_Can_Independent_Walks_Cover_a_Graph.tex`: `96230a50ff417d3fdbc44cf8c05312d23b31840b7592397fb7f27a368c076fca`
* `hexagon/Hexagon_Parallel_Cover_Source.zip`: `b11a27fe2814edf749d3741701e9559417c1c324a5b76195a531a4c03c37c4a8`
* `archive/Parallel_Cover_Replay.zip`: `90edf4bd66764e84d113bd31c0dcfb543d76645157131a9bfc1c619e1566ef72`
