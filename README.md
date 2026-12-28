# Sharp weak-$L^{p_*}$ endpoint and operator-distance stability for outer-distortion quasiregular maps in all dimensions $n \ge 3$

**Peiwei Wu and Qian Peng**  
Qian Peng is the sole corresponding author. [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)  
December 28, 2026

[Prospective repository](https://github.com/zxcipo753/sharp-weak-lp-endpoint-outer-distortion-quasiregular-all-dimensions)

## Main result

Let $n\ge 3$, $K>1$ and $f\in W^{1,n}_{\mathrm{loc}}(\Omega,\mathbb R^n)$.
Assume $g^n\le K\det Df$ almost everywhere, where $g=\|Df\|_{\mathrm{op}}$.
Put $p_* = nK/(K-1)$, $d=1/K$ and
$\mathcal R_d=SO(n)\operatorname{diag}(1,\ldots,1,d)SO(n)$.
For every ball $B$ with $2B\Subset\Omega$, Theorem 1 gives

$$
\sup_{\lambda>0}\lambda^{p_*}\frac{|B\cap\{g>\lambda\}|}{|B|}
+\frac{1}{|B|}\int_B g^{p_*}\operatorname{dist}_{\mathrm{op}}(Df/g,\mathcal R_d)
\le C_{n,K}\left(\frac{1}{|2B|}\int_{2B} g^n\right)^{p_*/n}.
$$

The weighted term is zero where $g=0$. Every strong local moment below $p_*$ follows. No injectivity or inner-distortion bound is assumed. Theorem 2 allows a weighted distortion error. Section 9 gives radial examples for the sharp exponent, the first power of the distance and the need for the error weight.

## Reading the paper

The statements and proof occupy Sections 1–9 of [the paper](main.pdf). Section 2 proves the projection lemma. Section 3 treats dimension three and all even dimensions. Sections 4–7 couple exterior powers at two scales in every odd dimension $n=2k+1\ge5$. Section 8 localizes the signed periodic estimate. Appendices A–F give additional comparisons and examples. Appendix G describes the finite checks.

[Shuo Zhang, zenodo:25665910](https://zenodo.org/records/25665910) (December 2026) treats the three-dimensional subcritical range without injectivity. [Agazzi et al., arXiv:2609.28311v2](https://arxiv.org/abs/2609.28311v2) prove a planar result and announce applications in even dimensions. The present paper addresses the sharp weak endpoint and weighted operator-distance stability together in all dimensions $n\ge3$.

## Reproduce the checks

From the directory containing this file, run

```sh
python3 -I -B verify.py
```

The full suite uses Python 3.9 or later and only the standard library. It needs no input files or network access. Keep assertions enabled. A successful run prints `PASS: full exact test suite` and exits with status 0. The optional `--certificate` argument runs a smaller subset.

The program evaluates rational polynomial identities, coefficient signs, exterior-product cancellations, finite schedules and cutoff examples. The single-return grid has **24 strictly positive-duration cases + 27 boundary checks = 51 grid cases**. The boundary cases have zero initial active duration or zero free duration. The separate 216-schedule test checks `t**(8*k) * abs_a2 <= 1` because the last free interval can extend to multiplicative scale $t^4$. Finite checks support the algebra. The analytic estimates for arbitrary measurable paths and Sobolev maps are proved in the paper.

To build [the LaTeX source](main.tex) with Tectonic in a separate directory, run

```sh
mkdir -p build
tectonic --outdir build main.tex
```

To verify the six files listed in [the checksum manifest](SHA256SUMS.txt), run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The manifest excludes itself. [CITATION.cff](CITATION.cff) provides the software citation and [.zenodo.json](.zenodo.json) describes the preprint.

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
