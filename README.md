# Sharp weak-$L^{p_*}$ endpoint and operator-distance stability for outer-distortion quasiregular maps in all dimensions $n \ge 3$

**Peiwei Wu and Qian Peng**  
Qian Peng is the sole corresponding author. [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)  
December 28, 2026

[Repository](https://github.com/zxcipo753/sharp-weak-lp-endpoint-outer-distortion-quasiregular-all-dim) · [First release](https://github.com/zxcipo753/sharp-weak-lp-endpoint-outer-distortion-quasiregular-all-dim/releases/tag/v1.0.0) · [Zenodo record](https://doi.org/10.5281/zenodo.25703925)

**Source revision of December 30, 2026.** The revised manuscript is [main.tex](main.tex). The included [PDF](main.pdf) is the 74-page first release of December 28. It predates the new results in Sections 9–12 and the expanded arithmetic checks. Rebuild the PDF from the current source before distributing this revision. The release date and version in the citation metadata identify the first public release.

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

The weighted term is zero where $g=0$. No injectivity or additional inner-distortion bound is assumed. The sharp exponent and first power of the distance are attained in the sense of the examples in Section 11.

The revised Theorem 1 also gives a singular Radon measure $\mu_f$ such that

$$
\lambda^{p_*}\mathbf{1}_{\{g>\lambda\}}\,dx \longrightarrow \mu_f
\quad\text{against all continuous compactly supported tests.}
$$

The limit can be a point mass or diffuse of full Hausdorff dimension. Theorem 2 includes weighted distortion errors.

## Reading the revised manuscript

* Sections 2–7 prove the signed periodic inequality. In odd dimensions $2k+1\ge5$, two projected lists of $k$-forms at different heights interact with a single gradient row.
* Sections 8–9 localize the estimate and prove convergence of the critical tails. The proof fixes the projection at each height while moving the cutoff.
* Sections 10–11 characterize the nonincreasing additive rearrangement bounds and relative errors at large gradients that guarantee both estimates. They also give a sharp criterion for a lower bound on the distance to force zero limiting mass.
* Section 12 gives a counterexample to the proposed weak-endpoint extension after [Astala et al., Theorem 1.5](https://arxiv.org/abs/2401.16138v3). With their sign convention, subtracting $\mu_f$ restores lower semicontinuity of the planar critical Burkholder energy. The coefficient one is necessary. Higher even dimensions use an energy of middle minors. With identity boundary data in even dimensions, maximal limiting mass determines the full distribution above level one.
* Appendices A–F explore complementary estimates and examples. Appendix G describes the arithmetic checks.

[Agazzi et al.](https://arxiv.org/abs/2609.28311v2) give the planar projection argument. [Zhang](https://zenodo.org/records/25665910) and [Chen and Zhong](https://github.com/ChenDuan01/gehring-outer-dilatation) address subcritical estimates. Independently and contemporaneously, [Huang, Kai and Li](https://arxiv.org/abs/2612.42134v1) obtain the weak endpoint and distance estimate, an equivalent periodic truncation, and related sharp moment and error estimates. Section 1 compares the results and proofs.

## Reproduce the checks

From the directory containing this file, run

```sh
python3 -I -B verify.py
```

The full suite uses Python 3.9 or later and only the standard library. It needs no input files or network access. Keep assertions enabled. A successful run prints `PASS: full exact test suite` and exits with status 0. The optional `--certificate` argument runs a smaller subset.

The program evaluates rational polynomial identities, coefficient signs, critical tail transforms, the energy normalization, exterior-product cancellations, finite schedules and cutoff examples. The single-return grid has **24 strictly positive-duration cases + 27 boundary checks = 51 grid cases**. The boundary cases have zero initial active duration or zero free duration. The separate 216-schedule test checks `t**(8*k) * abs_a2 <= 1` because the last free interval can extend to multiplicative scale $t^4$. Finite checks support the algebra. The analytic estimates for arbitrary measurable paths and Sobolev maps are proved in the paper.

To build [the LaTeX source](main.tex) with Tectonic in a separate directory, run

```sh
mkdir -p build
tectonic --outdir build main.tex
```

To verify the six files listed in [the checksum manifest](SHA256SUMS.txt), run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The manifest includes the first-release PDF and excludes itself. After replacing the PDF with a newly checked build, regenerate the manifest from the six listed files. [CITATION.cff](CITATION.cff) provides the software citation and [.zenodo.json](.zenodo.json) describes the preprint.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
