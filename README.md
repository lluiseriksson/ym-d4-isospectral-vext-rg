# Four Creative Breakthroughs Beyond Hypercubic Wilson Lattice Yang–Mills

**Author:** Lluis Eriksson (Independent Researcher, Östersund, Sweden)  
**Companion Repositories:** [`ym-multiscale-rg-gap`](https://github.com/lluiseriksson/ym-multiscale-rg-gap), [`ym-4d-hypercubic-rg-barriers`](https://github.com/lluiseriksson/ym-4d-hypercubic-rg-barriers)

## Summary of the Four Verified Breakthroughs

1. **4D $D_4$ Root-Lattice (24-Cell) Triangular-Plaquette $\mathrm{SU}(N)$ Yang–Mills Theory:**
   - Exact $O(a^2)$ interacting non-Abelian $\mathrm{SO}(4)$ rotational isotropy across all $4^6 = 4096$ tensor components (`residual = 0` vs. $\mathbb{Z}^4$ `1/24`), with **zero $1\times 2$ rectangles** and **exact optical-mode Schur cancellation** $S_4^{\mathrm{mid}}(p) \equiv -\frac{1}{54}|p|^2(|p|^2 I_4 - p p^\top)$ ($12.8\times$–$25.6\times$ smaller $O(a^4)$ dispersion anisotropy than Symanzik, zero doublers).
   - **Exact 24-mirror $W(F_4)$ Osterwalder–Schrader reflection positivity** for all $\mathrm{SU}(N)$ and $\beta > 0$ (12 short-root zero-straddle Site-RP + 12 long-root symmetric-straddle Link-RP).
   - Beats $\mathbb{Z}^4$ on every structural constant: 16-cell $\Tr(H_T^{-1}) = \frac{257}{24}$, tetrahedral Bianchi 2-star barrier ($2 > \frac{9}{5}$), $\Delta_{\mathrm{tet}} = 9$ (vs. 20), $|\Gamma_{\min}| = 8$ (vs. 6), and $2.25\times$ larger strong-coupling Bakry–Émery range.
2. **Character-Positive 1-Step Link-RP Exterior-Power Action $V_{\mathrm{ext}}$ & Complete Bhanot–Creutz Dichotomy:**
   - $V_{\mathrm{ext}}(U) = \sum_{m=1}^{N-1} \frac{1}{m(N-m)}(1 - \frac{\operatorname{Re}\chi_{\Lambda^m}(U)}{\binom{N}{m}}) \equiv \frac{1}{N}\int_0^1 \frac{1-\operatorname{Re}\det((1-t)I_N + t U)}{t(1-t)}\,dt$: 100% unconditional 1-step Link-RP ($T \succeq 0$) + Site-RP ($T^2 \succeq 0$) for all $\beta > 0, N \ge 2$ (100% compatible with all 24 $D_4$ mirrors!), exact Wilson normalization $+\frac{1}{N} I$, and **every nontrivial center element turned into a strict local maximum** $-\frac{1}{N(N-1)} I \prec 0$ ($5.74 \times 10^6\times$ $\mathrm{SU}(5)$ spectral-gap restoration at $\beta = 1600$).
   - Complete if-and-only-if Bhanot–Creutz Morse annihilation window $\alpha \in (\frac{1}{2}\cos\frac{2\pi}{N}, \frac{1}{2})$, exact 1-step Link-RP obstruction ($c_1(\frac{1}{4},\frac{1}{3}) < 0$), $N \ge 8$ higher-winding impossibility, and Super-Hurwitz left-half-plane Fisher-zero shift.
3. **UV-Cutoff-Free Rational Cayley–Sylvester Isospectral RG & Sharp All-$L$ ALT / $\frac{\beta^4}{24}$ Golden–Thompson Ceiling:**
   - Exact isospectral unitary $U_S$ ($AS - SC = B$): preserves exact mass gap, $T \succeq 0$, and gauge covariance with zero $\Lambda_{\mathrm{UV}}$ dependence, sharp cubic contraction $\|B_1\| \le \frac{5}{4}\frac{\|B\|^2}{\delta_0^2}\|B\|$, and exact $O(g^4)$ Schrieffer–Wolff remainder.
   - Sharp all-$L$ quantitative Araki–Lieb–Thirring ceiling $\frac{L^2(L^2-1)}{24}\|[A,B]\|_F^2$ $\implies$ globally unimprovable $\frac{\beta^4}{24}$ Golden–Thompson ceiling, coupling-independent Kogut–Susskind $\mathrm{SU}(2)$ commutator $\frac{(N-1)(4N^2+4N+3)}{6}$, and Strong-BMV kernel obstruction ($\det S_{2,1} = -\frac{9}{4} < 0$).
4. **All-$\mathrm{SU}(N)$ 4D Migdal–Kadanoff 2-Loop CUE/Vandermonde Planar Universality & Collar-MI Gap Equivalence:**
   - Exact Killing–Vandermonde curvature + double 2-loop cancellation ($L_2(N) \equiv 0$, $1/N^2$ non-planar cancellation) $\implies$ $\gamma'_{\mathrm{W}} = \gamma_{\mathrm{W}} - \frac{b^2-1}{12} - \frac{b^2-1}{144\,\gamma_{\mathrm{W}}}$, $b_0^{\mathrm{MK}} = \frac{N}{24}$, $b_1^{\mathrm{MK}} = (b_0^{\mathrm{MK}})^2$, $K = \frac{4\beta_0}{N^2} + O(1)$ steps into $\gamma < 1/48$ (verified on physical $\mathrm{SU}(3)$ QCD entering at step 9), plus exact $\lim_{t\to\infty}(-\frac{1}{2t}\ln I(\Sigma_0:\Sigma_t)) = \Delta(H)$.

## Reproducing Verification

```powershell
lean -DwarningAsError=true lean/YMD4IsospectralVextRG.lean
python src/verify_ym_d4_isospectral_vext.py
pytest -v tests/test_ym_d4_isospectral_vext.py
tectonic paper/main.tex
```

## Epistemic Honesty
No proof of the 4D continuum Clay Millennium Problem is claimed; see Section 5 of `paper/main.pdf`.

## License
MIT License (code, verifiers, Lean 4 formalizations) / CC-BY-4.0 (manuscript).
