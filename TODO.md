# TODO: fixing the DRC study and technical report

Findings from the review (October 2026). The verification scripts were in the Claude session
scratchpad; `drc_template/kdrc.py` reproduces the corrected KDRC values.

## A. Results that are wrong and must be redone

- [x] **TDRC denominator bug (all TDRC results).** Fixed in `drc_template/tdrc.py`; the old notebooks and TDRC CSVs
      were deleted (December 2026). Both old notebooks (`TDRC_Covg_SS.ipynb`, `TDRC_reactor_sim_SS.ipynb`) computed
      `-(surf.standard_gibbs_RT[index] - G[index])` with the numerator at the *perturbed* coverages and `G` at the
      *base* coverages. With `coverage-dependent-surface` thermo, `standard_gibbs_RT` depends on coverage, so this is
      wrong for every species with a coverage dependency (XCH, XCO, CH3XCO, XH, XCCH3).
      - Effect at α = 0.001 kJ/mol: XCH at 673 K (H2) is −1.908 but should be −1.055; at 473 K (EtOH) −1.78 → −0.69; at 873 K (H2) −2.55 → −1.92.
      - Other species agree to within 1e-4.
      - Fix: divide by the imposed shift `dH*1000/(R*T)` (i.e. Δ/RT).
- [ ] Regenerate the TDRC figures (Figs. 7 and 8) with `drc_template/tdrc.py`, then redo the TDRC-vs-coverage discussion.
      The CSTR-based TDRC figure (`TDRC_vs_Ncstr_sim_SS.png`) is dropped: its data had the denominator bug, and the
      KDRC CSTR figure already makes the point about the CSTR approach.

## B. Report: reframe the main argument

- [ ] **Explanation of the N_CSTR dependence (Sec. 3.1, lines ~266–273, 307–311).** The report blames "numerical
      inaccuracies" at small volume. What actually happens:
      - The CSTR result converges cleanly to the fixed-composition result for N ≥ 1e9.
      - The remaining dependence at N = 1e6–1e8 is chemistry. The surface is ~90–97 % CH*, and trace product H2
        (sub-ppm) re-adsorbs and hydrogenates CH*, which changes the rate-controlling steps.
      - The fixed-composition KDRC evaluated at the CSTR outlet composition reproduces the trend and always sums to 1.
      - The CSTR sum ≠ 1 comes from the gas composition responding to the perturbation.
      - Suggested new figure: X vs. outlet x_H2 (or vs. conversion) for the fixed-composition method.
- [ ] State that "differential conversion" is not sufficient. What matters is whether the trace product partial
      pressures still affect the kinetics. The zero-product inlet limit is singular for this mechanism.
- [ ] Check the mechanism itself. Is ~95 % CH* coverage at the inlet physical, or an artifact of the simplified
      mechanism (no CH* oxidation steps)? Compare with Sutton et al. 2013. This affects every DRC conclusion.
- [ ] Correct the perturbation discussion (Sec. 3.2, lines ~366–372):
      - Noise at small α ≈ (steady-state precision ~1e-8)/α.
      - The ethanol target is noisier because its net rate is ~2.6e-8 of the adsorption flux at 473 K (quasi-equilibrated adsorption).
      - Recommend central differences. "Sum closest to 1" is a weak criterion, because the sum rule is exact at fixed composition.
      - Use X stability across α instead.

## C. Report: text corrections

- [ ] Intro (lines ~111–114): Σ X_KDRC = 1 is exact at fixed gas composition (homogeneity of the rates in the
      rate constants). It is not "uncertain". Deviations for competing pathways refer to *selectivity* DRC (Σ = 0).
- [ ] Line ~123: "TDRC values range between zero and a negative number" is not generally true. Rephrase.
- [ ] Lines ~316–318: it *is* possible to evaluate rates without a reactor (`advance_coverages_to_steady_state()` +
      `get_net_production_rates()`), which is exactly the recommended method. Rephrase.
- [ ] TDRC code listing (lines ~401–448): broken indentation, and the `for m` loop that restores Ea is missing.
      Replace it with a corrected, minimal listing.
- [ ] Fig. 2 caption mentions N = 1e3, but the figure shows 1e5–1e8. The text cites the conversion at N = 1e6, but
      Fig. 3 shows 1e3/1e5/1e7/1e9. Make these consistent.
- [ ] Explain why the H2 and EtOH panels look nearly identical (expected at fixed composition), otherwise readers will
      suspect a copy-paste error.
- [ ] Notation: `$1e^{-7}$` → `$10^{-7}$`. Typos: "usedfor", "were the rate constant", "special focused".
- [ ] State the Cantera version caveat: from Cantera 3.2/4, reactors clone their phase objects by default. The CSTR
      scripts as written then silently give DRC = 0 (`surf.set_multiplier` no longer reaches the reactor).

## D. Code and repository cleanup

- [ ] `KDRC_reactor_sim_SS.ipynb`:
      - The target is `"H2"`, but the files are saved as `..._EtOH_...`.
      - The CSV is written after the α loop, so only the last α is saved.
      - The α list doesn't match the files on disk.
      - So the committed notebook did not produce the committed data. Fix it, or document how the data were generated.
      - This notebook and its data are kept only for the CSTR figure (`drc-technical-report/`), which shows the problems
        with the CSTR approach. Regenerate the data with a fixed notebook before the figure goes into the report.
- [x] Fixed-composition and TDRC notebooks: replaced by `drc_template/kdrc.py` and `drc_template/tdrc.py`; deleted.
- [ ] Conversion notebook: compute conversion from molar flows, not mole fractions (the mole number changes during reforming).
- [x] Switch all DRC calculations to central differences with a converged steady state (repeated
      `advance_coverages_to_steady_state()`): done in `drc_template/`.
- [ ] Pin the environment (Cantera 3.1 or 4.x) in the README; add a `requirements`/`environment.yml`.
- [ ] Move the Overleaf folder `6932e5922dc9e559077bf3e9/` (with its own `.git`) to a submodule or a clearly named
      folder. For now it is in `.gitignore`.

## E. Later

- [x] Write a clean TDRC template analogous to `drc_template/` (with the fixed denominator). Done: `drc_template/tdrc.py`.
- [ ] Add a product-sensitivity study (X vs. trace H2/CO mole fraction) as a recommended check in the report.
