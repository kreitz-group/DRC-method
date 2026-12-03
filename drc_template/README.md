# Degree of rate control (KDRC and TDRC) with Cantera

This folder contains two scripts:

- `kdrc.py`: the kinetic degree of rate control for every reaction (this section).
- `tdrc.py`: the thermodynamic degree of rate control for every surface species
  (see [Thermodynamic degree of rate control](#thermodynamic-degree-of-rate-control-tdrc-tdrcpy) below).

Both use the same approach (fixed gas composition, central differences, same steady-state
solver and checks), and both have the same `CONFIG` keys for mechanism and conditions.

`kdrc.py` computes the kinetic degree of rate control for every reaction in a surface
mechanism:

$$X_i = \frac{k_i}{r}\left(\frac{\partial r}{\partial k_i}\right)_{k_{j\neq i},\,K_i}
      = \frac{\partial \ln r}{\partial \ln k_i}$$

Here, $r$ is the net production rate of a chosen gas species (the *target*).

## How the script works (read this first)

1. **The gas composition is held fixed.** There is no reactor model; only the surface
   coverages are solved to steady state at the given T, P and gas composition. This removes
   any dependence on reactor volume, catalyst area or flow rate. Do **not** use a CSTR
   simulation to compute DRCs. In a reactor the gas composition responds to the
   perturbation, so you no longer measure the derivative defined above.
2. **The forward and reverse rate constants are perturbed together.**
   `surf.set_multiplier(1 ± alpha, i)` scales both, so the equilibrium constant (the
   thermodynamics) stays unchanged. That is what the definition requires.
3. **Central finite differences are used:** $X_i \approx [r(1+\alpha) - r(1-\alpha)] / (2\alpha r)$.
   The error is of order $\alpha^2$, compared with order $\alpha$ for one-sided differences.
4. **Steady state is solved with Cantera's steady-state solver**
   (`advance_coverages_to_steady_state`), starting from a bare surface. One call can stop
   before the coverages are fully converged, so the call is repeated until the coverages
   change by less than 1e-12. Each perturbed calculation starts from the unperturbed
   steady state.

## Setting up a new reaction system

1. **Mechanism file:** use a Cantera YAML file with one gas phase and one surface
   (`Interface`) phase. Convert Chemkin files with `ck2yaml` first. Check the converted file
   by loading it in Python and printing a few reactions.
2. **Edit only the `CONFIG` block** at the top of `kdrc.py`:

   | key | meaning |
   |---|---|
   | `mechanism` | path to the YAML file (relative to the script, or absolute); the example is in `mechanism/` |
   | `gas_phase`, `surface_phase` | phase names from the `phases:` section of the YAML file |
   | `vacant_site` | name of the empty-site species (e.g. `Pt`, `Ni`, `X`); the solver starts from a bare surface |
   | `temperatures` | list of temperatures in **K** |
   | `pressure` | pressure in **Pa** |
   | `gas_composition` | mole fractions of the gas, e.g. `"CH4:0.1, H2O:0.2, Ar:0.7"` |
   | `targets` | gas species to analyze (a product and/or a reactant) |
   | `alpha` | relative perturbation, default `1e-3` |
   | `alpha_check` | a second, smaller perturbation used to check independence of `alpha` |

3. **Run it:** `python kdrc.py`. It takes a few seconds for ~40 reactions and 5
   temperatures. The run time scales with (number of reactions) × (number of temperatures)
   × (number of targets).
4. **Validate your setup first.** Before you change anything, run the script once
   unmodified on the ethanol steam reforming example (`CONFIG` as shipped). You must get:

   | T / K | target | $\sum X$ | largest values |
   |---|---|---|---|
   | 673.15 | H2 | 1.0000 | H2 + 2 Pt <=> 2 XH: **−1.446**; CH3CH2OHX + Pt <=> CH3XCHOH + XH: **+1.145**; CH4 + 2 Pt <=> XCH3 + XH: **+0.828** |
   | 873.15 | H2 | 1.0000 | H2 + 2 Pt <=> 2 XH: **−2.580**; CH4 + 2 Pt <=> XCH3 + XH: **+1.838** |

## Output (in `kdrc_results/`)

- `kdrc_all_reactions.csv`: X for every reaction, temperature and target.
- `kdrc_summary.csv`: one row per (T, target), with the base rate and all the checks below.
- `coverages.csv`: steady-state coverages at each temperature.
- `kdrc_<target>.png`: bar chart of the six reactions with the largest |X|.

## Checks you must do before trusting or reporting any number

The script prints a warning when one of these fails. Do not ignore the warnings.

1. **Sum rule: $\sum_i X_i = 1$.** At fixed gas composition this is exact; scaling all
   rate constants by the same factor scales every rate by that factor. A deviation larger
   than ~0.01 means a numerical problem (poor steady state, or `alpha` too large or too
   small), **not** chemistry. On its own, though, the sum rule is a weak test, because
   errors can cancel. Always do check 2 as well.
2. **Independence of `alpha`.** `max_dX_alpha_check` is the largest change in any $X_i$
   between `alpha` and `alpha_check`. It should be < 0.01. If it is not, try
   `alpha = 1e-2, 1e-3, 1e-4` and use the range where the X values stop changing.
   - If `alpha` is too large, the derivative is inaccurate.
   - If `alpha` is too small, the change in rate drowns in the solver's numerical noise.
     The steady-state rate is only accurate to roughly 1e-8 (relative), so the noise in X
     is about 1e-8/alpha.
3. **Cancellation (`net_over_gross`).** This is the target's net rate divided by its gross
   creation (or destruction) rate. For a reactant whose adsorption is nearly in
   equilibrium, the net rate can be a tiny difference of two huge fluxes (e.g. 1e-8 for
   ethanol at 473 K). When this ratio is below ~1e-6 the KDRC loses precision. Prefer a
   product as the target (for a single dominant pathway they carry the same information),
   or tighten the solver tolerances.
4. **Steady state.** `ss_residual` is the largest |dθ/dt| in 1/s. It should be many orders
   of magnitude smaller than the turnover frequency (rate / site density).
5. **Look at the coverages.** If one species covers > 90 % of the surface, the results
   describe a nearly poisoned surface. Make sure that is physically reasonable for your
   system and not an artifact of missing reactions.

## Choosing the gas composition (important)

The DRC is a property of one specific gas composition. It is **not** a property of the
catalyst in general, so always report the T, P and composition you used.

- The usual choice is the reactor inlet composition, i.e. the differential conversion limit.
- At the inlet, all **product** partial pressures are exactly zero. For some mechanisms,
  even ppm levels of a product change the DRCs completely. In the ethanol example at 673 K, trace
  products (about 0.3 ppm H₂ plus smaller amounts of others) change X for H₂ adsorption
  from −1.45 to −0.98.
- **Always test this.** Repeat the analysis with a small amount of each main product added
  (e.g. 1e-6, 1e-4 and 1e-2 mole fraction) and see whether the conclusions change. If they
  do, the composition at which the DRC is evaluated must be chosen and justified carefully,
  for example from the composition at a relevant position in the reactor.

## Things the script does not do

- **Gas-phase reactions.** These are not perturbed, because the gas composition is fixed.
- **Mechanisms with more than one surface phase.** Ask before adapting the script for these.
- **Selectivity DRC.** For the DRC of a selectivity, the values sum to 0, not 1.

## Reporting

For every result, record:
- the mechanism file (and its version or commit);
- the Cantera version (printed at the top of the output);
- T, P and gas composition;
- `alpha`; and
- the checks from `kdrc_summary.csv`.

Report X values to 2–3 decimals; more digits are not meaningful.

---

# Thermodynamic degree of rate control (TDRC): `tdrc.py`

$$X_{\mathrm{TRC},n} = \frac{\partial \ln r}{\partial (-G_n^\circ/RT)}
      \bigg|_{G_{m\neq n}^\circ,\ G_{\mathrm{TS}}^\circ}$$

Only the standard Gibbs energy of surface species $n$ changes. All other species and **all
transition states** keep their energies. A negative $X_\mathrm{TRC}$ means that making the
species more stable slows the reaction (typical for a species that blocks sites). The
empty site (`vacant_site`) and gas species are not perturbed.

## How the script works

1. **Gas composition fixed, coverages at steady state, central differences.** This is the
   same as in `kdrc.py`:
   $X_n \approx -[r(+\delta) - r(-\delta)] / (2\,(\delta/RT)\,r)$.
2. **The denominator is the imposed shift $\delta/RT$.** Do not use the change in
   `surf.standard_gibbs_RT[n]`. With `coverage-dependent-surface` thermo, $G_n$ also depends
   on the coverages, which change in response to the perturbation. Using that change as
   the denominator gave wrong values in the original notebooks (e.g. XCH at 673 K: −1.91
   instead of −1.06).
3. **How $G_n$ is shifted at fixed transition-state energies:**
   - The NASA7 enthalpy coefficient $a_6$ of species $n$ is shifted by $\delta/R$ in both
     temperature ranges (with `modify_species`). This changes $G_n$ by exactly $\delta$ and
     with it every equilibrium constant involving $n$. Coverage dependencies are kept.
   - Every reaction that **consumes** $n$ (stoichiometric coefficient $\nu$ on the reactant
     side) gets `set_multiplier(exp(ν δ / RT))`. Since the multiplier scales $k_f$ and
     $k_r = k_f/K$ together, $k_f$ rises when $n$ is a reactant, $k_r$ rises when $n$ is a
     product, and every other rate is unchanged. That is what a fixed transition state
     means.
   - This works for Arrhenius, sticking and coverage-dependent rate expressions. Do
     **not** rebuild the reactions with a new `InterfaceArrheniusRate`, as the original
     notebooks did. That silently turns sticking reactions into Arrhenius reactions and
     drops coverage-dependent activation energies.
4. Everything is restored after each perturbation, so each species is perturbed alone.

## Settings

The `CONFIG` block is the same as in `kdrc.py`, except that the perturbation is an energy:

| key | meaning |
|---|---|
| `delta_kJ_per_mol` | shift of $G_n$ in kJ/mol, default `1e-2` ($\delta/RT$ = 1.8e-3 at 673 K) |
| `delta_check_kJ_per_mol` | a second, smaller shift used to check independence of $\delta$ |

Only NASA7 thermo is supported. For other thermo models, the script stops with an error.

## Validation

Run `python tdrc.py` unmodified first. You must get:

| T / K | target | largest values |
|---|---|---|
| 473.15 | CH3CH2OH | XCH: **−0.692**; CH3XCO: **−0.058**; XCO: **−0.028** |
| 673.15 | H2 | XCH: **−1.055** (all other species below 0.01 in magnitude) |
| 873.15 | H2 | XCH: **−1.923** |

These values agree to ~1e-12 with an independent implementation that rebuilds the
Arrhenius expressions (possible for this mechanism only, since no surface species other
than `Pt` is consumed in a sticking reaction).

## Output (in `tdrc_results/`)

- `tdrc_all_species.csv`: X and the coverage for every species, temperature and target.
- `tdrc_summary.csv`: one row per (T, target), with the base rate and the checks.
- `coverages.csv`: steady-state coverages at each temperature.
- `tdrc_<target>.png`: bar chart of the six species with the largest |X|.

## Checks

The checks are the same as for `kdrc.py`, with two differences:

- **There is no sum rule.** The TDRC values do not have to sum to anything, so the
  independence of $\delta$ (`max_dX_delta_check` < 0.01) is the main numerical check.
- **Compare with the coverages.** For a site-blocking species, $X_\mathrm{TRC}$ is
  typically negative and of the order of its coverage (or a multiple of it if the
  rate-controlling step needs several free sites). A large $X_\mathrm{TRC}$ for a species
  with negligible coverage is unusual and deserves a closer look.
