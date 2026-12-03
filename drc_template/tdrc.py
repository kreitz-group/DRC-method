"""
Thermodynamic degree of rate control (TDRC) at fixed gas-phase composition.

For each temperature and each target gas species, this script computes

    X_TRC,n = d ln(r_target) / d(-G_n / RT)

for every surface species n (except the empty site). Only the standard Gibbs
energy of species n is changed; the energies of all other species and of all
transition states are held fixed. The gas composition is held fixed and only
the surface coverages are relaxed to steady state; there is no reactor model.
The derivative is evaluated by central finite differences.

How a species energy is perturbed by delta (keeping transition states fixed):
    1. The NASA7 enthalpy coefficient a6 of species n is shifted by delta/R in
       both temperature ranges, so G_n changes by exactly delta. This changes
       the equilibrium constant of every reaction that involves n.
    2. Every reaction that consumes n (n on the reactant side with stoichiometric
       coefficient nu) gets the rate multiplier exp(nu * delta / RT).
   Because set_multiplier scales k_f and k_r = k_f / K together, the result is:
       - n is a reactant: k_f changes by exp(nu*delta/RT), k_r is unchanged.
       - n is a product:  k_f is unchanged, k_r changes by exp(nu*delta/RT).
   That is exactly what a fixed transition-state energy implies. It works for
   Arrhenius, sticking and coverage-dependent rate expressions alike, and it
   keeps coverage-dependent thermo (coverage-dependent-surface) intact.

Usage:
    1. Edit the CONFIG block below (mechanism file, phase names, conditions, targets).
    2. Run:  python tdrc.py
    3. Read the printed checks and the files written to CONFIG["output_dir"].

See README.md for the full instructions and the checks you must do before
trusting the numbers.

Tested with Cantera 4.0.
"""

from pathlib import Path

import cantera as ct
import numpy as np
import pandas as pd

# =============================================================================
# CONFIG -- edit this block only
# =============================================================================
CONFIG = {
    # Mechanism file and the names of the phases inside it
    "mechanism": "../drc-technical-report/YAML_file/simp_vlachos_Adsorption.yaml",
    "gas_phase": "gas",
    "surface_phase": "SURFACE",
    # Name of the empty-site species (the steady-state solver starts from a bare
    # surface; this species is not perturbed)
    "vacant_site": "Pt",

    # Conditions. Temperatures in K, pressure in Pa,
    # gas composition as mole fractions (normalized automatically)
    "temperatures": [473.15, 573.15, 673.15, 773.15, 873.15],
    "pressure": ct.one_atm,
    "gas_composition": "CH3CH2OH:0.125, H2O:0.375, He:0.5",

    # Gas species whose net production rate is analyzed
    "targets": ["H2", "CH3CH2OH"],

    # Perturbation of the species Gibbs energy in kJ/mol
    # (0.01 kJ/mol corresponds to delta/RT = 1.8e-3 at 673 K)
    "delta_kJ_per_mol": 1e-2,
    # A second, smaller delta used only to check that the result does not depend
    # on delta. Set to None to skip the check (not recommended).
    "delta_check_kJ_per_mol": 1e-3,

    # Species with |X| below this value are left out of the printed summary
    # (all species are always written to the CSV)
    "print_threshold": 0.01,

    "output_dir": "tdrc_results",
    "make_plot": True,
}
# =============================================================================


def load_phases(cfg):
    gas = ct.Solution(cfg["mechanism"], cfg["gas_phase"])
    surf = ct.Interface(cfg["mechanism"], cfg["surface_phase"], adjacent=[gas])
    return gas, surf


def set_conditions(gas, surf, T, cfg):
    gas.TPX = T, cfg["pressure"], cfg["gas_composition"]
    surf.TP = T, cfg["pressure"]


def solve_steady_state(surf, theta_start, max_calls=10, tol=1e-12):
    """Solve for the steady-state coverages at the current (fixed) gas state,
    starting from theta_start, with Cantera's steady-state solver.

    One call to advance_coverages_to_steady_state() can stop before the
    coverages are fully converged (e.g. from a bare surface), so the call is
    repeated until the coverages change by less than tol between calls.
    """
    surf.coverages = theta_start
    theta_old = surf.coverages.copy()
    for _ in range(max_calls):
        surf.advance_coverages_to_steady_state()
        if np.max(np.abs(surf.coverages - theta_old)) < tol:
            break
        theta_old = surf.coverages.copy()
    else:
        print(f"  WARNING: coverages still changing after {max_calls} calls "
              "to advance_coverages_to_steady_state()")
    return surf.coverages.copy()


def target_rate(gas, surf, k_gas):
    """Net production rate of a gas species on the surface [kmol/m^2/s]."""
    return surf.get_net_production_rates(gas)[k_gas]


def coverage_residual(surf):
    """Largest |d(theta)/dt| [1/s] at the current coverages (0 at true steady state)."""
    sdot = surf.get_net_production_rates(surf)
    sizes = np.array([surf.species(k).size for k in range(surf.n_species)])
    return np.max(np.abs(sdot * sizes / surf.site_density))


def cancellation_ratio(surf, target):
    """|net rate| / gross creation rate of the target.

    Small values (< ~1e-6) mean the net rate is a tiny difference of large,
    nearly equilibrated forward and reverse fluxes, so it is numerically
    sensitive and the TDRC will be noisy.
    """
    k = surf.kinetics_species_index(target)
    created = surf.creation_rates[k]
    destroyed = surf.destruction_rates[k]
    gross = max(created, destroyed)
    return abs(created - destroyed) / gross if gross > 0 else 0.0


def check_thermo_models(surf, species):
    """The energy shift is implemented for NASA7 thermo only; fail early otherwise."""
    for name in species:
        thermo = surf.species(name).thermo
        if not isinstance(thermo, ct.NasaPoly2):
            raise NotImplementedError(
                f"Species {name} uses {type(thermo).__name__} thermo. Only NASA7 "
                "(NasaPoly2) is supported; see README.")


class EnergyPerturbation:
    """Shift the standard Gibbs energy of one surface species by delta [J/kmol]
    at fixed transition-state energies (see module docstring), and undo it."""

    def __init__(self, surf, name):
        self.surf = surf
        self.name = name
        self.k = surf.species_index(name)
        self.original_thermo = surf.species(self.k).thermo
        # reactions that consume the species, with its reactant coefficient
        self.consuming = [(i, surf.reactant_stoich_coeff(name, i))
                          for i in range(surf.n_reactions)
                          if surf.reactant_stoich_coeff(name, i) > 0]

    def apply(self, delta, T):
        th = self.original_thermo
        c = th.coeffs.copy()  # [T_mid, 7 high-T coefficients, 7 low-T coefficients]
        c[6] += delta / ct.gas_constant   # a6 (high-T range): H -> H + delta
        c[13] += delta / ct.gas_constant  # a6 (low-T range)
        sp = self.surf.species(self.k)
        sp.thermo = ct.NasaPoly2(th.min_temp, th.max_temp, th.reference_pressure, c)
        self.surf.modify_species(self.k, sp)

        self.surf.set_multiplier(1.0)
        for i, nu in self.consuming:
            self.surf.set_multiplier(np.exp(nu * delta / (ct.gas_constant * T)), i)

    def undo(self):
        sp = self.surf.species(self.k)
        sp.thermo = self.original_thermo
        self.surf.modify_species(self.k, sp)
        self.surf.set_multiplier(1.0)


def tdrc(gas, surf, target, delta_kJ, theta_base, perturbations, T):
    """Central-difference TDRC for every perturbed surface species.

    X_n = -[r(+delta) - r(-delta)] / (2 * (delta/RT) * r0)

    The denominator is the imposed shift delta/RT; with coverage-dependent
    thermo, G_n/RT evaluated at the perturbed coverages is NOT the right
    denominator.
    """
    k_gas = gas.species_index(target)
    delta = delta_kJ * 1e6                     # kJ/mol -> J/kmol
    delta_RT = delta / (ct.gas_constant * T)

    surf.set_multiplier(1.0)
    surf.coverages = theta_base
    r0 = target_rate(gas, surf, k_gas)
    if r0 == 0.0:
        raise ValueError(f"Net rate of {target} is exactly zero; TDRC is undefined.")

    X = np.zeros(len(perturbations))
    for j, pert in enumerate(perturbations):
        rates = []
        for sign in (+1.0, -1.0):
            pert.apply(sign * delta, T)
            solve_steady_state(surf, theta_base)
            rates.append(target_rate(gas, surf, k_gas))
            pert.undo()
        X[j] = -(rates[0] - rates[1]) / (2.0 * delta_RT * r0)

    # leave the coverages in their unperturbed state
    surf.coverages = theta_base
    return X, r0


def plot_results(df, out_dir, n_top=6):
    import matplotlib.pyplot as plt

    for target, d in df.groupby("target"):
        piv = d.pivot(index="T_K", columns="species", values="X")
        top = piv.abs().max().sort_values(ascending=False).index[:n_top]
        ax = piv[top].plot(kind="bar", figsize=(9, 4.5), width=0.8)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel("temperature / K")
        ax.set_ylabel(r"$X_\mathrm{TRC}$ / 1")
        ax.set_title(f"TDRC, target: {target} (largest {len(top)} species)")
        ax.set_xticklabels([f"{t:.0f}" for t in piv.index], rotation=0)
        ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
        plt.tight_layout()
        plt.savefig(out_dir / f"tdrc_{target}.png", dpi=200)
        plt.close()


def main(cfg=CONFIG):
    here = Path(__file__).resolve().parent
    mech = Path(cfg["mechanism"])
    if not mech.is_absolute():
        mech = here / mech
    cfg = {**cfg, "mechanism": str(mech)}
    out_dir = here / cfg["output_dir"]
    out_dir.mkdir(exist_ok=True)

    gas, surf = load_phases(cfg)
    for t in cfg["targets"]:
        gas.species_index(t)  # fails early if a target name is misspelled
    species = [n for n in surf.species_names if n != cfg["vacant_site"]]
    check_thermo_models(surf, species)
    perturbations = [EnergyPerturbation(surf, n) for n in species]
    print(f"Cantera {ct.__version__}: {surf.n_reactions} surface reactions, "
          f"{len(species)} perturbed surface species")
    if gas.n_reactions > 0:
        print(f"Note: the {gas.n_reactions} gas-phase reactions are not used "
              "(gas composition is fixed).")

    rows, summary, coverage_rows = [], [], []
    for T in cfg["temperatures"]:
        set_conditions(gas, surf, T, cfg)
        surf.set_multiplier(1.0)
        theta = solve_steady_state(surf, f"{cfg['vacant_site']}:1")
        resid = coverage_residual(surf)

        coverage_rows += [{"T_K": T, "species": n, "coverage": c}
                          for n, c in zip(surf.species_names, theta)]
        top_cov = np.argsort(-theta)[:3]
        print(f"\n=== T = {T:.2f} K ===")
        print("  largest coverages: " + ", ".join(
            f"{surf.species_names[j]}={theta[j]:.3g}" for j in top_cov))
        print(f"  steady-state residual max|dtheta/dt| = {resid:.1e} 1/s")

        for target in cfg["targets"]:
            X, r0 = tdrc(gas, surf, target, cfg["delta_kJ_per_mol"], theta,
                         perturbations, T)
            cancel = cancellation_ratio(surf, target)
            dev = np.nan
            if cfg["delta_check_kJ_per_mol"]:
                X2, _ = tdrc(gas, surf, target, cfg["delta_check_kJ_per_mol"], theta,
                             perturbations, T)
                dev = np.max(np.abs(X - X2))

            summary.append({"T_K": T, "target": target, "rate_kmol_m2_s": r0,
                            "max_dX_delta_check": dev, "net_over_gross": cancel,
                            "ss_residual": resid})
            rows += [{"T_K": T, "target": target, "species": n, "X": x,
                      "coverage": theta[surf.species_index(n)]}
                     for n, x in zip(species, X)]

            print(f"  target {target}: rate = {r0:.3e} kmol/m2/s, "
                  f"max |X(delta) - X(delta_check)| = {dev:.1e}, net/gross = {cancel:.1e}")
            for j in np.argsort(-np.abs(X)):
                if abs(X[j]) < cfg["print_threshold"]:
                    break
                print(f"      {X[j]:+8.4f}   {species[j]:<10s} "
                      f"(coverage {theta[surf.species_index(species[j])]:.3g})")
            if cfg["delta_check_kJ_per_mol"] and dev > 0.01:
                print("      WARNING: result depends on delta (max change > 0.01)")
            if cancel < 1e-6:
                print("      WARNING: net rate is a tiny difference of large fluxes; "
                      "expect numerical noise")

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "tdrc_all_species.csv", index=False)
    pd.DataFrame(summary).to_csv(out_dir / "tdrc_summary.csv", index=False)
    pd.DataFrame(coverage_rows).to_csv(out_dir / "coverages.csv", index=False)
    if cfg["make_plot"]:
        plot_results(df, out_dir)
    print(f"\nResults written to {out_dir}")


if __name__ == "__main__":
    main()
