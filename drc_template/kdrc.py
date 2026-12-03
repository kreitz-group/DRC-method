"""
Kinetic degree of rate control (KDRC) at fixed gas-phase composition.

For each temperature and each target gas species, this script computes

    X_i = d ln(r_target) / d ln(k_i)      (forward AND reverse k_i scaled together,
                                            so the equilibrium constant K_i is unchanged)

for every reaction i of the surface mechanism. The gas composition is held fixed
and only the surface coverages are relaxed to steady state; there is no reactor model.
The derivative is evaluated by central finite differences.

Usage:
    1. Edit the CONFIG block below (mechanism file, phase names, conditions, targets).
    2. Run:  python kdrc.py
    3. Read the printed checks and the files written to CONFIG["output_dir"].

See README.md for the full instructions and the checks you must do before
trusting the numbers.

Tested with Cantera 3.1 and 4.0.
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
    # Name of the empty-site species (the steady-state solver starts from a bare surface)
    "vacant_site": "Pt",

    # Conditions. Temperatures in K, pressure in Pa,
    # gas composition as mole fractions (normalized automatically)
    "temperatures": [473.15, 573.15, 673.15, 773.15, 873.15],
    "pressure": ct.one_atm,
    "gas_composition": "CH3CH2OH:0.125, H2O:0.375, He:0.5",

    # Gas species whose net production rate is analyzed
    "targets": ["H2", "CH3CH2OH"],

    # Relative perturbation of the rate constants (0.001 = 0.1 %)
    "alpha": 1e-3,
    # A second, smaller alpha used only to check that the result does not depend
    # on alpha. Set to None to skip the check (not recommended).
    "alpha_check": 1e-4,

    # Reactions with |X| below this value are left out of the printed summary
    # (all reactions are always written to the CSV)
    "print_threshold": 0.01,

    "output_dir": "kdrc_results",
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
    sensitive and the KDRC will be noisy.
    """
    k = surf.kinetics_species_index(target)
    created = surf.creation_rates[k]
    destroyed = surf.destruction_rates[k]
    gross = max(created, destroyed)
    return abs(created - destroyed) / gross if gross > 0 else 0.0


def kdrc(gas, surf, target, alpha, theta_base):
    """Central-difference KDRC for every surface reaction.

    The forward and reverse rate constants are both multiplied by (1 +/- alpha);
    Cantera's set_multiplier does this, so K_i stays fixed.
    """
    k_gas = gas.species_index(target)
    surf.set_multiplier(1.0)
    surf.coverages = theta_base
    r0 = target_rate(gas, surf, k_gas)
    if r0 == 0.0:
        raise ValueError(f"Net rate of {target} is exactly zero; KDRC is undefined.")

    X = np.zeros(surf.n_reactions)
    for i in range(surf.n_reactions):
        rates = []
        for factor in (1.0 + alpha, 1.0 - alpha):
            surf.set_multiplier(1.0)          # reset all reactions
            surf.set_multiplier(factor, i)    # perturb reaction i only
            solve_steady_state(surf, theta_base)
            rates.append(target_rate(gas, surf, k_gas))
        X[i] = (rates[0] - rates[1]) / (2.0 * alpha * r0)

    # leave the mechanism and the coverages in their unperturbed state
    surf.set_multiplier(1.0)
    surf.coverages = theta_base
    return X, r0


def plot_results(df, out_dir, n_top=6):
    import matplotlib.pyplot as plt

    for target, d in df.groupby("target"):
        piv = d.pivot(index="T_K", columns="equation", values="X")
        top = piv.abs().max().sort_values(ascending=False).index[:n_top]
        ax = piv[top].plot(kind="bar", figsize=(9, 4.5), width=0.8)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel("temperature / K")
        ax.set_ylabel(r"$X_\mathrm{KDRC}$ / 1")
        ax.set_title(f"KDRC, target: {target} (largest {len(top)} reactions)")
        ax.set_xticklabels([f"{t:.0f}" for t in piv.index], rotation=0)
        ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
        plt.tight_layout()
        plt.savefig(out_dir / f"kdrc_{target}.png", dpi=200)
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
    print(f"Cantera {ct.__version__}: {surf.n_reactions} surface reactions, "
          f"{surf.n_species} surface species")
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
            X, r0 = kdrc(gas, surf, target, cfg["alpha"], theta)
            cancel = cancellation_ratio(surf, target)
            dev = np.nan
            if cfg["alpha_check"]:
                X2, _ = kdrc(gas, surf, target, cfg["alpha_check"], theta)
                dev = np.max(np.abs(X - X2))

            summary.append({"T_K": T, "target": target, "rate_kmol_m2_s": r0,
                            "sum_X": X.sum(), "max_dX_alpha_check": dev,
                            "net_over_gross": cancel, "ss_residual": resid})
            rows += [{"T_K": T, "target": target, "reaction_index": i,
                      "equation": surf.reaction(i).equation, "X": X[i]}
                     for i in range(surf.n_reactions)]

            print(f"  target {target}: rate = {r0:.3e} kmol/m2/s, sum X = {X.sum():.4f}, "
                  f"max |X(alpha) - X(alpha_check)| = {dev:.1e}, net/gross = {cancel:.1e}")
            for i in np.argsort(-np.abs(X)):
                if abs(X[i]) < cfg["print_threshold"]:
                    break
                print(f"      {X[i]:+8.4f}   {surf.reaction(i).equation}")
            if abs(X.sum() - 1.0) > 0.01:
                print("      WARNING: sum of X deviates from 1 by more than 0.01")
            if cfg["alpha_check"] and dev > 0.01:
                print("      WARNING: result depends on alpha (max change > 0.01)")
            if cancel < 1e-6:
                print("      WARNING: net rate is a tiny difference of large fluxes; "
                      "expect numerical noise")

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "kdrc_all_reactions.csv", index=False)
    pd.DataFrame(summary).to_csv(out_dir / "kdrc_summary.csv", index=False)
    pd.DataFrame(coverage_rows).to_csv(out_dir / "coverages.csv", index=False)
    if cfg["make_plot"]:
        plot_results(df, out_dir)
    print(f"\nResults written to {out_dir}")


if __name__ == "__main__":
    main()
