# drc-technical-report

What is left of the original study. Use `../drc_template/` (`kdrc.py`, `tdrc.py`) for all
new DRC calculations; the mechanism now lives in `../drc_template/mechanism/`.

The files here are kept only for the CSTR figures in the report, which show why the DRC
should **not** be computed from a CSTR simulation:

| Folder | Contents |
|---|---|
| `Reactor_sim_SS_DRC_codes/` | `KDRC_reactor_sim_SS.ipynb` (KDRC from a CSTR simulation) and `Conversion_vs_T.ipynb` (conversion vs. T for a given N_CSTR) |
| `Results/KDRC/reactor_vs_freeze_covg/` | KDRC vs. N_CSTR data and `DRC_Nreactor_Plotting.ipynb` (figure `KDRC_vs_Ncstr_Sim_SS.png`) |
| `Results/KDRC/Conversion_different_N/` | conversion vs. T data and `Conversion_combined_profile.ipynb` (figure `conv_vs_T_various_Ncstr.png`) |

Run the plotting notebooks from their own folder.

Known issues (see `../TODO.md`, section D):
- `KDRC_reactor_sim_SS.ipynb` did not produce the committed data as written (target `H2` saved as
  `EtOH`, only the last α written). Regenerate the data before the figure goes into the report.
- With Cantera ≥ 3.2, reactors clone their phase objects, so `surf.set_multiplier` in the CSTR
  notebook no longer reaches the reactor and every DRC comes out as 0.
- `Conversion_vs_T.ipynb` computes conversion from mole fractions instead of molar flows.
