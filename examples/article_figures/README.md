# Article figure scripts

These scripts generate the figures and tables of the VLab4Mic article. Each script is named after the figure, and the panels, that it produces:

- `fig` for main figures;
- `ed_fig` for Extended Data figures;
- `si_fig` and `si_table` for Supplementary figures and tables.

Each script's docstring lists:

- the panels it makes;
- its settings and environment variables;
- its outputs;
- its run time and memory needs.

## Running

To run every script into one folder, use this command from the repository root:

```bash
python generate_figures.py --output-dir <folder>
```

Use `--pattern "ed_fig3*"` to run a subset, and `--dry-run` to list the scripts without running them. See `python generate_figures.py --help` for all options.

To run a single script, use `python examples/article_figures/<script>.py`. Each script writes to the VLab4Mic output directory. This is `~/vlab4mic_outputs` by default; set the `VLAB4MIC_OUTPUT_DIR` environment variable to use another folder. Output names start with the figure and panel they belong to, for example `ed_fig2b_...`.

Some scripts depend on the outputs of others:

- `ed_fig1_clathrin_blur_linkage.py` reads the `<date>fig2_distinguishability.csv` table written by `fig2_distinguishability.py`.
- `ed_fig3abc_quantifications.py` reads the outputs of the five `ed_fig3abc_<method>.py` scripts.
- `si_table3_runtimes.py` imports `fig2_distinguishability.py`.

`generate_figures.py` runs these scripts in the right order.

## Figure-to-script table

| Figure | Script | Content |
|---|---|---|
| Fig. 1a | `fig1a_renderings.py` | Renderings of the VLab4Mic workflow on the HIV-1 capsid |
| Fig. 1b | `fig1b_multiple_structures.py` | Different structures and probes: labelled models and SMLM images |
| Fig. 1c (labelling efficiency, structural integrity) | `fig1c_efficiency_and_integrity.py` | Labelling efficiency and structural integrity sweeps on the HIV-1 capsid |
| Fig. 1c (primary and secondary labelling) | `fig1c_primary_and_secondary.py` | HIV-1 capsid with primary antibody alone or with a secondary nanobody or antibody |
| Fig. 1c (probes, imaging methods) | `fig1c_probes_modalities.py` | Probe views of the HIV-1 capsid, and STED, SMLM and Airyscan images |
| Fig. 1d | `fig1d_clathrin.py` | Dome and flat clathrin lattices, labelled and imaged |
| Fig. 2 | `fig2_distinguishability.py` | Distinguishability of dome and flat clathrin lattices; also writes the data for Extended Data Fig. 1 |
| Extended Data Fig. 1a–c | `ed_fig1_clathrin_blur_linkage.py` | Dome vs flat lattices against PSF width and linkage error |
| Extended Data Fig. 2a–b | `ed_fig2_hiv_response.py` | Response of the HIV-1 capsid to labelling efficiency and structural integrity |
| Extended Data Fig. 3a–c | `ed_fig3abc_widefield.py`, `ed_fig3abc_confocal.py`, `ed_fig3abc_airyscan.py`, `ed_fig3abc_sted.py`, `ed_fig3abc_smlm.py` | Simulated NPCs placed at the local maxima of experimental images, one script per imaging method |
| Extended Data Fig. 3a–c | `ed_fig3abc_quantifications.py` | Experimental vs simulated images: intensity histograms and W1 distances |
| Extended Data Fig. 4b–e | `ed_fig4bcde_radius.py` | Nuclear pore ring radius with four probes |
| Extended Data Fig. 4f–h | `ed_fig4fgh_corner_detection.py` | Corner detection on simulated SMLM nuclear pores |
| Extended Data Fig. 4i | `ed_fig4i_distinguishability.py` | Distinguishability of intact and incomplete nuclear pores |
| Extended Data Fig. 5 | `ed_fig5_precision_analysis.py` | Nuclear pore SMLM with fixed and photon-limited localisation precision |
| Extended Data Fig. 6a–d | `ed_fig6abcd_shareloc_microtubule_break_analysis.py` | Break detection in a microtubule built from experimental 3D SMLM localisations |
| Extended Data Fig. 7a–c | `ed_fig7abc_pcna_distinguishability.py` | Resolving the PCNA trimer and its labelling by SMLM |
| Extended Data Fig. 8a–c | `ed_fig8abc_photobleaching_and_simulator_handoffs.py` | Photobleaching, and passing VLab4Mic positions to pySTED and ThunderSTORM (needs `pip install pysted`) |
| Extended Data Fig. 9a | `ed_fig9a_pcna_site_specific_labelling.py` | Single-channel site-specific labelling of PCNA |
| Extended Data Fig. 9b | `ed_fig9b_pcna_multicolour.py` | Multicolour site-specific labelling of PCNA |
| Extended Data Fig. 10a | `ed_fig10a_probe_examples.py` | Probe models |
| Extended Data Fig. 10c–d | `ed_fig10cd_tilt_and_wobble.py` | Probe tilt and wobble, and estimation of surface normals |
| Supp. Fig. S1 | `si_fig1_alphafold.py` | Simulating an AlphaFold model |
| Supp. Fig. S2a–c | `si_fig2abc_structure_parsing_and_targets.py` | Structure parsing and target selection |
| Supp. Fig. S3a–e | `si_fig3_primary_and_secondary.py` | Primary and secondary labelling |
| Supp. Fig. S4a–b | `si_fig4_steric_size.py` | Labelling efficiency and probe steric hindrance |
| Supp. Fig. S5a–c | `si_fig5abc_structural_integrity.py` | Structural integrity |
| Supp. Table S3 | `si_table3_runtimes.py` | Run times of the Fig. 2 analysis |
| Supp. Table S6 | `si_table6_probe_geometry.py` | Linkage error and steric size of the probe templates (run with `VLAB4MIC_N_REALISATIONS=10` to reproduce the article; `generate_figures.py` sets this) |

The scripts in [`archived/`](archived/) are earlier versions of these scripts. They are not used for the article and `generate_figures.py` does not run them.
