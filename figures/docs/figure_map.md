# Paper figure -> notebooks -> data (draft 2, built from the SI PDF captions)

Paper: R. Borbély, M. Hledík and G. Tkačik, *Regulatory architectures optimized for rapid evolution of gene expression*
(bioRxiv 10.1101/2025.06.10.658850; SI PDF of the resubmission: Figs S1-S14, in-text SI figures F1-F13, Table S1).

How the mapping was made: SI captions <-> names of the figure files that each notebook exports (`plots/` folders)
<-> panel headings of the notebooks. Confidence: **high** = caption content and exported file names agree; **medium** = one of the two is
indirect; **?** = guess, please check. The old `plots/` folder names are shifted against the final numbering
(e.g. `no_cooperativity_model/plots/SI_fig3` holds S4 + S5, `SI_fig4` holds S6 + S7, `limit_.../Figure1plots` is main Fig. 2).
Main-figure panel assignment needs the author (only the preprint captions are known to me).

Short names, with the original project folder they stand for (and, in brackets, the folder of this repository that holds its data):
**STLC** = `limit_cooperativity_model` (`stlc`), **smooth** = `no_cooperativity_model` (`smooth_threshold`), **coop** = `cooperativity_model` (`cooperativity`),
**repr-STLC** = `STLC_with_repressor` (`repression_stlc`), **repr-smooth** = `smoothThr_repressor` (`repression_smooth`); the original notebooks are in the
`plot_codes/` folder of each. The notebooks of this repository (`../notebooks/`, one per figure) are listed in `../README.md`; this page records where each panel came from.

## Main figures

| Fig | Content | Notebook(s) | Exported files (examples) | Conf. |
|---|---|---|---|---|
| 1 | model schematic (finished in Inkscape) | STLC `model_plots` | `Figure1plots/model`, `bs_sample_colored_*`, `fitness_curves_combined` | medium |
| 2 | STLC: trajectories at 3 mu, mismatch classes, site composition, rate vs mu | STLC `Figure1_new` | `fitness_crosstalk_*`, `mismatch_dist_noncognate_colored_*`, `num_of_BS_*`, `rate_to_evolve_ontop_witharrows_*` | high |
| 3 | information-theory prediction (D, optimal mu, rate approximation, site structure) | STLC `Figure2_new`, `Figure2_BSstructure`, `Figure2_overallAlpha` | `rho_dsitribution_*`, `Dmin_over_params`, `rate_of_evolution_limit_with_info_*`, `optimal_mu_dynamics_vs_info`, `numofSigBS_l6vs12`, `aveKsigBS_*` | high |
| 4 | beyond STLC: smooth threshold, optimum in (mu, cmax), l / eps / T, N and alpha | smooth `Figure3_rates_info`, `Figure3_rate_over_Nalpha`, `Figure3_BS`, `low_high_comparison`, `low_high_comparison_BS`, `results_over_Npop` | `Figure3plots/info_scan_*`, `rates_high_vs_low_all_*`, `adaptation_rate_over_NpopAlpha_*`, `binding_sites` | high (notebooks), ? (panels) |
| 5 | mismatch / fitness-level information (D_mm, D_fit) vs rate | smooth `Figure4_explanation_plots`, `rates_vs_info_over_params`, `Mismatch_dist_alphaDep`, `D_fitness_high` | `newFigure4plots/Dkl_fitness_*`, `Dkl_mismatches_*`, `Dfit_vs_*` | high |
| 6 | cooperativity: synergy eta=3, homodimer Ec=-4 (approximate model), l = 6 / 12 | coop `Figure5_time_over_coop`, `Figure5_BS` (+ `comparison_homo_vs_heteroDimer`) | `Figure5plots/rates_over_diff_coop_compressed_with_HOMODimer_approxEq_*`, `concentration_over_4_scenarios_*`, `numofBS_over_4_scenarios_*` | high |

## Supplementary figures S1-S14

| SI | Content (caption) | Notebook(s) | Exported files (folder) | Conf. |
|---|---|---|---|---|
| S1 | N*s of fixed mutations vs adaptation rate, fixation statistics (smooth, T=8, l=6, eps=3) | smooth `selection_coeff_allGPmaps` (A-F); `selection_coeff` (example trajectories at three grid points) is not in the final SI | `selection_coeff_DFE/*` | high |
| S2 | STLC control without crosstalk: A trajectories, B site composition, C mismatch ratios | STLC `SI_plots_fig1&2` | `SI_plots/fitness_without_crosstalk_*`, `num_of_BS_without_crosstalk_*`, `mismatch_dist_cognate_colored_*_withoutXtalk` | high |
| S3 | STLC for eps {1.5,...,3}, l {6,...,12}: A rho distributions, B D and rate, C site contributions, D rate from D | STLC `SI_plots_fig2_compact` (2x2), `SI_plots_fig1&2` (full 4x5) | `SI_plots/rho_plots_*`, `info_rate_curves_*`, `cognate_occupancy_at_optimum_*`, `info_rate_prediction_*` | high |
| S4 | smooth GP maps, l 6 vs 12 x T 3 vs 8 x eps: A rate landscape, B occupancy curves, C ranked sites | smooth `low_high_comparison`, `low_high_comparison_BS` | `SI_fig3/rates_high_vs_low_all_*`, `occupancy_curves_*`, `binding_sites` | high |
| S5 | optimal solutions: A rho_ON/OFF, B optimal cmax, C site structure, D matches | smooth `low_high_comparison`, `low_high_comparison_BS` | `SI_fig3/interaction_strength_*`, `conc_list_*`, `numofBS_*`, `numofSigLoci_*` | high |
| S6 | D_fit vs D_mm, rate vs D, ordering of information measures | smooth `Dmm_rate_scans`, `info_measures_SI`, `D_fitness_high` | `SI_fig4/Dmm_vs_Dfit_*`, `combined_Dmm*`, `Dfit_vs_*` | medium |
| S7 | D~_mm landscape over (mu, cmax) and rate contours | smooth `Dmm_rate_scans` | `SI_fig4/combined_Dmm_contourf_plot`, `combined_Dmm_rates` | medium |
| S8 | optimal rates vs N*alpha and delta; rate vs D_mm | smooth `alpha_delta_dependence_dynamics`, `D_fitness_delta_dep` | `SI_deltaDep/opt_adaptation_rate_*` | high |
| S9 | four GP maps (monomer, synergy, homo-, heterodimer): rate landscapes, occupancy curves, ranked sites | coop `comparison_noCoop_Synergy_Dimer` (-> `figS09_S10_cooperative_gp_maps`, one notebook for S9 and S10) | `SI_fig5/rates_nocoop_synergy_dimer`, `occupancy_curves_*`, `ranked_BS_*` | high |
| S10 | properties of the optima of S9 (rates, cmax, matches, structure, rho) | coop `comparison_noCoop_Synergy_Dimer` | `SI_fig5/opt_adaptation_rate_*`, `concentration_*`, `numofBS_*`, `numofmatches_*`, `interaction_strength_*` | high |
| S11 | synergy eta scan (1-8) | coop `synergy_eta_scan` | `SI_figs_synergy_eta_scan/*` | high |
| S12 | homodimer Ec scan, **full** dimer model | coop `cmax_homodimer_scale` | `SI_figs_dimerCoop_ec_scan/*` | high |
| S13 | repression in the STLC limit (A schematic; B-C rates, D sites, E-G information) | repr-STLC `model_plots`, `info_time_curves`, `rates`, `Figure2_BSstructure` | `model/sigmoid_*`, `info_time/*`, `binding_sites/*` | high |
| S14 | repression on smooth GP maps (A rate planes, B rate vs mu, C difference, D occupancy, E sites) | repr-smooth `cmax_AB_scenarios`, `rate_plot_explore` | `AB_scenarios/*`, `SI_figs_repr_comparison/*` | high |

## In-text SI figures F1-F13 ("Supporting text")

| F | Content | Notebook(s) | Exported files | Conf. |
|---|---|---|---|---|
| F1 | fitness / phenotype states in the STLC limit | STLC `model_plots` (Fitness sample), `explnatory_plots` | `SI_plots/pictogram_trajectories_eps3_l8`, `Figure1plots/fitness_*` | ? |
| F2 | fitness-level information on realistic GP maps (weighted vs substitution distribution, bin dependence) | smooth `D_fitness_high`, `info_measures_SI` | `SI_fig4/Dfit_vs_weightedDfit`, `KL_plots/fitness_KL_binDependence_*` | medium; **no notebook yet** (needs the stationary segments of the 8 optima, `creevo_figures.optimum.stationary_fitness`, plus 10^8 random CREs) |
| F3 | neutral sequence distribution in (rho_ON, rho_OFF) with approximations | STLC `explnatory_plots` | `SI_plots/rho_dist_with_lines_*`, `rho_dist_with_noncognate_lines_*` | high |
| F4 | strongest evolved site vs predicted mismatch k* | STLC `SI_plots_fig1&2` | `SI_plots/mismatches_in_evolved_strong_site*` | high |
| F5 | optimal regime at higher concentrations (delta -> inf): number of sites vs cmax, mu | STLC `SI_plots_fig1&2` | `SI_plots/numOfBS_delta1e7_*_with_line_xtalking`, `rate_dynamics_delta1e7_*` | high |
| F6 | regimes where adaptation is impossible / very slow (leaky expression, crosstalk) | smooth `explnatory_plots` | `SI_fig3/leaky_expression`, `rate_dynamics_delta4_*_explanatory` | medium |
| F7 | rates vs N*alpha (smooth), l = 6 and 12 | smooth `results_over_Npop`, `Figure3_rate_over_Nalpha` | `Figure3plots/adaptation_rate_over_NpopAlpha_*`, `position_of_optima_at_various_NpopAlpha_*`, `SI_fig3/rate_over_NpopAlpha_*` | medium |
| F8 | outcomes depend on delta: rate landscapes, ... | smooth `delta_dependence_dynamics` | `SI_deltaDep/*` | high |
| F9 | optimal outcomes for delta = 1-4 | smooth `delta_dependence_dynamics` | `SI_deltaDep/opt_adaptation_rate_*`, `numofBS_delta1234*`, `occupancy_curves_delta1234*` | high |
| F10 | D_fit for different delta (binning, neutral vs adapted distribution) | smooth `D_fitness_delta_dep`, `D_fitness_alpha_transform` | `SI_deltaDep/fitness_distributions_*` | high |
| F11 | rate vs N*alpha and delta landscapes | smooth `alpha_delta_dependence_dynamics` | `SI_deltaDep/*alphaDep*` | medium |
| F12 | multiple optima at high crosstalk in repression-STLC | repr-STLC `info_time_curves` | `info_time/rho_plots_n0/n3/n10_*`, `info_across_n*` | high |
| F13 | multiple good thresholds on smooth GP maps with repression | repr-smooth `rate_plot_explore` | `SI_figs_repr_comparison/rho_*`, `rates_over_mu_marked*` | high |

## Not part of the paper (confirmed by the author; not carried into the repository)
* coop `compare_dimer_solutions`, `comparison_plots_rates`, coop `selection_coeff` (synergy version);
* smooth `fitness_time_BS_plots`, `Figure5_BS`, `Figure5_time_over_coop` (old copies of Fig 6), `small_sample_genetic_vs_mismatch_info`;
* exploratory: `similarity_scan/*`, `stuck_sequences`, `pfix_selection_effects`, `presentation_plot`, `exploring_rich_model_limit`.

## Parameters per GP-map family (SI Table S1 and captions) -> run recipes
| Family | L | l | T (noncognate) | eps | cmax, mu | delta | N | alpha | notes |
|---|---|---|---|---|---|---|---|---|---|
| STLC (Figs 2, 3, S2, S3, F1, F4, F5) | 256 | 6,7,8,10,12 | 3 (S2: 0) | 1.5, 2, 2.5, 3 | cmax 0.1, mu scanned (`logmu2` tables) | 1e7 | 100 | 1 | t_sim = 80 (S2), 100 replicates (1000 for l=8, eps=3) |
| smooth (Figs 4-5, S1, S4-S7, F2, F6) | 256 | 6 vs 12 | 3 vs 8 | 1.5/2 vs 3 | both optimised (smart scan around the ridge) | 4 | 100 (40 vs 100 in the N scans) | 1 (0.0001...25 in the N*alpha scans) | stop at F > 0.99 (alpha-dependent F_thr); t_sim = 100 (10000 at low N*alpha) |
| delta scans (S8, F8-F11) | 256 | 6 vs 12 | 8 | 3 | optimised | 1, 2, 3, 4 | 100 | 0.25, 1, 5 (+ alpha scans) | |
| synergy (Fig 6, S9-S11) | 256 | 6, 12 | 8 | 3 | optimised | 4 | 100 | 1 | eta = 3 (S11: 1-8) |
| dimer (Fig 6, S9, S10 approx; S12 full) | 256 | 6+6 | 8 | 3 | optimised | 4 | 100 | 1 | Ec = 0, -4 (S12: -8...4), homo- and heterodimer; Fig 6: approximation, S12: full model |
| repression (S13, S14, F12, F13) | 256 | 8 (STLC) / 6 (smooth) | 2-3 (STLC), 8 (smooth) | 3 | STLC: mu scanned; smooth: optimised | 1e7 / 4 | 100 | 1 | 1 activator + 1 repressor + T noncognate |

## Not shippable
`rhos_rhons_thr_info_*.pkl`, `rhoON_rhoOFF_*_bins1000.pkl`, `mu_numSigBS_*_cognate.pkl` are too large and come from random-sequence sampling
(Figs 1-3, S2, S3, S13, F3, F12). In this repository they are re-created by the random-sequence sampler (`simulator/src/tools/neutral_sampler.c`, `creevo_figures.neutral`, `creevo_figures.stlc.info_curve`).
