# Which input / plotting-data files are needed (selection from the author's full folders)

Folder names that refer to the author's archive (`limit_cooperativity_model/...`) are the original ones; the folders of this repository are called
`smooth_threshold`, `stlc`, `cooperativity`, `repression_smooth`, `repression_stlc` (table in `../data/README.md`).

## Starting point
`paper_source_code2.zip` added the parameter tables (`inputs/*.dat`) and the processed plotting data to the first zip
(597 new files, 490 MB, nothing in the first zip changed). Inventory of `inputs/` (without start sequences):
151 small label tables + 149 big tables (468 MB); processed data: 192 files in `plotting_data/` (5 MB).

## How the selection was made
1. **What the notebooks load.** The code of all notebooks was scanned for file names (string literals, with
   `%d`/`{}` placeholders turned into patterns; commented-out lines ignored) and matched against the files.
   Figure notebooks (`MAIN`, `SI`, `REPRESSOR` in `notebook_inventory.csv`) load **only plotting data**
   (190 of the 192 files, 5.3 MB) - none of the `inputs/` tables. Those 190 files are kept in `figures/data/plotting_data/`.
2. **Which tables produced that data.** Every processed file has the columns (label, cmax, mu), so each was checked against
   all label tables: 146 of 182 files with such columns are explained by at least one table (the others are
   `Npop1000`, `dimer_coop`, `KL_..._optimum`, `old_coop`, `IT_...` files, listed with "table not determined" in the manifest).
   Where several tables have identical content (e.g. the `smartScan_alpha*` copies) the ones that a notebook loads by name
   were kept. Plus the tables loaded by figure notebooks directly and the STLC tables of `fitness.ipynb` / `generate_input_params.ipynb`.
   Result: **85 label tables, 3.7 MB** (`simulator/data/input_tables/`).
3. **Big tables are not stored.** In 108 of 108 checked cases a big table is exactly *label table x replicates* with the replicate index
   inserted and `fitLevel` inserted before the number of TFs (a function of alpha for the alpha-dependent scans).
   `simulator/data/table_recipes.json` + `simulator/workflows/expand_param_table.py` rebuild **70 big tables (288 MB) byte for byte** from the shipped
   label tables (tested against the originals). The `*_TEST*`, `*_missing`, `*_endBatch`, `*_chunk*`, `*_extra90`, similarity-scan and
   other run-management variants were not selected.

## Limits of this selection (please check)
* The figure notebooks loop over parameter sets (alpha, delta, l, ...) and the file patterns cover the whole loop, so a file is
  "loaded by a figure notebook", not necessarily "shown in a panel". `figures` in `data_manifest.csv` is therefore at notebook level.
* **Processed STLC data (third upload, `plotting_data_STLC.zip`)**: 20 files (0.7 MB) are in `figures/data/plotting_data/stlc/`
  (checkpoint copies were ignored). The multi-eps files (`to_1e-5_limit_data_..._eps1.522.53_..._delta1e7[_with_l7]`, alpha 0.25 / 1 / 5)
  contain exactly the (eps, l, mu) grid of the label table `l6781012_eps1.522.53_R2_logmu2.dat` (1446 distinct points incl. l = 7), the
  `eps3` files that of `l8_eps3_R2_logmu2.dat`; both are shipped. Six of the 20 files are not referenced by any notebook name
  (`limit_data_*linear_times*`, `*eps1.523*`, `*sample_size_2env*` without success rate, `*alpha1_l12.dat`, plain `limit_data_*alpha1_delta1e7`): probably older versions; marked in the manifest.
* **Not shipped (by decision): the information-theory pickles** of the STLC figures: `rhos_rhons_thr_info_R*_L*_l*_n*_eps*_eta*_cmax*.pkl`
  (Figs 1-3, S2, S3), `mu_numSigBS_numSigStd_kSigBS_kSigStd_cognateSites_sampleSize_label_n*_cognate.pkl` (the `n3` `.txt` version exists)
  and, for the repressor version, `rhoON_rhoOFF_{lin,log}thr_info_R*_L*_l*_repr1_n*_eps*_eta1_cmax*(_zoom_in2)_bins1000.pkl`.
  They come from `info_calc/calculate_cooperative_rho.py`, which reads mismatch statistics of random sequences produced by another project folder
  (`crosstalk_onePromoter_onGrid/...`, not in the zip) and ran 10 cores for up to 100 h per parameter set. Decision (author): not shipped, too large; they are derived from random-sequence samples, so they
  are replaced by the random-sequence sampler (`simulator/src/tools/neutral_sampler.c`, `creevo_figures.neutral`; see `analysis_pipeline.md`).
* Start sequences: the `initialSequences_*` folders are empty except 50 leftover files in `limit_cooperativity_model/inputs/initialSequences_l7_L256_xtalkingTFs3`
  (replicate indices 32-494). `generate_start_sequences 7 256 4 <dir> --count 500` reproduces **all 50 byte for byte** (including indices above 100,
  so the stream continues beyond 100 files as the 1000-replicate STLC scans need).
* Raw runs (`data_out/`) are not part of the zip; sizes of the raw data and the exact scan lists remain to be written down per figure.
