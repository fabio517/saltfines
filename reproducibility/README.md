# Reproducibility material for the IJGGC article

*Salt and fines near CO2 injection wells: a coupled model with PHREEQC chemistry, verified against MRST*
(manuscript v0.9). The model code is the `saltfines` package in the parent folder of this repository.

This folder lets you

1. **regenerate every generated number, table and data figure of the article from stored results** in about two
   minutes on one core (`reproduce_article.sh`), and
2. **re-run the simulations and validations behind those stored results** (hours to days of CPU), with PHREEQC 3.8.6
   and, for the code comparison, MATLAB + MRST 2026a.

The four study folders keep their original (Portuguese) names, as cited in the thesis and the article. Their notes
(`LEIAME.md`, `LEIA-ME.md`, `RELATORIO_VALIDACAO.md`, ...) are the original working documents, left unchanged; the
absolute paths they quote (`/home/labmec/...`) correspond to the locations listed under [Configuration](#configuration).

## Layout

```
reproducibility/
  reproduce_article.sh     stored results -> output/numeros.tex, output/tabelas/*.tex, output/figures/*.pdf
  paths.py, env.sh         the only place where locations are set (Python and shell); see Configuration
  path_edits.diff          every change made to the copied scripts (paths and imports only)
  EXTRACTED_RESULTS.json   stored result files that were trimmed to the arrays the pipeline reads
  article/
    analise/               analysis scripts of the article (write numeros.tex and tabelas/*.tex)
      dados/               values transcribed from Peysson et al. (2014) and Rostami et al. (2025)
      resultados/          stored outputs of the analysis scripts (reference copies)
    figures/scripts/       the six data-figure scripts used by v0.9 and their common modules
    figures/regions.tex    schematic of Fig. 1 (TikZ, no data)
    figures/graphical_abstract/  scripts of the graphical abstract (needs the thesis Blender package; see below)
    reference/             numeros.tex and tabelas/*.tex exactly as used by the manuscript v0.9
  07_validacao_saltfines/  saltfines x PHREEQC validation (V01-V12) and the thesis base case (caso_consistente)
  08_ajuste_experimental/  PHREEQC constants of the experiments and fit of the damage coefficients to core floods
  09_revisao_artigo/       article base case (run VISC) and one-parameter variations
  10_verificacao_mrst/     MRST cross-check and capillary-pressure runs (MATLAB)
  00_ferramentas/          checar_pqi.py (ASCII/DATABASE check of .pqi files, used by 07)
  thesis_style/            plot style shared with the thesis (visuals/plots/base_case.py)
  external/resultados_v3/  two small files of the legacy thesis run (parameters, history), read by V08 and V12
```

## Quick start: numbers, tables and figures

```bash
pip install -e ..            # or: export SALTFINES_SRC=/path/to/folder/containing/saltfines
./reproduce_article.sh       # about 90 s on one core; add OMP_NUM_THREADS=1 PYTHON=/path/to/python3 if needed
```

Requirements: Python 3.12 with numpy, scipy, matplotlib (tested: Python 3.12.3, numpy 2.4.4, scipy 1.17.1,
matplotlib 3.10.9) and the `saltfines` package importable (only `saltfines.parameters` is imported at this stage, so
Firedrake is not needed). Optional: PHREEQC 3.8.6 with `pitzer.dat` for `tempo_de_secagem.py` (without it, the stored
`tempo_de_secagem.json` is used and a warning is printed); `pdflatex` for `regions.pdf`. The figures use Times New
Roman from `msttcorefonts` when present (`thesis_style/visuals/plots/base_case.py`); with another font they differ in
appearance only.

Output goes to `output/` (git-ignored): `numeros.tex`, `tabelas/*.tex`, `analise/resultados/*.json`,
`figures/*.pdf` and `figures/previews/*.png`, one log per step in `log/`. Nothing outside `output/` is written. The
script ends by comparing `numeros.tex` and `tabelas/*.tex` with `article/reference/`. Every figure script checks, by
assertion, the plotted values against the macros of the regenerated `numeros.tex`.

What is recomputed from stored simulation results in the default run, and what is read as stored analysis output:

| Step | Script (`article/analise/`) | Reads | Default run |
|---|---|---|---|
| c_w and drying time at several states | `tempo_de_secagem.py` | PHREEQC (via `08_ajuste_experimental/01_phreeqc.py`) | recomputed |
| salt damage coefficient vs dry core-flood data | `fechamentos.py` | `08_ajuste_experimental/{dados,resultados}` | recomputed |
| effective CO2 permeability in the core flood | `rostami_gas.py` | `08_ajuste_experimental/resultados/run_R_central.*` | recomputed |
| skin (two radial maps, decomposition) | `skin_reanalise.py VISC`, `skin_reanalise.py vG1000` | `09_revisao_artigo/resultados/{VISC,B0,vSA040,vG1000}.*`, `08_.../TCB_sai004.*`, `07_.../CP-vazao.*` | recomputed |
| verification and one-parameter sensitivity | `verifica_sensibilidade.py VISC` | the 26 runs of `09_revisao_artigo` (about 200 MB, not in this repository) | **stored** `verificacao_sensibilidade.json`, unless all 26 run files are present |
| MRST comparison and capillary runs | `mrst.py` | `10_verificacao_mrst/resultados/*.{mat,json,npz}` | recomputed |
| macros and tables | `gera_numeros.py` (+ `numeros_caso_base.py`) | all of the above | recomputed |

With the complete 09 run files in place (see [Re-running](#re-running-the-simulations)), the same script recomputes
`verificacao_sensibilidade.json` too; the result was checked to be byte-identical to the stored file.

### Result of the comparison (run of 2026-12-01)

- `tabelas/*.tex`: all eight files identical to `article/reference/tabelas/`.
- Figures: the six data figures and `regions.pdf` render pixel-identical (300 dpi, `pdftoppm`) to the PDFs used by
  the manuscript.
- `numeros.tex`: differs from `article/reference/numeros.tex` in one value and 18 extra macros (see next section).

### Known differences in numeros.tex

The manuscript v0.9 uses the `numeros.tex` generated for draft v0.4 (repository commit `32cd577` of the article),
renamed from `numeros_v04.tex` when v0.9 became the main file. The analysis scripts were changed twice after that, and
the scripts here are the current ones:

1. `aguaPoroAberto`: `+1.9` in the manuscript, `+2.0` here. On 2026-11-23 the pore volume opened by dissolution was
   put on the same basis as the total water defect (initial water instead of initial pore volume; commit `6fc59c7`
   of the article: "na base da agua inicial o poro aberto passa de +1,9% para +2,0%"). The manuscript text (Section 3.2,
   Code checks, water balance) still prints +1.9 %. **Author decision pending:** update the text to +2.0 % or keep v0.4.
2. Eighteen macros added on 2026-11-24 (commit `2e26695`: `betaSDados`, `kSecoCinquenta`, `salFechadoVolCinquenta`,
   `salFechadoVolMinUm`, `salUmAnoCinquenta`, `salTrintaAnosCinquenta`, `capSapBaseArr`, `linVDArr`, `linVDAnalArr`,
   `linXDArr`, `radSAnalArr`, `radSMrstArr`, `radSSfArr`, `radSapArr`, `radSigmaArr`, `radVDAnalArr`, `radVDMrstArr`,
   `radVDSfArr`). They are not used by the v0.9 text; their presence does not change the compiled article.

Apart from these, the regenerated `numeros.tex` is identical, line by line, to the manuscript copy; it is also
identical to the article's `numeros.tex` at commit `2e26695`.

## Map: article item -> script -> stored result

| Article item | Script | Stored inputs (this repository) |
|---|---|---|
| Fig. 1 (regions, schematic) | `article/figures/regions.tex` | none |
| Table 2 (MRST comparison), `tabelas/mrst_comparacao.tex` | `analise/mrst.py`, `gera_numeros.py` | `10_verificacao_mrst/resultados/{compara_linear,compara_radial,termo}.json` and `.mat` |
| Fig. 2 (MRST comparison), `mrst-comparison.pdf` | `figures/scripts/fig_mrst_comparacao.py` | `10_.../resultados/{compara_*.json, compara_radial_series.npz, lin_N1000.mat, vAGUA.*}` |
| Section 4 constants, Fig. 3 (drying time), `drying-time-v4.pdf` | `tempo_de_secagem.py`; `fig_drying_time_v4.py` | PHREEQC; `07_.../V01_ancoras/resultados/conjuntos.json`, `V09_frente_seca_residual/resultados/*`, `V12_ponta_a_ponta/resultados/{historico.csv, metricas.json}` |
| Fig. 4 (profiles at 10 PVI), `profiles-v3.pdf` | `fig_profiles_v3.py` | `09_revisao_artigo/resultados/VISC.*`, `08_.../resultados/ajuste.json` |
| Section 6.1, Fig. 5 (skin), `skin-v3.pdf` | `skin_reanalise.py vG1000`; `fig_skin_v3.py` | `09_.../resultados/vG1000.*` |
| Sections 6.2-6.3 (well pressure, sensitivity) | `skin_reanalise.py`, `verifica_sensibilidade.py` | `09_.../resultados/*.json` and run files (see above) |
| Calibration numbers (damage coefficients) | `fechamentos.py`, `rostami_gas.py` | `08_ajuste_experimental/resultados/{ajuste.json, run_R_central.*}`, `08_.../dados/*.json` |
| Supplementary table of states, `tabelas/estados.tex` | `numeros_caso_base.py` | `tempo_de_secagem.json` |
| Supplementary convergence table, `tabelas/convergencia.tex` | `numeros_caso_base.py` | `verificacao_sensibilidade.json`, `09_.../resultados/newton_VISC.json` |
| Supplementary sensitivity table, `tabelas/sensibilidade.tex` | `numeros_caso_base.py` | `verificacao_sensibilidade.json` |
| Supplementary figure (displacement), `displacement-v2.pdf` | `fig_displacement_v2.py` | `09_.../resultados/VISC.*` |
| Supplementary capillary pressure: `tabelas/mrst_{capilar,kelly_mathias,patamares,malha}.tex`, `mrst-capillary.pdf` | `mrst.py`, `gera_numeros.py`; `fig_mrst_capilar.py` | `10_.../resultados/{base,km,ot,vk}_*.mat`, `compara_cap*.json`, `km2018_digitalizado.json` |
| Every `\nv{...}` macro in the text | `gera_numeros.py` | each line of `numeros.tex` names its source file and key in a comment |

Section and figure numbers refer to the v0.9 manuscript. The graphical abstract (`graphical-abstract-v2.pdf`) is an
illustration composed from a Blender render of the thesis package `visuals/co2viz`, which is not distributed; its
scripts and the profile data it plots are in `article/figures/graphical_abstract/` (set `CO2VIZ_DIR` to use them).
The PHREEQC constants table and the base-case parameter table are typed in the manuscript; their values come from
`08_ajuste_experimental/resultados/constantes_phreeqc.json` and `07_validacao_saltfines/caso_consistente/`.

## Data in this repository

Size: about 103 MB (largest file 7.9 MB). Simulation outputs were selected as follows:

- **Kept in full**: every JSON/CSV the article pipeline reads; all of `08_ajuste_experimental/resultados` (except
  logs and one PNG); all JSON of `09_revisao_artigo/resultados` and `10_verificacao_mrst/resultados`; the summary
  files (JSON, CSV, TXT, `.pqi` up to 50 kB) of every 07 test, plus `resultados_gerais/tabela_mestra.csv`.
- **Trimmed** (33 files; listed in `EXTRACTED_RESULTS.json` with the original size, SHA-256, kept and dropped
  arrays): `09_revisao_artigo/resultados/{VISC,B0,vSA040,vG1000}.npz`, `07_.../caso_consistente/resultados/CP-vazao.npz`,
  `10_.../resultados/{compara_radial_series,vAGUA}.npz` and 26 `.mat` files of 10. Only the arrays the pipeline reads
  were kept; values are unchanged (checked element by element), and the pipeline output with the trimmed files is
  identical to the output with the originals.
- **Left out** (about 2.3 GB): field snapshots (`.vtu`, `.pvd`, 07: 285 MB), 07 run arrays (`.npz`, 1.1 GB), large
  07 JSON/CSV profiles and series (> 50 kB, 366 MB), raw PHREEQC outputs (`.sel`, `.pqo`, `.out`, `.xls`, `.gz`,
  `saida_phreeqc/`: about 150 MB), the run files of 22 of the 26 runs of 09 (197 MB), 23 unused MRST `.mat` files and
  5 `.npz` of 10 (103 MB), audit dumps, logs, PNG previews and `__pycache__`. All of these are regenerated by the run
  scripts below.

## Re-running the simulations

Simulations need the `saltfines` package with Firedrake (tested: Firedrake 2026.4.0, PETSc/petsc4py 3.25.0, vtk 9.6.2,
Python 3.12.3), one thread per process (`OMP_NUM_THREADS=1`). PHREEQC: the command-line program 3.8.6 with its
`pitzer.dat` (md5 `0cb9cd2a566e256ff616982e5f2c2169`; `phreeqc.dat` only for labelled sensitivity runs). Runtimes
below are wall-clock times recorded in the stored results or in the notes, on a shared 24-core workstation.

| Folder | What it produces | Order | Time |
|---|---|---|---|
| `08_ajuste_experimental` | constants at the experimental states; core-flood runs; fit of the damage coefficients; thesis base case with reduced fines inventory (`TCB_sai004`) | `01_phreeqc.py`; `lanca_rodadas.sh`, `lanca_rodadas2.sh` (20 runs of `02_roda.py`); `03_ajuste.py`; `06_roda_caso_base.py`; `04_caso_base.py` (see `LEIAME.md`, section 2) | PHREEQC seconds; `TCB_sai004` 11 min (other run times not recorded) |
| `09_revisao_artigo` | article base case `VISC`, `B0`, 19 variations `v*`, graded-grid runs `vG*`, Newton count | `roda.py <id>` (`--lista`; `lanca.sh` launches all ids of `roda.py`, `lanca_v.sh` the `v*` set), `roda_graduada.py vG500/vG1000/vG2000/vG1000DT001/vG1000TS002`, `conta_newton.py` | 7 to 59 min per run (VISC 31 min; vN2000 52 min; vDT0005 59 min); about 12.6 CPU h for the 26 runs |
| `10_verificacao_mrst` | saltfines reference runs, MRST runs, comparison JSON | `roda_referencia.py vGSAL` (and vAGUA, vSAL, vGAGUA, vGSAL500, vGSAL2000); `roda_matlab.sh` for `termo`, `bo_linear`, `roda_rad`, `roda_cap`; `compara_linear.py`, `compara_radial.py`, `compara_cap.py`, `compara_cap_malha.py`; `figura.py`, `figura_cap.py` (commands in `LEIA-ME.md`) | 12 to 20 min per 1000-cell run in either code; about 38 min at 2000 cells |
| `07_validacao_saltfines` | validation V01-V12 against PHREEQC; thesis base case runs (`caso_consistente/roda_tc.py`, `roda_controle.py` for `CP-vazao`) | `roda_tudo.py --lista`, then `roda_tudo.py --paralelo 4` (V01 first, then V02-V10, then V11-V12, then the synthesis); details in `RELATORIO_VALIDACAO.md`, section 8 | from seconds (V01) to 6 CPU h (V09); the whole battery takes days of CPU (`RELATORIO_VALIDACAO.md`, 8.4); `CP-vazao` 12 min |

Order across folders: 07 (`V01_ancoras/resultados/conjuntos.json` is read by later tests and by the drying-time
figure) -> 08 (`ajuste.json` is read by 09's analysis) -> 09 -> 10 (`roda_referencia.py` reuses `09_revisao_artigo/roda.py`)
-> `reproduce_article.sh`. Re-running a folder overwrites its `resultados/`.

MATLAB + MRST (folder 10 only): MRST 2026a with the modules `ad-core`, `ad-blackoil`, `ad-props` and, for `termo.m`,
`co2lab-mit`. `roda_matlab.sh` runs `"$MATLAB" -singleCompThread -batch` after `run('$MRST_ROOT/startup.m')`. See
`10_verificacao_mrst/LEIA-ME.md` for MRST pitfalls (the `sombra/getDatasetPath.m` shadow prevents a dataset download).

Not reproducible from this repository alone: `10_verificacao_mrst/km2018_vetor.py` (needs the PDF of Kelly and
Mathias 2018, `KM2018_PDF`; its output `km2018_digitalizado.json` is included); thesis figure scripts of 07 that read
the PHREEQC battery folders `01_...` to `05_...` of the original project (`comum/figuras_termo.py`, `resultados_gerais/termo`);
scripts that read the legacy run fields `resultados_v3/v3_campos` (`00_mapas/existentes/m4_*.py`); the graphical
abstract render.

## Configuration

All locations come from `paths.py` (Python) and `env.sh` (shell launchers); both read the same environment
variables, and both default to locations relative to this folder.

| Variable | Default | Used for |
|---|---|---|
| `SALTFINES_REPRO_ROOT` | this folder | root holding `07_...` to `10_...` and `article/` (in the original layout, `hidro-geo-quim/CCS_Injetividade`) |
| `SALTFINES_REPRO_OUTPUT` | `<root>/output` | regenerated numbers, tables, figures; scratch of audit scripts |
| `SALTFINES_SRC` | parent of `<root>` | folder that contains the `saltfines` package (put on `sys.path`; harmless if installed) |
| `PYTHON` | `python3` | interpreter started by the launchers |
| `PHREEQC` | `phreeqc` on `PATH`, else `/usr/local/bin/phreeqc` | PHREEQC command-line program |
| `PHREEQC_DATABASE_DIR` | `/usr/local/share/doc/phreeqc/database` | folder with `pitzer.dat` and `phreeqc.dat` |
| `MATLAB` | `matlab` | folder 10 |
| `MRST_ROOT` | `<root>/external/MRST-2026a` | folder with MRST's `startup.m` |
| `SALTFINES_THESIS_DIR` | `<root>/thesis_style` | plot style module |
| `SALTFINES_V3_DIR` | `<root>/external/resultados_v3` | legacy thesis run |
| `CO2VIZ_DIR`, `KM2018_PDF` | `<root>/external/...` | not distributed (see above) |

Original machine paths and their replacements: `/home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade` ->
`SALTFINES_REPRO_ROOT`; `/home/labmec/Documentos/co2-injection/participants/fabio_martins` -> `SALTFINES_SRC`;
`.../venv-firedrake/bin/python` -> `PYTHON`; `/home/labmec/Documentos/artigo_ijggc/{figures,numeros.tex,tabelas}` ->
`SALTFINES_REPRO_OUTPUT`; `/home/labmec/Documentos/thesis/Figures` -> `SALTFINES_REPRO_OUTPUT/thesis_figures`;
`/usr/local/bin/phreeqc` and `/usr/local/share/doc/phreeqc/database` -> `PHREEQC`, `PHREEQC_DATABASE_DIR`;
`/home/labmec/installation/bin/matlab` and `.../mrst-2026a/MRST-2026a` -> `MATLAB`, `MRST_ROOT`.

Changes to the copied scripts are limited to these locations and the imports that read them; numerical content,
parameters and analysis logic are untouched. `path_edits.diff` lists every change (216 files). Besides the path
substitutions, the article scripts write to `SALTFINES_REPRO_OUTPUT` instead of the article folder
(`comum_an.OUT`, `gera_numeros.py`, `numeros_caso_base.py`, `comum_fig.ART`, `fig_mrst_*.py`), and `comum_v3.py`
checks the figures against the regenerated `numeros.tex` (it read `numeros_v04.tex`, the file that the manuscript
now uses as `numeros.tex`). `analise/refaz_tudo.sh` is the original v0.4 driver, kept for reference; use
`reproduce_article.sh`. Stored result files keep the absolute paths of the original machine in provenance fields
(`script`, `pqi`, `origem`); they are not read by the pipeline.

## Third-party material

No PHREEQC database, MRST file or article PDF is included. The repository contains values taken from published
papers, each with its source in the file:

- `08_ajuste_experimental/dados/`: Rostami et al. (2025, Energy Fuels 39, 4395) tables (EXP-1, EXP-3); Md Yusof et
  al. (2021, SPE J. 26, 1455; 2022, J. Pet. Explor. Prod. Technol. 12, 2191) numbers from the text; Bacci et al. (2011,
  Energy Procedia 4, 4450) Table 2. `08_ajuste_experimental/yusof/` holds a survey of the Yusof papers and
  `dados/yusof2021b_45ensaios.json`, values for 45 tests.
- `article/analise/dados/`: Peysson et al. (2014, IJGGC 22, 291) and Rostami et al. (2025) tables.
- `10_verificacao_mrst/resultados/km2018_digitalizado*.json`: curves of Kelly and Mathias (2018, J. Fluid Mech. 852),
  Figs. 6 and 7, extracted from the vector drawing of the PDF.
- `10_verificacao_mrst/sombra/getDatasetPath.m`: a stand-in for an MRST function (MRST is GPL-3.0).
- `thesis_style/visuals/plots/base_case.py`: from the author's thesis repository.
