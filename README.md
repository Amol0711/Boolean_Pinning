# Minimum Permanent Pinning and the Value of Rule Information in Random Boolean Networks

Ziyu Xuan, Yang Liu, Amol Yerudkar, Jianquan Lu and Shaoting Tang

**Version `v1.0.0`** · **[Computational supplement (PDF, 20 pages)](TNSE_Pinning_Computational_Supplement.pdf)**

Page S1 summarizes the main comparisons and points to the corresponding sections of the paper. Sections S1–S4 describe the sampling and certification procedures, finite-network results, limiting coverage calculations and CD4 certificates. Page S20 explains which experiments use the same networks.

The PDF can be read on its own. To reproduce the numerical results, use **quick** for the tables, plotted values and CD4 certificates, or **full** to repeat the sampling experiments as well. [Finding a result](#finding-a-result) connects the paper and supplement to the generated files.

## Quick start

Use tag `v1.0.0` for the computations in the paper. If you have the ZIP, extract the outer archive once and open a terminal in the folder containing this README. To obtain the same version with Git, run

```bash
git clone --branch v1.0.0 --depth 1 https://github.com/Amol0711/Boolean_Pinning.git
cd Boolean_Pinning
```

Keep the four files together. Run `pinning.pyz` directly and leave `observations.zip` intact.

| File | Contents |
| --- | --- |
| `TNSE_Pinning_Computational_Supplement.pdf` | Methods, numerical results and certificates for the paper. |
| `pinning.pyz` | Executable Python archive with readable Python and C++ sources, the figure sources and the comparison manifest. |
| `observations.zip` | Study designs, retained draws, pin sets, model and other inputs. |
| `README.md` | Instructions, result locations, seed conventions and data provenance. |

[Inspecting the methods](#inspecting-the-methods) explains how to extract the source code and trace an individual network.

The tested environment is Linux with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Run these commands from that folder.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -B pinning.pyz verify
python -m pip install numpy==2.3.5 scipy==1.17.0
python -B pinning.pyz quick
python -B pinning.pyz check runs/quick
```

Only dependency installation needs a package source. With the packages installed, all calculations run offline. Quick mode runs without a compiler or TeX. Allow at least 500 MB of free working space in addition to the Python environment. Use a writable directory and keep Python assertions enabled.

**Expected result.** The last line of the check should read `PASS. All 88 outputs match.` Open `runs/quick/results/` to inspect the numerical results. The file `runs/quick/summary.json` records the mode, environment, elapsed time and SHA-256 digest of every output. Small differences in the environment or elapsed time do not enter the numerical comparison.

**Measured running times.** On a two-core Linux machine with Python 3.12.3, NumPy 2.3.5, SciPy 1.17.0 and g++ 13.3, `quick` took about 31 seconds and `full --workers 2` took about 12 minutes. These measurements exclude environment setup and figure compilation. Times vary with hardware and software.

## Reproducing the figures

After a successful quick run, choose either command. The destinations differ, so both commands can also run in sequence. To use a full run instead, replace `runs/quick` with `runs/full`.

```bash
# Export all seven editable drawings and their data without installing TeX
python -B pinning.pyz figures runs/quick --sources-only --output runs/sources

# Export the sources and compile all seven vector PDFs
python -B pinning.pyz figures runs/quick
```

The second command requires pdfLaTeX with `standalone`, TikZ, PGFPlots 1.18 or later, Latin Modern, Helvetica support and the AMS packages. It typesets Figure S2 twice for the shared legend. The article figures appear under `runs/quick/figures/main/` and the supplement figures under `runs/quick/figures/supplement/`. Both folders include their own `data/` and can be used independently. To rebuild one figure after editing, run pdfLaTeX on the corresponding wrapper from that folder, for example `pdflatex fig4_apc.tex`.

The command checks the numerical run before exporting. Both commands require an unused destination outside `results/`. Use `--output` to select another directory. The reference comparisons cover numerical outputs and source files. PDF metadata and rendering can vary with the TeX installation.

## Repeating the simulations

Full mode requires a C++17 compiler and a temporary directory that permits execution. The package was tested with GNU g++ 13.3 and 14.2. The commands below use two simulation workers. Changing the worker count preserves the seeds and draw order.

```bash
export CXX=g++
python -B pinning.pyz full --workers 2
python -B pinning.pyz check runs/full
```

| Command | What it verifies |
| --- | --- |
| `verify` | Checks the bundled modules, LaTeX sources and inputs against the integrity manifest using only the Python standard library. |
| `quick` | Recomputes statistics from retained draws, checks changed pin sets, recomputes both limiting laws, and enumerates CD4 certificates from the Boolean model. |
| `full` | Regenerates the multigraph, joint, simple, ranking, matched, paired and peeling samples. Checks the original network digests and witnesses, repeats all checks in `tests` and applies all quick-mode output checks. |
| `tests` | Runs the three C++ suites for ranking, synchronous feasibility and the constructions. It independently checks the first triple of every K block (750 networks). Use `python -B pinning.pyz tests`. |
| `figures DIRECTORY` | Checks an existing run, exports 14 LaTeX sources and 12 CSVs, and builds the four article and three supplement figures unless `--sources-only` is given. |
| `check DIRECTORY` | Checks a finished run against its own summary and the bundled reference hashes. It reads existing files without resampling. |

The program saves the result folder after all comparisons succeed. It preserves existing runs. For a repeat, use `python -B pinning.pyz quick --output runs/quick-2` and then `python -B pinning.pyz check runs/quick-2`. Use the same option with `full`. If a comparison fails, inspect the named output, run `verify` and check the two dependency versions. If the compiler cannot run in the default temporary directory, set `TMPDIR` to a writable, executable location.

## Finding a result

Paths below start in `runs/quick/results/` or `runs/full/results/`. Tables and figures with an S prefix belong to the supplement. Source paths in the last column start at the root of `pinning.pyz`.

| Paper or supplement | Generated evidence | Computation in the source archive |
| --- | --- | --- |
| Sections 5.2–5.3, Table 2, Figures 1–2, Tables S1 and S12 | `finite/mixtures.tex`, `information/coverage.csv`, `information/crossings.csv`, `diagnostics/levels.csv` | `tools/information.py`, `tools/numerics/limits.py`, `tools/diagnostics/gamma_bounds.py` |
| Section 6.1, Table 3, Sections S1.2 and S2.1–S2.6 | `finite/ab_budget.tex`, `finite/coverage.csv`, `finite/distribution.csv`, `finite/theorem_constants.csv`, `diagnostics/fair.csv` | `ensembles.py`, `finite.py`, `tools/diagnostics/verify.py` |
| Three constructions on the original A and B draws | `matched/draws.csv`, `matched/summary.csv`, `matched/changes.csv` | `tools/matched/study.py`, `tools/refinements/refinements.hpp` |
| S2.6–S2.8, peeling, simple digraphs and joint laws | `diagnostics/peeling.csv`, `finite/simple_refinement.csv`, `finite/joint_cells.csv`, `finite/joint_rules.csv` | `tools/peeling.py`, `ensembles.py`, `finite.py` |
| Section 6.2, S2.9–S2.11, paired laws | `boundary/summary.csv`, `boundary/paired_contrasts.csv`, `refinements/k/summary.csv`, `finite/algorithm_timing.csv` | `archive/engine/reliability/summarize.py`, `tools/make_reliability.py`, `tools/refinements/kstudy.py`, `finite.py` |
| Section 6.3, Section S1 and the paired comparison on pp. S1 and S20 | `hidden/draws.csv`, `hidden/summary.csv`, `hidden/diagnostics.csv` | `tools/hidden/study.py` and `tools/hidden/sample.cpp` |
| Figure 3, pp. S8 and S14 | `figure-data/recovery.csv` from `matched/summary.csv` and `refinements/k/summary.csv` | `figures.py` |
| Figure 4, p. S17 and Table S16 (p. S18) | `figure-data/apc_nodes.csv`, `figure-data/apc_counts.csv`, `cd4/certificates.csv` | `figures.py` and `tools/cd4/certify.py` |
| Table 4 and S4 | `cd4/certificates.csv`, `cd4/competitors.csv`, `cd4/support_layers.csv`, `cd4/isolated_maps.csv` | `cd4.py` and `tools/cd4/certify.py` |
| CD4 structural bounds and refinements | `cd4/fvs.csv`, `diagnostics/cycles.csv`, `diagnostics/order.csv`, `refinements/cd4/targets.csv` | `tools/diagnostics/verify.py` and `tools/refinements/cd4study.py` |

The 12 files in `figure-data/` supply the plotted data. Figure 1 is a schematic. Its 49 and four pins are the 95% limiting budgets for B in Table 2. Figure 2 uses `coverage_figure.csv`. Figure S1 uses the five `pmf_*.csv` files, Figure S2 uses `finite_performance.csv` and `failure_ratio.csv`, and Figure S3 uses `reliability_figure.csv`. Article Table 3 uses `finite/ab_budget.tex`. The 23 numerical TeX inputs used in the supplement follow the same paths under `results/`.

**Reading Figures 1 and 2.** The budgets in Figure 1 and the first panel of Figure 2 refer to multigraph mixture B. The 95% limiting budgets are 49 pins with hidden rules and four with observed rules. At a fixed budget of four, observation raises limiting coverage from 62.41% to 97.58%. For C and D the observed budgets are both three, while the hidden budgets are 12 and 19. Table S12 gives the probabilities on either side of each crossing. The finite-network results in Section 6.3 concern the specified ranking rule. They do not establish the optimal finite budget.

**Reading Figure 3.** At each network size, compare the three nested sets of draws meeting the same budget, four pins for B and five for K3. Subtract `raw_fits` from `used_fits` for the used-slot gain and `used_fits` from `local_fits` for the additional localization gain. The denominator is the sum of the two gains. At 25,600 vertices, localization accounts for 34 of 44 recoveries in B. Used slots account for 1,798 of 1,916 recoveries in K3. These shares describe the recovered draws only.

**Reading Figure 4.** Fix the exterior of the 17-variable APC residual at target. Hold GATA3, TBET and proliferation at zero. Start FOXP3 at zero and vary all 13 remaining bits. Releasing FOXP3 gives 1,024 starts reaching the target and 7,168 reaching the competing fixed point. Holding FOXP3 at zero sends all 8,192 starts to the target within three synchronous updates. The separate full-network certificate bounds convergence by 13 rounds. For the bit order see Table S16. The target and competitor have codes 576 and 2.

The node file contains the union of the positive-time images, 52 states with three pins and 24 with four. A zero in `first_step_starts` marks a state first reached after the first update. A fixed point is its own successor. Summing `first_step_starts` by panel and attractor gives the counts in `apc_counts.csv`. The drawing coordinates group states by distance to the fixed point.

### Three checks by hand

1. In `matched/changes.csv` select mixture B, size 25600, replicate 1134. The pins 1811, 13357 and 17970 empty the support bound in 31 iterations (p. S4). This reduces the cost interval from [2, 5] to [2, 3]. Draw and vertex indices start at zero.
2. In `hidden/summary.csv` select size 1600 and budget 4. The paired difference is 6,817–6,899. Four draws have both decisions unresolved. They explain the difference between the marginal lower bound of 6,813 and the paired lower count of 6,817.
3. In `cd4/competitors.csv` select `target_id = CD4_OFF_FP03` and `pin_mask = 260`. The competitor has code 12 and mismatch mask 4. Clamping HLX removes its sole mismatch. The calculation checks 22,082 cheaper target–set pairs, including 955 cases with a competitor only after clamping.

To inspect these rows directly after a quick run, use the following commands.

```bash
grep '^B,25600,1134,' runs/quick/results/matched/changes.csv
grep '^1600,4,' runs/quick/results/hidden/summary.csv
grep '^CD4_OFF_FP03,260,' runs/quick/results/cd4/competitors.csv
```

## Inspecting the methods

For normal use, run the application directly. To inspect the source code, the following optional commands unpack the plain-text sources and data into a new `study` folder. They also reproduce the worked support trace on page S4. Keep the two original archives beside `study`.

```bash
python -m zipfile -e pinning.pyz study
python -m zipfile -e observations.zip study
python -B study/tools/matched/study.py --witness B 25600 1134
```

`study/__main__.py` contains the workflow. `study/checks.json` lists 45 computational source files, 14 LaTeX artwork sources, 54 inputs and the expected digests for 88 outputs. The manifest lists the reference SHA-256 values used for comparison. The application compiles the C++ code locally for `full` and `tests`. The source directory can also be run as `python -B study verify`.

### Tracing a draw

The following paths start inside `observations.zip` or in the extracted `study/` directory.

- **Original multigraph records.** In `archive/engine/baseline/original/ensembles/`, `design.json` defines the sampling designs. The 35 compressed tables under `observations/` retain 250,000 A–E draws, 18,000 joint-law draws and 20,000 additional J1 draws. Each row preserves the replicate index, network digest, initial cost bounds, pin set and diagnostics. For the worked example, open `observations/bernoulli/B_n25600.csv.gz` and find replicate 1134.
- **Matched comparisons.** All three constructions use the same 100,000 original A and B draws. The physical dependency check raises 14 lower bounds across A–E before the matched comparisons. In B, localization narrows 595 intervals and determines 129 previously unresolved minima. The changes are recorded in the generated `matched/changes.csv`.
- **Separate ranking experiment.** The 40,000 rows in `evidence/hidden/draws.csv` give the network size `n`, draw index `i`, seeds `wiring_seed` and `rule_seed`, and sets `pins4` and `pins49`. Each set lists distinct zero-based vertex indices in increasing order, separated by periods. A vertex chosen for several cycles appears once. The two budgets use the same network.
- **Timing summaries.** Both modes use the recorded times from 1,250 calls on 250 graphs and six CD4 settings. The elapsed time in a new run measures the local computation.

The K array in `evidence/k.npy` contains one record per network, ordered by size, block, index and law. Its ten columns store the eight measurements after `family` in `boundary/draws.csv` followed by the two costs after `family` in `refinements/k/draws.csv`. Join the exports on `n, block, index, family`. Counts of triples and network cases refer to the same sample.

<details>
<summary>Random streams, sample sizes and draw reuse</summary>

For A–E, `j` runs from 1 to 5. For J1–J3 it runs from 1 to 3. Size index `s` runs from 0 to 4 for 100, 400, 1,600, 6,400 and 25,600 vertices. Draw indices `i` and block indices `b` start at zero. Brackets denote NumPy seed sequences.

| Experiment | Generator and seed | Draws and reuse |
| --- | --- | --- |
| A–E original | PCG64 `[2026101301,j,n,i]` | 250,000. The three constructions share the 100,000 original A and B networks. |
| A–E independent | PCG64 `1000*j+s` | 250,000, with 10,000 per stream. |
| Simple digraphs | PCG64 `50000+1000*j+n` | 35,500 distinct accepted networks at 1,600 and 6,400. Both search limits share the sample. |
| Joint laws | PCG64 `[2026101504,j,n,i]` | 18,000 at 100, 1,600 and 25,600. |
| J1 follow-up | PCG64 `[2026101601,3101,25600,i]` | 20,000 additional draws after cell selection. |
| J2 replication | PCG64 `70000+n` | 12,000 at 400, 1,600, 6,400 and 25,600. |
| Algorithm 1 timings | Original A–E seeds | Replicates 0, 1000, …, 9000. Five calls after one warm-up per graph. |
| K1–K3 | MT19937-64 `20261222111000+100*s+b` | 50 blocks of 1,000 triples per size. Each triple shares wiring, tickets and slot choices. |
| Independent B peeling | MT19937 `141200+n` | 20,000 per size from 400 through 102,400 on the factor-four grid. |
| B ranking | MT19937-64 `W=2026123001000000+100000*g+2*i` for wiring, `W+1` for rules | `g=0,1` for 1,600 and 25,600. Both budgets share all 40,000 draws. The relaxed cutoffs reuse the first 50 in each block of 1,000. |

</details>

## Sources and acknowledgments

The authors generated the multigraph observations under the sampling designs described above. The compressed records preserve the original draw order. The initial bounds and pin sets remain available alongside the material used to recompute the refinements. The two archives contain all study inputs needed for the calculations.

The CD4 model comes from [B. D. Conroy et al., *Frontiers in Immunology* 5, 599 (2014)](https://doi.org/10.3389/fimmu.2014.00599) and [Cell Collective](https://doi.org/10.1186/1752-0509-6-96) model 3521. The file `tools/cd4/inputs/model.bnet` is an unchanged copy of `050.bnet` from `edition-2022-bnet.zip` in Samuel Pastva’s [Biodivine Boolean Models, Edition 2022](https://doi.org/10.5281/zenodo.8020309). The Zenodo record lists [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the collection. The file has SHA-256 digest `24722017d5be15ab31cf9a8c3dfc31139a80313c7a69196f8ab77b0945444209`. The programs derive truth tables, target states and certificates from these rules.

No additional project-wide license is granted.

## Checking the downloaded files

The following optional Linux command checks the exact supplement and both archives distributed with this README. Run it before extracting the two inner archives. The separate `verify` command checks their contents against the application manifest.

```bash
sha256sum --check <<'SHA256'
26e8462af5e421a2f68e58b6318eedd5eaf87f372b9f1a46d8eae3c04877395a  TNSE_Pinning_Computational_Supplement.pdf
2c24c0e75b40f912966c45b553acc3b117e3c7c2e85745c15e86cfb6c4ceae99  pinning.pyz
7ec547e9a246dd33424320d4811ab73f6d9939736c312bdf54fe97431a707c27  observations.zip
SHA256
```
