# Same capital, different saving: believed to 0.003%, proved to 0.1%

## What can actually be proved about approximate aggregation in the Krusell-Smith economy

Tohid Atashbar. Version 1.0, 21 December 2026. Not yet peer reviewed.
Archived on Zenodo: https://doi.org/10.5281/zenodo.25507093 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25507094 .

This is ongoing work. For the most recent version, check https://github.com/tatashbar/same-capital-different-saving-krusell-smith.

## What this is

A paper (`paper/same_capital_different_saving.pdf`, with its LaTeX source `paper/same_capital_different_saving.tex`, one file with the reference list inside) and, in `code/`, the programs, data tables, saved outputs and technical notes that check its computer-assisted steps. The main body of the paper states the question, the results and their limits; the full proofs are in its annexes. `code/` has three folders: `ceiling/` (the upper bounds on the forecast error, the range of capital and mean log capital), `floor/` (existence of equilibrium, household facts, the lower bounds on the forecast error and the limit of aggregate tests) and `miss/` (the one-quarter miss of the reference rule). Each folder keeps the layout of the calculation in which it was made, with the earlier calculations it builds on nested under `previous/` and `prior/`, so that the relative paths used by the scripts still work. Program paths in the annexes of the paper are relative to the root of this repository (they begin with `code/`). `CHANGES.md` records the versions.

## The question

In the benchmark Krusell-Smith economy, a forecast of next quarter's capital from current capital and the regime alone is believed to be almost exact: Krusell and Smith (1998, p. 877) report, for their fitted log-linear rule, an in-sample regression error of about 0.003% (0.0028% in good times and 0.0036% in bad times; about 30 parts per million), measured in simulations of a computed approximate solution. That is a measurement, not a theorem. What can be proved, for every equilibrium? The economy is the quarterly benchmark with log utility, discount factor .99, depreciation .025, capital share .36, two regimes that persist with probability 7/8, exact conditional job flows, no borrowing and no unemployment benefit. One ppm is 10^-6 log units.

Every result below holds in every strictly stationary sequential equilibrium of this benchmark. The public state may include the population and the whole contingent tree of future capital; productivity is the only new aggregate shock. Existence is proved in this class. Not proved: uniqueness, and the existence of an equilibrium that is a function of the regime and the wealth distribution alone. Errors are long-run root mean square log errors, bias included, unless a result says otherwise. A ceiling on the root mean square error is not a bound on each quarter's error.

The reference rule is next capital = k (k*_j / k)^(alpha_j) with rest points k* = (36.61, 42.46) and slopes 1 - alpha = (.965, .963) in recession and expansion. Its coefficients were chosen for this work as a representative log-linear rule of the kind fitted in the literature; it is close to printed rules but identical to none, it is not claimed to be the best-fitting rule of the benchmark, and no simulated accuracy is claimed for it. The title compares the accuracy reported by Krusell and Smith for their own fitted rule (0.003%) with what is proved for an explicit rule that uses only capital and the regime (995 ppm, rounded up to 0.1%).

## Results and their status

1. **Existence.** A strictly stationary sequential equilibrium exists. *Proved (analytic); notes `code/floor/previous/prior/evidence/now_review/existence.md` and `code/floor/previous/prior/evidence/ks_path/prior/existence/existence.md`.*
2. **Range of capital.** In every such equilibrium capital lies in (36.23, 50.30]. *Computer-assisted; `code/ceiling/previous/prior/lower/` (upper end) and `code/floor/previous/prior/evidence/ks_path/prior/dynamics/` (lower end).*
3. **No exact log-linear rule.** No log-linear rule with slopes in [.964,.966] x [.961,.963] is exact. *Computer-assisted; the proof gives a strictly positive error, not a usable size; `code/floor/` (stage `first`).*
4. **The reference rule: floor and ceiling.** The reference rule has long-run root mean square log error of at least 3.480 ppm and at most 1,424 ppm (earlier ceiling 2,043 ppm) in every equilibrium. *Computer-assisted; floor in `code/floor/` (stage `fitted`), ceilings in `code/ceiling/previous/` (1,424) and `code/ceiling/previous/prior/` (2,043).*
5. **A rule that uses only capital and the regime.** An explicit rule that uses only current capital and the regime has long-run root mean square log error at most 995 ppm (0.0995%) in every equilibrium; earlier adjusted rules of the same kind had ceilings of 1,557 and 1,144 ppm. *Computer-assisted; `code/ceiling/` (995), `code/ceiling/previous/` (1,144), `code/ceiling/previous/prior/` (1,557).* This is a different rule from the reference rule and from any fitted rule of the literature; its ceiling and the reported 0.003% concern different rules and are statements of different kinds. The margin of the certificate is thin (989,451.09 squared ppm against 995 squared = 990,025). No floor is proved for it.
6. **A one-quarter miss.** With positive probability, the one-quarter log error of the reference rule exceeds 744 ppm, in every equilibrium. *Computer-assisted; `code/miss/`.* This concerns single quarters, not the root mean square error; nothing is proved about how often such quarters occur.
7. **A limit of aggregate tests.** Aggregate tests alone cannot lift the floor of the reference rule above 3.879 ppm. *Computer-assisted; `code/floor/` (stage `fitted`, folders `now_loss/` and `now_groups/`).*

All acceptance tests use integers, exact fractions or rounding directed outwards. Floating point was used only to search for candidate coefficients and tables; the search is outside the proofs, and the programs check the proposed numbers. The programs check the finite inequalities of the proofs, not the logic of the written arguments. No part has been verified by a proof assistant.

## Layout of `code/`

**`code/ceiling/` (upper bounds).** Three calculations are nested; each runs the one below it first (Annex C of the paper uses the innermost, Annex D the middle one, Annex E the outer one). The innermost, `code/ceiling/previous/prior/`, proves the range of capital, the bound on mean log capital and the first ceilings (2,043 ppm for the reference rule, 1,557 ppm for an adjusted rule). Its stages are `lower/` (lower cash policies, the band for next capital and the capital ceiling; saved `improved.csv`, `checked.txt`), `euler/` (drift of a household potential and mean log capital; saved `drift.txt`, `weighted.txt`, `checked.txt`), `extension/` (inherited-asset distribution functions; saved `inherited.txt`) and `proof/` (the ceiling inequality in directed 64- and 128-bit integer arithmetic; witnesses `fit.txt`, `adjusted.txt`; saved `checked.txt`). The script `run_all.sh` in that folder runs them, together with side checks (`mpc/`, `poor/`, `history/`, `upper/`, `barrier/`, `basis/run.sh`); the combined transcript is `replication.txt`. The middle calculation, `code/ceiling/previous/`, gives 1,424 ppm (reference rule) and 1,144 ppm (adjusted rule): `run_all.sh` runs the inner calculation, then `core.sh` (stages `credit/`, `losses/`, `resets/`, `weighted/`, `revised/`, `final/` and the three examples `barrier/`, `revised_barrier/`, `final_barrier/`), then `proof/run.sh` (saved `fitted.out`, `adjusted.out`; transcript `replication.txt`). The outer calculation, `code/ceiling/`, gives 995 ppm: `run_all.sh` runs the middle calculation, regenerates the cash table, then `mesh/run.sh`, `joint/run.sh`, `fine/run.sh` (saved `upper.txt` and `checked.txt` in each) and `proof/run.sh` (saved `adjusted.out`, `comparisons.txt`; transcript `replication.txt`). `proof/forecast.py` evaluates the reference rule and the 995 ppm rule (`proof/adjusted.txt`, last two rows); `Quadratic.md`, `proof/HARMONIC.md`, the `PROOF.md` files and `MARGINS.md` are the technical notes, and `KS_Population.tex`, `previous/KS_Dynamics.tex` and `previous/prior/KS_Ceiling.tex` with `previous/prior/appendices/` are the notes of the three calculations.

**`code/floor/` (existence, household facts, floors; Annexes A and B of the paper).** The newest calculation is at the top: `verify_separation.sh` replays, in `previous/prior/evidence/`, the stages `first` (`now_map/`, `now_review/`, `now_free/`: the uniform map and the absence of an exact log-linear rule), `fitted` (`now_groups/`, `now_lead/`, `now_loss/`: the 3.480 ppm floor and the 3.879 ppm limit of aggregate tests) and `upper` (`now_ceiling/` and the shifted and capped tests in `now_lead/`); give one stage name as argument to run only that stage. Saved transcripts are in `replay/` and in the `checked.txt` and other `.txt` files of each folder; the note is `ks_separation.tex`. The earlier calculations it builds on are nested below it: `previous/` (`verify.sh`, folders `mid_*` in `previous/prior/evidence/`: earlier, weaker bounds and the map of floors over 180 rules `ks_floor_map.csv` used in Annex B), `previous/prior/` (`check.sh` with `pre.sh`, folders `wh_*`: household transfer and spread bounds), `previous/prior/evidence/` (`check.sh`, folders `ix_*`: the household ordering of `ix_households/` and moment bounds) and `previous/prior/evidence/ks_path/` (`recheck.sh`: the model, the household cash bounds, the band for next capital in `forecast/`, the price and tail bounds; its `prior/` folder, with `replay.sh`, `endchecks.sh` and `second.sh`, holds the original existence argument, the stock and payroll bounds and the dated archive `prior/archive/`).

**`code/miss/` (one-quarter miss; Annex F of the paper).** `README.md` is the working note of the proof, which Annex F gives in full; `tube.py` checks every constant in exact rational and integer arithmetic and `tube.txt` is its saved output.

## How to run the checks

The source scripts require Linux, a POSIX shell with GNU core utilities (including `realpath`, `diff`, `cmp`, `sha256sum`), a writable temporary directory, Python 3.10 or later with NumPy, and g++ supporting C++17, OpenMP, signed 128-bit integers and the undefined-behaviour sanitizer. Leave Python assertions enabled. No network, TeX or optimization software is needed for verification (the optional floating-point searches need SciPy). The recorded run of the first ceiling calculation used Python 3.12.16, NumPy 2.3.5 and g++ 14.2.0. Verify the digests first, from `code/`:

    cd code
    sha256sum -c SHA256SUMS

Each nested calculation also keeps its own `SHA256SUMS`, limited to the files included here.

- Ceilings: `sh ceiling/run_all.sh` (the full chain; computationally intensive; `OMP_NUM_THREADS` sets the number of threads). The inner calculation alone takes several minutes: `sh ceiling/previous/prior/run_all.sh`. The final inequalities alone, on the stored tables: `sh ceiling/proof/run.sh` (995 ppm) and `sh ceiling/previous/proof/run.sh` (1,424 and 1,144 ppm). One script was changed for this repository: `ceiling/previous/prior/basis/run.sh` (called by `ceiling/previous/prior/run_all.sh`) used to unpack an archive of the earlier calculation; that archive is shipped unpacked, with identical files, as `code/floor/previous/`, so the script now copies it from there (see `CHANGES.md`). This edit was made after the last full rerun of the programs; that rerun used the archive form.
- Floors and existence: `sh floor/verify_separation.sh` (or with `first`, `fitted` or `upper`); the earlier calculations with `sh floor/previous/verify.sh`, `sh floor/previous/prior/check.sh`, `sh floor/previous/prior/evidence/check.sh` and `sh floor/previous/prior/evidence/ks_path/recheck.sh` (several minutes and at least 1 GB of free space); the inherited results of `ks_path/prior/` with the scripts named above in that folder.
- One-quarter miss: `cd miss && python3 tube.py | diff - tube.txt`.

The scripts compare regenerated outputs with the saved ones and stop on any difference. Large intermediate tables (for example the cash table `cash.dat`) are regenerated in temporary storage and are not stored.

## What is not claimed

The folders under `code/` contain the working notes (`.tex`, `.md`) from which the paper was written, next to the programs. The notes use the name "fitted rule" for what the paper calls the reference rule. Some notes state more than the paper does (for example statements on what certain aggregate tests cannot certify for ceilings, floors for shifted rules, and exploratory searches). Only the statements of the paper are claimed; where a note and the paper differ, the paper holds.

The folders keep the full record of the calculations, including material whose statements the paper does not claim:

- Floating-point searches that only proposed coefficients: `code/ceiling/search/`, `code/ceiling/previous/search/`, `code/ceiling/previous/prior/proof/search.py`.
- Constructed aggregate examples that limit what aggregate tests can certify for ceilings: `code/ceiling/previous/prior/barrier/` (appendix 8 of the first ceiling note), `code/ceiling/previous/barrier/`, `code/ceiling/previous/revised_barrier/`, `code/ceiling/previous/final_barrier/`.
- Side results of the first ceiling note: `code/ceiling/previous/prior/poor/`, `history/` and `upper/` (appendices 5 to 7 in `appendices/`). Appendix 4 (`mpc/`) is an input of the later ceilings and is used only as such.
- Intermediate ceilings superseded by the final ones: `code/ceiling/previous/weighted/` and `revised/`.
- Upper tests and side results of the floor calculation: `code/floor/previous/prior/evidence/now_ceiling/`, the shifted and capped tests in `now_lead/` (`offset*`, `clip*`) and the exclusion for measurable forecasts in `now_free/`.
- Results of the earlier notes nested in `code/floor/previous/` that the paper does not use, among them the 50 ppm screens of the folders `wh_*` and `ix_*`, the bounds for a second explicit rule in `mid_ratio/`, and the statements on exact and continuous forecasts in `ks_path/` and `ks_path/prior/`; the folder `ks_path/prior/archive/` is a dated record of earlier drafts. The paper uses from these notes only the lemmas its annexes name.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the certificates and the programs were obtained with these systems in a sequence of working notes; separate checks, made with Claude Fable 5.2, went through the proofs part by part, reran the programs and led to corrections of wording and scope, which are applied in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The author is responsible for the content and for any errors.

Every result stated in the paper was divided into parts, and each part was read once, step by step, by an AI-assisted reading that had not produced it; the programs were rerun from their sources and their outputs compared with the stored ones; the final arithmetic of each headline number was recomputed separately. The last section of the paper ("How this work was carried out") gives the status of each result, the thin margins, and what was not done. The results have not yet been peer reviewed, and no outside expert has read the proofs.

## Licence

Text, technical notes, data tables and saved outputs of the author: CC BY 4.0. Programs of the author: MIT. See `LICENSE`.

## Additional material for the journal version

`journal-version-additional-material/additional_material.pdf` (with its LaTeX source, a small file of cross-reference numbers and its own `SHA256SUMS`) contains proofs and tables that complement a shorter journal version of this paper, "Bounds on the Error of Approximate Aggregation in the Krusell-Smith Economy", and its Online Appendix. It adds no result beyond version 1.0 of the text; it arranges proofs of that version under the numbers used in the journal version. It is in the folder https://github.com/tatashbar/same-capital-different-saving-krusell-smith/tree/main/journal-version-additional-material .

## How to cite

Atashbar, T. (2026). *Same capital, different saving: believed to 0.003%, proved to 0.1%. What can actually be proved about approximate aggregation in the Krusell-Smith economy.* Version 1.0, 21 December 2026. https://doi.org/10.5281/zenodo.25507093 (all versions); https://github.com/tatashbar/same-capital-different-saving-krusell-smith. See `CITATION.cff`.
