# OXI-RP-S1: flavin-superoxide radical pair, forecast before the experiment

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24757509.svg)](https://doi.org/10.5281/zenodo.24757509)

OXI-RP-S1 is the public name of this study. The frozen files keep its working name ROS-RP-S1, because their SHA-256 hashes were posted under that name before the run; renaming them would break the check against the post.

Julia Ryzhkova (Siriona, siriona.one; ORCID 0009-0005-4194-6059). Release v0.1.0, 2 December 2026.

Third check of the QR-L1 recipe for quantum processes in organisms. The question: if a FADH•/O₂•⁻ radical pair works in cells, how should it respond to a weak field (50 µT vs zero) and to replacing oxygen-16 with oxygen-17, and up to what superoxide spin relaxation rate are these responses visible? Oxygen-18 (no nuclear spin) is the control.

## Pre-registration

- Protocol v0.2, code and pilots were frozen and their SHA-256 hashes posted at https://t.me/attractordm/84 before the run.
- Run started 2 Dec 2026 14:24 UTC, finished 16:41 UTC; 63/63 jobs; the frozen `analyze.py` was run unchanged.
- `SHA256SUMS_freeze.txt` lists the frozen files; `SHA256SUMS.txt` lists everything in this release.

## Results (frozen analysis)

| Hypothesis | Verdict |
|---|---|
| H1. Isotope effect at least half of the field effect | met (min ratio 0.708) |
| H2. With asymmetric kinetics the isotope effect exceeds the field effect | not met (1 of 14 rows, short by 2.7%) |
| H3. Sign of the field effect distinguishes the regimes | not met (tight pair has the same negative sign) |
| H4. Peroxide distinguishes the regimes | met formally (medians 0.396 vs 0.020); post-run: reduces to the superoxide/peroxide yield split |
| H5. Measurability | met (38 rows) |

Main post-run observation (outside the frozen design): in both regimes the ¹⁷O effect stays above 1% at superoxide relaxation rates 4-400 times faster than those at which the 50 µT field effect drops below 1%.

Full results, tables and post-run analyses are in `protocol/ROS-RP-S1_protocol_v0.2_with_results_ru.md` (sections 13-14). Protocols are in Russian.

## Contents

- `protocol/`: v0.1 (now a pilot), v0.2 (frozen), v0.2 with results.
- `code/`: `ros_rp.py` (model, exact Liouville solve), `checks.py` (checks I1-I5), `run_confirm.py` (63 jobs), `analyze.py` (H1-H5).
- `pilot/`: our pilot and the independent check of v0.1.
- `results/`: raw per-job output (`run_out/`), `results.json`, logs, run record.

## Reproduce

```
python3 code/run_confirm.py out 2
python3 -I code/analyze.py out results.json
```

About two hours on two cores. Re-running only the analysis on `results/run_out` reproduces `results.json` byte for byte (SHA-256 ab382aaffea6026c33c40964164b38b648f9f7b1607955d1e20ed151a3e4fafc).

This is a model forecast. It says what an experiment with ¹⁷O vs ¹⁸O should look for; it does not show that the pair operates in cells.

## License

Code (`code/*.py`, `pilot/pilot.py`): MIT. Text, protocols, results and logs: CC BY 4.0. See `LICENSE`.

## Cite

Ryzhkova J. (2026). OXI-RP-S1: flavin-superoxide radical pair, pre-registered forecast of ¹⁷O and field effects. Version 0.1.0. https://doi.org/10.5281/zenodo.24757509
