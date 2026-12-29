# Lunar-Surface Strapdown Inertial Navigation: Recursion Formulas and Error Budget

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25741989.svg)](https://doi.org/10.5281/zenodo.25741989)

Single-author research manuscript on lunar-surface strapdown inertial navigation (SINS), containing full attitude/velocity/position recursion formulas in the selenocentric inertial frame with lunar rotation and Earth-induced tidal acceleration, an analytic pure-inertial accuracy ceiling with a realignment-cadence criterion, and experimental validation on public NCLT and EuRoC datasets.

**Author:** Haoyue Sun (Jude Sun) — ORCID [0009-0005-9220-2607](https://orcid.org/0009-0005-9220-2607)  
**Affiliation:** Beijing No. 101 Middle School, Beijing, China  
**Archived preprint:** [Zenodo v1, 2026-12-29](https://doi.org/10.5281/zenodo.25741989)  
**Journal submission:** *Engineering Research Express* (IOP Publishing)

## Cite this work

```bibtex
@misc{sun2026lunar,
  author       = {Sun, Haoyue},
  title        = {Lunar-Surface Strapdown Inertial Navigation: Recursion Formulas and Error Budget},
  year         = {2026},
  month        = {12},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25741989},
  url          = {https://doi.org/10.5281/zenodo.25741989},
  note         = {Archived preprint, version 1}
}
```

## Repository layout

| Path | Contents |
|---|---|
| `manuscript/main_en.tex` | Final English LaTeX source (66-page compiled PDF) |
| `manuscript/main.tex` | Final Chinese LaTeX source (60-page compiled PDF) |
| `manuscript/Lunar_INS_VO_EN_FINAL.pdf` | Final English PDF — identical to the Zenodo v1 archived file |
| `manuscript/lunar_ins_cn.pdf` | Final Chinese PDF |
| `manuscript/figures_en/` | 21 figures used by the English manuscript |
| `manuscript/figures/` | 21 figures used by the Chinese manuscript |
| `scripts/` | Figure generation, Monte-Carlo recomputation, statistical verification, and EuRoC/NCLT validation scripts |
| `data/` | Deterministic summary results (JSON) used by the scripts |
| `submission/` | Submission abstract and cover letter (with Zenodo DOI disclosure) |
| `LICENSE` | CC BY-NC-ND 4.0 (same as Zenodo record) |

## Reproducing the results

1. **Compile the manuscript** (requires `xelatex` with `ctex` for Chinese, `pdflatex`/`xelatex` for English):
   ```bash
   xelatex -interaction=nonstopmode main.tex
   xelatex -interaction=nonstopmode main.tex
   xelatex -interaction=nonstopmode main_en.tex
   xelatex -interaction=nonstopmode main_en.tex
   ```
2. **Regenerate the figures** with `scripts/make_figs_en.py`, `scripts/make_sens_fig_en.py`, `scripts/make_euroc_fig_en.py`.
3. **Recompute the Monte-Carlo statistics** (20 seeds, 2.5th–97.5th percentile bands) with `scripts/recompute_mc_unified.py`; output is `scripts/mc_unified_stats.json`.
4. **Validate against real IMU/trajectory datasets**: download the public **NCLT** (University of Michigan) and **EuRoC MAV** (ETH Zurich) datasets and run `scripts/nclt_pipeline.py`, `scripts/mc_nclt_agg.py`, and `scripts/analyze_euroc.py`. The raw public datasets are not redistributed here.

## AI use disclosure

Generative AI tools were used for numerical verification, LaTeX typesetting, figure generation and language polishing. The research question, analytical derivations, simulation design, interpretation of results and manuscript content were developed by the author.

## License

[CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) — attribution required, non-commercial use only, no derivatives. Matches the Zenodo archived preprint to avoid license conflicts with the subscription-mode journal submission.

## Contact

haoyuesun09@outlook.com
