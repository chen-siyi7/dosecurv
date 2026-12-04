# JBS reproduction code

Code for *The Value of Learning Which Doses Can Be Recommended*, version 1.6.0. The `dosecurv` directory contains the package source and trial routines used in the study.

## Reproduce the manuscript displays

Use the `analysis/results` directory from the separate JBS Data Files v1.6.0. Install R, Ghostscript, and the R packages `trialr` 0.1.6, `ggplot2`, `patchwork`, and `scales`. From this folder, run the following with a new or empty output directory.

```sh
Rscript --vanilla reproduce.R "/path/to/JBS Data Files/analysis/results" ../jbs-reproduced
```

The runner writes the tables, numerical summaries, and five main figures to the output directory.

To reproduce the exposure comparisons and boundary resolution bounds, supply the root of the extracted Data Files.

```sh
Rscript --vanilla analysis/exposure_and_resolution.R "/path/to/JBS Data Files" ../jbs-exposure
```

## Rerun the trial simulations

Use a scratch copy of the code alongside the saved results, protocol files, and frozen trial inputs in the extracted Data Files. The study guide in the Data Files lists the full dependencies and commands. To run the comparator and toxicity-gradient studies with the bundled code, set `data` to the absolute path of the extracted Data Files and run these commands from this folder.

```sh
data="/path/to/JBS Data Files"
work="$(mktemp -d)"
cp -R analysis dosecurv "$work/"
cp -R "$data/analysis/results" "$work/analysis/"
cp "$data"/analysis/*_protocol.txt "$work/analysis/"
mkdir -p "$work/dosecurv/output_A1"
rsync -a --exclude='/diagnostic_revision/sources/' "$data/dosecurv/output_A1/" "$work/dosecurv/output_A1/"
cd "$work/dosecurv"
Rscript --vanilla ../analysis/jbs_comparator_trials.R ../analysis "$work/comparator" 4
Rscript --vanilla ../analysis/jbs_scope_trials.R ../analysis "$work/gradient" 8
```

## Repository and citation

This folder can live at `reproducibility/jbs-v1.6.0/` in the [dosecurv repository](https://github.com/chen-siyi7/dosecurv). Cite it as Chen S. Code for *The Value of Learning Which Doses Can Be Recommended*. Version 1.6.0.

## Source notices

The `dosecurv` snapshot is by Siyi Chen. The bundled comparator functions come from [boinet 1.6.0](https://cran.r-project.org/package=boinet) by Yusuke Yamaguchi and Kentaro Takeda.

### MIT License

Copyright (c) 2026 Siyi Chen

Copyright (c) 2022 boinet authors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
