# JBS reproduction code

Code for *The Value of Learning Which Doses Can Be Recommended*. The `dosecurv` directory contains the package source and trial routines used in the study.
```

## Rerun the trial simulations

Use a scratch copy of the code alongside the saved results, protocol files, and frozen trial inputs in the extracted Data Files. The study guide in the Data Files lists the full dependencies and commands. To run the comparator and toxicity-gradient studies with the bundled code, set `data` to the absolute path of the extracted Data Files and run these commands from the repository root.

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
