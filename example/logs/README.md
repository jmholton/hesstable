# Example Refmac logs

Trimmed log output from runs of the example scripts on both the current and
modified Refmac5 binaries.

## Contents

| File | Source binary | Driver | Notes |
|------|---------------|--------|-------|
| `gt48_original.log`     | current (occ² Hessian) | `run_gt48.sh`    | head + tail of the full log |
| `gt48_modified.log`     | proposed (occ¹ Hessian) | `run_gt48.sh`    | head + tail of the full log |
| `vs_real_original.log`  | current (occ² Hessian) | `run_vs_real.sh` | head + tail of the full log |
| `vs_real_modified.log`  | proposed (occ¹ Hessian) | `run_vs_real.sh` | head + tail of the full log |
| `*.Rplot.txt`           | (one per run)         | (one line per Refmac job, full trajectory)            |

Each `.log` file contains the first 1000 lines and last 1000 lines of the full
Refmac stdout, with a marker noting how many lines were elided in between.  Full
logs were 50k–400k lines (3–37 MB) and were trimmed to keep the repository
small.  The user name in the Refmac banner and the CCP4 install directory
(now shown as `$CCP4`) were rewritten; nothing else was changed.

## `Rplot.txt` columns

```
n  Rwork  Rfree  FOM  LL  LLfree  rmsBond  Zbond  rmsAngle  Zangle  rmsChiral  functionValue
```

One line per Refmac job (each job ran NCYC cycles internally; the wrapper
chained jobs until a stopping criterion was reached).  The "original"
trajectories were terminated automatically when the wrapper detected
divergence, which is why they have many fewer rows than the "modified"
trajectories.

## What to look for

`gt48_original.Rplot.txt`:
* Cycle 1: Rwork = 1.02% (perfect starting model)
* Cycle 5: Rwork = 38.57%, rmsBond = 0.56 Å (geometry destroyed)

`gt48_modified.Rplot.txt`:
* Rwork stays in the 1–2% range; rmsBond stays at ~0.012 Å for hundreds of cycles.

`vs_real_original.Rplot.txt`:
* Cycle 1: Rwork/Rfree = 8.75%/11.37%
* Cycle 4: Rwork/Rfree = 30.94%/35.39%, rmsBond = 0.30 Å

`vs_real_modified.Rplot.txt`:
* Rwork/Rfree converge to ~8.5%/11.0% with rmsBond ~0.012 Å.
