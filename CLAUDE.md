# CLAUDE.md

Guidance for Claude Code (or any assistant) working in a clone of this repository.

## What this repository is

A proposed two-file patch to **Refmac5** (CCP4) plus a reproducer. It is not a
standalone program and has no build system of its own.

The problem: when a model has k alternate conformers each at occupancy
occ = 1/k, Refmac's X-ray Hessian diagonal (curvature) scales as occ² while the
gradient scales as occ¹, so Newton-Raphson shifts scale as 1/occ. With k = 48
(occ ~ 0.02) coordinate and B-factor shifts are ~48x too large and refinement
diverges. The patch changes the positional and B-factor Hessian diagonal terms
from occ² to occ¹. `README.md` is the write-up addressed to the Refmac
developers and is the authoritative description of the change and results.

## Layout

| Path | What |
|------|------|
| `fast_hessian_tabulation.f` | Modified Refmac source: Hessian diagonal in the fast-tabulation path (`H_XX`, `H_UU`, aniso `H_UU(1..)` near lines 722-734 use `OCCUP_mod` to the first power) |
| `subag_scale_hessian.f` | Modified Refmac source: the non-tabulated (HDIAG_R) path (`HXX1`, `HUU1` near lines 2631-2633 use `OCCUP(IA)` instead of `OCCUP2`) |
| `example/` | Reproducer: `gt48.pdb`, `refme.mtz` (synthetic), `refme_real.mtz` (observed), `run_gt48.sh`, `run_vs_real.sh` |
| `example/logs/` | Trimmed Refmac logs (first and last 1000 lines) and per-job R-factor trajectories (`*.Rplot.txt`) for both binaries |

Both `.f` files are complete copies of Refmac5 source files (CCP4 Part 2
licence, see file headers), taken from Refmac 5.8.0404 as shipped with CCP4
8.0. They are meant to replace the same-named files in a Refmac5 source tree.
Line numbers quoted in the README refer to these copies; other Refmac versions
will differ, so locate the lines by content, not by number.

## Dependencies

- CCP4 (provides `refmac5` and the libraries needed to link it). Source the
  CCP4 setup script for your shell (`ccp4.setup-sh` or `ccp4.setup-csh`) so
  `refmac5` and `$CLIBD` etc. are on the environment. SBGrid installs CCP4
  under `/programs`; any standard CCP4 install works.
- To build a patched binary: a Refmac5 source tree matching the version of
  these files, a Fortran compiler, and the CCP4 libraries that tree builds
  against. Use the CCP4/Refmac build system (cmake) unchanged.

## Building a patched Refmac

1. Obtain the Refmac5 source matching these files.
2. Diff each `.f` here against the original to see the change (it is a
   handful of lines; everything else should be identical). If your source is
   a different Refmac version, apply the diff rather than copying the files.
3. Rebuild with the normal CCP4/Refmac build. Install the result under a
   distinct name (e.g. `refmac5-newhess`) so it does not shadow the stock
   `refmac5`.

A gotcha: the patched binary must link against libraries built with the same
gfortran major version as itself (libgfortran ABI). Linking a self-compiled
Refmac against a prebuilt CCP4's Fortran libraries can fail for that reason;
building against the libraries from the same source tree, with an RPATH, avoids
it.

## Running the example

```sh
cd example
# source CCP4 first
./run_gt48.sh      # refine gt48.pdb vs synthetic refme.mtz (50 cycles)
./run_vs_real.sh   # refine gt48.pdb vs observed refme_real.mtz
```

The scripts call `refmac5` from `PATH`. To test a patched binary, edit the
command name or put the patched binary first on `PATH`. Expected behaviour
(stock vs patched) is in `example/README.md`; follow `R factor`, `R free` and
`rms BondLength` in the log. There is no automated test suite; the comparison
with `example/logs/` is the check.

## Conventions and gotchas

- **Multi-conformer PDB convention:** conformers are encoded as *chains*, not
  altlocs. In `gt48.pdb` each chain letter (A-Z, a-v, 48 total) is one
  conformer, all atoms occ = 1/48. Do not "fix" this into altloc records.
- **MTZ columns:** `FP`, `SIGFP` (real data only), `FreeR_flag`, `Fpart`,
  `PHIpart`. The partial structure is used via `scpart 1` and
  `LABIN ... FPART1=Fpart PHIP1=PHIpart`; bulk solvent is off (`solvent no`).
- **Weight scale changes with the patch.** SCALXRAY = GEOMDIAG/XRAYDIAG, so
  with the occ¹ Hessian XRAYDIAG rises ~k-fold and the "actual weight" Refmac
  prints for a given `weight matrix` drops ~k-fold. `weight matrix 6-10` with
  the patched binary is roughly `weight matrix 2` with the stock one. Compare
  runs at matched actual weight, not matched keyword.
- `H_UQ` (occ¹) and `H_QQ` (occ⁰) are already correct and are deliberately not
  changed. `OCCUP2` is still needed in `subag_scale_hessian.f` for the
  occupancy curvature; do not delete it.
- Refmac keyword notes useful here: `make hydr Y` keeps input H atoms (they
  enter Fcalc but are not X-ray refined unless `hydr refi`); `make hydr A`
  regenerates riding H each cycle; `damp X X X` scales position/B/occupancy
  shifts (default 1.0).
- `Rplot.txt` columns: `n Rwork Rfree FOM LL LLfree rmsBond Zbond rmsAngle
  Zangle rmsChiral functionValue`, one line per Refmac job.
- The example drivers are `bash` scripts using here-documents for Refmac
  keywords. If you write tcsh/csh drivers instead, remember csh has no `2>&1`
  (use `>&` or `|&`).
- The `.mtz` and `.pdb` files are binary/large test inputs; do not regenerate
  or reformat them.
