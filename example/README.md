# Example reproducer for the hesstable modification

These files reproduce the divergence behaviour reported in the top-level
`README.md`.  They use the 1AHO 48-conformer test case (P2₁2₁2₁,
45.9 × 40.7 × 30.1 Å, occ ≈ 1/48 per conformer).

## Files

| File | Contents |
|------|----------|
| `gt48.pdb` | 48-conformer model of 1AHO (chains A–Z, a–v; one chain per conformer) |
| `refme.mtz` | Synthetic structure factors derived from `gt48.pdb`: `FP`, `FreeR_flag`, `Fpart`, `PHIpart` |
| `refme_real.mtz` | Real observed structure factors: `FP`, `SIGFP`, `FreeR_flag`, `Fpart`, `PHIpart` |
| `run_gt48.sh` | Refine `gt48.pdb` against `refme.mtz` (synthetic data) |
| `run_vs_real.sh` | Refine `gt48.pdb` against `refme_real.mtz` (real data) |
| `logs/` | Trimmed example Refmac logs and full per-job R-factor trajectories from runs of both binaries on both drivers |

## Running

After installing a Refmac5 binary (either the current source or one with the
proposed modification applied), source the CCP4 environment and run either
script:

```sh
./run_gt48.sh     # synthetic-data test
./run_vs_real.sh  # real-data test
```

Look for `R factor` and `R free` lines in the Refmac log to follow convergence,
and `rms BondLength` for the geometry.

## Expected behaviour

With the **current** Refmac5 source (occ² Hessian):

* `run_gt48.sh`: Rwork starts at ~0.79% and rises past 40% within ~25 cycles.
* `run_vs_real.sh`: Rwork/Rfree start at ~8.23/10.91% and rise past 38/40% within
  15 cycles; rmsBond reaches ~0.24 Å.

With the **proposed** modification (occ¹ Hessian):

* `run_gt48.sh`: Rwork remains below ~2% indefinitely; coordinate shifts decay
  monotonically.
* `run_vs_real.sh`: Rwork/Rfree converge near ~8.5/11.0%; rmsBond holds at
  ~0.012 Å.

Note that the modified Hessian reduces `XRAYDIAG` by approximately k-fold
(k = 48 here), so the actual X-ray weight at `weight matrix 2` is
correspondingly smaller.  `weight matrix 6–10` recovers an equivalent X-ray
contribution if a direct comparison at matching weight is desired.
