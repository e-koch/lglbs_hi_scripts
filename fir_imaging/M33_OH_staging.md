# M33 OH staging: why `m33oh` is a separate target

## Problem

In the staged M33 OH tars (`m33_<cfg>_oh*.ms.tar`), most 17B-162 (B config) observations come out with 100% `FLAG_ROW`
and inf/zero weights. The exceptions are obsids 12 and 13.

The calibrated per-track MSs are clean. The split tars `eb34635762` and `eb34601252` were checked with
`final_staging_pipeline/inspect_spw_rows.py`:

- 0% `FLAG_ROW`
- 0% inf/zero weight
- 0% of the line band flagged
- about 10% of points flagged

So the flags and bad weights are added during the phangs staging, not by the VLA pipeline. phangs' split also uses
`keepflags=False`.

## Cause: the HI velocity window does not fit the 17B-162 OH SPWs

phangs reads `vsys`/`vwidth` once per target (`target_definitions.txt`), and every line uses the same window. For M33
the window is set for HI: -180 / 500 km/s, i.e. -430 to +70 km/s.

The 17B-162 OH SPWs are much narrower than that:

| line | SPW | channels | centre (TOPO) |
|---|---|---|---|
| OH1612 | 11 | 256 × 7.8125 kHz (2 MHz) | 1613.0399 MHz |
| OH1665 | 13 | 256 × 7.8125 kHz (2 MHz) | 1666.2375 MHz |
| OH1667 | 14 | 256 × 7.8125 kHz (2 MHz) | 1668.1957 MHz |
| OH1720 | 15 | 256 × 7.8125 kHz (2 MHz) | 1721.3935 MHz |

2 MHz is about 350–370 km/s, so a 500 km/s window covers the whole SPW. This has two effects:

- **Continuum subtraction has nothing to fit.** `contsub` excludes vsys ± vwidth/2 from the fit, which leaves 0
  line-free channels in each 17B OH SPW.
- **The neighbouring OH SPW is selected too.** `find_spws_for_line` also picks up the other main line's SPW (13 ↔ 14),
  which gives extra row sets that `combine_spws` later has to drop.

phangs also compares rest-frame velocity ranges directly against TOPO channel frequencies, with no frame correction.
For 17B-162 this shifts the window by -17 to +14 km/s, depending on the track date.

We have not confirmed exactly which staging step writes the 100% flags (contsub with an empty fit range, the regrid, or
statwt). It is also not clear why obsids 12 and 13 survived.

## Fix: stage the OH lines under `m33oh`

The OH lines are staged as a separate target, `m33oh`, with `vsys = -165` and `vwidth = 270` km/s (-300 to -30 km/s).
17B-162 is the limiting setup; 14B-088 and 20A-346 have wider OH SPWs.

This window was checked against all 17 17B-162 tracks, in both TOPO and LSRK:

| line | SPW selected | min TOPO margin | min LSRK margin (-300 / -30 side) | contsub fit channels |
|---|---|---|---|---|
| OH1612 | 11 only | 36.4 km/s | 21.7 / 48.1 km/s | ≥ 72 |
| OH1665 | 13 only | 30.4 km/s | 15.8 / 42.2 km/s | ≥ 65 |
| OH1667 | 14 only | 30.2 km/s | 15.6 / 42.0 km/s | ≥ 65 |
| OH1720 | 15 only | 24.7 km/s | 10.0 / 36.4 km/s | ≥ 59 |

Changes made for this:

- `lglbs_keys/target_definitions.txt`: new `m33oh` row.
- `lglbs_keys/ms_file_key.txt`: `m33oh` block pointing at the same MSs as `m33`. **Keep the two blocks in sync.**
- `lglbs_keys/distance_key.txt`: `m33oh,0.93`.
- `run_lglbs_line_staging.py`: `m33oh` stages only the OH products, and `m33` stages only the HI products.
- `job_submit_lglbs_staging.sh`: `m33oh` reads from `MeasurementSets/m33`.

To stage:

```
sbatch ~/lglbs_hi_scripts/fir_imaging/job_submit_lglbs_staging.sh m33 A+B+C+D      # HI
sbatch ~/lglbs_hi_scripts/fir_imaging/job_submit_lglbs_staging.sh m33oh A+B+C+D    # OH
```
