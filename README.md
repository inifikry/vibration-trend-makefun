[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/inifikry/vibration-trend-makefun/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/inifikry/vibration-trend-makefun/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
# Vibration Trend Classification and Onset Estimation

Entry for make.fun `u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08` (@siganteng).
Given a series of vibration amplitudes over time, classify the trend
(`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`) and estimate the onset time of the change.

## Approach

- Detect low inactive floor readings by the largest log-gap in the lower
  values, plus a secondary detector for low clusters interleaved with the
  baseline; apply rules A (<15 active readings) and B (active span <14 days)
  to `insufficient_data`.
- Two-layer deglitching in log space (isolated points + short runs far from
  the baseline on both sides), then a 5-wide moving median.
- Change detection via a CUSUM split on log-mean (confirmed by an abrupt
  jump or a sustained post slope) or a whole-series trend; a lone elevated
  tail of 2-6 readings at the end is `insufficient_data` (rule C).
- Post-onset shape: `spike_recovery` when the level recovers toward baseline,
  `sustained_rise` when the last-third slope still climbs, else `step_stable`.
  Onset from a line fit on the rising edge extrapolated to the baseline
  (midpoint around the split for abrupt steps).

## Run

```sh
python3 main.py        # reads /input/<id>.in, writes /output/<id>.out
```

`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override the default `/input` and
`/output`. Python 3.13, standard library only.

## Verification

All 8 public examples pass (labels match the references; onset times within
the 4-day tolerance, dev-4 and dev-6 exact to 2 decimals), each case well
under the 1.2 s cap. Two consecutive runs produce byte-identical outputs.
