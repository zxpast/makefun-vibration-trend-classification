# CANDIDATES.md — Vibration Trend Classification and Onset Estimation

## Entry
- Title: "Vibration Trend Classifier: 8/8 dev, 93/96 synthetic, 0.02s/case"
- Competition: u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
  ("Vibration Trend Classification and Onset Estimation"), $20, winner-take-all
  (100 points, partial credit, prize needs ≥1 hidden pass)
- main.py (Python 3.13 stdlib only): reads one JSON line per case
  ({timestamps, values}) from MAKEFUN_INPUT_DIR, writes
  {label, onset_time} to same-stem .out. Deterministic, no network.

## Verification (builder v3, first-hand, 29 Nov 2026)
- Dev: house checker (examples/reference/checker/main.ts) on the 8 dev
  cases: **8/8 PASS** (~0.02 s/case; limit 1.2 s/case).
- Synthetic: 96-case suite, generator rebuilt from RULES.txt (synth/synth.py):
  v2 76/96 (original generator) / 81/96 (fixed generator), v3 **93/96**.
  Remaining 3 fails, all slow/steep-start rise onsets:
  rise_two s0 onset −7.3 d, rise_slow s0 label (step vs rise),
  rise_slow s1 onset −7.9 d.
- Determinism: dev outputs byte-identical across two runs.
- Rules A/B/C + confirmed-change counting + spike check implemented per
  RULES.txt; onset tolerance ±4 days of the bracketing interval.

## v3 changes (vs v2, 18,597 bytes → 30,413 bytes)
- Fixed the synthetic generator's rule-A cases (generator bug, not solver):
  each reading was active with p=0.08, so cases had ~20 actives and were
  not rule-A cases at all; now forced to exactly 8–12 actives.
- floor_split glitch-cluster guard (validation d): a small upper cluster
  must have ≥6 readings, or ≥10× level ratio, or a close pair, else the
  next gap is used. Fixed a false insufficient_data on no_change seed=1.
- Kink fit on a 5-reading running median over [series start, tau_star+w]
  (raw CUSUM lands ~24 days late on monotone rises), B-vs-A loss
  comparison (L1 ratio < 0.92) + relative still-climbing end-level test
  (climb > max(0.10, 2σ) and > 0.20×shift) to separate rise from step.
- Ramp-midpoint onset (±10 d local slope, half-plateau crossing) on a
  ±4.5-day running median for rises; level departure (δ=0.10) for small
  steps; raw bracket for large steps.
- Candidates tested and REJECTED with measured evidence: median-window
  CUSUM (raw CUSUM already confirms correctly; aliasing risk), climb
  anchored at the flat+line kink tauB (false "climbing" on every step),
  level condition on the ramp (delays slow-linear rises +5–8 d),
  ramp frac 0.65 (shifts all rises late; 89/96), climb anchored at the
  ramp onset (false rise on 2 steps; 88/96).

## Coordinator notes
- Repo-proof: owner.json wallet HMWcMREeryPVsiuk7mZ1b6KxamxsfbpUTV2zKLteGXPE,
  homepage https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08,
  topics ["makefun"].
- README badges verified against the competition requirements text
  (three live make.fun badges + bounty-page links); kit check run
  without transcripts (bundle is top-level work).
- A parallel agent also overwrote repo/main.py during v3 (median-bins
  approach); its version is preserved at entry root as
  main_v3_parallel.py and scored 67/96, dev 7/8 — NOT adopted.
