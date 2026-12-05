# Vibration trend classifier

Python 3.13 standard library only. `main.py` reads every `*.in` JSON object in `MAKEFUN_INPUT_DIR` (default `/input`) and writes a matching `*.out` in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Each input object has `timestamps` and `values`. Each output object has exactly `label` and `onset_time`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## Gates

Active readings drop an inactive floor: a low mode about a decade under an operating mode that is present in both halves of the record, or an early low prefix that ends before a short late operating run. Isolated sensor glitches are ignored for shape and still count toward the active time base.

- **A.** Fewer than 15 active readings → `insufficient_data`.
- **B.** Last active time minus first active time under 14 days → `insufficient_data`.
- **C.** A clear upward departure only at the end, with a literal count of 2 to 5 elevated clean active readings, whose tail from the midpoint of the last pre-departure sample and the first elevated sample is under 7 days → `insufficient_data`. Density does not change that count. A restart transient, a return to an earlier high regime, or a lone glitch does not trigger C. An earlier confirmed change is classified from that departure; a later terminal run does not replace its onset. An earlier candidate that failed confirmation does not block C. A short cleaned series cannot confirm a change, but it still evaluates C. An early inactive floor that leaves the remaining active span under 14 days is rule B, not C.

A confirmed change needs 15 active readings spanning 14 days, 6 readings strictly before onset spanning 10 days, and 7 at or after onset spanning 14 days. Candidates are tried in time order; the earliest one that passes those gates is the change. Onset is the midpoint of the last pre-departure cleaned sample and the first elevated cleaned sample. Six post-onset readings, or a post span of 7 days up to but not including 14, stays unconfirmed.

After confirmation the shape is a rise that is still gaining, a step onto a higher plateau, or a spike that rises and then recovers toward the earlier baseline.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Two runs on the same input write identical bytes. No network, no third-party packages, no example lookup table.
