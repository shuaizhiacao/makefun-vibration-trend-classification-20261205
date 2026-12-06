# Vibration trend classifier

Python 3.13 standard library only. `main.py` reads every `*.in` JSON object in `MAKEFUN_INPUT_DIR` (default `/input`) and writes a matching `*.out` in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Each input object has `timestamps` and `values`. Each output object has exactly `label` and `onset_time`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## Gates

Active readings drop an inactive floor: a low mode about a decade under an operating mode that is present in both halves of the record, or an early low prefix that ends before a short late operating run. Isolated sensor glitches are ignored for shape and still count toward the active time base.

- **A.** Fewer than 15 active readings → `insufficient_data`.
- **B.** Last active time minus first active time under 14 days → `insufficient_data`.
- **C.** A clear upward departure only at the end, with a literal count of 2 to 5 elevated clean active readings, whose tail from the midpoint of the last pre-departure active timestamp and the first elevated tail timestamp is under 7 days → `insufficient_data`. Both of those times come from the full active sequence, glitches kept. Density does not change that count. A restart transient does not trigger C: a noisy tail that peaks early and falls toward the earlier level, a packed cold-start tip after a quieter pre, or a tip already relaxing toward that level. A long gap alone is not that transient. A short new elevation that stays up, including after a gap of days to weeks, still does. A return to an earlier high regime is a sustained earlier plateau at the terminal level spanning days, not a few noisy hits. A lone glitch does not trigger C. Any earlier departure candidate before that terminal run blocks C, whether or not it passed the confirmation gates: the tip is `no_change` unless that earlier candidate gate-passes and receives a change label. A short cleaned series cannot confirm a change, but it still evaluates C. An early inactive floor that leaves the remaining active span under 14 days is rule B, not C. A low prefix sampled like the later run is a lower operating regime, not that floor.

A confirmed change needs 15 active readings spanning 14 days, 6 active readings strictly before onset spanning 10 days, and 7 active readings at or after onset spanning 14 days. Glitches during active periods count in those gates. Candidates are tried in time order. For each one the bar crossing and a backdated rising approach are both tried, and the earliest onset that passes those gates is kept. Onset is the midpoint of the adjacent active readings that bracket that cleaned index, glitches kept. A sustained departure needs the next window to stay elevated. A spike candidate is an elevated window followed by recovery, and it still has to pass those gates. Six post-onset active readings, or a post span of 7 days up to but not including 14, stays unconfirmed and is not rule C.

After a gate-pass the shape is a rise that is still gaining, a step onto a higher plateau, or a spike. A spike is labeled only when the post-onset group itself holds a multi-reading elevation and a later multi-reading recovery toward the earlier baseline. A gate-pass whose shape is a change owns the decision. A gate-pass whose shape is `no_change` does not: later candidates still run, then the earlier-departure block, then rule C.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Two runs on the same input write identical bytes. No network, no third-party packages, no example lookup table.
