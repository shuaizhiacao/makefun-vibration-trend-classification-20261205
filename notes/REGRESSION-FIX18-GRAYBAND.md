# Fix18 regression — gray band, packed plateau, fix15–16

Session on baseline `e747df6`. Predicates were not retuned. The gray band `(0.45, 0.55]` is documented as intentional: decay and relax do not exclude C there. A mild settle near `0.60 * elev` does not either.

Public checker: **8/8**, **8/8**, dual-run identical.

## 1. Gray band

`end_pre / elev` is the finish’s share of the elevation above the pre level. Peak is 1, pre is 0, bar is 0.05. Each tail has length 5 and the peak sits in the first half, so the early-peak test can pass.

| ratio | last-sample-only jump | 2-point giveback | multi-point giveback |
|---|---|---|---|
| 0.35 | decay False, relax False | decay True, relax True | decay True, relax True |
| 0.40 | decay False, relax False | decay True, relax True | decay True, relax True |
| 0.45 | decay False, relax False | decay True, relax True | decay True, relax True |
| 0.50 | decay False, relax False | decay False, relax False | decay False, relax False |
| 0.55 | decay False, relax False | decay False, relax False | decay False, relax False |
| 0.60 | decay False, relax False | decay False, relax False | decay False, relax False |

Tails, peak first:

- last-sample-only: `[1, 1, 1, 1, ratio]`
- 2-point giveback: `[1, 1, 1, ratio, ratio]`
- multi-point giveback: `[1, ratio, ratio, ratio, ratio]`

Design check, all held:

- At or below 0.45 with multi-point giveback, both predicates are True, so that shape can exclude C.
- A last-sample-only jump is False at every ratio. One noisy dip is not a decay.
- Gray 0.50 and 0.55, including multi-point, are False. They are not a C exclusion through decay or relax.
- Mild 0.60 is False on every shape.

Equality at 0.45 is True for a 2-point or multi-point giveback. The next float above 0.45 is False. A two-sample tip never decays (`_restart_decay` needs three samples). It relaxes only at or below 0.45.

## 2. Packed plateau vs unstable tip

Quiet pre: 20 samples at amplitude 1, every 2 days (span 38 days). Gap 4 days, except the tiny-wiggle row, which uses 5. Packed tip spacing is 0.05 days (0.04 on the wiggle). C-eligible here means `classify` returns `insufficient_data` and `_restart_context` is False.

| case | tip amplitudes | decay | relax | unstable | restart_context | label |
|---|---|---|---|---|---|---|
| stable high plateau | 10, 10, 10, 10 | False | False | False | False | insufficient_data |
| high plateau, tiny wiggle | 12, 11.5, 12.2, 11.8 | False | False | False | False | insufficient_data |
| still climbing hard | 2, 4, 8, 16 | False | False | True | True | no_change |
| wandering | 20, 4, 18, 5 | False | False | True | True | no_change |

The plateau rows stay C-eligible. The climbing and wandering rows may exclude C, and on this layout they do, through `_tip_unstable` plus the packed cold-start clue. Decay and relax stay False on those two rows: the exclusion is the amplitude evidence, not the gray band.

A packed tip that jumps from the peak down to 0.50 or 0.60 and holds there is a different shape. Decay and relax are still False. The range inside the tip is half or more of the elevation, so `_tip_unstable` is True and the packed clue excludes C. That is the hold-a-level test, not a tightening of 0.45. The same 0.50 and 0.60 multi-point tails without the packed layout (pre every 2 days, tip every 0.5 days, gap 2 days) stay C-eligible: decay False, relax False, `restart_context` False, label `insufficient_data`.

## 3. fix15–16 seven-item regression

| # | input shape | expected | actual | pass |
|---|---|---|---|---|
| 1 | `pre_level is None`: logs `[0, 0, 1, 1]`, abort pair, right tip of 2, quiet prefix before the abort pair empty | scan reject | `pre_level=None`, status `reject` | pass |
| 2 | shallow abort: 8 quiet at 0, abort pair at 0.06 (above floor 0.035, below bar 0.10), right tip of 3 at 0.50. Classify twin: 18 quiet days at 1, shallow pair near 1.047, tip of 3 near 1.78 | scan reject; classify `no_change` (no short recount) | scan `reject`; label `no_change` | pass |
| 3 | confirmed boundary: 8 quiet at 0, abort pair on the floor, right tip of 3 elevated. Classify twin: 20 quiet days at 1, notch at 1, tip of 3 at 10 within 0.6 day | scan ok, n_elev 2–5; classify `insufficient_data` | scan `ok` start 10 n_elev 3; label `insufficient_data` | pass |
| 4 | unified window, bar 0.10: pure 5; pure 6; 5 elevated plus one dip at 0.08; 6 elevated plus one dip | ok; reject; ok n_elev 5; reject | `('ok', 8, 5)`; `('reject', 0, 0)`; `('ok', 8, 5)`; `('reject', 0, 0)` | pass |
| 5 | no `_terminal_run` symbol; a dip at the pre level inside an otherwise 5-elev window is not recounted | symbol absent; scan reject | symbol absent; `('reject', 0, 0)` | pass |
| 6 | `_smooth3` calls per `classify`: dense bumps n=400; flat n=40; terminal tip of 3 | at most one call each | 1 (`spike_recovery`); 0 (`no_change`); 0 (`insufficient_data`) | pass |
| 7 | 30k warmed `classify`, 3650-day span | flat, dense bumps, and steps all well under 1.2 s | flat 44.3 ms; dense bumps 39.6 ms; steps 49.5 ms | pass |

Same 30k pass, remaining shapes: rise 39.1 ms, oscillate 71.0 ms, rise plus pulses 32.5 ms. Max of the six is 71.0 ms.

Fix19 re-measured the same six on Python 3.13.5, host `grok-bot-vm-478388571`, session `01a2496b`, warmed `classify`: flat 37.118 ms, rise 38.431 ms, oscillate 69.599 ms, dense bumps 39.900 ms, steps 51.187 ms, rise plus pulses 31.322 ms. Max 69.599 ms. Full closure, including the predicate diff vs `e747df6` and dual-run hashes, is in `notes/REGRESSION-FIX19-EVIDENCE-CLOSURE.md`. The tables above are unchanged.
