# Fix19 evidence closure

**7/7 pass.** Algorithm unchanged vs `e747df6` (docs only in `9a31ac8`). No constant changed: 0.45, 0.55, sample gates, packed 5.0/1.0/14/4.0, cadence 0.25–4.0.

Public **8/8** and **8/8**. **Dual-run identical.** Bundle sha256 `89db22ea5d1877897c18c6877e8cc54b3757050efacc928c5f200474715114b7` on both runs. Sessions: measure `01a2496b`, fix18 author `01a2495a`, HEAD `9a31ac8`.

30k warmed `classify`, n=30000, span 3650 days, even `i*(3650/(n-1))`, Python 3.13.5, host grok-bot-vm-478388571. Max **69.599 ms** ≪ 1.2 s. flat 37.118; rise 38.431; oscillate 69.599; dense bumps 39.900; steps 51.187; rise+pulses 31.322.

## §3 fix15–16 seven-item regression — 7/7 pass

Bar 0.10 unless noted. Scan uses `_scan_end_elevation`. Classify uses `classify`. Flags are restart_context / decay / relax / unstable when the row has a tip.

| # | input shape | expected | actual | restart_context / decay / relax / unstable | pass |
|---|---|---|---|---|---|
| 1 | logs `[0,0,1,1]`: abort pair, right tip of 2, quiet prefix before abort empty | scan reject, pre_level None | scan reject; `_quiet_baseline_before` → None | n/a (no C tip) | pass |
| 2 | 8 quiet at 0, abort pair 0.06 (above floor 0.035, below bar 0.10), right tip of 3 at 0.50. Twin: 18 daily at 1, shallow pair 1.047, tip of 3 at 1.78 | scan reject; classify `no_change` | scan reject; label `no_change` | n/a (window rejected, no recount) | pass |
| 3 | 8 quiet at 0, abort pair on floor, right tip of 3 at 0.50. Twin: 22 daily at 1, notch at 1, tip of 3 at 10 within 0.6 day | scan ok, n_elev 2–5; classify `insufficient_data` | scan ok start 10 n_elev 3; label `insufficient_data` | restart False (C-eligible) | pass |
| 4 | unified window, bar 0.10: pure 5; pure 6; 5 elev + dip 0.08; 6 elev + one dip | ok; reject; ok n_elev 5; reject | `('ok',8,5)`; `('reject',0,0)`; `('ok',8,5)`; `('reject',0,0)` | n/a | pass |
| 5 | no `_terminal_run`; dip at pre level inside an otherwise 5-elev window | symbol absent; scan reject | symbol absent; `('reject',0,0)` | n/a | pass |
| 6 | `_smooth3` calls per classify: dense bumps n=400; flat n=40; terminal tip of 3 | at most one call each | 1 (`spike_recovery`); 0 (`no_change`); 0 (`insufficient_data`) | n/a | pass |
| 7 | 30k warmed classify, 3650-day span, even spacing | flat, dense bumps, and steps all ≪ 1.2 s | flat 37.118 ms; dense bumps 39.900 ms; steps 51.187 ms | n/a | pass |

**Summary: 7/7 pass.** No blank, unknown, or “same as above” cells.

## Predicate / constant diff vs `e747df6`

`git diff e747df6 9a31ac8 -- main.py` is **+19 / −3**, all comments and docstrings. AST compare (docstrings stripped): **40/40 functions identical**, **0 changed function bodies**, **399/399 numeric literals identical**, module constants identical.

Unchanged (listed, not retuned):

- Giveback cutoff **0.45** and complement **0.55** in `_restart_decay` and `_tip_relaxing`. Gray band `(0.45, 0.55]` still does not exclude C. Next float above 0.45 (`math.nextafter(0.45, 1)`) is False on 2-point and multi-point giveback.
- Sample-count gates: decay needs **3** samples and giveback in **2** later samples; relax needs **2** samples, and past two needs fallen **≥ 2**. Rule C elevated count **2–5** (`RULE_C_MAX = 5`). Quiet floor needs **≥ 2** prefix samples. One dip only. Window span **< 7** days (`AMBIGUOUS_SPAN_DAYS = 7.0`).
- Packed gap/spacing: `typical / tip_med < 5.0` rejects the packed clue; `tip_span >= 1.0`; `pre_span < 14.0`; `pre_span < 4.0 * max(tip_span, 0.25)`; pause `gap < max(1.0, 1.5 * typical)`. Unstable range/climb share **0.35**. Cadence ratio **0.25–4.0** (`_same_operating_cadence`).
- Related constants unchanged: `GLITCH_DECADE = 0.45`, `MIN_BAR = 0.035`, `PRE_REGIME_CLEAR = 0.35`, `FLOOR_GAP = 0.85`, `EARLY_OFF_GAP = 0.75`.

**No constant changed.** No regression row is required for a retune. Fix18 did not move a branch.

## Dual-run linkage

Measured on `9a31ac8` / session `01a2496b` (fix18 author session `01a2495a`). Checker: node22 `--experimental-strip-types` kit `examples/reference/checker/main.ts`. Two `python3 main.py` runs. Each case exit 0.

- Run 1: **8/8**, bundle sha256 `89db22ea5d1877897c18c6877e8cc54b3757050efacc928c5f200474715114b7`.
- Run 2: **8/8**, bundle sha256 `89db22ea5d1877897c18c6877e8cc54b3757050efacc928c5f200474715114b7`.
- **Dual-run identical.** Same bundle hash. Per-case hashes match (listed under Narrative).

## 30k performance raw

Environment: Python **3.13.5**, machine **grok-bot-vm-478388571**, Linux 6.12.113+ x86_64, 8 CPUs. One process. Each shape: n=30000, timestamps `i * (3650/(n-1))` days, one untimed `classify` warm-up, then one `time.perf_counter` `classify`. Cap 1.2 s. Max **69.599 ms** (oscillate), ≪ 1.2 s.

| shape | construction | warm | ms | label |
|---|---|---|---|---|
| flat | amplitude 1.0 × 30000 | yes | 37.118 | no_change |
| rise | `10**(0.8*i/(n-1))` | yes | 38.431 | step_stable |
| oscillate | `10**(0.15*sin(2π i/40))` | yes | 69.599 | spike_recovery |
| dense bumps | elev 8 / quiet 12, period 20, +0.25 decade | yes | 39.900 | spike_recovery |
| steps | period 40: quiet 16, ramp 12, plateau 12, +0.2 decade | yes | 51.187 | step_stable |
| rise+pulses | `0.4*i/(n-1)` plus +0.18 decade when `i%30<8` | yes | 31.322 | step_stable |

Row 7 uses flat, dense bumps, and steps from this table.

## Gray band (fix18, re-measured)

`end_pre/elev` finish share. Peak 1, pre 0, bar 0.05. Tail length 5, peak in the first half. Last-only `[1,1,1,1,r]`; 2-point `[1,1,1,r,r]`; multi `[1,r,r,r,r]`.

| ratio | last-sample-only | 2-point giveback | multi-point giveback |
|---|---|---|---|
| 0.35 | decay F, relax F | decay T, relax T | decay T, relax T |
| 0.40 | decay F, relax F | decay T, relax T | decay T, relax T |
| 0.45 | decay F, relax F | decay T, relax T | decay T, relax T |
| 0.50 | decay F, relax F | decay F, relax F | decay F, relax F |
| 0.55 | decay F, relax F | decay F, relax F | decay F, relax F |
| 0.60 | decay F, relax F | decay F, relax F | decay F, relax F |

Equality at 0.45 is True for 2-point and multi. Next float `0.45000000000000007` is False on both. A two-sample tip never decays. It relaxes only at or below 0.45 (two-sample `[1, 0.45]` relax True; `[1, nextafter]` relax False).

## Packed plateau (fix18, re-measured)

Quiet pre: 20 samples at amplitude 1, every 2 days. Gap 4 days (wiggle gap 5). Tip spacing 0.05 days (wiggle 0.04). Flags use log10 tail, pre median 0, classify bar.

| case | tip amplitudes | decay | relax | unstable | restart_context | label |
|---|---|---|---|---|---|---|
| stable high plateau | 10, 10, 10, 10 | F | F | F | F | insufficient_data |
| high plateau, tiny wiggle | 12, 11.5, 12.2, 11.8 | F | F | F | F | insufficient_data |
| still climbing hard | 2, 4, 8, 16 | F | F | T | T | no_change |
| wandering | 20, 4, 18, 5 | F | F | T | T | no_change |

Packed hold at 0.50 and 0.60 of elevation (peak 10, then hold): decay F, relax F, unstable T, restart T, label `no_change`. Same tails unpacked (pre every 2 days, tip every 0.5 days, gap 2 days): decay F, relax F, unstable T, restart F, label `insufficient_data`. Exclusion is packed plus hold-a-level, not a tighter 0.45.

## Narrative

Per-case output sha256, both runs: dev-1 `7d43fa2d01dff558d7053ceee80631f9288da2eb27996d7ac3c1bc87b5031d08`; dev-2 `1d728969d5faa334a69db754099f5322801c2a11c7efe4af4b45be2c533fe2ee`; dev-3 `7534a88adb02ed1814f056d6dcfae1fde7ebce8c9451f05e3d2438512735058b`; dev-4 `20524bc2ad051dfd477b9828383eb1d28fe4ca1cb0d7db30fa2f3cb1e8837c35`; dev-5 `1d728969d5faa334a69db754099f5322801c2a11c7efe4af4b45be2c533fe2ee`; dev-6 `dcfd98acbf97f29c80b8d9f4ca1602d28ed028ab0fadd2ad0edcb2c6cf8d5da4`; dev-7 `72b015226718695de55d57d439f7f7f81e3e2dbdef930dcf452150101453defd`; dev-8 `1d728969d5faa334a69db754099f5322801c2a11c7efe4af4b45be2c533fe2ee`.

Predicate files: `e747df6` main.py sha256 `269f1c632e2be14d5654be251770e944107445225487290c1f568ecab718bf6b` (61786 bytes). `9a31ac8` main.py sha256 `21d668e5c5bfe126b39db78087cfb7256b70c577df9dbbeed2d1e6f4700e5463` (62802 bytes). The extra bytes are comments.

Ergo’s fix18 short review stopped at a truncated `| # | input` header, so §3 was not checkable, and the short materials lacked a predicate diff, hash linkage, and raw 30k environment. Those four items are above, before this paragraph, so a ~4KB prefix still contains the complete seven-row table.

Deepseek accepted the gray-band matrix, the packed plateau table, and the seven-row regression as written, and treated rise-OR / cadence-stability / two-sample tip pre-gap as next-round structure. Those items are not in this commit. Thresholds were not retuned. Stdlib only.

Fix18 tables also remain in `notes/REGRESSION-FIX18-GRAYBAND.md`.
