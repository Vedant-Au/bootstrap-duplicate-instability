# Dated hash keys

During the study, each amendment and each metric script that had to be fixed before its results existed was recorded in a separate dated note ("key") outside the project folder, in a claude.ai project, before the code was run. Each key gives the SHA-256 of the protocol and/or scripts at that moment. This file lists those keys and checks each recorded hash against the files in this repository.

**What this does and does not show.** A match shows that the file released here is byte-identical to the file whose hash was written down at the stated time. The times are the creation times shown by the claude.ai project; they are not a third-party timestamp, and later additions inside a key carry their own stated times. The full text of each key can be exported on request.

Check them yourself with `python3 docs/check_hash_keys.py` (run from the repository root).

## Keys and hashes

| Key (project creation time, UTC) | Fixed before | File | SHA-256 recorded in the key | Status in this repository |
|---|---|---|---|---|
| A10 (2026-10-07 14:27) | any S2 or SA6 metric | `docs/02b_protocol_A.md` after A9–A10 | `e07687dabd6fb4f2…` (truncated in the key) | intermediate protocol version, not included |
| A11 (2026-10-08 00:30) | any SA6b fit | `docs/02b_protocol_A.md` after A11 | `87972067669842144e1e998834ebc39fba81a24a77703a942d18d745687f4284` | intermediate protocol version, not included |
| A12 (2026-10-08 17:56) | any fit for the sources-of-variation description | `docs/02b_protocol_A.md` after A12 | `ababafbd3355071b25331279d331eb1aac01e17b484f058fbdc901f1ada7c4db` | intermediate protocol version, not included |
| A13, post hoc (2026-10-09 19:19) | any metric against a seed-k ≥ 1 reference | `docs/02b_protocol_A.md` after A13 | `1a5d8cbc84b354ac6790e8fb03b4bc8ed40e5c72b4e0a5f9e0fffb295d1eb6ff` | intermediate protocol version, not included |
| A14 (2026-10-09 19:51) | any SA3, SA5 or SA7 fit | full amendment text (no hash) | — | amendment text in protocol §19 A14 |
| A15 (2026-10-12 19:08) | any M2t code or fit | full amendment text (no hash) | — | amendment text in protocol §19 A15 |
| Extra metrics (2026-10-13 16:27) | any secondary metric of Supplementary Section S8 | `src/a_extra_metrics.py` | `3039be36e761e5b19d4444e1600e067c270ddc026059bb2671d71e665d417825` | matches `src/_preS25/a_extra_metrics.py`; the released script differs only by the D46 fix (see below) |
| | | `src/extra_verify.py` | `56327dd9b98e4f60fc3c80674841287c4746cb2adc2830debf9d2d3b1395543b` | changed before its first run (see below); first version not kept |
| A16 (2026-10-13 18:49) | any simulation code or data | `docs/02b_protocol_A.md` after A16 | `242fa71a932e92694001447d186a2391a9ec55023e972b10c92f695a4486606e` | matches `docs/protocol_snapshots/02b_protocol_A_before_A17.md` |
| A17 (2026-10-13 22:01) | any simulation fit | `docs/02b_protocol_A.md` after A17 | `5b60516ff3603a2e1afbeee71e6b7d114e309c878f26eb3fa75b190e429b5a97` | matches `docs/protocol_snapshots/02b_protocol_A_before_A18.md` |
| Simulation scripts (2026-10-13 22:42) | any simulation performance measure | `src/sim_metrics.py` | `55248a2cc816d1e0c03b8d55546b3b6b191452b5f1a639fc927c2af0d180577e` | matches |
| | | `src/sim_verify.py` | `f0f149942ead4a211a5d0585e5a591637bb68221101f1a9c2d5709129a6c4f34` | matches |
| | | `src/test_a16.py` | `902d9ca86dd43bc4842feb803890eb9919325b91b6818cb9bb52c2f9e7d0c579` | matches |
| | | `configs/SIM_core.yaml` | `5db58a1a69185787ef8836ac54e182b7ba3aa096640e43648c93656fd98fd221` | matches |
| | | `configs/SIM_identity_check.yaml` | `248cd38fc804d2a48d6d62d7d8ffa1dbd2dc1d9859cd7da3ada9a05e92d9a7d6` | matches |
| | | `src/sim_run.py` | `c42770d29f2147287cdcb5b792ff0e988ad7a4fcdaf0c06ba8a3c8c79056854c`, then (execution changes only, recorded 14 Oct 15:20) `ee101d2428b4a2aa6b5b165891f883bcbd42d067f569216ed744accbdad82f53` | matches the second |
| | | `src/sim_posthoc.py`, post hoc (added 14 Oct 19:09, before any R = 100 result) | `00bff7cd3453b619c60ab52bda35cae78f849517d219afba3dc461f58da86673` | matches |
| | | `src/sim_dgm.py` | `decd72690a2d508a6bd9f65a1dd6c242915117893e642df6246dbe1c7f523ef2`, then changed for A18 (below) | matches the A18 version |
| A18, post hoc (2026-11-03 23:21) | any code, data or fit for the stronger-signal scenario | `docs/02b_protocol_A.md` after A18 | `495bf2a336edc206ae48fa8cab1dac13f047bce97b2f5b10aa0513203c2cb9c9` | matches `docs/protocol_snapshots/02b_protocol_A_before_A19.md` |
| | | `src/sim_scenario.py`, `src/sim_scenario_checks.py`, `src/sim_dgm.py`, `configs/SIM_SIG.yaml` (added 23:30, before any truth or core fit of the scenario) | `3a669b1a…`, `1b16a041…`, `90f974c3…`, `1f59be59…` (first 8 characters in the key) | match |
| A19, post hoc (2026-11-12 20:23) | any out-of-bag quantity from the simulation | `docs/02b_protocol_A.md` after A19 | `90d8e41013dd8f9e3fc3142973d8be79b5f54fd954a0f2f4e07b95a09d8277e3` | matches `docs/02b_protocol_A.md` (final) |
| | | `src/sim_oob.py` | `e3d341a36806fa7123e3a200f95d6cdb714c73b2598fe33f47c68f0340fd0acd` | matches |
| | | `src/sim_oob_verify.py` | `41464968412aa6a704c3f40a0da7388eea333f18e81d248f69b16656372f588a` | matches |

## Known differences

- **`src/a_extra_metrics.py` (D46).** The first run showed that the Cox fitter used for the calibration measure (Newton–Raphson without step control) diverged on many resample models. The released script calls a step-halving version of the same estimator (`a_metrics.cox_fit_safe`); nothing else changed. The first version is kept as `src/_preS25/a_extra_metrics.py` (its hash is the one in the key), and the first run's outputs as `out/A/EXTRA/_run1_cox_fit_D46/` in the full project archive.
- **`src/extra_verify.py`.** The key's version planned to check the calibration measure with `lifelines`, which stops at a lower likelihood on some of these designs (D46). It was changed to an independent spline basis with a scipy optimizer before it was first run, as its docstring states. The first version was not kept.
- **Protocol versions after A9–A13.** Only the snapshots before A16, A17, A18 and A19 were kept, so the A10–A13 keys cannot be checked against a file here; the amendment texts themselves are in protocol §19.
