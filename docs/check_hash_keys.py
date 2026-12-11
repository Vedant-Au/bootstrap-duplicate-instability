"""Check the SHA-256 values recorded in the dated keys (docs/HASH_KEYS.md) against the files in this repository.
Run from the repository root: python3 docs/check_hash_keys.py"""
import hashlib
from pathlib import Path

# (file, hash recorded in a key; a short value is a prefix as written in the key)
KEYS = [
    ("docs/protocol_snapshots/02b_protocol_A_before_A17.md", "242fa71a932e92694001447d186a2391a9ec55023e972b10c92f695a4486606e"),  # A16
    ("docs/protocol_snapshots/02b_protocol_A_before_A18.md", "5b60516ff3603a2e1afbeee71e6b7d114e309c878f26eb3fa75b190e429b5a97"),  # A17
    ("docs/protocol_snapshots/02b_protocol_A_before_A19.md", "495bf2a336edc206ae48fa8cab1dac13f047bce97b2f5b10aa0513203c2cb9c9"),  # A18
    ("docs/02b_protocol_A.md", "90d8e41013dd8f9e3fc3142973d8be79b5f54fd954a0f2f4e07b95a09d8277e3"),                             # A19
    ("src/_preS25/a_extra_metrics.py", "3039be36e761e5b19d4444e1600e067c270ddc026059bb2671d71e665d417825"),
    ("src/sim_metrics.py", "55248a2cc816d1e0c03b8d55546b3b6b191452b5f1a639fc927c2af0d180577e"),
    ("src/sim_verify.py", "f0f149942ead4a211a5d0585e5a591637bb68221101f1a9c2d5709129a6c4f34"),
    ("src/test_a16.py", "902d9ca86dd43bc4842feb803890eb9919325b91b6818cb9bb52c2f9e7d0c579"),
    ("configs/SIM_core.yaml", "5db58a1a69185787ef8836ac54e182b7ba3aa096640e43648c93656fd98fd221"),
    ("configs/SIM_identity_check.yaml", "248cd38fc804d2a48d6d62d7d8ffa1dbd2dc1d9859cd7da3ada9a05e92d9a7d6"),
    ("src/sim_run.py", "ee101d2428b4a2aa6b5b165891f883bcbd42d067f569216ed744accbdad82f53"),
    ("src/sim_posthoc.py", "00bff7cd3453b619c60ab52bda35cae78f849517d219afba3dc461f58da86673"),
    ("src/sim_scenario.py", "3a669b1a"),
    ("src/sim_scenario_checks.py", "1b16a041"),
    ("src/sim_dgm.py", "90f974c3"),
    ("configs/SIM_SIG.yaml", "1f59be59"),
    ("src/sim_oob.py", "e3d341a36806fa7123e3a200f95d6cdb714c73b2598fe33f47c68f0340fd0acd"),
    ("src/sim_oob_verify.py", "41464968412aa6a704c3f40a0da7388eea333f18e81d248f69b16656372f588a"),
]

bad = 0
for f, h in KEYS:
    p = Path(f)
    if not p.exists():
        print(f"MISSING  {f}"); bad += 1; continue
    got = hashlib.sha256(p.read_bytes()).hexdigest()
    ok = got.startswith(h)
    bad += not ok
    print(f"{'OK      ' if ok else 'MISMATCH'} {f}  {got[:16]}")
print(f"\n{len(KEYS) - bad} of {len(KEYS)} recorded hashes match.")
raise SystemExit(1 if bad else 0)
