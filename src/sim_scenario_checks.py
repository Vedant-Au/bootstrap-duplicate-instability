import sys, json, time
sys.path.insert(0, 'src')
import sim_scenario as SC
out, _ = SC.configure('out/SIM_SIG', 'configs/SIM_SIG.yaml', 16)
import test_a16 as T
part = sys.argv[1]; t0 = time.time()
{"dgm": T.part_dgm, "dev": T.part_dev}[part]()
R = T.RES; R["_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()); R["_secs"] = round(time.time()-t0, 1)
fails = [k for k, v in R.items() if isinstance(v, dict) and v.get("pass") is False]; R["_all_pass"] = not fails
(out / f"test_a16_{part}.json").write_text(json.dumps(R, indent=1, default=float)); print("ALL PASS" if not fails else f"FAILED: {fails}")
