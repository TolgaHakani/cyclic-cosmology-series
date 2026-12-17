"""Paper 73: runs every script of this archive in turn and writes the output files next to the scripts.
Usage: python3 hepsi73.py        (about 7 minutes on two cores)
"""
import os, subprocess, sys, time
here = os.path.dirname(os.path.abspath(__file__)); base = dict(os.environ); base["PYTHONPATH"] = here
def run(cmd, **env):
    t = time.time(); r = subprocess.run([sys.executable, "-W", "ignore"] + cmd, cwd=here, env=dict(base, **env), capture_output=True, text=True)
    print("%-14s %-40s rc=%d  %.0f s" % (cmd[0], " ".join("%s=%s" % kv for kv in env.items()), r.returncode, time.time() - t)); sys.stdout.flush()
    if r.returncode: print(r.stderr[-600:])
run(["ates73.py"]); run(["uzun73.py"]); run(["dogrula73.py"])
cases = (("0.01", "1e-7"), ("0.005", "1e-7"), ("0.02", "1e-7"), ("0.01", "1e-8"), ("0.01", "1e-6"))
for xs in ("0.05", "0.04", "0.06"):
    for rho, B in cases:
        e = dict(J73_RHO=rho, J73_B=B, J73_XS=xs); run(["j73.py", "64"], **e); run(["nrad73.py"], **e)
        if xs == "0.05": run(["turev73.py"], **e)
run(["tablo73.py"]); run(["egri73.py"])
