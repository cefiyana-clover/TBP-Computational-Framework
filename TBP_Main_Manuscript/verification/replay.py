"""Rebuild the seven dynamic calculations in a fresh directory, then compare bytes."""
from pathlib import Path
import hashlib, os, shutil, subprocess, sys, tempfile
if not __debug__:
    raise SystemExit("Run with assertions enabled")
where = Path(__file__).resolve().parent
ref = where.parent / "data" / "P5" / "results"
env = dict(os.environ, PYTHONOPTIMIZE="0", PYTHONDONTWRITEBYTECODE="1",
           PYTHONHASHSEED="0", PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
with tempfile.TemporaryDirectory() as temp:
    t = Path(temp)
    shutil.copytree(where / "model", t / "code")
    (t / "results").mkdir()
    for mod in ("mode", "load", "poles", "diagnostics", "force", "occupation", "link"):
        print("RUN", mod, flush=True)
        subprocess.run([sys.executable, "-B", str(t / "code" / (mod + ".py"))],
                       cwd=t, env=env, check=True)
    files = sorted((t / "results").iterdir())
    expected = {
        "balance.csv", "capture.csv", "covariance.csv", "delay_ivp.csv",
        "dilation.csv", "exact.json", "force_checks.csv", "link.csv",
        "mesh.csv", "mirror_loss.csv", "occupation.csv", "poles.csv",
        "quench.csv", "residue.csv", "resonances.csv", "space.csv",
    }
    actual = {p.name for p in files}
    if actual != expected:
        raise SystemExit(f"Output inventory mismatch: missing={sorted(expected-actual)}, extra={sorted(actual-expected)}")
    diff = []
    for p in files:
        same = (ref / p.name).read_bytes() == p.read_bytes()
        if not same:
            diff.append(p.name)
        print("OK" if same else "DIFF", p.name, hashlib.sha256(p.read_bytes()).hexdigest())
    if diff:
        raise SystemExit("Byte differences. Check environment and numerical tolerance: " + str(diff))
    print("Reproduced", len(files), "files byte for byte.")

