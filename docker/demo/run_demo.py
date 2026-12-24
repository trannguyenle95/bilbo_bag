#!/usr/bin/env python3
"""Offline replication of BILBO: recorded bag states and constrained DMPs.

    run_demo.py [all | runs | dmp] [bags]      for example:  run_demo.py dmp A

The authors' files are not changed. The MATLAB scripts run in a copy, in which bag,
tau_scale and gamma_a are set, and a few MATLAB-only expressions are replaced (PATCHES).
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
GMP = "novel-DMP-constraints-main/simulations/utils/gmp_lib"
# (files, pattern, replacement): only what GNU Octave does not accept
PATCHES = [
    (f"{GMP}/TrajScale/TrajScale.m", r"(?ms)^    methods \(Abstract.*?^    end$", ""),
    (f"{GMP}/**/*.m", r"(?m)^(\s*(?:properties|methods) \()Access = (?:private|protected|\{[^}]*\})",
     r"\1Access = public"),
    (f"{GMP}/GMP_regressor.m", r"@this\.kernelFun;", "@(x) this.kernelFun(x);"),
    (f"{GMP}/GMP/GMP.m", r"this\.W = yd_data / H;", "this.W = mrdivide_qr (yd_data, H);"),
    (f"{GMP}/GMP/GMP_Opt.m", r"= @GMP_Opt\.(\w+);",
     r"= @(varargin) GMP_Opt.\1(varargin{:});"),
]
SCRIPTS = {
    "tau_DMP": "TC_DMP_constrainedVelAcc/own_tauDMP_main.m",
    "TC_DMP": "TC_DMP_constrainedVelAcc/own_TCDMP_main.m",
    "Opt_DMP": "novel-DMP-constraints-main/simulations/own_OptDMP_main.m",
}


def make_copy(target):
    for name in ("SupportScripts", "TC_DMP_constrainedVelAcc", "novel-DMP-constraints-main"):
        shutil.copytree(REPO / name, target / name)
    shutil.copytree(REPO / "Data" / "demos", target / "Data" / "demos")
    (target / "Data" / "trajectories").mkdir()
    (target / "SupportScripts" / "generate_plots.m").unlink()
    shutil.rmtree(target / GMP / "deps" / "OSQP")
    (target / GMP / "deps" / "OSQP").mkdir()
    for files, pattern, new in PATCHES:
        count = 0
        for path in target.glob(files):
            text, n = re.subn(pattern, new, path.read_text(encoding="utf-8"))
            path.write_text(text, encoding="utf-8")
            count += n
        if not count:
            raise SystemExit(f"patch does not apply: {files} {pattern}")


def run_method(target, method, bag, **values):
    """Run one main script of the authors with other values for its settings."""
    script = target / SCRIPTS[method]
    text = script.read_text(encoding="utf-8")
    for name, value in {"bag": f"'{bag}'", **values}.items():
        text, n = re.subn(rf"(?m)^{name} = [^;\n]*;", f"{name} = {value};", text)
        if n != 1:
            raise SystemExit(f"{script.name}: {name} found {n} times")
    ours = script.with_name(f"run_{method}.m")
    ours.write_text(text, encoding="utf-8")
    command = ["octave-cli", "--no-init-file", "--path", str(HERE / "shims"), "--path",
               os.environ.get("OSQP_DIR", "/opt/osqp"), "--eval",
               f"set (0, 'defaultfigurevisible', 'off'); {ours.stem}; "
               f"writematrix (demo_traj.pos', '{target}/demo_{bag}.csv')"]
    done = subprocess.run(command, cwd=script.parent, text=True, check=False,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if done.returncode:
        print(done.stdout[-6000:])
        raise SystemExit(f"[demo] {method} for bag {bag} did not finish")
    return done.stdout


def main():
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    bags = sys.argv[2] if len(sys.argv) > 2 else "ABCDE"
    out = Path(os.environ.get("OUT_DIR") or tempfile.mkdtemp(prefix="bilbo_"))
    codes = []
    if part in ("all", "runs"):
        codes.append(subprocess.run([sys.executable, str(HERE / "recorded_runs.py"),
                                     str(REPO), str(out / "runs")], check=False).returncode)
    if part in ("all", "dmp"):
        sys.path.insert(0, str(HERE))
        from check_dmp import check_bags
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder)
            make_copy(target)
            codes.append(check_bags(REPO, target, out / "dmp", bags, run_method))
    good = bool(codes) and not any(codes)
    print(f"[demo] outputs in {out}")
    print(f"[demo] RESULT: {'PASS' if good else 'FAIL'}")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
