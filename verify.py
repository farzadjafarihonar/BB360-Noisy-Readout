"""Run from any directory. Python 3.10+ and a C++17 compiler for the full check."""
import argparse
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile
import time

base = Path(__file__).resolve().parent
py = [sys.executable, "-B"]
options = argparse.ArgumentParser(description=__doc__)
options.add_argument("--full", action="store_true", help="rebuild both shells, histogram and periodic-mask enumeration")
options.add_argument("--threads", type=int, default=2, choices=range(1,9))
options.add_argument("--cxx", default=os.environ.get("CXX", "c++"))
options.add_argument("--checker", type=Path, help="path to a separately obtained OpenPhysics check.py")
args = options.parse_args()


def need(ok, what):
    if not ok:
        raise ValueError(what)


def run(label, cmd, expected=None, show=False):
    print("Checking", label, flush=True)
    t = time.monotonic()
    out = sp.run(cmd, check=True, stdout=sp.PIPE, text=True, cwd=base).stdout
    if expected:
        ref = (base / expected).read_text(encoding="utf-8-sig")
        need(out.splitlines() == ref.splitlines(), "output differs from " + expected)
    if show:
        print(out.strip())
    print("  passed in %.2f seconds" % (time.monotonic()-t), flush=True)
    return out


def compile_cpp(source):
    name = Path(tmp) / (Path(source).stem + (".exe" if os.name=="nt" else ""))
    flags = ["-O3","-std=c++17","-march=native","-pthread"]
    if os.name=="nt":
        flags.append("-static")
    run(source, [args.cxx,*flags,source,"-o",name])
    return name


def verify():
    log = (base/"submission/logical.txt").read_text().split()
    paths = json.loads((base/"energy/paths.json").read_text())
    need(log[0]=="X" and list(map(int,log[1:]))==paths[0], "logical file disagrees with path")
    run("two-check residual syndromes without a shell", py+["noise/two_check.py"],show=True)
    run("noisy auxiliary measurements", py+["noise/auxiliary.py"],show=True)
    run("optimal schedules in both models",py+["noise/schedule.py"],"noise/schedules.csv")
    run("joint-limit counts and direct small-code MAP tests",py+["noise/joint.py"],show=True)
    run("rank-minimal bases on all minimum supports",py+["noise/verify_basis.py"],show=True)
    run("adaptive cover optima and all two-fault triggers",py+["noise/adaptive_products.py"],show=True)
    run("adaptive measurement controller",py+["noise/policy.py","--test"],show=True)
    run("unrestricted bases and repeated reports",py+["noise/bounds.py"],show=True)
    tmpcsv = Path(tmp)/"terminal.csv"
    run("fully noisy terminal constructions",py+["terminal/verify_terminal.py","--csv",tmpcsv],show=True)
    need(tmpcsv.read_text().splitlines()==(base/"terminal/terminal_schedule.csv").read_text().splitlines(),
         "terminal schedule differs")
    run("correction of eleven combined faults",py+["terminal/verify_eleven.py",tmpcsv],show=True)
    need(tmpcsv.read_text().splitlines()==(base/"terminal/eleven.csv").read_text().splitlines(),
         "eleven-fault schedule differs")
    run("barrier lemma hypotheses", py+["energy/differences.py"],show=True)
    data = json.loads(run("cap-4 exhaustion and cap-5 paths",py+["energy/verify_barrier.py"]))
    need(data["barrier_in_violated_checks"]==5 and data["X"]["cap_4"]["vertices"]==8821, "wrong barrier")
    run("path reconstruction",py+["energy/find_paths.py","--compare"])
    if args.full:
        engine = compile_cpp("distance/exhaust.cpp")
        for bound, catalogue in [(22,None),(24,"orbits24.txt"),(26,"orbits_all.txt")]:
            cmd = [engine,str(bound),str(args.threads)]
            if catalogue:
                path = Path(tmp) / catalogue
                cmd.append(path)
            run("exhaustion through %s" % bound,cmd,"distance/run%d.log"%bound)
            if catalogue:
                need(path.read_text().splitlines()==(base/"distance"/catalogue).read_text().splitlines(),
                     "mismatched catalogue " + catalogue)
        deg = compile_cpp("noise/degrees.cpp")
        run("half-support degrees",[deg,"distance/orbits24.txt"],"noise/degrees.txt")
        periodic = compile_cpp("noise_extra/periodic.cpp")
        run("periodic masks and unrestricted witness",[periodic,"distance/orbits24.txt"],show=True)
    run("mixed operators and erasures",py+["distance/shells.py","distance/orbits_all.txt",
        "distance/orbits24.txt"],"distance/counts.log")
    run("minimum path counts",py+["energy/shell_paths.py","distance/orbits24.txt"],"energy/shell_paths.csv")
    run("readout-noise coefficients",py+["noise/verify_noise.py"],show=True)
    if args.checker:
        verdict = run("separate benchmark checker", [sys.executable,"-IB",args.checker.resolve(),"submission"],show=True)
        need(json.loads(verdict.splitlines()[-1])["valid"],"benchmark rejection")
    print("Full research replay passed." if args.full else
          "Certificate checks passed. Use --full for exhaustive searches and C++ recounts.")


if __name__=="__main__":
    with tempfile.TemporaryDirectory(prefix="bb360-") as tmp:
        verify()
