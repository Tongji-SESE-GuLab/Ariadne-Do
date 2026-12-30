"""Paired benchmarks, with full output validation. No network or external engines.

Inputs are publication CIF files from tools/fetch_examples.py. Both binaries
receive the exact same files, flags, and output format in alternating order.
"""
import argparse
import json
import resource
import pathlib
import platform
import random
import statistics
import subprocess
import time


def perturb(source, target):
    """Perturb all XYZ, include boundary collisions and split occupancies."""
    text = source.read_text()
    lines = text.splitlines()
    first = lines.index("_atom_site_u_iso_or_equiv") + 1
    rng = random.Random(1701)
    modified = 0
    for i in range(first, len(lines)):
        cols = lines[i].split()
        if len(cols) != 11:
            break
        xyz = [float(s.split("(")[0]) + rng.uniform(-0.00005, 0.00005) for s in cols[6:9]]
        k = i - first
        if k % 1000 < 6:
            if k % 1000 == 0:
                pair = xyz
            if k % 1000 == 1:
                xyz = [pair[0] + 1.008, pair[1] - 1, pair[2] + 1]
            if k % 1000 in (2, 3):
                if k % 1000 == 2:
                    split = xyz
                xyz = split
                cols[9] = "0.5"
            if k % 1000 in (4, 5):
                if k % 1000 == 4:
                    disorder = xyz
                xyz = [disorder[0] + 0.003 * (k % 2), *disorder[1:]]
                cols[4:6] = ["A", str(1 + k % 2)]
                cols[9] = "0.5"
        cols[6:9] = [f"{x:.12f}" for x in xyz]
        lines[i] = " ".join(cols)
        modified += 1
    assert modified == 9000
    target.write_text("\n".join(lines) + "\n")


def contact_inputs(exe, inputs, work):
    files = []
    for name, n in (("PMC13239017", "5,5,10"), ("PMC4011292", "5,2,2")):
        src = inputs / (name + ".cif")
        dst = work / (name + "-P1.cif")
        if not dst.exists():
            subprocess.run([exe, "transform", src, "--supercell", n, "-o", dst,
                            "--fail-on", "none"], check=True, capture_output=True)
        files.append(dst)
    perturbed = work / "disorder-P1.cif"
    perturb(files[0], perturbed)
    return [*files, perturbed]


def measure(exe, args):
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter_ns()
    p = subprocess.run([exe, *args, "--rules", "current", "--json", "--fail-on", "none"],
                       capture_output=True, check=False, timeout=300)
    elapsed = (time.perf_counter_ns() - t0) * 1e-6
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = ((after.ru_utime - usage.ru_utime) + (after.ru_stime - usage.ru_stime)) * 1000
    if p.returncode:
        raise RuntimeError(str(args) + "\n" + str(p.stderr[:500]) + "\n" + str(p.stdout[:1000]))
    doc = json.loads(p.stdout)
    assert doc["reports"] and all(not r["error"] for r in doc["reports"])
    assert all(r["info"].get("contacts") == "completed" for r in doc["reports"])
    return elapsed, cpu, doc["reports"]


def compare(old, new, args, runs):
    reference = None
    times = [[], []]
    cpu_times = [[], []]
    largest = 0.
    identical = True
    added_metadata = {}
    def check_values(a, b, path=()):
        nonlocal largest
        if a == b:
            return
        if isinstance(a, dict) and a.keys() == b.keys():
            for key in a:
                check_values(a[key], b[key], path+(key,))
        elif isinstance(a, list) and len(a)==len(b):
            for i, (x, y) in enumerate(zip(a,b)):
                check_values(x,y,path+(i,))
        elif (args[0]=="powder" and isinstance(a, float) and isinstance(b, float)
              and (("powder_pattern" in path and path[-1]==1) or path[-1]=="relative_area")
              and abs(a-b)<1e-8):
            largest = max(largest, abs(a-b))
        else:
            raise ValueError(f"Report mismatch for {args} at {path} values {str(a)[:120]} and {str(b)[:120]}")
    for j in range(runs + 1):
        for k in (j % 2, 1 - j % 2):
            elapsed, cpu, reports = measure((old, new)[k], args)
            if k==1 and args[0]=="powder":
                kernel = reports[0]["data"].pop("structure_factor_kernel")
                assert added_metadata.setdefault("structure_factor_kernel", kernel) == kernel
            if reference is None:
                reference = reports
            if reference != reports:
                identical = False
                check_values(reference,reports)
            if j:
                times[k].append(elapsed)
                cpu_times[k].append(cpu)
    r = reference[0]
    medians = list(map(statistics.median, times))
    entry = dict(command=[str(a) if not isinstance(a, pathlib.Path) else a.name for a in args],
                 sites=r["metrics"]["sites_cell"], findings=len(r["findings"]),
                 exact_report_match=identical and not added_metadata, original_fields_identical=identical,
                 new_metadata=added_metadata, max_intensity_difference=largest,
                 cpu_medians_ms=list(map(statistics.median, cpu_times)), before_ms=times[0], after_ms=times[1],
                 medians_ms=medians, speedup=medians[0] / medians[1])
    print(json.dumps(entry), flush=True)
    return entry


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=pathlib.Path)
    p.add_argument("optimized", type=pathlib.Path)
    p.add_argument("--inputs", required=True, type=pathlib.Path)
    p.add_argument("--work", required=True, type=pathlib.Path)
    p.add_argument("--runs", type=int, default=7)
    p.add_argument("--out", type=pathlib.Path, required=True)
    p.add_argument("--cases", nargs="+", choices=["contacts", "powder", "void"], default=["contacts","powder","void"])
    a = p.parse_args()
    assert a.runs >= 3
    a.work.mkdir(parents=True, exist_ok=True)
    results = dict(platform=platform.platform(), machine=platform.machine(), runs=a.runs,
                   timing="Serial alternating wall time with one untimed warmup per binary per case. Includes process startup, input, output, and exit.",
                   contacts=[], powder=[], void=[])
    if platform.system() == "Darwin":
        results["cpu"] = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    inputs = contact_inputs(a.optimized, a.inputs, a.work)
    def record(group, args):
        entry = compare(a.baseline, a.optimized, args, a.runs)
        if "disorder" in args[1].name:
            assert entry["findings"] > 0
        results[group].append(entry)
        a.out.write_text(json.dumps(results, indent=2) + "\n")
    if "contacts" in a.cases:
        for src in inputs:
            record("contacts", ["check", src])
    if "powder" in a.cases:
        for i, end in enumerate((36,35,36)):
            record("powder", ["powder", inputs[i], "--two-theta", str(end), "--step", "0.01"])
    if "void" in a.cases:
        for src, step, probe in [(a.inputs/"PMC13239019.cif", ".075", "1.2"),
                                 (pathlib.Path(__file__).resolve().parents[1]/"examples/periodic_pore.cif", ".125", "3.0")]:
            record("void", ["void", src, "--grid", step, "--probe", probe])


if __name__ == "__main__":
    main()
