"""Aether single-node adaptive queue. No scheduler submission or network I/O."""
import argparse
import concurrent.futures as futures
import copy
import csv
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
FORMAT = "aether.adaptive.v1"


def windows_mask(cpus=None):
    import ctypes as c
    k = c.WinDLL("kernel32", use_last_error=True)
    if k.GetActiveProcessorGroupCount()!=1:
        raise RuntimeError("Use Linux for multi-group pinning")
    mask, system = c.c_size_t(), c.c_size_t()
    handle = c.c_void_p(-1)
    if cpus is not None and not k.SetProcessAffinityMask(handle, c.c_size_t(sum(1 << i for i in cpus))):
        raise c.WinError(c.get_last_error())
    if not k.GetProcessAffinityMask(handle,c.byref(mask),c.byref(system)):
        raise c.WinError(c.get_last_error())
    return {i for i in range(64) if mask.value & (1<<i)}


def pin(cpus):
    if os.name=="nt":
        require(set(cpus) <= windows_mask() and windows_mask(cpus)==set(cpus), "Process mask mismatch")
    else:
        require(set(cpus) <= os.sched_getaffinity(0), "Outside CPU allocation")
        os.sched_setaffinity(0,set(cpus))
        require(set(cpus)==os.sched_getaffinity(0), "Worker pinning failed")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def atomic(p, obj):
    tmp = p.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, allow_nan=False, indent=2)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(p)


def integer(x, a, b):
    return type(x) is int and a <= x <= b


def finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def validate(p):
    require(p["format"] == FORMAT, "Not an Aether adaptive plan")
    require(p["engine"] in ("pyscf", "orca"), "Engine")
    require(p["method"] in ("HF", "BP86", "PBE0", "B3LYP", "PBE") and
            p["basis"] in ("sto-3g", "6-31g", "def2-SVP", "def2-TZVP", "cc-pVDZ"), "Method/basis")
    require(integer(p["charge"], -99, 99) and integer(p["multiplicity"], 1, 100), "Charge/spin")
    atoms = p["atoms"]
    require(2 <= len(atoms) <= 5000 and all(len(a) == 4 and re.fullmatch("[A-Z][a-z]?", a[0])
            and all(finite(x) and abs(x) < 1e5 for x in a[1:]) for a in atoms), "Atoms")
    frozen = p.get("frozen", [])
    require(isinstance(frozen, list) and all(integer(i,0,len(atoms)-1) for i in frozen) and
            len(frozen)==len(set(frozen)), "Invalid frozen indices")
    charges = p.get("charges", [])
    require(isinstance(charges, list) and len(charges) <= 100000 and all(len(r)==4 and
            all(finite(x) for x in r) for r in charges), "Point charges must be [charge,x,y,z] in e and Å")
    idx = p["coordinate"]
    require(len(idx) in (2, 3) and len(set(idx)) == len(idx)
            and all(integer(i, 0, len(atoms)-1) for i in idx), "Use distinct zero-based atom indices")
    q = p["targets"]
    require(1 <= len(q) <= 4096 and all(finite(x) and abs(x) <= 500 and (len(idx) == 3 or x >= .1)
            for x in q) and len(set(q)) == len(q), "Invalid or repeated target")
    require(integer(p["cpus"], 1, 65536) and integer(p["slots"], 1, 1024)
            and integer(p["memoryMiB"], 512, 2**31) and integer(p["workerMiB"], 512, p["memoryMiB"]), "CPU, slots or memory")
    require(len(p["widths"]) in (1, 2) and all(integer(w, 1, p["cpus"]) for w in p["widths"])
            and sorted(set(p["widths"])) == p["widths"], "Widths must be increasing and fit CPU allocation")
    if p["engine"]=="orca":
        require(max(p["widths"]) <= 256 and p["workerMiB"]*.75 >= 64*max(p["widths"]), "ORCA ranks or per-rank memory")
    require(integer(p["maxSteps"], 1, 10000) and finite(p["gradient"]) and 0 < p["gradient"] <= 1
            and finite(p["trust"]) and 1e-5 <= p["trust"] <= .25 and finite(p["minOverlap"])
            and 0 < p["minOverlap"] <= 1, "Relaxation and continuity limits")
    require(p["policy"] in ("fixed", "learn"), "Policy")
    for w in p["widths"]:
        rows = p["times"].get(str(w), [])
        require(isinstance(rows, list) and len(rows) <= 1024 and all(finite(x) and x > 0 for x in rows)
                and (rows or p["policy"] == "learn"), "Missing or invalid timing history")
    return p


def capacity(p, w):
    return min(p["slots"], p["cpus"] // w, p["memoryMiB"] // p["workerMiB"])


def choose(p, remaining, history, active=()):
    """Compare accepted work at the currently attainable concurrency, including running points."""
    rates = {}
    probes = []
    for w in p["widths"]:
        rows = [(s, True) for s in p["times"].get(str(w), [])]
        running = sum(x == w for x in active)
        if p["policy"] == "learn":
            rows = (rows + history.get(w, []))[-24:]
            if len(rows) < 2:
                probes.append((len(rows) + running, w))
        if rows:
            rate = 3600 * sum(int(ok) for _, ok in rows) / sum(s for s, _ in rows)
            rates[w] = min(remaining, capacity(p, w)) * rate
    if probes:
        # Calibrate on real work, alternating widths, without duplicate evaluations.
        return min(probes)[1], rates
    small, large = p["widths"][0], p["widths"][-1]
    return (small if rates[small] > 1.02*rates[large] else large), rates


def check_allocation(p):
    if os.name=="nt":
        ids = sorted(windows_mask())
        require(p["cpus"]<=len(ids),"Insufficient available CPUs")
        require(p["engine"]!="orca" or p["widths"]==[1],"Use Linux for MPI pinning or one CPU per ORCA point on Windows")
        return ids[:p["cpus"]]
    require(hasattr(os, "sched_getaffinity"), "Run the queue under Linux or WSL with CPU affinity support")
    from affinity import ordered_cpus
    ids = ordered_cpus()
    require(len(ids) >= p["cpus"], "Requested CPUs exceed the allowed CPU mask")
    if "SLURM_JOB_ID" in os.environ:
        require(int(os.environ.get("SLURM_JOB_NUM_NODES", 1)) == 1, "Use a single-node allocation")
        require(int(os.environ.get("SLURM_CPUS_PER_TASK", 0)) >= p["cpus"], "Check --cpus-per-task")
        require(len(ids) <= int(os.environ["SLURM_CPUS_PER_TASK"]), "Launch inside a bound step, not an unbound login shell")
        if os.environ.get("SLURM_MEM_PER_NODE"):
            require(int(os.environ["SLURM_MEM_PER_NODE"]) >= p["memoryMiB"], "Insufficient Slurm memory")
    return ids[:p["cpus"]]


def worker(task, folder):
    # One separate process per point and step. Never change the parent process's mask.
    atomic(folder / "task.json", task)
    env = dict(os.environ, OMP_NUM_THREADS=str(len(task["cpus"])), MKL_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", OMP_DYNAMIC="FALSE",
               OMP_PROC_BIND="FALSE", TMPDIR=str(folder))
    for key in ("GOMP_CPU_AFFINITY", "KMP_AFFINITY", "OMP_PLACES"):
        env.pop(key, None)
    with (folder/"worker.log").open("w") as log:
        r = subprocess.run([sys.executable, "-I", "-B", str(HERE/"relax.py")],
                           cwd=folder, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError("Worker failed. Read " + folder.name + "/worker.log")
    result = json.loads((folder/"result.json").read_text())
    require(result["cpus"] == task["cpus"], "Worker CPU mask mismatch")
    return result


def mirror_pairs(p):
    """Exact spatial reflection only. User opts in for equivalent electronic states."""
    if not p.get("mirror",False):
        return {}
    require(p["mirror"] is True and len(p["coordinate"])==3 and not p.get("charges") and
            p["multiplicity"]==1, "Reflection requires a singlet distance difference without external charges")
    import numpy as np
    a,b,c=p["coordinate"]
    x=np.asarray([row[1:] for row in p["atoms"]],dtype=float)
    normal=x[a]-x[c]
    require(np.linalg.norm(normal)>1e-6,"Coincident atoms")
    normal/=np.linalg.norm(normal)
    y=x-2*((x-(x[a]+x[c])/2)@normal)[:,None]*normal
    perm=[]
    frozen=set(p.get("frozen",[]))
    for i,point in enumerate(y):
        ids=np.flatnonzero(np.linalg.norm(x-point,axis=1)<1e-7)
        require(len(ids)==1,"Structure lacks an unambiguous A ↔ C mirror plane")
        j=int(ids[0])
        require(p["atoms"][i][0]==p["atoms"][j][0] and (i in frozen)==(j in frozen),"Element or frozen atom breaks symmetry")
        perm.append(j)
    require(perm[b]==b and perm[a]==c and all(perm[perm[i]]==i for i in range(len(perm))), "Invalid reflection")
    pairs={}
    for i,q in enumerate(p["targets"]):
        hits=[j for j,v in enumerate(p["targets"][:i]) if abs(v+q)<1e-10]
        require(len(hits)<=1, "Targets too close for unique reflection")
        if hits:
            pairs[i]=hits[0]
    return pairs


def initial(p):
    pairs=mirror_pairs(p)
    state=dict(format=FORMAT, points=[dict(index=i, q=q, status="ready", steps=0, attempts=0,
                trust=p["trust"], rejected=0) for i, q in enumerate(p["targets"])], events=[])
    for i,j in pairs.items():
        state["points"][i].update(status="mirror", equivalentTo=j)
    return state


def evaluate(lane, result, p, folder):
    for key in ("q", "energy", "gradient", "overlap"):
        require(finite(result[key]), "Non-finite " + key)
    require(abs(result["q"]-lane["q"]) <= 1e-7 and result["gradient"] >= 0, "Constraint or gradient check failed")
    require(result["converged"] is True, "Unconverged electronic structure")
    reason = None
    if result["overlap"] < p["minOverlap"]:
        reason = "Electronic continuity"
    elif lane["steps"] and result["energy"] > lane["energy"] + 1e-9:
        reason = "Uphill step"
    if reason:
        lane["rejected"] += 1
        lane["trust"] *= .5
        if lane["rejected"] >= 5 or lane["trust"] < 1e-6:
            lane.update(status="hold", reason=reason + " after backtracking")
        return False, reason
    files = {name:digest(folder/name) for name in result["files"]}
    lane.update(steps=lane["steps"]+1, rejected=0, energy=result["energy"], gradient=result["gradient"],
                overlap=result["overlap"], folder=folder.name, files=files)
    if result["gradient"] <= p["gradient"]:
        lane.update(status="converged")
    elif lane["steps"] >= p["maxSteps"]:
        lane.update(status="limit", reason="Step limit")
    else:
        lane["trust"] = min(p["trust"], lane["trust"] * 1.2)
    return True, lane["status"]


def schedule(p, ids, root, state, orca=None, run=worker):
    from collections import deque
    free, active = set(ids), {}
    history = {w:[] for w in p["widths"]}
    for e in state["events"]:
        history[e["width"]].append((e["seconds"], e["accepted"]))
    queue = deque(i for i,lane in enumerate(state["points"]) if lane["status"] == "ready")
    with futures.ThreadPoolExecutor(max_workers=min(p["slots"], len(queue) or 1)) as pool:
        while queue or active:
            while queue and len(active) < min(p["slots"], p["memoryMiB"] // p["workerMiB"]):
                remaining = len(queue) + len(active)
                width, rates = choose(p, remaining, history, [len(t["cpus"]) for t in active.values()])
                if width > len(free):
                    # Never let already launched work overlap a larger tail step.
                    break
                cpus = [cpu for cpu in ids if cpu in free][:width]
                free.difference_update(cpus)
                index = queue.popleft()
                lane = state["points"][index]
                folder = root / ("p%04d-%04d-%s" % (index, lane["attempts"]+1, uuid.uuid4().hex[:10]))
                folder.mkdir()
                task = dict(plan=p, lane=copy.deepcopy(lane), cpus=cpus, orca=orca)
                started = time.time()
                fut = pool.submit(run, task, folder)
                active[fut] = dict(index=index, cpus=cpus, folder=folder.name, start=started,
                                   scores=rates, width=width, remaining=remaining)
                print("start", index, lane["q"], width, cpus, flush=True)
            require(active, "No feasible allocation")
            finished, _ = futures.wait(active, return_when=futures.FIRST_COMPLETED)
            for f in finished:
                event = active.pop(f)
                lane = state["points"][event["index"]]
                lane["attempts"] += 1
                free.update(event["cpus"])
                event["seconds"] = max(1e-6, time.time()-event["start"])
                try:
                    r = f.result()
                    accepted, reason = evaluate(lane, r, p, root / event["folder"])
                    event.update({k:r[k] for k in ("energy","gradient","overlap")})
                except Exception as exc:
                    accepted, reason = False, str(exc)
                    lane.update(status="hold", reason=reason)
                event.update(accepted=accepted, reason=reason)
                history[event["width"]].append((event["seconds"], accepted))
                state["events"].append(event)
                if lane["status"] == "ready":
                    queue.append(lane["index"])
                atomic(root/"state.json", state)
                print("finish", lane["index"], reason, flush=True)
    for lane in state["points"]:
        if "equivalentTo" in lane:
            src=state["points"][lane["equivalentTo"]]
            if src["status"]=="converged":
                lane.update(status="equivalent",energy=src["energy"],reason="Reflected from point %d"%src["index"])
            else:
                lane.update(status="hold",reason="Reflected source did not converge")
    atomic(root/"state.json",state)
    return state


def run_plan(p, root, orca=None):
    validate(p)
    ids = check_allocation(p)
    root = Path(root).resolve()
    root.mkdir(exist_ok=True)
    from contextlib import ExitStack
    with (root/"queue.lock").open("a") as lock, ExitStack() as leases:
        # Abstract Linux sockets release the reservation even if a controller is killed.
        if os.name=="nt":
            import msvcrt
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK,1)
            for cpu in ids:
                lease = leases.enter_context((Path.home()/(".aether-cpu-%d.lock"%cpu)).open("a"))
                lease.seek(0)
                msvcrt.locking(lease.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import socket, fcntl
            for cpu in ids:
                sock = leases.enter_context(socket.socket(socket.AF_UNIX))
                try:
                    sock.bind("\0aether-queue-%d-%d" % (os.getuid(),cpu))
                except OSError as e:
                    raise RuntimeError("CPU %d unavailable to this Aether queue" % cpu) from e
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        stamp = dict(plan=p, driver=digest(__file__), relax=digest(HERE/"relax.py"),
                     pyscf=importlib.metadata.version("pyscf"), numpy=importlib.metadata.version("numpy"))
        if p["engine"] == "orca":
            require(orca and Path(orca).is_absolute(), "Supply --orca /absolute/path/to/orca")
            stamp.update(orca=digest(orca), converter=digest(Path(orca).with_name("orca_2mkl.exe" if os.name=="nt" else "orca_2mkl")),
                         affinity=digest(HERE/"affinity.py"))
        else:
            require(not orca, "The selected plan uses PySCF")
        path = root/"state.json"
        if path.exists():
            state = json.loads(path.read_text())
            require(state["stamp"] == stamp, "Settings, code or engine changed. Use a new run directory")
            for lane in state["points"]:
                if "files" in lane:
                    require(all(digest(root/lane["folder"]/name) == sha for name,sha in lane["files"].items()),
                            "Checkpoint digest mismatch. Quarantine or restore this run")
        else:
            state = initial(p)
            state["stamp"] = stamp
            atomic(path, state)
        schedule(p, ids, root, state, orca)
        with (root/"points.csv").open("w", newline="") as out:
            fields = "index q status equivalentTo steps attempts energy gradient overlap reason folder".split()
            writer = csv.DictWriter(out, fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(state["points"])
        return state


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("plan", type=Path)
    cli.add_argument("--run", type=Path, help="Start/resume in this directory. Omit for preview.")
    cli.add_argument("--orca", help="Absolute Linux ORCA path for an ORCA plan")
    args = cli.parse_args()
    p = validate(json.loads(args.plan.read_text(encoding="utf-8")))
    if not args.run:
        if p.get("mirror"):
            print("Reflected points → source (zero-based):", mirror_pairs(p))
        for n in range(4, 0, -1):
            w, rates = choose(p, n, {})
            print(n, "points:", w, "CPU x", min(n,capacity(p,w)), "projected accepted/h", rates or "learning")
        return 0
    result = run_plan(p, args.run, args.orca)
    return 0 if all(l["status"] in ("converged","equivalent") for l in result["points"]) else 2


if __name__ == "__main__":
    sys.exit(main())

