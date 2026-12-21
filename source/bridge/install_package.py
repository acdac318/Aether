"""Prepare, smoke-test and approve a Python/ASE package from a local folder or public GitHub."""
import argparse
from email.parser import BytesParser
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import venv
import zipfile

ROOT = Path(__file__).resolve().parents[1]
MIB = 1024**2
PIN = r"([A-Za-z0-9][A-Za-z0-9._-]*)==([A-Za-z0-9][A-Za-z0-9.+!_-]*)"
CODE = ["-I", "-B", "-X", "utf8"]


def check(value, message):
    if not value:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(value):
    return (json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n").encode()


def decode(data, *, allow_array=False):
    def unique(pairs):
        result = dict(pairs)
        check(len(result) == len(pairs), "Duplicate JSON field")
        return result

    obj = json.loads(data.decode("utf-8-sig"), object_pairs_hook=unique)
    check(isinstance(obj, dict) or (allow_array and isinstance(obj, list)), "Expected a JSON object")
    encode(obj)  # Reject non-finite numbers.
    return obj


def local(path):
    raw = str(path)
    check(not raw.startswith(("//", "\\\\")) and not any(x in raw for x in "\r\n\x00"),
          "Choose a local path")
    path = Path(os.path.abspath(raw))
    for part in (*reversed(path.parents), path):
        if part.exists() or part.is_symlink():
            info = part.lstat()
            check(not stat.S_ISLNK(info.st_mode) and not getattr(info, "st_file_attributes", 0) &
                  stat.FILE_ATTRIBUTE_REPARSE_POINT, "Links and junctions are not allowed: " + str(part))
    return path


def read(path, limit=262144):
    file = local(path)
    check(file.is_file() and 0 < file.stat().st_size <= limit, "Invalid file or size: " + file.name)
    return file.read_bytes()


def execute(args, *, data=None, directory=ROOT, registry=None, timeout=330):
    env = {k: os.environ[k] for k in ("PATH", "SystemRoot", "TEMP", "TMP", "TMPDIR", "HOME",
                                      "USERPROFILE", "LOCALAPPDATA", "APPDATA", "LANG", "LC_ALL") if k in os.environ}
    env.update(PIP_CONFIG_FILE=os.devnull, HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1")
    if registry:
        env["AETHER_PACKAGES"] = str(registry)
    proc = subprocess.run(args, shell=False, cwd=directory, env=env, input=data or b"",
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout)
    if proc.returncode:
        detail = (proc.stderr or proc.stdout)[-2400:].decode("utf8", errors="replace")
        raise RuntimeError(detail.strip() or "Local subprocess failed")
    return proc.stdout


def node(*args, data=None, registry=None, timeout=330):
    bundled = ROOT / "runtime/node/node.exe"
    exe = str(bundled) if bundled.is_file() else shutil.which("node")
    check(exe and Path(exe).is_absolute(), "Use the kit's Node or put Node 22+ on PATH")
    return decode(execute([exe, *args], data=encode(data) if data else None, registry=registry, timeout=timeout), allow_array=True)


# Fixed program only. Package data travels over stdin and is never treated as JS.
NORMALIZE = """
require('./src/model.js');
require('./src/extensions.js');
require('./src/packages.js');
const {manifest:m,job:j,policy}=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
const key=AetherPackages.validate(m,policy);
const job=AetherPackages.job(m,j,j.parameters,j);
if(j.format!==job.format || j.model!==job.model ||
   Object.keys(j).some(k=>!Object.hasOwn(job,k)))throw Error('Unexpected sample job fields');
console.log(JSON.stringify({key,job}));
"""
SAMPLE = """
const {key,job,digest}=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
require('./bridge/packages.cjs').run(key,job,digest)
.then(x=>console.log(JSON.stringify(x))).catch(e=>{console.error(e.message);process.exitCode=1});
"""


def name(s):
    return re.sub(r"[-_.]+", "-", s).lower()


def pin(value):
    match = isinstance(value, str) and re.fullmatch(PIN, value)
    check(match, "Use an exact dependency pin, e.g. demo==1.2.0")
    return name(match[1]), match[2]


def wheel_info(path):
    """Check paths and METADATA without importing anything from the wheel."""
    file = local(path)
    check(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.+!-]{1,230}\.whl", file.name), "Invalid wheel filename")
    check(file.is_file() and 0 < file.stat().st_size <= 1024*MIB, "Expected wheel up to 1 GiB")
    with zipfile.ZipFile(file) as whl:
        check(sum(x.file_size for x in whl.infolist()) <= 4*1024*MIB, "Wheel expansion exceeds 4 GiB")
        for part in whl.infolist():
            f = part.filename
            check(f and not f.startswith("/") and ":" not in f and "\\" not in f and
                  ".." not in f.split("/") and not stat.S_ISLNK(part.external_attr >> 16), "Unsafe wheel member")
        meta = [x for x in whl.infolist() if re.fullmatch(r"[^/]+\.dist-info/METADATA", x.filename)]
        check(len(meta) == 1 and meta[0].file_size < MIB, "Expected one wheel METADATA")
        fields = BytesParser().parsebytes(whl.read(meta[0]), headersonly=True)
        check(all(len(fields.get_all(k, [])) == 1 for k in ("Name", "Version")), "Missing wheel name or version")
        req = str(fields["Name"]) + "==" + str(fields["Version"])
        dist, ver = pin(req)
        parts = file.name.split("-")
        check(len(parts) in (5, 6) and name(parts[0]) == dist and parts[1] == ver, "Wheel metadata mismatch")
        check(dist not in ("pip", "setuptools", "wheel"), "Use a runtime-only wheel set without installer tools")
    digest = hashlib.sha256()
    with file.open("rb") as stream:
        for block in iter(lambda: stream.read(MIB), b""):
            digest.update(block)
    return {"file": file.name, "requirement": req, "sha256": digest.hexdigest()}


def wheel_lock(folder):
    files = sorted(local(folder / "wheels").glob("*.whl"))
    check(0 < len(files) <= 128, "Place 1–128 local wheels in wheels/")
    rows = [wheel_info(x) for x in files]
    check(len({pin(x["requirement"])[0] for x in rows}) == len(rows), "Choose one wheel per dependency")
    return {"format": "aether.wheel-lock.v1", "wheels": rows}


def inspect_package(folder, policy=None):
    folder = local(folder)
    # Resolve the operator's policy once, before reading any third-party source.
    limits = (node("bridge/packages.cjs", "policy", str(local(policy))) if policy else
              node("-e", "console.log(JSON.stringify(require('./bridge/packages.cjs').policy()))"))
    raw = read(folder / "aether.json")
    code = read(folder / "adapter.py", limits["adapterKiB"]*1024)
    manifest = decode(raw)
    check(manifest.get("kind") in ("python", "ase"), "Use the app directly for declarative extensions")
    digest = sha(code)
    check(manifest.get("adapter", {}).get("sha256") == digest, "Set adapter.sha256 to the reviewed SHA-256 " + digest)
    check("\x00" not in code.decode("utf-8-sig"), "Invalid source")
    sample = decode(read(folder / "sample.json", limits["inputMiB"]*MIB+65536))
    check(set(sample) <= {"job", "expect", "atol"} and isinstance(sample.get("job"), dict) and
          isinstance(sample.get("expect"), dict) and sample["expect"], "Sample requires {job,expect,atol?}")
    atol = sample.get("atol", 1e-8)
    check(type(atol) in (int, float) and 0 <= atol <= 1e-3, "Absolute tolerance must be within 0–0.001")
    check(all(type(v) in (str, bool, int, float) for v in sample["expect"].values()), "Use scalar expected values")
    normalized = node("-e", NORMALIZE, data={"manifest": manifest, "job": sample["job"], "policy": limits})
    check(len(normalized["job"]["atoms"]) <= limits["maxAtoms"], "Too many sample atoms")
    pins = [pin(x) for x in manifest.get("requirements", [])]
    check(len(dict(pins)) == len(pins), "Duplicate dependency")
    lockfile = folder / "wheels.lock.json"
    lock = None
    rows = []
    if pins:
        lock = read(lockfile)
        actual = wheel_lock(folder)
        check(decode(lock) == actual, "Wheel files, pins or SHA-256 differ from wheels.lock.json")
        rows = actual["wheels"]
        check(set(pins) <= {pin(x["requirement"]) for x in rows}, "Direct dependency missing from lock")
    else:
        check(not lockfile.exists(), "Unexpected lock for a dependency-free manifest")
    info = dict(format="aether.package-check.v1", key=normalized["key"], kind=manifest["kind"],
                manifestSHA256=sha(raw), adapterSHA256=digest, lockSHA256=sha(lock) if lock else None,
                policy=limits, wheels=rows, job=normalized["job"], expect=sample["expect"], atol=atol)
    return info, raw, code, lock


def build_env(target, source, rows):
    # A new path for every attempt. No --upgrade, shared Python packages or editable installs.
    venv.EnvBuilder(symlinks=False, with_pip=False).create(target / "venv")
    python = target / "venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if rows:
        with tempfile.TemporaryDirectory(prefix="wheels-", dir=target) as tmp:
            requirements = []
            for item in rows:
                wheel = Path(tmp) / item["file"]
                shutil.copyfile(local(source / "wheels" / wheel.name), wheel)
                check(wheel_info(wheel) == item, "Wheel changed during preparation")
                requirements.append(wheel.as_uri() + " --hash=sha256:" + item["sha256"])
            req = Path(tmp) / "requirements.txt"
            req.write_bytes(("\n".join(requirements) + "\n").encode())
            execute([python, *CODE, "-m", "ensurepip"], directory=tmp)
            pip = [python, *CODE, "-m", "pip", "--isolated", "--disable-pip-version-check", "--no-cache-dir"]
            execute([*pip, "install", "--no-index", "--no-deps", "--only-binary=:all:", "--require-hashes",
                     "--no-compile", "-r", req], directory=tmp)
            execute([*pip, "check"], directory=tmp)
    return python


def prepare(folder, *, trust_code, trust_lock=None, root=None, registry=None, confirm=False, policy=None,
            reviewed=None, provenance=None):
    """Run only an explicitly trusted snapshot. Publish the entry after its sample passes."""
    folder = local(folder)
    info, manifest, code, lock = inspect_package(folder, policy)
    if reviewed is not None:
        check(reviewed == info, "Reviewed package, sample, dependencies or policy changed")
    check(info["adapterSHA256"] == trust_code, "Review adapter.py and supply --trust-code SHA256")
    check(info["lockSHA256"] == trust_lock, "Review all wheels and supply --trust-lock SHA256")
    if registry is not None:
        check(confirm is True, "Registration requires --confirm")
        registry = local(registry)
        check(registry.parent.is_dir(), "Create the local registry's parent first")
        entries = node("bridge/packages.cjs", "list", registry=registry) if registry.exists() else []
        check(not any(x["key"] == info["key"] for x in entries),
              "Already registered")
    else:
        check(not confirm, "Choose install to register a tested package")
    base = local(root or Path.home()/".aether"/"package-envs")
    base.mkdir(mode=0o700, parents=True, exist_ok=True)
    target = Path(tempfile.mkdtemp(prefix=info["key"].split("@")[0]+"-", dir=base))
    try:
        python = build_env(target, folder, info["wheels"])
        adapter = target / "adapter.py"
        adapter.write_bytes(code)
        (target / "aether.json").write_bytes(manifest)
        if lock:
            (target / "wheels.lock.json").write_bytes(lock)
        # The same timeout, isolated worker, job checks and result validation as a live Aether session.
        entry = dict(kind=info["kind"], python=str(python), adapter=str(adapter), sha256=trust_code, policy=info['policy'])
        probe = target / "test-only.json"
        probe.write_bytes(encode({info["key"]: entry}))
        try:
            result = node("-e", SAMPLE, data=dict(key=info["key"], digest=trust_code, job=info["job"]), registry=probe,
                          timeout=info["policy"]["maxSeconds"] + 30)
        finally:
            probe.unlink(missing_ok=True)
        values = result["values"] if info["kind"] == "python" else result
        for field, wanted in info["expect"].items():
            got = values.get(field)
            ok = (type(got) in (int, float) and abs(got-wanted) <= info["atol"]
                  if type(wanted) in (int, float) else type(got) is type(wanted) and got == wanted)
            check(ok, "Sample mismatch for " + field)
        check(read(adapter, info["policy"]["adapterKiB"]*1024) == code and read(target / "aether.json") == manifest, "Snapshot changed during test")
        if provenance is not None:
            info["origin"] = provenance
            (target / "origin.json").write_bytes(encode(provenance))
            (target / "sample.json").write_bytes(encode(dict(job=info["job"], expect=info["expect"], atol=info["atol"])))
        info.update(tested=True, environment=str(target), result=result)
        (target / "verification.json").write_bytes(encode(info))
        policy_file = target / "policy.json"
        policy_file.write_bytes(encode(info["policy"]))
        if registry is not None:
            node("bridge/packages.cjs", "trust", info["key"], "--kind", info["kind"], "--python", str(python),
                 "--adapter", str(adapter), "--sha256", trust_code, "--policy", str(policy_file),
                 "--manifestSHA256", info["manifestSHA256"], "--confirm", registry=registry)
        info["registered"] = registry is not None
        return info
    except Exception as error:
        raise RuntimeError(f"Approval failed. Inspect the unregistered attempt at {target}. {error}") from error


def scaffold(folder, *, identifier, title, packager, kind="python"):
    """Start from an attributed instructional example, including a numerical smoke test."""
    check(kind in ("python", "ase"), "Use python or ase")
    ase = kind == "ase"
    template = ROOT / "examples/packages" / ("ase" if ase else "angle")
    jobfile = "dimer-job.json" if ase else "water-job.json"
    m = decode(read(template / "aether.json"))
    m.update(id=identifier, name=title, packagers=list(dict.fromkeys([*m["packagers"], packager])))
    job = decode(read(template / jobfile))
    if ase:
        job["task"] = "sp"
        # Shifted Lennard-Jones energy of two Ar atoms at 1.4 Å, rc=3, σ=1 Å, ε=0.01 eV.
        energy = 0.04*(1.4**-12 - 1.4**-6 - 3**-12 + 3**-6)
        expected = {"energyEV": energy}
    else:
        expected = {"angle": 104.49961303064212, "unit": "deg"}
    check(sha(read(template / "adapter.py")) == m["adapter"]["sha256"], "Damaged example source")
    key = node("-e", NORMALIZE, data={"manifest": m, "job": job})["key"]
    target = local(folder)
    target.mkdir(mode=0o700, parents=True, exist_ok=False)
    for f in ["LICENSE", ".gitattributes", "adapter.py", jobfile]:
        (target / f).write_bytes(read(template / f))
    (target / "aether.json").write_bytes(encode(m))
    (target / "sample.json").write_bytes(encode({"job": job, "expect": expected}))
    (target / "README.md").write_bytes((
        "# " + title + "\n\nAdapted from the Aether " + template.name + " teaching example by Aether "
        "example contributors. The package identifier, title and packager changed, and a numerical "
        "test was added. The original example is CC BY 4.0. Keep its LICENSE and history. "
        "Review code, test data, license scope, attribution and every dependency before sharing.\n"
    ).encode())
    return {"key": key, "folder": str(target), "kind": kind, "adapterSHA256": m["adapter"]["sha256"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    sub = parser.add_subparsers(dest="op", required=True)
    for op in ("scaffold", "lock", "inspect", "test", "install"):
        p = sub.add_parser(op, allow_abbrev=False)
        p.add_argument("folder", type=Path)
        if op == "scaffold":
            p.add_argument("--id", required=True)
            p.add_argument("--name", required=True)
            p.add_argument("--packager", required=True)
            p.add_argument("--kind", choices=["python", "ase"], default="python")
        if op in ("inspect", "test", "install"):
            p.add_argument("--policy", type=Path, help="Local operator resource policy, outside the package")
        if op in ("test", "install"):
            p.add_argument("--trust-code", required=True, metavar="SHA256")
            p.add_argument("--trust-lock", metavar="SHA256")
            p.add_argument("--root", type=Path, help="Parent folder for private environments")
        if op == "install":
            p.add_argument("--registry", type=Path, required=True)
            p.add_argument("--confirm", action="store_true", required=True)
    p = sub.add_parser("github", allow_abbrev=False, help="Review and install a GitHub package with PyPI wheels")
    p.add_argument("url")
    p.add_argument("--registry", type=Path)
    p.add_argument("--root", type=Path)
    p.add_argument("--review-only", action="store_true")
    p.add_argument("--desktop", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--manifest", help="Require this aether.json SHA-256")
    p.add_argument("--language", choices=("ja","en"), default="en")
    args = parser.parse_args()
    if args.op == "github":
        import runpy
        module = runpy.run_path(str(ROOT / "bridge/github_package.py"))
        result = module["install"](sys.modules[__name__], args)
    elif args.op == "scaffold":
        result = scaffold(args.folder, identifier=args.id, title=args.name, packager=args.packager, kind=args.kind)
    elif args.op == "lock":
        folder = local(args.folder)
        raw = encode(wheel_lock(folder))
        with (folder / "wheels.lock.json").open("xb") as stream:
            stream.write(raw)
        result = {"lockSHA256": sha(raw), "file": str(folder / "wheels.lock.json")}
    elif args.op == "inspect":
        result = inspect_package(args.folder, args.policy)[0]
    else:
        result = prepare(args.folder, policy=args.policy, trust_code=args.trust_code, trust_lock=args.trust_lock,
                         root=args.root, registry=getattr(args, "registry", None),
                         confirm=getattr(args, "confirm", False))
    sys.stdout.buffer.write(encode(result))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.buffer.write(encode({"error": str(exc)}))
        raise SystemExit(1)
