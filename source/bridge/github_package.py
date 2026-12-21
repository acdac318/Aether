"""Public GitHub package snapshots. Resolve wheel-only dependencies without running downloaded code."""
from email.parser import BytesParser
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlsplit, quote, unquote
import http.client
import json
import os
import re
import ssl
import sys
import tempfile
import zipfile

MIB = 1 << 20
DIGEST = re.compile("[0-9a-f]{64}")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(url, limit, *, missing=False, file=None):
    # No credentials, proxy environment, redirects, arbitrary hosts or dynamic filenames.
    u = urlsplit(url)
    check(u.scheme == "https" and u.netloc in ("api.github.com", "raw.githubusercontent.com",
          "pypi.org", "files.pythonhosted.org") and not u.query and not u.fragment, "Unsupported download URL")
    accept = "application/vnd.pypi.simple.v1+json" if u.netloc == "pypi.org" else "*/*"
    if u.netloc == "api.github.com":
        accept = "application/vnd.github+json"
    conn = http.client.HTTPSConnection(u.netloc, timeout=25, context=ssl.create_default_context())
    try:
        conn.request("GET", u.path, headers={"User-Agent": "Aether-Package-Installer", "Accept": accept})
        with conn.getresponse() as r:
            if missing and r.status == 404:
                return None
            if (u.netloc == "api.github.com" and r.status in (403, 429)
                    and r.getheader("X-RateLimit-Remaining") == "0"):
                raise ValueError("GitHub API rate limit reached. Retry after the quota resets or "
                                 "paste a reviewed https://github.com/OWNER/REPO/tree/40_DIGIT_COMMIT_SHA URL.")
            check(r.status == 200, f"HTTP {r.status} for {u.netloc}{u.path}")
            check(int(r.getheader("Content-Length", 0)) <= limit, "Download too large")
            if file is None:
                data = r.read(limit + 1)
                check(0 < len(data) <= limit, "Empty or oversize download")
                return data
            count = 0
            with file.open("xb") as stream:
                while data := r.read(MIB):
                    count += len(data)
                    check(count <= limit, "Wheel exceeds approved download size")
                    stream.write(data)
            check(count == limit, "Wheel download size changed")
    finally:
        conn.close()


def snapshot(url, get):
    check(len(url) <= 2048 and re.fullmatch(r"https://(?:github\.com|raw\.githubusercontent\.com)/[a-zA-Z0-9._/@+-]+", url),
          "Use a public https://github.com/owner/repo URL or a public aether.json link")
    u = urlsplit(url)
    parts = u.path.strip("/").split("/")
    check(len(parts) >= 2 and all(i and i not in (".", "..") for i in parts), "Invalid GitHub path")
    owner, repo, *tail = parts
    repo = repo.removesuffix(".git")
    check(re.fullmatch(r"[a-zA-Z0-9_-]{1,100}", owner) and re.fullmatch(r"[a-zA-Z0-9_.-]{1,100}", repo)
          and repo not in (".", ".."), "Invalid GitHub project")
    if u.netloc == "github.com":
        if not tail:
            tail = ["HEAD", "aether.json"]
        else:
            mode = tail.pop(0)
            check(mode in ("tree", "blob", "raw"), "Expected a GitHub tree or aether.json")
            if mode == "tree":
                tail.append("aether.json")
    check(len(tail) >= 2 and tail[-1] == "aether.json", "Expected an aether.json package")
    repository = f"{owner}/{repo}"
    ref = tail[0]
    if re.fullmatch("[0-9a-f]{40}", ref):
        revision = ref
    else:
        revision = json.loads(get(f"https://api.github.com/repos/{repository}/commits/{quote(ref,safe='')}", 6*MIB))["sha"]
        check(re.fullmatch("[0-9a-f]{40}", revision), "GitHub did not provide a commit SHA")
    prefix = "/".join([repository, revision, *tail[1:-1]]) + "/"
    return f"https://raw.githubusercontent.com/{prefix}"


def resolve(api, pins, get, lock=None):
    """Bounded backtracking over compatible wheel tags and Requires-Dist metadata."""
    if not pins:
        check(lock is None, "Unexpected wheels.lock.json with no requirements")
        return []
    try:
        from packaging.tags import sys_tags
        from packaging.utils import parse_wheel_filename
        from packaging.requirements import Requirement
        from packaging.specifiers import SpecifierSet
    except ImportError:
        from pip._vendor.packaging.tags import sys_tags
        from pip._vendor.packaging.utils import parse_wheel_filename
        from pip._vendor.packaging.requirements import Requirement
        from pip._vendor.packaging.specifiers import SpecifierSet
    tags = {tag: i for i, tag in enumerate(sys_tags())}
    py = ".".join(map(str, sys.version_info[:3]))
    locked = {}
    if lock is not None:
        check(lock.get("format") == "aether.wheel-lock.v1" and 0 < len(lock["wheels"]) <= 128, "Invalid wheels.lock.json")
        for row in lock["wheels"]:
            key, version = api.pin(row["requirement"])
            check(key not in locked and DIGEST.fullmatch(row["sha256"]), "Invalid wheel lock entry")
            locked[key] = row
    direct = {api.pin(pin)[0]: Requirement(pin) for pin in pins}
    check(len(direct) == len(pins), "Duplicate dependency")

    @lru_cache(maxsize=128)
    def candidates(key):
        check(key not in ("pip", "setuptools", "wheel") and re.fullmatch(r"[a-z0-9][a-z0-9-]*", key),
              "Unsupported installer or dependency name")
        listing = json.loads(get(f"https://pypi.org/simple/{key}/", 32*MIB))
        all_files = []
        for entry in listing["files"]:
            filename = entry["filename"]
            if (not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.+!-]{1,230}\.whl", filename)
                    or entry.get("yanked", False) is not False):
                continue
            if locked and (key not in locked or locked[key]["file"] != filename or
                           locked[key]["sha256"] != entry["hashes"]["sha256"]):
                continue
            try:
                dist, ver, _, compatible = parse_wheel_filename(filename)
                if dist != key or not SpecifierSet(entry.get("requires-python") or "").contains(py, prereleases=True):
                    continue
            except ValueError:
                continue
            rank = min((tags[tag] for tag in compatible if tag in tags), default=None)
            if rank is not None:
                all_files.append((ver, -rank, filename, entry))
        return sorted(all_files, key=lambda row: row[:3], reverse=True)

    @lru_cache(maxsize=256)
    def describe(key, index):
        version, _, filename, entry = candidates(key)[index]
        url = entry["url"]
        u = urlsplit(url)
        check(u.scheme == "https" and u.netloc == "files.pythonhosted.org" and
              u.path.startswith("/packages/") and unquote(u.path.split("/")[-1]) == filename and
              not u.query and not u.fragment, "Unexpected wheel source")
        size = entry.get("size")
        check(type(size) is int and 0 < size <= 1024*MIB, "Missing or excessive wheel size")
        meta = entry.get("core-metadata") or entry.get("dist-info-metadata")
        check(isinstance(meta, dict) and DIGEST.fullmatch(meta.get("sha256", "")) and
              DIGEST.fullmatch(entry["hashes"].get("sha256", "")), "Missing PyPI wheel or metadata digest for " + filename)
        raw = get(url+".metadata", MIB)
        check(api.sha(raw) == meta["sha256"], "PyPI metadata SHA-256 mismatch")
        fields = BytesParser().parsebytes(raw, headersonly=True)
        check(api.name(fields["Name"]) == key and str(fields["Version"]) == filename.split("-")[1],
              "PyPI metadata identity mismatch")
        dependencies = []
        for spec in fields.get_all("Requires-Dist", []):
            dep = Requirement(str(spec))
            check(not dep.url, "Direct-URL dependencies are not permitted")
            dependencies.append(dep)
        license_id = str(fields.get("License-Expression") or fields.get("License") or "Check separately").splitlines()[0][:180]
        return dict(file=filename, requirement=str(fields["Name"])+"=="+str(fields["Version"]),
                    url=url, sha256=entry["hashes"]["sha256"], metadataSHA256=meta["sha256"],
                    size=size, license=license_id), dependencies

    attempts = 0
    failures = []
    def solve(chosen):
        nonlocal attempts
        needs = {}
        queue = list(direct.values())
        expanded = set()
        while queue:
            req = queue.pop()
            key = api.name(req.name)
            needs.setdefault(key, []).append(req)
            check(len(needs) <= 128, "Over 128 dependencies")
            if key in chosen:
                version = candidates(key)[chosen[key]][0]
                if not req.specifier.contains(version):
                    return None
                for extra in {"", *req.extras}:
                    if (key, extra) in expanded:
                        continue
                    expanded.add((key, extra))
                    for child in describe(key, chosen[key])[1]:
                        if not child.marker or child.marker.evaluate({"extra": extra}):
                            queue.append(child)
        key = next((key for key in needs if key not in chosen), None)
        if key is None:
            return [describe(key, index)[0] for key, index in chosen.items()]
        for i, (version, *_) in enumerate(candidates(key)):
            if all(r.specifier.contains(version) for r in needs[key]):
                attempts += 1
                check(attempts <= 256, "Dependency conflicts. Pin a compatible set in requirements.")
                answer = solve({**chosen, key:i})
                if answer is not None:
                    return answer
        failures.append(key)
        return None

    selected = solve({})
    check(selected is not None, "No compatible wheels for " + ", ".join(sorted(set(failures))[:10]) + " under Python " + py)
    check(sum(row["size"] for row in selected) <= 4*1024*MIB, "Wheel download exceeds 4 GiB")
    if locked:
        check(set(locked) == {api.pin(x["requirement"])[0] for x in selected}, "Inconsistent dependency lock")
    return selected


def clean(value):
    # Never let reviewed source or terminal escape sequences paint an approval prompt.
    return "".join(c if c in "\n\t" or c.isprintable() else ascii(c)[1:-1] for c in str(value))


def ask(text, args):
    if not args.desktop:
        check(sys.stdin.isatty(), "Review from an interactive local terminal")
        print(text, file=sys.stderr, flush=True)
        print("Install these exact files, run the sample and allow Research to execute this version? Type INSTALL:", file=sys.stderr)
        return sys.stdin.readline().strip() == "INSTALL"
    import tkinter as tk
    from tkinter import ttk
    from tkinter.scrolledtext import ScrolledText
    ja = args.language == "ja"
    window = tk.Tk()
    window.title("Aether · GitHub   /   " + ("実行の承認" if ja else "Local execution approval"))
    window.geometry("820x650")
    window.minsize(530, 380)
    ok = False
    def approve():
        nonlocal ok
        ok = True
        window.destroy()
    buttons = ttk.Frame(window, padding=12)
    buttons.pack(side="bottom", fill="x")
    ttk.Button(buttons, text="キャンセル" if ja else "Cancel", command=window.destroy).pack(side="left")
    ttk.Button(buttons, text="インストールして実行を許可" if ja else "Install and approve execution", command=approve).pack(side="right")
    warning = ("作者・コード・依存関係を確認してください。仮想環境でもファイルやネットワークにアクセスできます。試験に合格すると Research と接続済みの AI から実行できます。"
               if ja else "Review the author, code and dependencies. A virtual environment still permits file and network access. Passing the sample enables execution by Research and its paired AI.")
    ttk.Label(window, text=warning, wraplength=500, padding=12).pack(side="top", fill="x")
    box = ScrolledText(window, wrap="none", padx=10, pady=10)
    box.insert("1.0", text)
    box.configure(state="disabled", wrap="char")
    box.pack(fill="both", expand=True, padx=12)
    window.bind("<Escape>", lambda event:window.destroy())
    window.mainloop()
    return ok


def install(api, args, *, get=fetch, confirm=ask):
    registry = api.local(args.registry or os.environ.get("AETHER_PACKAGES") or Path.home()/".aether/approved-packages.json")
    prefix = snapshot(args.url, get)
    with tempfile.TemporaryDirectory(prefix="aether-source-") as temp:
        folder = api.local(temp)
        raw = get(prefix+"aether.json", 256*1024)
        manifest = api.decode(raw)
        if args.manifest is not None:
            check(args.manifest == api.sha(raw), "GitHub manifest changed. Review it again.")
        check(manifest.get("kind") in ("python","ase"), "Expected a Python or ASE Aether package")
        code = get(prefix+"adapter.py", 256*1024)
        check(api.sha(code) == manifest["adapter"]["sha256"], "Adapter SHA-256 mismatch")
        source = code.decode("utf-8-sig")
        check("\0" not in source, "Invalid source")
        sample_raw = get(prefix+"sample.json", 8*MIB+65536)
        sample = api.decode(sample_raw)
        limits = api.node("-e","console.log(JSON.stringify(require('./bridge/packages.cjs').policy()))")
        key = api.node("-e",api.NORMALIZE,data={"manifest":manifest,"job":sample["job"],"policy":limits})["key"]
        if registry.exists():
            check(not any(entry["key"]==key for entry in api.node("bridge/packages.cjs","list",registry=registry)),
                  "Already registered. Use a new version for an update.")
        for file, data in (("aether.json",raw),("adapter.py",code),("sample.json",sample_raw)):
            (folder/file).write_bytes(data)
        lock = get(prefix+"wheels.lock.json", 256*1024, missing=True)
        requirements = manifest.get("requirements", [])
        wheels = resolve(api, requirements, get, api.decode(lock) if lock is not None else None)
        origin = dict(source=prefix+"aether.json", manifestSHA256=api.sha(raw), adapterSHA256=api.sha(code),
                      sampleSHA256=api.sha(sample_raw), wheels=wheels, publisherLockSHA256=api.sha(lock) if lock else None)
        details = dict(key=key, python=sys.version.split()[0], origin=origin, policy=limits, manifest=manifest,
                       downloadBytes=sum(w["size"] for w in wheels), registered=False)
        if args.review_only:
            return details
        text = clean(key+"\n"+prefix+"\n"+sys.executable+"\n"+
                     str(details["downloadBytes"])+" B from PyPI\n"+api.encode(details).decode()+
                     "\n── sample.json ──\n"+sample_raw.decode("utf-8-sig")+"\n── adapter.py ──\n"+source)
        check(confirm(text,args), "Installation cancelled")
        if wheels:
            dest = folder/"wheels"
            dest.mkdir()
            for wheel in wheels:
                target = dest/wheel["file"]
                get(wheel["url"],wheel["size"],file=target)
                check(api.wheel_info(target) == {k:wheel[k] for k in ("file","requirement","sha256")},
                      "Wheel SHA-256 or metadata mismatch")
                with zipfile.ZipFile(target) as archive:
                    path = next(f for f in archive.namelist() if re.fullmatch(r"[^/]+\.dist-info/METADATA",f))
                    check(api.sha(archive.read(path)) == wheel["metadataSHA256"],"Installed metadata differs from the review")
            generated = api.wheel_lock(folder)
            check(not lock or generated==api.decode(lock),"Publisher lock differs from resolved wheels")
            (folder/"wheels.lock.json").write_bytes(lock or api.encode(generated))
        inspected, snapshot_raw, adapter, reviewed_lock = api.inspect_package(folder)
        check(snapshot_raw == raw and adapter == code and api.read(folder/"sample.json",8*MIB+65536) == sample_raw and
              inspected["policy"] == limits, "Package changed during review")
        registry.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
        result = api.prepare(folder,trust_code=api.sha(code),trust_lock=api.sha(reviewed_lock) if reviewed_lock else None,
                             root=args.root,registry=registry,confirm=True,reviewed=inspected,provenance=origin)
        return dict(key=key, sha256=api.sha(code), manifestSHA256=api.sha(raw), tested=result["tested"],
                    registered=result["registered"], dependencies=[x["requirement"] for x in wheels])
