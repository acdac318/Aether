"""Build a private CycloneDX inventory and apply Aether's fail-closed publication policy.

Never import or execute code from an artifact. All decisions are local and tied
to archive bytes. The tool checks evidence, not ownership or legal validity.
"""
from __future__ import annotations

import argparse
import base64
from collections import Counter, defaultdict
from contextlib import contextmanager
from email.parser import BytesHeaderParser
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import sys
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
FILES = ("sbom.cdx.json", "inventory.sha256", "report.json", "report.md")
MIB = 1 << 20
MAX_MEMBER = 640 * MIB
MAX_TOTAL = 12 * 1024 * MIB
MAX_COUNT = 180000
ZIP = (".zip", ".whl", ".conda", ".docx", ".xlsx", ".pptx", ".jar")
TAR = (".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tar.xz", ".tar.zst")
NATIVE = re.compile(r"\.(?:exe|dll|pyd|dylib|so(?:\.\d+)*|a|node|wasm)$", re.I)
PROPRIETARY = re.compile(r"^(?:orca(?:[_\-.0-9].*)?|g(?:03|09|16)|gaussian\d*|gview|gaussview|molpro|qchem|vasp(?:_\w*)?|chemdraw)(?:\.exe|\.bin|\.app)?$", re.I)
DATA = (".json", ".jsonl", ".ndjson", ".out", ".log", ".csv", ".tsv", ".txt", ".xyz",
        ".aether", ".cube", ".hess", ".engrad", ".gbw", ".molden", ".dat", ".yml", ".yaml", ".xml")
ORCA = re.compile(rb"""(?ix)
    ORCA\s+TERMINATED\s+(?:NORMALLY|ABNORMALLY) | FINAL\s+SINGLE\s+POINT\s+ENERGY |
    \bO\s+R\s+C\s+A\b | \b(?:generated|calculated|computed)\s+(?:by|with|using)\s+ORCA\b |
    (?:^|[\n\r,;{])\s*["']?(?:engine|program|generator|creator|origin|source|software|backend|provider|producer|generatedBy|code)["']?\s*[:=]\s*["']?\s*ORCA(?:\b|\d) |
    \b(?:orca-output|orca-result|orca-private)\b
""")
NOTICE = re.compile(r"(?:^|/)(?:licen[cs]es?|copying|notice|third[-_ ]party|copyright)(?:[._/-]|$)", re.I)
ALLOWED = set(("MIT MIT-0 ISC BSD-2-Clause BSD-3-Clause BSD-0-Clause Apache-2.0 PSF-2.0 Python-2.0 "
               "0BSD Zlib BSL-1.0 Unlicense CC-BY-4.0 CC0-1.0 OFL-1.1 bzip2-1.0.6").split())
FIX = {
    "unreviewed": "Obtain a rights and provenance review for these exact bytes or exclude the artifact.",
    "unknown-license": "Resolve the missing or ambiguous license from the upstream distribution and regenerate the package.",
    "restricted": "Remove proprietary payloads. Keep external integrations as user-installed adapters.",
    "orca-private": "Exclude ORCA-generated private records and outputs, including derived tables. Regenerate data with an approved independent source.",
    "source-review": "Document applicable source, relinking and notice obligations before including this dependency.",
    "psi4-source": "Omit the bundled Psi4 distribution until matching source, build materials and license delivery have been reviewed.",
    "declaration": "Supply the declared license file or third-party notices in the same distribution.",
    "noncommercial": "Replace noncommercial content or obtain a separately documented commercial grant.",
    "integrity": "Rebuild from reviewed inputs. Reconcile checksums, lock entries and actual package metadata.",
    "opaque": "Remove or inspect this unsupported, unreadable, duplicate, unsafe or oversized payload.",
    "native": "Map all native components to source and license evidence, including vendored libraries.",
    "empty": "Stage at least one reviewed artifact before publication.",
}


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def canonical(value):
    value = str(value or "").strip()
    aliases = {"MIT License": "MIT", "Apache License 2.0": "Apache-2.0", "The MIT License": "MIT",
               "Python Software Foundation License": "PSF-2.0"}
    return aliases.get(value, value[:190].splitlines()[0] if value else "NOASSERTION")


def clean_member(path):
    name = path.replace("\\", "/")
    while name.startswith("./"):
        name = name[2:]
    if (not name or name.startswith("/") or ":" in name or "!/" in name or
            any(part in ("", ".", "..") for part in name.split("/")) or
            any(ord(ch) < 32 or 0xd800 <= ord(ch) <= 0xdfff for ch in name)):
        raise ValueError("invalid member path")
    return name


@contextmanager
def tar_reader(name, src):
    # Windows bsdtar's @- converts the archive to a POSIX tar on stdout.
    # Never extract members onto disk. No executables are taken from the release.
    if not name.endswith(".tar.zst") or sys.version_info >= (3, 14):
        with tarfile.open(fileobj=src, mode="r|*", bufsize=MIB) as tf:
            yield tf
        return
    if os.name == "nt":
        cmd = [str(Path(os.environ["SystemRoot"]) / "System32/tar.exe"), "-cf", "-", "@-"]
    else:
        cmd = ["/usr/bin/zstd", "-dc"]
    with tempfile.TemporaryFile(dir=ROOT) as data:
        data.write(src.read())
        data.seek(0)
        with subprocess.Popen(cmd, stdin=data, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)) as task:
            try:
                with tarfile.open(fileobj=task.stdout, mode="r|", bufsize=MIB) as tf:
                    yield tf
                while task.stdout.read(MIB):
                    pass
                if task.wait(timeout=15):
                    raise ValueError("zstd reader failed")
            finally:
                if task.poll() is None:
                    task.kill()


class Audit:
    def __init__(self, reviews=None):
        self.reviews = reviews or {}
        self.hashes = {}
        self.notices = set()
        self.components = []
        self.links = defaultdict(set)
        self.flags = defaultdict(list)
        self.total = 0
        self.tree = {}
        self.metadata = []
        self.conda = {}
        self.locks = {}
        self.headers = {}
        self.packages = set()

    def flag(self, code, path, detail=""):
        self.flags[code].append({"path": path, "detail": detail[:230]})

    def item(self, path, name, version="", license_id="", kind="library", evidence="", depends=()):
        license_id = canonical(license_id)
        cid = "urn:sha256:" + sha((path + "\n" + name + "\n" + str(version)).encode())
        props = [{"name": "aether:path", "value": path},
                 {"name": "aether:declared-license", "value": license_id}]
        obj = {"name": str(name), "type": kind, "bom-ref": cid, "properties": props}
        if version:
            obj["version"] = str(version)
        if evidence:
            props.append({"name": "aether:evidence", "value": str(evidence)})
        if path in self.hashes:
            if evidence and kind == "library" and not path.endswith((".conda", ".whl")):
                props.append({"name": "aether:evidence-sha256", "value": self.hashes[path]})
            else:
                obj["hashes"] = [{"alg": "SHA-256", "content": self.hashes[path]}]
        if license_id != "NOASSERTION":
            obj["licenses"] = [{"license": {"name": license_id}}]
        for requirement in depends:
            props.append({"name": "aether:declared-requirement", "value": str(requirement)[:350]})
        self.components.append(obj)
        self.links[cid]
        parent = path
        while "!/" in parent:
            parent = parent.rsplit("!/", 1)[0]
            if parent in self.tree:
                self.links[self.tree[parent]].add(cid)
                break
        self.tree.setdefault(path, cid)
        return cid

    def license(self, path, expr):
        expr = canonical(expr)
        if re.search(r"proprietary|all rights reserved|licenseref-(?:microsoft|intel)|commercial.only", expr, re.I):
            self.flag("restricted", path, expr)
        elif re.search(r"\b(?:A?GPL|LGPL|MPL|EPL)", expr, re.I):
            self.flag("source-review", path, expr)
        elif expr in {"CC-BY-NC-4.0", "CC-BY-NC-SA-4.0"}:
            self.flag("noncommercial", path, expr)
        elif any(token not in ALLOWED for token in re.split(r" (?:AND|OR) ", expr)):
            self.flag("unknown-license", path, expr)
        return expr

    def register(self, path, digest, size):
        if path in self.hashes:
            raise ValueError("duplicate path")
        self.total += size
        if self.total > MAX_TOTAL or len(self.hashes) >= MAX_COUNT:
            raise ValueError("inventory safety limit")
        self.hashes[path] = digest
        if NOTICE.search(path) and size:
            self.notices.add(path)

    def member(self, parent, path, src, size):
        if size > MAX_MEMBER or size + self.total > MAX_TOTAL or size < 0:
            raise ValueError("archive member exceeds safety limit")
        b = src.read(size + 1)
        if len(b) != size:
            raise ValueError("truncated member")
        ref = parent + "!/" + path
        self.register(ref, sha(b), size)
        self.inspect(ref, b)

    def archive(self, path, stream, zipped):
        if path.count("!/") > 7:
            raise ValueError("nesting limit")
        seen = set()
        scope = zipfile.ZipFile(stream) if zipped else tar_reader(path, stream)
        with scope as archive:
            for info in archive.infolist() if zipped else archive:
                if info.is_dir() if zipped else info.isdir():
                    continue
                item = clean_member(info.filename if zipped else info.name)
                if item in seen:
                    raise ValueError("duplicate member")
                seen.add(item)
                if zipped and stat.S_ISLNK(info.external_attr >> 16) or not zipped and not info.isfile():
                    self.flag("opaque", path + "!/" + item, "link or special entry")
                    continue
                with (archive.open(info) if zipped else archive.extractfile(info)) as src:
                    self.member(path, item, src, info.file_size if zipped else info.size)
        if path.lower().endswith(".conda") and path not in self.conda:
            self.flag("opaque", path, "missing conda info/index.json")

    def inspect(self, path, b):
        lower = path.lower()
        leaf = lower.split("/")[-1]
        if PROPRIETARY.fullmatch(leaf) and (not PurePosixPath(leaf).suffix or leaf.endswith((".exe", ".bin", ".app", ".so", ".dll", ".zip", ".tar.gz", ".msi"))):
            self.flag("restricted", path, "proprietary software name")
        if lower.endswith(DATA + (".ipynb",)):
            data = b.lower()
            if (leaf.endswith((".gbw", ".engrad", ".hess")) or
                    (b"orca" in data or b"final single point energy" in data or b"o r c a" in data) and
                    (ORCA.search(b) or lower.endswith((".tsv", ".csv")) and
                     re.search(rb'(?im)(?:^|[\t,;])\s*"?orca(?:\s+\d[\d.]*)?"?\s*(?:$|[\t,;])', data))):
                self.flag("orca-private", path, "ORCA marker or output format")
        if lower.endswith(".whl") and not b:
            # The Windows installer ships one empty SciPy marker beside the installed package.
            self.item(path, leaf, kind="file", evidence="zero-byte marker, no wheel content")
            return
        if lower.endswith(ZIP + TAR) or b[:4] in (b"PK\x03\x04", b"PK\x05\x06"):
            zipped = not lower.endswith(TAR)
            if "!/" in path:
                self.item(path, path.split("/")[-1], kind="file")
            if lower.endswith(".conda"):
                self.packages.add(path)
            try:
                self.archive(path, io.BytesIO(b), zipped)
            except (OSError, RuntimeError, EOFError, ValueError, tarfile.TarError, zipfile.BadZipFile, subprocess.SubprocessError) as exc:
                self.flag("opaque", path, type(exc).__name__)
            return
        if NATIVE.search(leaf) or b[:4] in (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe") or b[:2] == b"MZ":
            if "!/" in path:
                self.item(path, path.split("/")[-1], kind="file")
            if not self.tree_review(path).get("nativeInventory"):
                self.flag("native", path, "native payload needs a reviewed component mapping")
            # Aether's .NET launcher stores one length-prefixed HTML resource.
            offset = b.find(b"<!doctype html>") if leaf.startswith("aether") and leaf.endswith(".exe") else -1
            if offset >= 4:
                size = int.from_bytes(b[offset-4:offset], "little")
                html = b[offset:offset+size]
                if len(html) == size and html.rstrip().endswith(b"</html>"):
                    self.member(path, "Aether.html", io.BytesIO(html), size)
                else:
                    self.flag("opaque", path, "launcher resource does not match its size")
            return
        if leaf == "metadata" and ".dist-info/" in lower or leaf == "pkg-info":
            self.metadata.append((path, BytesHeaderParser().parsebytes(b)))
        elif leaf in ("index.json", "psi4-win64.lock.json", "aether.json", "sources.json", "dependencies.json", "package.json"):
            self.read_metadata(path, b)
        elif lower.endswith((".html", ".htm")):
            for i, font in enumerate(re.findall(rb"data:font/woff2;base64,([A-Za-z0-9+/=]+)", b)):
                data = base64.b64decode(font, validate=True)
                ref = f"{path}!/font-{i}.woff2"
                self.register(ref, sha(data), len(data))
                self.font(ref, data, b)
        elif lower.endswith((".woff", ".woff2", ".ttf", ".otf")):
            self.font(path, b, b"")
        elif leaf == "prop_nmr_rhf.py":
            self.item(path, "pyscf-properties", "0.1.0", "Apache-2.0", evidence="modified RHF NMR source")
            self.headers[path] = "properties-license.md"
        elif leaf.endswith(".ipynb"):
            obj = json.loads(b)
            for i, cell in enumerate(obj.get("cells", [])):
                code = "".join(cell.get("source", []))
                if "b64decode" in code:
                    enc = "".join(re.findall(r"""(?m)^\s*b['"]([A-Za-z0-9+/=]+)['"]\s*$""", code))
                    if not enc.startswith("UEs"):
                        self.flag("opaque", path, "unrecognized embedded notebook payload")
                        continue
                    data = base64.b64decode(enc, validate=True)
                    self.member(path, f"cell-{i}.whl", io.BytesIO(data), len(data))

    def tree_review(self, path):
        root = path.split("!/", 1)[0]
        review = self.reviews.get(root, {})
        return review if review.get("sha256") == self.hashes.get(root) else {}

    def font(self, path, payload, html):
        digest = sha(payload)
        known = digest == "70ed13275972448c0ae41790dd989c8dda3d04b704bac9608d77de2f60b11117"
        self.item(path, "Google Sans Latin" if known else path.split("/")[-1], kind="file", license_id="OFL-1.1" if known else "")
        if not known:
            self.flag("unknown-license", path, "unrecognized font")
        elif b"SIL OPEN FONT LICENSE" not in html.upper():
            self.headers[path] = "google-sans-OFL.txt"

    def read_metadata(self, path, b):
        try:
            record = json.loads(b)
        except (UnicodeError, ValueError):
            self.flag("opaque", path, "invalid package metadata")
            return
        low = path.lower()
        if low.endswith("psi4-win64.lock.json"):
            for pkg in record["packages"]:
                self.locks[(path.split("!/", 1)[0], pkg["file"])] = pkg
        elif ".conda!/" in low and low.endswith("!/info/index.json"):
            scope = path.rsplit("!/", 2)[0]
            if scope.endswith(".conda"):
                self.conda[scope] = (path, record)
        elif low.endswith(("aether.json", "package.json")) and isinstance(record, dict):
            if record.get("format") == "aether.package.v1" or low.endswith("package.json") and record.get("name"):
                name = record.get("name") or record.get("id")
                expr = self.license(path, record.get("license"))
                self.item(path, name, record.get("version"), expr, evidence="manifest")
                self.headers[path] = "LICENSE"
        elif low.endswith(("/runtime/sources.json", "/runtime/dependencies.json")):
            for obj in record.values() if isinstance(record, dict) else record:
                if not isinstance(obj, dict):
                    continue
                filename = obj.get("filename", obj.get("file", ""))
                match = re.match(r"(cpython|python|node)-v?(\d+\.\d+\.\d+)", filename)
                if not match:
                    continue
                name = "Node.js" if match[1] == "node" else "CPython"
                self.item(path, name, match[2], "MIT" if name == "Node.js" else "Python-2.0",
                          evidence="Runtime provenance manifest. Inspect bundled library notices separately.")
                self.headers[path + "/" + name] = "node/LICENSE" if name == "Node.js" else "LICENSE.txt"

    def finish(self):
        for path, meta in self.metadata:
            if not meta["Name"] or not meta["Version"]:
                self.flag("opaque", path, "missing Python package identity")
                continue
            declared = meta["License-Expression"] or meta["License"]
            if not declared:
                classifiers = [s.split(" :: ")[-1] for s in meta.get_all("Classifier", []) if s.startswith("License :: ")]
                declared = classifiers[0] if len(classifiers) == 1 else None
            expr = self.license(path, declared)
            if meta["Name"].lower() == "psi4":
                self.flag("psi4-source", path)
            self.item(path, meta["Name"], meta["Version"], expr, evidence="Python distribution metadata",
                      depends=meta.get_all("Requires-Dist", []))
            prefix = path.rsplit("/", 1)[0] + "/"
            files = meta.get_all("License-File", [])
            if files:
                for entry in files:
                    candidates = [prefix + entry, prefix + "licenses/" + entry]
                    if path.endswith("PKG-INFO") and ".tar.gz!/" in path:
                        archive, member = path.rsplit("!/", 1)
                        candidates.append(archive + "!/" + member.split("/")[0] + "/" + entry)
                    if not any(self.hashes.get(name) not in (None, sha(b"")) for name in candidates):
                        self.flag("declaration", path, "missing License-File " + entry)
            elif not any(s.startswith(prefix) for s in self.notices):
                self.flag("declaration", path, "no Python distribution notice found")
        for scope, (path, obj) in sorted(self.conda.items()):
            name = obj["name"]
            expr = self.license(path, obj.get("license"))
            if name.lower() == "psi4":
                self.flag("psi4-source", scope, "Corresponding source not cleared for this binary distribution.")
            expected = self.locks.get((scope.split("!/", 1)[0], scope.split("/")[-1]))
            if not expected or expected["sha256"] != self.hashes[scope] or expected["license"] != obj.get("license"):
                self.flag("integrity", scope, "conda package missing from lock or checksum/license mismatch")
            if not any(s.startswith(scope + "!/") for s in self.notices):
                self.flag("declaration", scope, "missing package notice")
            self.item(scope, name, obj.get("version"), expr, evidence=path, depends=obj.get("depends", []))
        for path, ending in self.headers.items():
            if ending == "LICENSE":
                present = path.rpartition("/")[0] + ("/" if "/" in path else "") + "LICENSE" in self.hashes
            else:
                owner = path.split("!/", 1)[0]
                present = any(p.startswith(owner+"!/") and p.endswith("/"+ending) for p in self.hashes)
            if not present:
                self.flag("declaration", path, "missing " + ending)
        if not self.hashes:
            self.flag("empty", ".")

    def scan(self, folder, out):
        exclude = {out / f for f in FILES}
        for fp in sorted(folder.rglob("*")):
            if fp in exclude:
                continue
            relative = fp.relative_to(folder).as_posix()
            if fp.is_symlink() or getattr(fp, "is_junction", lambda: False)():
                self.flag("opaque", relative, "links are excluded from publication")
                continue
            if fp.is_dir():
                continue
            clean_member(relative)
            size = fp.stat().st_size
            if not fp.is_file() or size > MAX_TOTAL or size + self.total > MAX_TOTAL:
                raise ValueError("release inventory limit exceeded")
            with fp.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
                self.register(relative, digest, size)
                review = self.tree_review(relative)
                if not (review.get("public") is True and str(review.get("evidence") or "").strip()):
                    self.flag("unreviewed", relative, "No exact, authorized public provenance record.")
                else:
                    self.license(relative, review.get("license"))
                    if review.get("commercial") is not True:
                        self.flag("noncommercial", relative, "No commercial approval.")
                self.item(relative, relative, license_id=review.get("license"), kind="file")
                stream.seek(0)
                try:
                    if relative.lower().endswith(ZIP + TAR):
                        if PROPRIETARY.fullmatch(fp.name.lower()):
                            self.flag("restricted", relative, "proprietary archive name")
                        self.archive(relative, stream, relative.lower().endswith(ZIP))
                    elif size <= MAX_MEMBER:
                        self.inspect(relative, stream.read())
                    else:
                        self.flag("opaque", relative, "oversized payload")
                except (OSError, RuntimeError, ValueError, EOFError, KeyError, AttributeError, TypeError,
                        tarfile.TarError, zipfile.BadZipFile, subprocess.SubprocessError) as exc:
                    self.flag("opaque", relative, type(exc).__name__)
        manifest = folder / "SHA256SUMS.txt"
        if manifest.is_file() and not manifest.is_symlink():
            entries = set()
            for line in manifest.read_text(encoding="utf-8-sig").splitlines():
                match = re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)", line)
                if not match or self.hashes.get(match[2]) != match[1].lower() or match[2] in entries:
                    self.flag("integrity", "SHA256SUMS.txt", "invalid line, missing artifact or checksum mismatch")
                else:
                    entries.add(match[2])
            for name in self.hashes:
                if "!/" not in name and "/" not in name and name != manifest.name and name not in entries:
                    self.flag("integrity", name, "unlisted root artifact")
        self.finish()

    def output(self, out, mode):
        public = not (set(self.flags) - {"noncommercial"})
        commercial = not self.flags
        issues = [{"code": key, "count": len(rows), "remedy": FIX[key], "findings": rows}
                  for key, rows in sorted(self.flags.items())]
        per_artifact = defaultdict(set)
        for code, rows in self.flags.items():
            for finding in rows:
                per_artifact[finding["path"].split("!/", 1)[0]].add(code)
        blocked = {key: sorted(per_artifact[key]) for key in sorted(per_artifact)}
        counts = Counter(item["type"] for item in self.components)
        report = {"format": "aether.release-audit.v1", "mode": mode, "publicReady": public,
                  "commercialReady": commercial, "files": len(self.hashes), "components": dict(counts),
                  "blockedArtifacts": blocked,
                  "condaPackages": len(self.conda), "notices": sorted(self.notices), "issues": issues}
        bom = {"bomFormat": "CycloneDX", "specVersion": "1.6", "version": 1,
               "components": self.components, "dependencies": [
                   {"ref": key, "dependsOn": sorted(items)} for key, items in sorted(self.links.items())]}
        state = lambda ok: "PASS" if ok else "BLOCKED"
        lines = ["# Aether distribution audit", "",
                 f"Public distribution **{state(public)}** · Commercial distribution **{state(commercial)}**", "",
                 f"{len(self.hashes):,} files and archive members · {len(self.components):,} components · {len(self.conda)} conda packages", "",
                 "This is a technical preflight. Verify the underlying rights and notices independently. "
                 "Do not publish the private inventory or this report automatically.", ""]
        if blocked:
            lines += ["## Files to withhold", "",
                      "Exclude each listed artifact until its findings are resolved. A sole noncommercial "
                      "finding blocks commercial distribution only. The full finding list is in report.json.", "",
                      "| Staged file | Blockers |", "| --- | --- |"]
            for path, reasons in blocked.items():
                safe = path.replace("`", "'").replace("<", "&lt;").replace(">", "&gt;").replace("|", "&#124;")
                lines.append(f"| `{safe}` | {', '.join(reasons)} |")
            lines += [""]
        for entry in issues:
            lines += [f"## {entry['code']} ({entry['count']})", "", entry["remedy"], ""]
            for row in entry["findings"][:4]:
                safe = row["path"].replace("`", "'").replace("<", "&lt;").replace(">", "&gt;")
                lines.append("- `" + safe + "`")
            lines += [""]
        out.mkdir(parents=True, exist_ok=True)
        payload = [json.dumps(bom, ensure_ascii=False, separators=(",", ":")) + "\n",
                   "".join(f"{digest}  {path}\n" for path, digest in sorted(self.hashes.items())),
                   json.dumps(report, ensure_ascii=False, indent=2) + "\n", "\n".join(lines) + "\n"]
        for name, content in zip(FILES, payload):
            with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n", dir=out, delete=False) as tmp:
                tmp.write(content)
            os.replace(tmp.name, out / name)
        return report


def local(path):
    resolved = Path(path).resolve()
    if not resolved.is_relative_to(ROOT):
        raise ValueError("audit paths must be inside the Aether workspace")
    return resolved


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--release", default=str(ROOT / "release"))
    cli.add_argument("--out", help="Defaults to the audit directory under --release")
    cli.add_argument("--review", help="Optional separately authorized, hash-bound rights inventory")
    policy = cli.add_mutually_exclusive_group()
    policy.add_argument("--public", action="store_true")
    policy.add_argument("--commercial", action="store_true")
    args = cli.parse_args(argv)
    mode = "commercial" if args.commercial else "public" if args.public else "private"
    folder = local(args.release)
    out = local(args.out or (folder / "audit"))
    if not folder.is_dir() or folder == ROOT or out == folder:
        raise ValueError("select a dedicated release directory and a separate output folder")
    reviews = {}
    if args.review:
        approvals = local(args.review)
        if approvals.is_relative_to(folder):
            raise ValueError("keep the trusted review ledger outside the release")
        reviews = json.loads(approvals.read_bytes())["artifacts"]
    audit = Audit(reviews)
    audit.scan(folder, out)
    report = audit.output(out, mode)
    print(f"Release audit · {report['files']} files · {len(audit.components)} components · "
          f"publicReady={report['publicReady']} commercialReady={report['commercialReady']} · {out.relative_to(ROOT)}/report.md")
    return 0 if mode == "private" or report[mode + "Ready"] else 2


if __name__ == "__main__":
    sys.exit(main())
