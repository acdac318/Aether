"""Prepare two local release candidates and a private report. No network or git."""
from pathlib import Path, PurePosixPath
from html.parser import HTMLParser
from urllib.parse import urlsplit, unquote
import argparse
import hashlib
import io
import json
import os
import re
import runpy
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "work" / "pages-candidate"
DELIVERY = OUT / "delivery"
COMMON = ("LICENSE", "NOTICE", "THIRD_PARTY_NOTICES.md", "CITATION.cff", "CITATION.bib", "CITATION.ris")
GUIDE = ("how-to-make-aether-package.html", "aether-package.schema.json",
         "aether-package-starter.zip", "aether-package-prompt.txt")
PRIVATE = re.compile(rb"(?:(?<![A-Za-z])[A-Za-z]:[\\/]+Users[\\/]+|[/]Users[/](?!Test%20Project/)|github_pat_[\w-]{28,}|gh[pousr]_[\w-]{30,}|"
                     rb"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----|sk-[\w-]{32,}|"
                     rb"AKIA[A-Z0-9]{16}|xox[baprs]-[\w-]{20,})")
OMIT = ("dist/", "colab/", "examples/H2-paper.pdf", "examples/H2-study.zip",
        "examples/water-mp2-study.zip", "examples/water-mp2.aether")
def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def run(root, *args):
    subprocess.run(args, cwd=root, check=True, env={**os.environ, "AETHER_DOCS_PYTHON":sys.executable})

def build(root):
    run(root, "node", "tools/citations.mjs", "--sync")
    run(root, sys.executable, "-I", "-B", "-X", "utf8", "tools/package_site.py")
    run(root, "node", "build.mjs")
    run(root, "node", "tools/site.mjs", "--check-ai")
    run(root, "node", "--test", "tests/citations.test.mjs")

class Links(HTMLParser):
    def __init__(self, files, name):
        super().__init__()
        self.files = files
        self.name = name

    def handle_starttag(self, tag, attrs):
        for k, value in attrs:
            if not value or k not in ("href", "src", "action") or value.startswith(("#","data:","blob:")):
                continue
            u = urlsplit(value)
            if u.scheme == "https":
                continue
            target = unquote(u.path).removeprefix("./")
            require(not u.scheme and not u.netloc and (not target or target in self.files),
                    "Unexpected URL in "+self.name+" "+value[:110])

def manual_names(root):
    return runpy.run_path(str(root / "tools/ai_distribution.py"))["guides"]()

def site(root):
    files = {name:(root / name).read_bytes() for name in COMMON}
    files["heading-jp-OFL.txt"] = (root/"art/heading-jp-OFL.txt").read_bytes()
    files["google-sans-OFL.txt"] = (root/"art/google-sans-OFL.txt").read_bytes()
    for name in [*GUIDE, *manual_names(root)]:
        files[name] = (root/"docs"/name).read_bytes()
    for name in ("index.html", "home.html", "en.html","ja.html","ko.html","zh.html","zh-TW.html","ar.html","hi.html","de.html","fr.html","es.html","aether-site.js","sitemap.xml", "aether-share.png", "site.webmanifest", "aether-180.png", "aether-192.png", "aether-512.png", "for-ai.html", ".nojekyll","CITATION.bib","CITATION.ris","CITATION.cff"):
        files[name] = (root/"dist/pages"/name).read_bytes()
    files["Aether.html"] = (root/"dist/index.html").read_bytes()
    for name in ("validation.html","VALIDATION.json","REPRODUCTIONS.json","validation-protocol.md","water-replay.json","no2-before.json","validation-free-frame.json","aether-core.cjs","Aether-AI.zip"):
        files[name]=(root/"dist/pages"/name).read_bytes()
    require(hashlib.sha256(files["aether-core.cjs"]).hexdigest()==json.loads(files["INSTALL.json"])["singleFile"]["sha256"],
            "Standalone CLI checksum mismatch")
    for clip in ("pc","mobile","ai","desktop","colab"):
        for ext in ("jpg","mp4","en.vtt"):
            name=f"aether-start-{clip}.{ext}"
            files[name]=(root/"dist/pages"/name).read_bytes()
    require(files["index.html"] == files["home.html"], "Different copies of Home")
    version = (root/"bridge/VERSION").read_text(encoding="ascii").strip()
    info = json.loads(files["VERSION.json"])
    require(info["version"] == info["cliReportedVersion"] == version, "Stale For AI version")
    require(info.get("commit") and info["commit"] == json.loads(files["INSTALL.json"])["commit"],
            "Pin the reviewed GitHub source with node tools/pin-agent-source.mjs and rebuild")
    for name,data in files.items():
        require(data or name==".nojekyll", "Empty site file "+name)
        require(not PRIVATE.search(data), "Local path or credential in "+name)
        if name.endswith(".html"):
            Links(files,name).feed(data.decode("utf8"))
    return files

def source_files(root, files):
    # Parse the static allowlist as data. Never execute the desktop packager.
    kit=(root/"package.ps1").read_text("utf-8-sig").split("$kit=@(",1)[1].split("\n  )",1)[0]
    require(not re.sub(r"'[^']+'|[\s,]", "", kit), "Review the changed Kit format")
    names=re.findall(r"'([^']+)'", kit)+["docs/"+x for x in manual_names(root) if x!="aether-ai.txt"]
    require(len(set(x.casefold() for x in names))==len(names), "Duplicate Kit file")
    result={}
    checked=set()
    for name in names:
        if name.startswith(OMIT):
            continue
        f=PurePosixPath(name)
        require(not f.is_absolute() and ".." not in f.parts and ":" not in name and "\\" not in name
                and f.parts[0] not in {"work","release",".git",".env","node_modules","private"} and
                f.suffix.lower() not in {".exe",".dll",".whl",".ipynb",".pem",".key",".pfx",".dylib",".so"},
                "Excluded source path "+name)
        path=root/name
        if path.parent not in checked:
            require(path.parent.resolve().is_relative_to(root), "Link "+name)
            checked.add(path.parent)
        require(not path.is_symlink(), "Link "+name)
        data=path.read_bytes()
        require(not PRIVATE.search(data), "Local path or credential in "+name)
        result["source/"+name]=data
    for name in COMMON:
        require(result["source/"+name]==files[name],"Out-of-sync software metadata "+name)
    return result

def repository(root, files):
    config=json.loads((root/"tools/site.json").read_bytes())
    meta=json.loads((root/"tools/citation.json").read_bytes())
    meta["version"]=(root/"bridge/VERSION").read_text(encoding="ascii").strip()
    url="https://"+config["owner"].lower()+".github.io/"+config["repo"]+"/"
    repo=source_files(root, files)
    repo.update({name:files[name] for name in COMMON})
    repo.update({"docs/"+name:data for name,data in files.items()})
    repo[".gitattributes"]=b"* -text\n*.sh text eol=lf\n"
    repo[".gitignore"]=b"/source/work/\n/source/release/\n/source/dist/\n/source/colab/\n__pycache__/\n*.pyc\n.env\n.env.*\n.DS_Store\n"
    readme=f"""# Aether {meta['version']}

A molecular workspace for browser calculations and reproducible computational chemistry.

[Home]({url}) · [Run Aether]({url}Aether.html) · [For AI]({url}for-ai.html) · [Research workflows](source/docs/research-start.md) · [Agent manual](docs/llms.txt)

Open [the web app](docs/Aether.html) locally after extracting the repository, or use the hosted application. Browser calculations use your device. Optional research engines have their own installation and licensing requirements. See the [development guide](source/README.md) for the wider project. Desktop installers, development archives, bundled runtimes and prebuilt Python wheels are excluded here.

## Cite Aether

Cite the software version used and the Aether paper listed on Home when preparing a manuscript. Cite the software alone until the paper is available. Verify methods and external references separately. Download [BibTeX](CITATION.bib), [RIS](CITATION.ris) or [CFF](CITATION.cff).

## Build and publish the web edition

Use Node.js 22 or newer and Python 3.11 or newer. From `source/`, run `python -I -B -X utf8 tools/prepare_pages.py --check-source` to rebuild and compare the packaged site. Source files live under `source/`. Only the generated `docs/` at the repository root is served. Select **Settings → Pages → Deploy from a branch → main → /docs**. See the [release guide](source/docs/pages.md).

## License

Copyright © 2026 Rinka Miura. The original software is licensed under the [Apache License 2.0](LICENSE). Personal, academic and commercial use are welcome. The citation workflow adds no license condition. Retain the [notice](NOTICE) and respect [third-party terms](THIRD_PARTY_NOTICES.md).
"""
    repo["README.md"]=readme.encode()
    return repo

def archive(files):
    result=io.BytesIO()
    with zipfile.ZipFile(result, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for name, data in sorted(files.items()):
            info=zipfile.ZipInfo(name, date_time=(2026,1,1,0,0,0))
            info.create_system=3
            info.external_attr=(0o100755 if name.endswith(".sh") else 0o100644)<<16
            z.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(result) as z:
        require(set(z.namelist())==set(files) and z.testzip() is None,"ZIP verification failed")
        for name,data in files.items():
            require(z.read(name)==data, "Corrupt member "+name)
    return result.getvalue()

def write(path, data):
    require(path.resolve().is_relative_to(ROOT) and not path.is_symlink(),"Review output path")
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_file() and path.read_bytes()==data:
        return
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as stream:
        stream.write(data)
    os.replace(stream.name,path)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-source",action="store_true",help="Rebuild Pages from the ZIP in a temporary directory")
    args=parser.parse_args()
    build(ROOT)
    files=site(ROOT)
    repo=repository(ROOT,files)
    version=(ROOT/"bridge/VERSION").read_text(encoding="ascii").strip()
    zips={"Aether-Pages-"+version+".zip":archive(files),"Aether-GitHub-"+version+".zip":archive(repo)}
    if args.check_source:
        with tempfile.TemporaryDirectory(prefix="aether-rebuild-") as tmp:
            with zipfile.ZipFile(io.BytesIO(zips["Aether-GitHub-"+version+".zip"])) as z:
                z.extractall(tmp)
            tree=Path(tmp)/"source"
            build(tree)
            rebuilt=site(tree)
            require(rebuilt==files,"Rebuild mismatch "+str([f for f in set(files)|set(rebuilt) if files.get(f)!=rebuilt.get(f)]))
            print("Rebuilt all Pages files byte-for-byte from the source ZIP.")
    for name, data in files.items():
        write(OUT/"site"/name,data)
    for name,data in zips.items():
        write(DELIVERY/name,data)
    require(set(x.name for x in DELIVERY.iterdir())==set(zips),"Unexpected items in delivery. Isolate earlier releases.")
    require(set(x.name for x in (OUT/"site").iterdir())==set(files),"Unexpected items in the local site preview")
    sums="".join(digest(data)+"  "+name+"\n" for name,data in sorted(zips.items()))
    write(OUT/"SHA256SUMS.txt",sums.encode())
    record={name:dict(sha256=digest(data),license="NOASSERTION",public=False,commercial=False,evidence="")
            for name,data in zips.items()}
    write(OUT/"review-template.json",(json.dumps(dict(artifacts=record),indent=2)+"\n").encode())
    print(f"{len(files)} web files and {len(repo)} repository files verified. Nothing uploaded.")
    print(sums)
    print("Use tools/release_audit.py against work/pages-candidate/delivery and keep its reports private.")

if __name__=="__main__":
    main()
