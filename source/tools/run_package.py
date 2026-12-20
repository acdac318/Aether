"""Run a reviewed Aether Package locally, without installing dependencies."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def read(name, limit):
    file = ROOT / name
    if file.is_symlink() or not file.is_file() or file.stat().st_size > limit:
        raise ValueError("Expected a plain file within the size limit: " + name)
    return file.read_bytes()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trust-code", required=True, metavar="SHA256",
                        help="Run this reviewed adapter with your local user permissions")
    args = parser.parse_args()
    raw = read("aether.json", 262144)
    desc = json.loads(raw.decode("utf-8-sig"))
    code = read("adapter.py", 262144)
    digest = sha(code)
    if digest != args.trust_code or digest != desc["adapter"]["sha256"]:
        raise ValueError("Adapter hash does not match your approval or the manifest")
    if desc.get("format") != "aether.package.v1" or desc["adapter"]["file"] != "adapter.py":
        raise ValueError("Unsupported package")
    job = read("job.json", 8388608)
    data = json.loads(job.decode("utf8"))
    command = [sys.executable, "-I", "-B", "-X", "utf8"]
    if desc["kind"] == "ase" and data["format"] == "aether.model-job.v1" and data["model"] == "custom":
        command.extend([str(ROOT / "model_runner.py"), "--plugin", str(ROOT / "adapter.py"),
                        "--sha256", digest, "--trust-code"])
        expected = "aether.model-result.v1"
    elif desc["kind"] == "python" and data["format"] == "aether.job.v1":
        command.append(str(ROOT / "adapter.py"))
        expected = "aether.result.v1"
    else:
        raise ValueError("Incompatible job and package")
    completed = subprocess.run(command, cwd=ROOT, input=job, stdout=subprocess.PIPE, check=True)
    if len(completed.stdout) > 8388608:
        raise ValueError("Output exceeds 8 MiB")
    result = json.loads(completed.stdout.decode("utf-8-sig"))
    if result.get("format") != expected:
        raise ValueError("Expected " + expected)
    output = dict(format="aether.package-result.v1", key=desc["id"] + "@" + desc["version"],
                  manifestSHA256=sha(raw), adapterSHA256=digest, jobSHA256=sha(job),
                  job=data, result=result)
    encoded = json.dumps(output, allow_nan=False, ensure_ascii=False, separators=(",", ":"))
    with (ROOT / "result.json").open("x", encoding="utf8") as f:
        f.write(encoded)
    print("Saved result.json for", output["key"])


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.exit(str(exc))
