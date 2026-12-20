"""Use the adjacent standalone Node.js solver from Python 3.10+ without pip."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

def run(job=None, operation="calculate"):
    """Run one offline calculation. Only JSON data is passed to the Node process."""
    if operation not in {"calculate","validate","capabilities","self-test","doctor","benchmark"}:
        raise ValueError("Unsupported local operation")
    folder=Path(__file__).resolve().parent
    core=folder/"aether-core.cjs"
    manifest=json.loads((folder/"INSTALL.json").read_bytes())
    if hashlib.sha256(core.read_bytes()).hexdigest()!=manifest["singleFile"]["sha256"]:
        raise ValueError("Standalone engine checksum mismatch")
    proc=subprocess.run(["node",str(core),operation],text=True,encoding="utf-8",
                        input=json.dumps(job,allow_nan=False),capture_output=True,check=False)
    if proc.returncode:
        raise RuntimeError(proc.stderr or proc.stdout)
    return json.loads(proc.stdout)

if __name__=="__main__":
    print(json.dumps(run(json.load(sys.stdin),sys.argv[1] if len(sys.argv)>1 else "calculate"),allow_nan=False))
