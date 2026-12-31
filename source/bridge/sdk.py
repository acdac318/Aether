"""Aether local Python API. Requires Python 3.9+ and Node.js. No pip packages."""
import json
import math
from pathlib import Path
import subprocess


class AetherError(RuntimeError):
    """The local process rejected the calculation or could not be started."""


class Aether:
    """Send one UTF-8 JSON job per local Node.js process. Coordinates are Å."""

    _operations = frozenset({
        "samples", "project", "calculate", "dynamics", "integrals", "batch", "properties", "build",
        "parse", "convert", "vqe", "slurm", "md", "photo", "sqd", "diagnose",
        "formula", "sheet", "materials", "study", "migrate", "protein",
    })

    def __init__(self, node="node", timeout=180):
        if not isinstance(timeout, (float, int)) or not math.isfinite(timeout) or timeout <= 0:
            raise ValueError("timeout must be positive seconds")
        self.node = str(node)
        self.timeout = timeout
        self._bridge = Path(__file__).resolve().parent

    def run(self, operation, **options):
        """Run an allowlisted Aether operation and return its decoded JSON."""
        if operation not in self._operations:
            raise ValueError(f"Unknown Aether operation: {operation}")
        if operation == "samples" and options:
            raise ValueError("samples takes no options")
        if operation == "integrals":
            argv = [self.node, str(self._bridge / "integrals.cjs")]
        else:
            argv = [self.node, str(self._bridge / "aether.cjs"), operation]
        payload = json.dumps(options, ensure_ascii=False, allow_nan=False).encode("utf-8")
        try:
            proc = subprocess.run(
                argv, input=payload, capture_output=True, shell=False,
                timeout=self.timeout, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
        except subprocess.TimeoutExpired as exc:
            raise AetherError(f"{operation} exceeded {self.timeout} seconds") from exc
        except OSError as exc:
            raise AetherError(f"Cannot start Node.js ({self.node}): {exc}") from exc
        if proc.returncode:
            detail = proc.stderr.decode("utf-8", errors="replace").strip()
            try:
                detail = json.loads(detail)["error"]
            except (ValueError, KeyError, TypeError):
                pass
            raise AetherError(detail or f"{operation} exited with code {proc.returncode}")
        try:
            return json.loads(proc.stdout.decode("utf-8"))
        except (UnicodeError, ValueError) as exc:
            raise AetherError("Aether did not return valid UTF-8 JSON") from exc

    def samples(self):
        """List sample geometries (each has a name and XYZ text)."""
        return self.run("samples")["samples"]

    def calculate(self, **options):
        """Single-point calculation. Use full=True for AO and MO details."""
        return self.run("calculate", **options)

    def dynamics(self, **options):
        """Run opt, freq, or optfreq with the local geometry driver."""
        return self.run("dynamics", **options)

    def integrals(self, **options):
        """Return flattened AO arrays in atomic units for up to 24 AOs."""
        return self.run("integrals", **options)

    def properties(self, **options):
        """Evaluate electron and spin densities and potential at points in Å."""
        return self.run("properties", **options)

    def build(self, **options):
        """Edit a molecular geometry. Atom indices are zero-based."""
        return self.run("build", **options)

    def project(self, **options):
        """Construct UI-compatible project data without writing a file."""
        return self.run("project", **options)

    def vqe(self, **options):
        """Simulate neutral H2 locally. No remote job submission."""
        return self.run("vqe", **options)

    def sqd(self, **options):
        """Sample determinants and diagonalize a local active space."""
        return self.run("sqd", **options)

    def md(self, **options):
        """Local classical, Born-Oppenheimer or embedded QM/MM dynamics."""
        return self.run("md", **options)

    def photo(self, **options):
        """CIS spectra and excited-state scans or trajectories."""
        return self.run("photo", **options)

    def diagnose(self, text, **options):
        """Classify a job log without executing any jobs."""
        return self.run("diagnose", text=text, **options)

    def batch(self, jobs):
        """Yield single-point results in input order. Stop on the first error."""
        for job in jobs:
            yield self.calculate(**job)

    def formula(self, **options):
        return self.run("formula", **options)

    def sheet(self, **options):
        return self.run("sheet", **options)

    def materials(self, **options):
        return self.run("materials", **options)

    def study(self, **options):
        return self.run("study", **options)

    def migrate(self, **options):
        return self.run("migrate", **options)

    def protein(self, **options):
        return self.run("protein", **options)
