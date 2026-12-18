"""Local Aether study client. No proxy, redirects, remote endpoints or implicit retries."""
from __future__ import annotations

import base64
import copy
import gzip
import http.client
import json
import math
import os
from pathlib import Path
import re
import time
import zipfile
from collections.abc import Mapping


_ORIGIN = "http://127.0.0.1:4317"
_SESSION = re.compile(r"(?:http://127\.0\.0\.1:4317/?#jobs=)?([0-9a-f]{64})")
_FINISHED = {"done", "failed", "interrupted", "stopped"}


class ProjectError(RuntimeError):
    """The local controller declined the operation or could not be reached."""

    def __init__(self, code: str, message: str, *, operation=None, status=None):
        super().__init__(message)
        self.code = code
        self.operation = operation
        self.status = status


def _positive(value, label="id"):
    if type(value) is not int or value < 1:
        raise ValueError(f"Expected a positive integer for {label}")
    return value


def _seconds(value):
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or value <= 0:
        raise ValueError("Expected a positive duration in seconds")
    return float(value)


def _memory(value):
    if isinstance(value, str):
        m = re.fullmatch(r"([0-9]+)\s*([MG])i?B", value.strip(), re.I)
        if not m:
            raise ValueError("Use integer MB or GB, for example 1024 or '2GB'")
        value = int(m[1]) * (1024 if m[2].upper() == "G" else 1)
    return _positive(value, "memory MB")


def _spec(spec):
    if not isinstance(spec, Mapping):
        raise TypeError("Provide a job specification mapping")
    return copy.deepcopy(dict(spec))


def _poll(read, done, timeout, interval, on_update=None):
    limit = time.monotonic() + _seconds(timeout) if timeout is not None else None
    interval = _seconds(interval)
    previous = None
    while True:
        reply = read()
        if on_update and previous != reply:
            on_update(copy.deepcopy(reply))
        if done(reply):
            return reply
        previous = reply
        remaining = interval if limit is None else limit - time.monotonic()
        if remaining <= 0:
            raise TimeoutError("Polling timed out. The controller still owns the job.")
        time.sleep(min(interval, remaining))


class Project:
    """Connect to the local project attached to the running Job Center.

    Construction never opens a network connection. Pass the session token or
    the private startup URL, or set AETHER_SESSION in the current environment.
    """

    def __init__(self, session: str | None = None, *, timeout: float = 60):
        token = os.environ.get("AETHER_SESSION", "") if session is None else session
        match = _SESSION.fullmatch(token) if isinstance(token, str) else None
        if not match:
            raise ValueError("Set AETHER_SESSION from the local Aether Job Center")
        self._token = match[1]
        self.timeout = _seconds(timeout)
        self.molecule = Molecules(self)
        self.resources = _Resources(self)
        self.methods = _Methods(self)

    def __getstate__(self):
        raise TypeError("Project connections contain a private session and cannot be serialized")

    @classmethod
    def create(cls, name: str, **settings) -> Project:
        """Register a study goal inside the server's current project directory."""
        p = cls(**settings)
        p.note(name, name, kind="goal")
        return p

    def _send(self, action: str, **data):
        op = data.get("op", action)
        body = json.dumps({"action": action, **data}, ensure_ascii=False, allow_nan=False,
                          separators=(",", ":")).encode("utf-8")
        if len(body) > (8 * 1024 * 1024 if action == "study" else 65536):
            raise ValueError("Request exceeds the Job Center size limit")
        headers = {"Content-Type": "application/json", "Origin": _ORIGIN,
                   "X-Aether-Session": self._token}
        if action == "study":
            headers["X-Aether-Import"] = "study"
        connection = http.client.HTTPConnection("127.0.0.1", 4317, timeout=self.timeout)
        try:
            connection.request("POST", "/api/jobs", body, headers)
            reply = connection.getresponse()
            status = reply.status
            if 300 <= status < 400:
                raise ProjectError("REDIRECT", "Local controller redirects are disabled",
                                   operation=op, status=status)
            raw = reply.read(64 * 1024 * 1024 + 1)
            if len(raw) > 64 * 1024 * 1024:
                raise ProjectError("SIZE", "Response exceeds 64 MiB", operation=op, status=status)
        except (OSError, http.client.HTTPException):
            raise ProjectError("TRANSPORT", "Local Job Center unavailable. Inspect the queue before "
                               "repeating a submission.", operation=op) from None
        finally:
            connection.close()
        try:
            payload = json.loads(raw.decode("utf-8"))
        except (UnicodeError, ValueError):
            raise ProjectError("PROTOCOL", "Expected UTF-8 JSON from the local controller",
                               operation=op, status=status) from None
        if not isinstance(payload, dict):
            raise ProjectError("PROTOCOL", "Expected a response object", operation=op, status=status)
        if status != 200:
            message = str(payload.get("error", "Controller rejected request")).replace(self._token, "[redacted]")
            raise ProjectError("SESSION" if status == 403 else "REJECTED", message[:1024],
                               operation=op, status=status)
        return payload

    def _study(self, op, **data):
        return self._send("study", op=op, **data)

    def inspect(self):
        return self._study("inspect")

    def preflight(self, spec):
        return self._study("preflight", spec=_spec(spec))

    def submit(self, spec, *, reason: str = "") -> Job:
        """Submit one explicit local calculation and immediately return its job handle."""
        reply = self._study("submit", spec=_spec(spec), reason=reason)
        return self.job(reply["id"])

    def job(self, id: int) -> Job:
        return Job(self, id)

    def _job_id(self, value):
        if isinstance(value, Job):
            if value.project._token != self._token:
                raise ValueError("Job belongs to a different controller session")
            value = value.id
        return _positive(value)

    def snapshot(self):
        return self._study("snapshot")

    def jobs(self):
        return self._send("list")["jobs"]

    def results(self, *ids) -> Results:
        if not ids:
            ids = [r["id"] for r in self.jobs() if r["status"] == "done"]
        return Results(self, [self._job_id(value) for value in ids])

    def validate(self, job):
        return self._study("validate", id=self._job_id(job))

    def compare(self, jobs, *, reference=None):
        ids = [self._job_id(job) for job in jobs]
        if not 1 <= len(ids) <= 256:
            raise ValueError("Choose 1–256 finished jobs")
        return self._study("compare", ids=ids, reference=reference)

    def resume(self, job) -> Job:
        return self.job(self._study("resume", id=self._job_id(job))["id"])

    def note(self, title: str, text: str, *, kind: str = "note"):
        return self._study("note", kind=kind, title=title, text=text)

    def search(self, query: str):
        return self._study("search", query=query)

    def budget(self, *, max_hours=None, max_memory=None, max_cores=None, max_cost=0):
        """Lower project limits. 1 GB is 1024 MB. No paid service is supported."""
        if max_cost != 0:
            raise ValueError("Only zero external cost is allowed")
        data = {"maxCost": 0}
        if max_hours is not None:
            data["maxHours"] = _seconds(max_hours)
        if max_memory is not None:
            data["maxMemoryMB"] = _memory(max_memory)
        if max_cores is not None:
            data["maxCores"] = _positive(max_cores, "cores")
        if len(data) == 1:
            return self.inspect()["budget"]
        return self._study("budget", **data)

    def workflow(self, name: str, nodes=()) -> Workflow:
        """Build a workflow locally. Only workflow.submit() sends it."""
        return Workflow(self, name, nodes)

    def get_workflow(self, id: int) -> Workflow:
        return Workflow(self, "", (), id=_positive(id))

    def export(self, path=None):
        """Export a snapshot. An optional new .json, .gz or .zip file is created exclusively."""
        report = self._study("export")
        if path is not None:
            target = Path(path)
            body = json.dumps(report, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode("utf-8")
            if target.suffix.lower() == ".zip":
                with zipfile.ZipFile(target, "x", compression=zipfile.ZIP_DEFLATED) as archive:
                    archive.writestr("study.json", body)
            elif target.suffix.lower() in {".json", ".gz"}:
                with target.open("xb") as out:
                    out.write(gzip.compress(body, mtime=0) if target.suffix.lower() == ".gz" else body)
            else:
                raise ValueError("Choose a new .json, .gz or .zip file")
        return report

    def dispatch(self, molecule, **options):
        return self._study("dispatch", molecule=self._geometry(molecule), options=options)

    def adaptive(self, molecule, **options):
        return self._study("adaptive", molecule=self._geometry(molecule), options=options)

    def sketch(self, text: str, mode="auto"):
        return self._study("sketch", text=text, mode=mode)

    @staticmethod
    def _geometry(molecule):
        if isinstance(molecule, Molecule):
            return molecule.data()
        return _spec(molecule)

    def figure(self, molecule, *, format="svg", **options) -> str | bytes:
        """Render a static figure. SVG returns text and PDF/PNG return bytes."""
        if format not in {"png", "svg", "pdf"}:
            raise ValueError("Expected svg, png or pdf")
        if format == "png":
            options.setdefault("resolution", [800, 600])
            options.setdefault("samples", 4)
        data = ([self._geometry(m) for m in molecule] if isinstance(molecule, (list, tuple))
                else self._geometry(molecule))
        result = self._study("figure", molecule=data, options=options, format=format)
        if format == "svg":
            return result["svg"]
        return base64.b64decode(result["base64"], validate=True)


class _Resources:
    def __init__(self, project=None):
        self.project = project

    def inspect(self):
        return (self.project or Project()).inspect()


class _Methods(_Resources):
    def available(self):
        reply = self.inspect()
        return {e: reply["methods"].get(e, []) for e in reply["engines"]}


resources = _Resources()
methods = _Methods()


class Molecules:
    def __init__(self, project):
        self.project = project

    def from_file(self, path, **params) -> Molecule:
        path = Path(path)
        if path.stat().st_size > 1024 * 1024:
            raise ValueError("XYZ file exceeds 1 MiB")
        params.setdefault("name", path.stem[:64])
        return self.from_xyz(path.read_text(encoding="utf-8-sig"), **params)

    def from_xyz(self, xyz: str, *, name=None, charge=0, multiplicity=1) -> Molecule:
        lines = xyz.strip().splitlines()
        if not lines:
            raise ValueError("Empty XYZ")
        title = "Molecule"
        if lines[0].strip().isdigit():
            if len(lines) < 3 or int(lines[0]) != len(lines) - 2:
                raise ValueError("XYZ count or comment line mismatch")
            title = lines[1].strip()[:64] or title
            lines = lines[2:]
        atoms = []
        for line in lines:
            columns = line.split()
            if len(columns) != 4 or not re.fullmatch(r"[A-Z][a-z]?", columns[0]):
                raise ValueError("Expected one element and three coordinates per line")
            xyz = [float(x.replace("D", "E").replace("d", "e")) for x in columns[1:]]
            if any(not math.isfinite(x) or abs(x) > 10000 for x in xyz):
                raise ValueError("Expected finite coordinates in angstrom")
            atoms.append(dict(el=columns[0], x=xyz[0], y=xyz[1], z=xyz[2]))
        return Molecule(self.project, dict(name=name or title, atoms=atoms,
                                          charge=charge, multiplicity=multiplicity))


class Molecule:
    def __init__(self, project, record):
        self.project = project
        self._record = _spec(record)

    def data(self):
        return _spec(self._record)

    def spec(self, *, task="sp", engine="pyscf", method="rhf", basis="sto-3g",
             cores=1, memory=1024, **options):
        if "memoryMB" in options:
            memory = options.pop("memoryMB")
        if "parallel" in options:
            raise ValueError("Use an explicit core count from project.inspect()")
        return dict(**self.data(), task=task, engine=engine.lower(), method=method.lower(),
                    basis=basis.lower(), cores=cores, memoryMB=_memory(memory), **options)

    def preflight(self, **settings):
        return self.project.preflight(self.spec(**settings))

    def submit(self, *, reason="", **settings):
        return self.project.submit(self.spec(**settings), reason=reason)

    def energy(self, **settings):
        return self.submit(task="sp", **settings)

    def optimize(self, *, frequencies=False, **settings):
        return self.submit(task="optfreq" if frequencies else "opt", **settings)

    def frequencies(self, **settings):
        return self.submit(task="freq", **settings)

    def figure(self, **settings):
        return self.project.figure(self, **settings)


class Job:
    """A job ID associated with a single running local controller."""
    def __init__(self, project, id):
        self.project = project
        self.id = _positive(id)

    def __repr__(self):
        return f"Job(id={self.id})"

    def snapshot(self):
        for record in self.project.jobs():
            if record["id"] == self.id:
                return record
        raise ProjectError("UNKNOWN_JOB", "Unknown job ID")

    @property
    def status(self):
        return self.snapshot()["status"]

    def wait(self, *, timeout=None, interval=1, on_update=None, check=True) -> Job:
        record = _poll(self.snapshot, lambda r: r["status"] in _FINISHED, timeout, interval, on_update)
        if check and record["status"] != "done":
            raise ProjectError("JOB_" + record["status"].upper(),
                               f"Job {self.id} is {record['status']}. Review validate() and log().")
        return self

    def result(self):
        return self.project._send("result", id=self.id)["result"]

    def validate(self):
        return self.project.validate(self)

    def molecule(self) -> Molecule:
        result = self.result()
        return Molecule(self.project, {key: result[key] for key in ("name", "atoms", "charge", "multiplicity")})

    def log(self, *, tail=True):
        return self.project._send("tail" if tail else "log", id=self.id)

    def stop(self):
        return self.project._send("stop", id=self.id)

    def retry(self) -> Job:
        jobs = self.project._send("retry", id=self.id)["jobs"]
        return self.project.job(jobs[-1]["id"])

    def resume(self) -> Job:
        return self.project.resume(self)


class Results:
    """Explicitly select completed jobs. Confirm comparability before ranking."""
    def __init__(self, project, ids):
        self.project = project
        self.ids = tuple(ids)

    def __iter__(self):
        return (self.project.job(id) for id in self.ids)

    def __len__(self):
        return len(self.ids)

    def validate(self):
        return [job.validate() for job in self]

    def compare(self, *, reference=None):
        return self.project.compare(self, reference=reference)

    def minima(self):
        records = self.validate()
        return Results(self.project, [r["id"] for r in records if r["execution"] == "completed"
                                      and r["validation"]["imaginary_frequencies"] == 0])

    def lowest(self, count=1):
        energies = {item["id"]: item.get("energy") for item in self.project.jobs() if item["status"] == "done"}
        if not all(isinstance(energies.get(i), (int, float)) and math.isfinite(energies[i]) for i in self.ids):
            raise ValueError("Ranking requires complete numeric energies")
        return Results(self.project, sorted(self.ids, key=energies.get)[:_positive(count, "count")])


class Workflow:
    """Explicit, reviewable dependency plan. Mutations never retry on network errors."""
    def __init__(self, project, name, nodes=(), id=None):
        self.project = project
        self.name = name
        self.nodes = [_spec(n) for n in nodes]
        self.id = id

    def step(self, key, spec, *, after=(), when="success", use_geometry=False) -> Workflow:
        if self.id is not None:
            raise ValueError("Already submitted. Use revise() to update a pending node.")
        parents = [after] if isinstance(after, str) else list(after)
        if not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_-]{0,47}", key) or any(n["key"] == key for n in self.nodes):
            raise ValueError("Choose a unique workflow key")
        if when not in {"success", "minimum", "imaginary", "failed", "always"}:
            raise ValueError("Unknown branch condition")
        if (use_geometry or when in {"minimum", "imaginary", "failed"}) and not parents:
            raise ValueError("Specify a parent step")
        self.nodes.append(dict(key=key, spec=_spec(spec), after=parents,
                               when=when, useGeometry=bool(use_geometry)))
        return self

    def preflight(self):
        return {n["key"]: self.project.preflight(n["spec"]) for n in self.nodes}

    def submit(self) -> Workflow:
        if self.id is not None or not self.nodes:
            raise ValueError("Submit a nonempty workflow only once")
        reply = self.project._study("workflow", name=self.name, nodes=self.nodes)
        self.id = _positive(reply["id"])
        return self

    def snapshot(self):
        for w in self.project.snapshot()["workflows"]:
            if w["id"] == self.id:
                return w
        raise ProjectError("UNKNOWN_WORKFLOW", "Submit the plan or check the workflow ID")

    def wait(self, *, timeout=None, interval=1, on_update=None):
        return _poll(self.snapshot, lambda r: r["status"] != "running", timeout, interval, on_update)

    def revise(self, key, spec):
        return self.project._study("revise", id=_positive(self.id), key=key, spec=_spec(spec))

    def retry_failed(self):
        return self.project._study("retryFailed", id=_positive(self.id))

    def job(self, key) -> Job:
        for node in self.snapshot()["nodes"]:
            if node["key"] == key and node.get("job"):
                return self.project.job(node["job"])
        raise ProjectError("NO_JOB", "Unknown node or no job has started for this node")
