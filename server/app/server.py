"""FastAPI backend for the 3D shape + property profile alignment tool."""

from __future__ import annotations

import io
import os
import threading
import time
import uuid
from pathlib import Path
from typing import Any, Optional

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from rdkit import Chem

from .align import iter_results, parse_library, prepare_query, rank
from .rgroups import decompose
from .properties import default_profile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
STATIC = ROOT / "static"
DATA = ROOT / "data"

MAX_LIBRARY = int(os.environ.get("SP_MAX_LIBRARY", "3000"))
N_PROC = int(os.environ.get("SP_PROCESSES", str(max(1, (os.cpu_count() or 2)))))

app = FastAPI(title="Shape & Profile", version="1.0")


# --------------------------------------------------------------------------
# bundled libraries
# --------------------------------------------------------------------------

def bundled_libraries() -> list[dict]:
    out = []
    for path in sorted(DATA.glob("*.smi")):
        meta_file = path.with_suffix(".txt")
        description = meta_file.read_text().strip() if meta_file.exists() else ""
        n = sum(
            1
            for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")
        )
        out.append(
            {
                "id": path.stem,
                "name": path.stem.replace("_", " "),
                "count": n,
                "description": description,
            }
        )
    return out


# --------------------------------------------------------------------------
# job store
# --------------------------------------------------------------------------

class Job:
    def __init__(self, job_id: str, total: int, settings: dict) -> None:
        self.id = job_id
        self.total = total
        self.done = 0
        self.status = "running"
        self.error = ""
        self.settings = settings
        self.records: list[dict] = []
        self.poses: dict[int, str] = {}
        self.query_molblock = ""
        self.query_source = ""
        self.started = time.time()
        self.finished: Optional[float] = None
        self.lock = threading.Lock()

    def summary(self, limit: int = 250) -> dict:
        with self.lock:
            ranked = rank([dict(r) for r in self.records], self.settings)
            failures = [
                {"name": r.get("name"), "error": r.get("error")}
                for r in self.records
                if not r.get("ok")
            ]
            return {
                "id": self.id,
                "status": self.status,
                "error": self.error,
                "done": self.done,
                "total": self.total,
                "elapsed": round((self.finished or time.time()) - self.started, 1),
                "query_molblock": self.query_molblock,
                "query_source": self.query_source,
                "n_failed": len(failures),
                "failures": failures[:25],
                "results": [
                    {k: v for k, v in r.items() if k != "molblock"} for r in ranked[:limit]
                ],
            }


JOBS: dict[str, Job] = {}
JOBS_LOCK = threading.Lock()


class Settings(BaseModel):
    n_confs: int = Field(5, ge=1, le=25)
    minimise: bool = True
    use_colour: bool = True
    opt_param: float = Field(0.5, ge=0.0, le=1.0)
    w_shape: float = Field(1.0, ge=0.0)
    w_colour: float = Field(0.5, ge=0.0)
    w_3d: float = Field(1.0, ge=0.0)
    w_property: float = Field(1.0, ge=0.0)
    combine_mode: str = "mean"
    profile_mode: str = "mean"
    prefilter: float = Field(0.0, ge=0.0, le=1.0)
    seed: int = 0xF00D
    profile: list[dict[str, Any]] = Field(default_factory=default_profile)


class AlignRequest(BaseModel):
    query: str
    library_id: Optional[str] = None
    library_text: Optional[str] = None
    settings: Settings = Field(default_factory=Settings)


def _run_job(job: Job, entries, ref_molblock: str) -> None:
    try:
        for rec in iter_results(entries, ref_molblock, job.settings, processes=N_PROC):
            with job.lock:
                job.done += 1
                mb = rec.pop("molblock", "")
                if mb:
                    job.poses[rec["idx"]] = mb
                job.records.append(rec)
        with job.lock:
            job.status = "done"
            job.finished = time.time()
    except Exception as exc:  # pragma: no cover - defensive
        with job.lock:
            job.status = "error"
            job.error = f"{type(exc).__name__}: {exc}"
            job.finished = time.time()


@app.get("/api/config")
def config() -> dict:
    return {
        "profile": default_profile(),
        "libraries": bundled_libraries(),
        "max_library": MAX_LIBRARY,
        "processes": N_PROC,
    }


@app.post("/api/jobs")
def create_job(req: AlignRequest) -> dict:
    try:
        ref, source = prepare_query(req.query)
    except ValueError as exc:
        raise HTTPException(400, str(exc))

    if req.library_text and req.library_text.strip():
        lib_text = req.library_text
    elif req.library_id:
        path = DATA / f"{req.library_id}.smi"
        if not path.exists() or path.parent != DATA:
            raise HTTPException(404, "Unknown library.")
        lib_text = path.read_text()
    else:
        raise HTTPException(400, "No library supplied.")

    entries = parse_library(lib_text)
    if not entries:
        raise HTTPException(400, "No molecules found in the library.")
    if len(entries) > MAX_LIBRARY:
        raise HTTPException(
            400,
            f"Library has {len(entries)} molecules; the cap is {MAX_LIBRARY}. "
            "Raise SP_MAX_LIBRARY if you mean it.",
        )

    settings = req.settings.model_dump()
    job = Job(uuid.uuid4().hex[:12], len(entries), settings)
    job.query_molblock = Chem.MolToMolBlock(ref)
    job.query_source = source
    with JOBS_LOCK:
        JOBS[job.id] = job
        for old_id, old in list(JOBS.items()):
            if old.finished and time.time() - old.finished > 3600:
                JOBS.pop(old_id, None)

    threading.Thread(
        target=_run_job, args=(job, entries, job.query_molblock), daemon=True
    ).start()
    return {"id": job.id, "total": job.total, "query_source": source}


def _job(job_id: str) -> Job:
    job = JOBS.get(job_id)
    if job is None:
        raise HTTPException(404, "Unknown job.")
    return job


@app.get("/api/jobs/{job_id}")
def job_status(job_id: str, limit: int = 250) -> dict:
    return _job(job_id).summary(limit=limit)


@app.get("/api/jobs/{job_id}/pose/{idx}", response_class=PlainTextResponse)
def job_pose(job_id: str, idx: int) -> str:
    job = _job(job_id)
    mb = job.poses.get(idx)
    if mb is None:
        raise HTTPException(404, "No pose for that molecule.")
    return mb


@app.get("/api/jobs/{job_id}/sdf")
def job_sdf(job_id: str, limit: int = 100):
    """Aligned poses of the top hits as an SDF, scores in the tags."""
    job = _job(job_id)
    ranked = rank([dict(r) for r in job.records], job.settings)[:limit]
    buf = io.StringIO()
    writer = Chem.SDWriter(buf)

    ref = Chem.MolFromMolBlock(job.query_molblock, removeHs=False)
    if ref is not None:
        ref.SetProp("_Name", "QUERY")
        ref.SetProp("role", "query")
        writer.write(ref)

    for r in ranked:
        mb = job.poses.get(r["idx"])
        if not mb:
            continue
        mol = Chem.MolFromMolBlock(mb)
        if mol is None:
            continue
        mol.SetProp("_Name", str(r.get("name", "")))
        mol.SetProp("rank", str(r.get("rank", "")))
        mol.SetProp("shape_tanimoto", f"{r.get('shape', 0):.4f}")
        mol.SetProp("colour_tanimoto", f"{r.get('colour', 0):.4f}")
        mol.SetProp("score_3d", f"{r.get('score_3d', 0):.4f}")
        mol.SetProp("property_score", f"{r.get('property_score', 0):.4f}")
        mol.SetProp("combined_score", f"{r.get('score', 0):.4f}")
        mol.SetProp("pareto_front", "1" if r.get("pareto") else "0")
        for k, v in (r.get("props") or {}).items():
            if v is not None:
                mol.SetProp(f"prop_{k}", str(v))
        writer.write(mol)
    writer.close()
    return PlainTextResponse(
        buf.getvalue(),
        media_type="chemical/x-mdl-sdfile",
        headers={
            "Content-Disposition": f'attachment; filename="aligned_{job_id}.sdf"'
        },
    )


@app.get("/api/jobs/{job_id}/csv")
def job_csv(job_id: str):
    import csv

    job = _job(job_id)
    ranked = rank([dict(r) for r in job.records], job.settings)
    prop_keys = list((ranked[0].get("props") or {}).keys()) if ranked else []
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(
        ["rank", "name", "smiles", "shape", "colour", "score_3d",
         "property_score", "combined_score", "pareto"] + prop_keys
    )
    for r in ranked:
        w.writerow(
            [r.get("rank"), r.get("name"), r.get("smiles"), r.get("shape"),
             r.get("colour"), r.get("score_3d"), r.get("property_score"),
             r.get("score"), 1 if r.get("pareto") else 0]
            + [(r.get("props") or {}).get(k) for k in prop_keys]
        )
    return PlainTextResponse(
        buf.getvalue(),
        media_type="text/csv",
        headers={"Content-Disposition": f'attachment; filename="hits_{job_id}.csv"'},
    )


class RGroupRequest(BaseModel):
    """Client-side scores travel with the request so the R-group summary
    reflects the weighting currently on screen."""

    scored: list[dict[str, Any]] = Field(default_factory=list)
    core: str = ""
    top: int = Field(25, ge=2, le=250)
    threshold: float = Field(0.8, ge=0.1, le=1.0)


@app.post("/api/jobs/{job_id}/rgroups")
def job_rgroups(job_id: str, req: RGroupRequest) -> dict:
    job = _job(job_id)
    by_idx = {r["idx"]: r for r in job.records if r.get("ok")}
    if req.scored:
        ordered = sorted(req.scored, key=lambda r: r.get("score") or 0, reverse=True)
        recs = []
        for r in ordered[: req.top]:
            base = by_idx.get(r.get("idx"))
            if not base:
                continue
            merged = dict(base)
            merged.update({k: r.get(k) for k in
                           ("rank", "shape", "colour", "score_3d",
                            "property_score", "score") if r.get(k) is not None})
            recs.append(merged)
    else:
        recs = rank([dict(r) for r in job.records], job.settings)[: req.top]
    if len(recs) < 2:
        raise HTTPException(400, "Need at least two hits to decompose.")
    return decompose(recs, core_smarts=req.core, threshold=req.threshold)


@app.get("/")
def index() -> FileResponse:
    return FileResponse(STATIC / "index.html")


app.mount("/static", StaticFiles(directory=STATIC), name="static")
