"""Scientific stage preparation, workers and conservative completion gates.

Only this module's run_task/collect methods invoke native scientific tools.
Native processes are delegated to common.run_native, which supplies audited,
immutable execution receipts. This module never submits queue jobs.
"""
from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from itertools import combinations
import hashlib
import json
import math
import re

import numpy as np

from . import common, gaussian_helpers as gaussian, xyz_helpers as xyz
from .resource_planner import stage_resources, check_runtime_pool

HARTREE_KCAL = 627.5094740631
STAGES = {"starts", "gentor", "md", "gfn0", "gfn2", "opt", "sp", "property"}


class DuplicateReviewRequired(common.NeedsReview):
    duplicate_review_pending = True


def _bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True,
                       allow_nan=False) + "\n").encode("utf-8")


def _immutable(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_symlink():
        raise common.WorkflowError("Refusing a symlink: " + str(path))
    if path.exists():
        if path.read_bytes() != data:
            raise common.NeedsReview("Prepared file changed: " + str(path))
    else:
        with path.open("xb") as stream:
            stream.write(data)


def _save_json(path, value):
    _immutable(path, _bytes(value))


def _manifest(paths):
    return {str(Path(p)): common.sha256(Path(p)) for p in paths}


def _check_manifest(values):
    for name, digest in values.items():
        path = Path(name)
        if not path.is_file() or path.is_symlink() or common.sha256(path) != digest:
            raise common.NeedsReview("Source or result checksum changed: " + name)


def _validated_upstream(project, stage):
    """Recheck the producer's frozen receipts before freezing a new consumer.

    Merely hashing the file as it exists now would bless a changed upstream
    result.  Native output receipts and the collection's source hashes are the
    evidence against which the current files must first agree.
    """
    folder = Path(project) / 'stages' / stage
    tasks = _existing_tasks(project, stage)
    if tasks is None:
        raise common.NeedsReview('Upstream frozen task manifest is missing: ' + stage)
    path = folder / 'result.json'
    result = common.read_json(path)
    if result.get('complete') is not True or not isinstance(result.get('sources'), dict) or not result['sources']:
        raise common.NeedsReview('Upstream stage lacks a complete frozen collection: ' + stage)
    sources = dict(result['sources'])
    for task in tasks:
        receipt = task_completion(project, stage, task)
        if receipt is None:
            raise common.NeedsReview('Upstream native completion receipt is missing: ' + stage + '/' + task['tag'])
        completion_sources = completion_manifest(project, task, receipt)
        if any(sources.get(name) != digest for name, digest in completion_sources.items()):
            raise common.NeedsReview('Upstream collection does not reference its frozen completion evidence: ' + stage)
        sources.update(receipt['outputs'])
    _check_manifest(result['sources'])
    state_file = Path(project) / 'state.json'
    if state_file.exists():
        state = common.read_json(state_file)
        entry = state.get('stages', {}).get(stage)
        if entry is not None:
            if entry.get('status') != 'COMPLETE' or entry.get('collection') != result:
                raise common.NeedsReview('Upstream collection differs from the confirmed workflow state: ' + stage)
            if entry.get('tasks_sha256') and common.sha256(folder / 'tasks.json') != entry['tasks_sha256']:
                raise common.NeedsReview('Upstream task manifest differs from its submitted receipt: ' + stage)
    return result, {str(Path(name).resolve()): digest for name, digest in sources.items()}


def _upstream_file(project, name, verified):
    path = common.project_path(project, name)
    if str(path) not in verified or common.sha256(path) != verified[str(path)]:
        raise common.NeedsReview('Upstream source is not covered by its original completion hashes: ' + str(path))
    return path


def _reference(project):
    return common.read_json(Path(project) / "structure.json")


def _geometry(frame, reference):
    return xyz.validate_coordinates(frame.coordinates, reference, symbols=frame.symbols)


def _require_geometry(frame, reference, context):
    report = _geometry(frame, reference)
    if not report["valid"]:
        raise common.NeedsReview("Geometry/atom mapping/stereochemistry requires review at " + context +
                                 ": " + json.dumps(report["errors"][:4]))
    return report


def _frozen_tasks(project, stage, tasks):
    path = Path(project) / "stages" / stage / "tasks.json"
    _save_json(path, tasks)
    return tasks


def _existing_tasks(project, stage):
    path = Path(project) / "stages" / stage / "tasks.json"
    if not path.is_file():
        return None
    tasks = common.read_json(path)
    if not isinstance(tasks, list) or [t["index"] for t in tasks] != list(range(len(tasks))) or not tasks:
        raise common.WorkflowError("Invalid/empty task list: " + str(path))
    from .recovery import active_task
    tasks = [active_task(project, stage, task) for task in tasks]
    for task in tasks:
        common.project_path(project, task["workdir"])
        _check_manifest(task["inputs"])
    return tasks


def _task(project, stage, index):
    tasks = _existing_tasks(project, stage)
    if tasks is None or not isinstance(index, int) or not 0 <= index < len(tasks):
        raise common.WorkflowError("Task index was not prepared")
    return tasks[index]


def _completed(project, task):
    path = common.project_path(project, task["workdir"]) / "completed.json"
    if not path.exists():
        return None
    result = common.read_json(path)
    if result.get("complete") is not True or result.get("exit_code") != 0 or result.get("inputs") != task["inputs"]:
        raise common.NeedsReview("Incomplete or mismatched completion receipt: " + str(path))
    _check_manifest(result["inputs"])
    _check_manifest(result["outputs"])
    return result


def _finish(project, task, output_paths, *, native, qc, **extra):
    result = {"complete": True, "exit_code": 0, "id": task["tag"],
              "inputs": task["inputs"], "outputs": _manifest(output_paths),
              "native": native, "qc": qc, **extra}
    _save_json(common.project_path(project, task["workdir"]) / "completed.json", result)
    return result


def task_completion(project, stage, task):
    """Native receipt or explicitly external evidence; never forge a receipt."""
    if stage == 'opt':
        from . import manual_opt
        external = manual_opt.accepted_task(project, task)
        if external is not None:
            return dict(external, complete=True, origin='external_manual',
                        outputs=external['sources'])
    return _completed(project, task)


def completion_manifest(project, task, receipt):
    if receipt.get('origin') == 'external_manual':
        return dict(receipt['sources'])
    return _manifest([common.project_path(project, task['workdir'])/'completed.json'])


def gaussian_input(route, symbols, coordinates, *, charge, multiplicity, cores, memory_GB,
                   checkpoint="calculation.chk", title="NEFlow conformer"):
    """Explicit-coordinate input, without optional SCF/grid overrides."""
    if not route.startswith("#") or any(c in route for c in "\n\r%"):
        raise common.WorkflowError("A Gaussian route must be one complete line")
    if re.search(r"\b(?:scf\s*=\s*(?:\([^)]*\b(?:xqc|qc)\b|(?:xqc|qc)\b)|"
                 r"(?:int|integral)\s*=|geom\s*=\s*(?:allcheck|check))", route, re.I):
        raise common.WorkflowError("Forbidden SCF/grid override or checkpoint geometry route")
    if len(symbols) != len(coordinates) or not symbols:
        raise common.WorkflowError("Coordinates and symbols differ")
    rows = []
    for symbol, coordinate in zip(symbols, coordinates):
        if len(coordinate) != 3 or any(not math.isfinite(float(v)) for v in coordinate):
            raise common.WorkflowError("Malformed coordinates")
        rows.append(symbol + " " + " ".join(f"{float(v):.10f}" for v in coordinate))
    if not isinstance(charge, int) or not isinstance(multiplicity, int) or multiplicity < 1:
        raise common.WorkflowError("Charge and multiplicity must be explicit integers")
    return (f"%nprocshared={cores}\n%mem={memory_GB}GB\n%chk={checkpoint}\n{route}\n\n"
            f"{title}\n\n{charge} {multiplicity}\n" + "\n".join(rows) + "\n\n")


def _md_input(config):
    s = config["sampling"]
    return ("$md\n" + "\n".join(f" {key}={s[source]}" for key, source in
            [("temp", "temperature_K"), ("time", "time_ps"), ("dump", "dump_fs"),
             ("step", "step_fs"), ("hmass", "hmass"), ("shake", "shake")]) + "\n$end\n")


def _set_setting(text, key, value):
    pattern = r"(?m)^(\s*)" + re.escape(key) + r"\s*=.*$"
    replacement = f"  {key}= {value}"
    if re.search(pattern, text):
        return re.sub(pattern, lambda match: replacement, text)
    return text.rstrip() + "\n" + replacement + "\n"


def _prepare_gfn(project, stage, config):
    from .search_runtime import options
    reference = _reference(project)
    search = options(config)
    folder = Path(project) / "stages" / stage
    folder.mkdir(parents=True, exist_ok=True)
    frames, origins, input_sources = [], [], []
    if stage == "gfn0":
        upstream = Path(project) / "stages/md/result.json"
        result, verified = _validated_upstream(project, 'md')
        source = _upstream_file(project, result["trajectory"], verified)
        frames = xyz.read_xyz(source)
        origins = result.get("candidate_provenance", [{"kind":"md", "frame":i} for i in range(1,len(frames)+1)])
        input_sources.extend([upstream, source])
    else:
        required = []
        if search['mode'] in ('md', 'hybrid'):
            required.append(('gfn0','cluster_xyz'))
        if search['mode'] in ('gentor', 'hybrid'):
            required.append(('gentor','trajectory'))
        for branch, key in required:
            upstream=Path(project)/'stages'/branch/'result.json'
            result, verified = _validated_upstream(project, branch)
            if not result.get('complete'):
                raise common.WorkflowError('Required source branch is incomplete: '+branch)
            source=_upstream_file(project,result[key],verified); batch=xyz.read_xyz(source)
            if branch=='gfn0':
                mapping=result['representative_provenance']
                batch_origins=[{'kind':'gfn0_representative','cluster_ordinal':i+1,
                                'representative_provenance':mapping[i]} for i in range(len(batch))]
            else:
                batch_origins=result['candidate_provenance']
            if len(batch_origins)!=len(batch):
                raise common.NeedsReview('Source candidate provenance count differs: '+branch)
            frames.extend(batch);origins.extend(batch_origins);input_sources.extend([upstream,source])
    if not result.get("complete") or len(origins)!=len(frames):
        raise common.WorkflowError("Upstream stage or provenance is incomplete")
    if not frames:
        raise common.WorkflowError("No conformers to optimize")
    source_ordinals = list(range(1, len(frames)+1))
    if stage == 'gfn0':
        from . import md_frame_screen
        frames, origins, source_ordinals, screening_paths = md_frame_screen.prepare(
            project, frames, origins, reference,
            _manifest([*input_sources, Path(project)/'structure.json', Path(project)/'config.json']),
            geometry=_geometry)
        input_sources.extend(screening_paths)
    else:
        # GFN2 receives already optimized/accepted candidates: never silently
        # discard failed optimized conformers under the raw-MD filter policy.
        screening = []
        for index, frame in enumerate(frames, 1):
            report = _geometry(frame, reference)
            if not report['valid']:
                screening.append({'source_ordinal': index, 'errors': report['errors']})
        common.atomic_json(folder/'input_geometry_screen.json',
                           {'count': len(frames), 'invalid': screening,
                            'thresholds': asdict(xyz.GeometryThresholds())})
        if screening:
            raise common.NeedsReview('Invalid sampled geometries preserved for review; no silent exclusion: ' + str(folder))
    _save_json(folder/'input_sources.json', {'candidate_provenance':origins,
        'source_sha256':_manifest(input_sources), 'common_refinement':'GFN2 GBSA '+config['solvent']['xtb'] if stage=='gfn2' else 'GFN0'})
    root = Path(config["workspace_root"])
    template = root / "templates" / config["workflow"].upper() / ("step2" if stage == "gfn0" else "step3") / "settings.ini"
    settings = template.read_text(encoding="utf-8-sig")
    args = f"--gfn {0 if stage == 'gfn0' else 2}"
    if stage == "gfn2":
        args += " --gbsa " + config["solvent"]["xtb"]
    args += f" --chrg {config['charge']} --uhf {config['multiplicity'] - 1}"
    for key, value in [("iprog", "4"), ("ngeom", "0"), ("itask", "0"), ("iappend", "0"),
                       ("freeze", "0"), ("ipause", "0"), ("distmax", "999"),
                       ("ibkout", "1"), ("xtb_arg", '"' + args + '"')]:
        settings = _set_setting(settings, key, value)
    count = min(int(config["resources"]["chunks"]), len(frames))
    tasks = []
    for i in range(count):
        start, end = math.floor(i * len(frames) / count), math.floor((i + 1) * len(frames) / count)
        cwd = folder / f"chunk_{i:03d}"
        _immutable(cwd / "traj.xyz", xyz.format_xyz(frames[start:end]).encode("utf-8"))
        _immutable(cwd / "settings.ini", settings.encode("utf-8"))
        tasks.append({"index": i, "tag": f"chunk_{i:03d}", "workdir": str(cwd),
                      "input_count": end-start, "source_ordinals": source_ordinals[start:end],
                      "candidate_provenance":origins[start:end],
                      "inputs": _manifest([cwd / "traj.xyz", cwd / "settings.ini", *input_sources, folder/'input_sources.json', template,
                                           Path(project) / "config.json", Path(project) / "structure.json"]),
                      "raw_output_backup": "Molclus ibkout=1; native backup files retained"})
    return tasks


def prepare(project: Path, stage: str):
    project = Path(project)
    config = common.load_config(project)
    if stage == "thermo":
        from . import post
        return post.prepare(project, stage)
    if stage not in STAGES:
        raise common.WorkflowError("Unknown stage: " + stage)
    existing = _existing_tasks(project, stage)
    if existing is not None:
        return existing
    folder = project / "stages" / stage
    folder.mkdir(parents=True, exist_ok=True)
    if stage in ('gentor','starts'):
        from . import search_runtime
        tasks=search_runtime.prepare(project,stage,config)
    elif stage == "md":
        from .search_runtime import options
        search=options(config)
        if search['md_starts']==3:
            upstream=project/'stages/starts/result.json'
            prepared, verified = _validated_upstream(project, 'starts')
            if prepared.get('complete') is not True or len(prepared.get('starts',[]))!=3:
                raise common.NeedsReview('Three distinct preoptimized MD starts are not ready')
            inputs=[(_upstream_file(project,row['file'],verified),row) for row in prepared['starts']]
        else:
            upstream=None; inputs=[(project/'inputs/start.xyz',{'id':'run','origin':{'kind':'original'}})]
        tasks=[]
        for index,(start,origin) in enumerate(inputs):
            tag=origin['id'];cwd=folder/tag;frames=xyz.read_xyz(start)
            if len(frames)!=1:raise common.WorkflowError('MD requires one geometry per starting file')
            _require_geometry(frames[0], _reference(project), 'initial MD structure '+tag)
            _immutable(cwd/'md.inp',_md_input(config).encode('utf-8'))
            tasks.append({'index':index,'tag':tag,'workdir':str(cwd),'start_file':str(start),
                          'preoptimized_start':upstream is not None,'start_origin':origin,
                          'inputs':_manifest([start,cwd/'md.inp',project/'config.json',project/'structure.json',*([upstream] if upstream else [])])})
    elif stage in {"gfn0", "gfn2"}:
        tasks = _prepare_gfn(project, stage, config)
    else:
        upstream = project / ("stages/gfn2/selected.json" if stage == "opt" else "stages/opt/retained.json")
        _, verified = _validated_upstream(project, 'gfn2' if stage == 'opt' else 'opt')
        upstream = _upstream_file(project, upstream, verified)
        source = common.read_json(upstream)
        if source.get("complete") is not True or not source.get("conformers"):
            raise common.WorkflowError("No validated input conformers")
        resource = (stage_resources(config, stage) if 'stage_profiles' in config['resources']
                    else {'cores': config['resources']['gaussian_cores'],
                          'gaussian_mem_GB': config['resources']['gaussian_mem_GB']})
        route_key = {"opt": "opt_route", "sp": "sp_route", "property": "property_route"}[stage]
        if stage == 'property' and config['workflow'] == 'ecd':
            from .profiles import property_methods
            methods = property_methods(config)
        else:
            methods = [{'id': None, 'label': None, 'route': config['methods'][route_key]}]
        tasks = []
        for method in methods:
            route = method['route']
            for conformer in source["conformers"]:
                identifier = conformer["id"]
                if not re.fullmatch(r"conf\d{4,}", identifier):
                    raise common.WorkflowError("Unsafe conformer id")
                tag = method['id'] + '__' + identifier if len(methods) > 1 else identifier
                cwd = folder / method['id'] / identifier if len(methods) > 1 else folder / identifier
                text = gaussian_input(route, conformer["symbols"], conformer["coordinates_A"],
                                      charge=config["charge"], multiplicity=config["multiplicity"],
                                      cores=resource["cores"],
                                      memory_GB=resource["gaussian_mem_GB"],
                                      checkpoint="calculation.chk", title=f"NEFlow {config['name']} {tag} {stage}")
                _immutable(cwd / "input.gjf", text.encode("utf-8"))
                task = {"index": len(tasks), "tag": tag, "workdir": str(cwd), "route": route,
                        "source_conformer": conformer, "input_sha256": common.sha256(cwd / "input.gjf"),
                        "inputs": _manifest([cwd / "input.gjf", upstream, project / "config.json", project / "structure.json"])}
                if method['id'] is not None:
                    task.update(conformer_id=identifier, functional_id=method['id'], functional_label=method['label'])
                tasks.append(task)
    return _frozen_tasks(project, stage, tasks)


def expected_modes(coordinates):
    coordinates = np.asarray(coordinates, dtype=float)
    if len(coordinates) < 2:
        return 0
    rank = np.linalg.matrix_rank(coordinates - coordinates.mean(axis=0), tol=1e-7)
    return 3 * len(coordinates) - (5 if rank <= 1 else 6)


def route_chain_valid(parsed, requested, stage):
    normalize = lambda value: re.sub(r"\s+", "", str(value or "")).lower()
    routes = [section.get("route") for section in parsed.get("routes", [])]
    if not routes or normalize(routes[0]) != normalize(requested) or normalize(routes[-1]) != normalize(parsed.get("route")):
        return False
    if stage != "opt":
        return len(routes) == 1
    if len(routes) == 1:
        return True
    if len(routes) != 2:
        return False
    method = re.search(r"(?:^|\s)([\w-]+)/(\S+)", requested)
    if not method:
        return False
    model = (method.group(1) + "/" + method.group(2)).lower()
    # Native route echoes may wrap inside a token (e.g. "Fre q").
    # Match the entire compact echo against this finite inherited-job grammar;
    # unknown suffixes or extra scientific options must never be ignored.
    mandatory = {"geom=allcheck", "guess=tcheck", "scrf=check", "genchk", "freq"}
    vocabulary = {word: word for word in mandatory}
    vocabulary.update({word: "model" for word in (model, "r"+model, "u"+model)})
    dispersion = re.search(r"(?:empiricaldispersion|em)\s*=\s*(\w+)", requested, re.I)
    if dispersion:
        value = dispersion.group(1).lower()
        vocabulary.update({"em="+value: "dispersion", "empiricaldispersion="+value: "dispersion"})
    text = re.sub(r"^#[pnt]?", "", normalize(routes[1]))
    words = sorted(vocabulary, key=len, reverse=True)
    counts = {}
    position = 0
    while position < len(text):
        word = next((word for word in words if text.startswith(word, position)), None)
        if word is None:
            return False
        kind = vocabulary[word]
        counts[kind] = counts.get(kind, 0) + 1
        position += len(word)
    return (all(counts.get(word, 0) == 1 for word in mandatory)
            and counts.get("model", 0) == 1 and counts.get("dispersion", 0) <= 1)


def gaussian_qc(parsed, reference, config, task, stage):
    symbols = [a["element"] for a in sorted(reference["atoms"], key=lambda a: a["original_id"])]
    issues = []
    if not parsed.get("success") or not parsed.get("final_job_success") or parsed.get("error_termination_count", 0):
        issues.append("Gaussian did not finish its final requested job normally")
    if parsed.get("charge") != config["charge"] or parsed.get("multiplicity") != config["multiplicity"]:
        issues.append("Charge/spin mismatch")
    if parsed.get("elements") != symbols or parsed.get("atom_ids") != list(range(1, len(symbols)+1)):
        issues.append("Atom count/order/mapping mismatch")
    if not parsed.get("coordinates_usable_as_completed_result"):
        issues.append("No complete geometry belonging to the final native Gaussian job")
    if not route_chain_valid(parsed, task["route"], stage):
        issues.append("Unexpected Gaussian route chain")
    energy = parsed.get("final_scf_energy_hartree")
    if isinstance(energy, bool) or not isinstance(energy, (float, int)) or not math.isfinite(energy):
        issues.append("Missing finite accepted electronic energy")
    coordinates = parsed.get("final_coordinates_A", [])
    geometry = xyz.validate_coordinates(coordinates, reference, symbols=parsed.get("elements", []))
    if not geometry["valid"]:
        issues.append("Geometry or stereochemistry changed")
    frequencies = parsed.get("frequencies_cm1", [])
    if stage == "opt":
        count = expected_modes(coordinates) if len(coordinates) == len(symbols) else -1
        if len(frequencies) != count or any(not math.isfinite(f) or f <= 0 for f in frequencies):
            issues.append("Wrong frequency count or nonpositive/nonfinite vibrational mode")
        if not parsed.get("frequencies_usable_as_completed_result"):
            issues.append("Frequency result is not complete")
    else:
        if geometry["valid"]:
            rmsd, transform = xyz.kabsch_rmsd(task["source_conformer"]["coordinates_A"], coordinates,
                                             return_transform=True)
            transformed = np.asarray(task["source_conformer"]["coordinates_A"]) @ np.asarray(transform["rotation"]) + np.asarray(transform["translation"])
            maximum = float(np.linalg.norm(transformed - np.asarray(coordinates), axis=1).max())
            geometry["input_geometry_agreement"] = {"rmsd_A": rmsd, "max_displacement_A": maximum}
            if maximum > 1e-5:
                issues.append("Fixed optimized geometry changed")
        if stage == "property" and config["workflow"] == "nmr":
            rows = parsed.get("nmr_isotropic_rows", [])
            if ([r.get("atom_id") for r in rows] != list(range(1, len(symbols)+1)) or
                    [r.get("element") for r in rows] != symbols or
                    any(not isinstance(r.get("isotropic_ppm"), (int,float)) or not math.isfinite(r["isotropic_ppm"]) for r in rows)):
                issues.append("Incomplete or mismatched shielding rows")
    return {"passed": not issues, "issues": issues, "geometry": geometry, "frequency_count": len(frequencies)}


def _run_gaussian(project, stage, task, config):
    cwd = Path(task["workdir"])
    native = common.run_native(project, stage, task["tag"],
                               [str(Path(config["workspace_root"])/"bin/gaussian16")], cwd,
                               stdin_path=cwd/"input.gjf", stdout_path=cwd/"gaussian.log",
                               timeout=int((stage_resources(config, stage)["walltime_hours"] if "stage_profiles" in config["resources"] else config["resources"]["walltime_hours"])*3600-120))
    parsed = gaussian.parse_gaussian(cwd/"gaussian.log", cclib_fallback=False)
    qc = gaussian_qc(parsed, _reference(project), config, task, stage)
    if stage == "property" and config["workflow"] == "ecd":
        requested = re.search(r"nstates\s*=\s*(\d+)", task["route"], re.I)
        expected = int(requested.group(1)) if requested else 3
        text = (cwd/"gaussian.log").read_text(errors="replace")
        states = sorted(set(map(int,re.findall(r"^\s*Excited State\s+(\d+)\s*:", text, re.M))))
        qc["excited_state_indices"] = states
        if states != list(range(1, expected+1)):
            qc["passed"] = False
            qc["issues"].append("Missing/incomplete requested TD states")
    parsed["neflow_qc"] = qc
    common.atomic_json(cwd/"parsed.json", parsed)
    if not qc["passed"]:
        raise common.NeedsReview(f"{stage} {task['tag']} native QC failed: " + "; ".join(qc["issues"]))
    return _finish(project, task, [cwd/"gaussian.log",cwd/"parsed.json"], native=native, qc=qc,
                   input_sha256=task["input_sha256"], output_sha256=common.sha256(cwd/"gaussian.log"),
                   output=str(cwd/"gaussian.log"), log=str(cwd/"gaussian.log"))


def run_task(project: Path, stage: str, index: int):
    if stage == "thermo":
        from . import post
        return post.run_task(project, stage, index)
    config = common.load_config(project)
    task = _task(project, stage, index)
    with common.locked(project, "worker_"+stage+"_"+task["tag"]):
        old = task_completion(project, stage, task)
        if old is not None:
            return old
        _check_manifest(task["inputs"])
        if stage in {"opt", "sp", "property"}:
            try:
                result = _run_gaussian(project, stage, task, config)
            except Exception as exc:
                if stage == 'opt':
                    common.atomic_json(Path(task['workdir'])/'failure.json',
                        {'error':type(exc).__name__+': '+str(exc), 'stage':stage, 'tag':task['tag']})
                    from . import opt_repair
                    opt_repair.inspect(project)
                raise
            if stage == 'opt':
                from . import opt_repair
                opt_repair.inspect(project)
            return result
        if stage in ('gentor','starts'):
            from . import search_runtime
            return search_runtime.run_task(project,stage,task,config)
        cwd = Path(task["workdir"])
        root = Path(config["workspace_root"])
        if stage == "md":
            native = common.run_native(project, stage, task["tag"],
                        [str(root/"bin/xtb"),task.get('start_file',str(Path(project)/"inputs/start.xyz")),"--input","md.inp",
                         "--md" if task.get('preoptimized_start') else "--omd","--gfn","0","--chrg",str(config["charge"]),"--uhf",str(config["multiplicity"]-1)],
                        cwd, stdout_path=cwd/"md.out", timeout=int((stage_resources(config, stage)["walltime_hours"] if "stage_profiles" in config["resources"] else config["resources"]["walltime_hours"])*3600-120))
            frames = xyz.read_xyz(cwd/"xtb.trj")
            expected = int(round(config["sampling"]["time_ps"]*1000/config["sampling"]["dump_fs"]))
            text = (cwd/"md.out").read_text(errors="replace")
            times = re.findall(r"MD time\s*/\s*ps\s*:\s*([\d.]+)",text,re.I)
            valid = (len(frames)>=expected-1 and (cwd/"xtbmdok").is_file() and
                     "normal exit of md()" in text.lower() and times and
                     abs(float(times[-1])-float(config["sampling"]["time_ps"]))<.011)
            qc = {"passed":bool(valid),"observed_frames":len(frames),"expected_frames":expected,
                  "native_md_time_ps":float(times[-1]) if times else None}
            if not valid:
                common.atomic_json(cwd/"qc_failed.json",qc)
                raise common.NeedsReview("MD did not prove completion of the full configured sampling")
            return _finish(project,task,[cwd/"xtb.trj",cwd/"md.out",cwd/"xtbmdok"],native=native,qc=qc,
                           trajectory=str(cwd/"xtb.trj"))
        if stage not in {"gfn0","gfn2"}:
            raise common.WorkflowError("Unknown worker stage")
        native = common.run_native(project,stage,task["tag"],[str(root/"bin/molclus")],cwd,
                                   stdout_path=cwd/"molclus.stdout",timeout=int((stage_resources(config, stage)["walltime_hours"] if "stage_profiles" in config["resources"] else config["resources"]["walltime_hours"])*3600-120))
        frames = xyz.read_xyz(cwd/"isomers.xyz")
        text = (cwd/"molclus.stdout").read_text(errors="replace")
        converged = text.count("Writing the converged geometry and energy to isomers.xyz")
        failures = []
        for ordinal,frame in enumerate(frames,1):
            report = _geometry(frame,_reference(project))
            if not report["valid"] or frame.energy_hartree is None:
                failures.append({"ordinal":ordinal,"errors":report["errors"],"energy":frame.energy_hartree})
        qc = {"passed":len(frames)==task["input_count"] and converged==task["input_count"] and not failures,
              "expected":task["input_count"],"observed":len(frames),"native_converged_records":converged,"invalid":failures}
        if not qc["passed"]:
            common.atomic_json(cwd/"qc_failed.json",qc)
            raise common.NeedsReview("Molclus result count/convergence/geometry check failed")
        return _finish(project,task,[cwd/"isomers.xyz",cwd/"molclus.stdout"],native=native,qc=qc)


def _invariant_heavy_distance_rmsd(a, b):
    """Screen for possible atom permutations; this never proves equivalence.

    Distances are sorted within element-pair classes so a ring atom exchange
    cannot hide a possible duplicate from fixed-map RMSD. Homometric structures
    and OH rotamers can pass this screen: they require an explicit review too.
    """
    def distances(conformer):
        coordinates = np.asarray(conformer["coordinates_A"], dtype=float)
        symbols = conformer["symbols"]
        groups = {}
        for i, j in combinations([k for k, s in enumerate(symbols) if s != "H"], 2):
            key = tuple(sorted((symbols[i], symbols[j])))
            groups.setdefault(key, []).append(float(np.linalg.norm(coordinates[i]-coordinates[j])))
        return {key: sorted(values) for key, values in groups.items()}
    da, db = distances(a), distances(b)
    if set(da) != set(db) or any(len(da[key]) != len(db[key]) for key in da):
        return math.inf
    differences = [x-y for key in sorted(da) for x, y in zip(da[key], db[key])]
    return math.sqrt(sum(value*value for value in differences)/len(differences)) if differences else 0.


def validate_cluster_representatives(clusters, optimized):
    """An isostat representative must preserve an actual optimized frame.

    isostat selects geometries, it must not generate a new geometry or change
    its energy. Tolerances allow only the native XYZ output rounding. The
    returned provenance retains every matching source ordinal for traceability.
    """
    if not clusters or len(clusters) > len(optimized):
        raise common.NeedsReview("Invalid isostat representative count")
    provenance = []
    for ordinal, cluster in enumerate(clusters, 1):
        matches = []
        for source_ordinal, frame in enumerate(optimized, 1):
            if cluster.symbols != frame.symbols or cluster.energy_hartree is None or frame.energy_hartree is None:
                continue
            if (abs(cluster.energy_hartree-frame.energy_hartree) <= 5e-7 and
                    float(np.abs(cluster.coordinates-frame.coordinates).max()) <= 5e-6):
                matches.append(source_ordinal)
        if not matches:
            raise common.NeedsReview("isostat representative differs from all optimized input frames: " + str(ordinal))
        provenance.append({"cluster_ordinal": ordinal, "optimized_source_ordinals": matches})
    return provenance


def duplicate_review(conformers, reference, selection, decisions=None):
    """All-pair evidence and explicit/manual decisions (historical API)."""
    excluded = [h for group in reference.get("methyl_groups",[]) for h in group["hydrogen_atom_ids"]]
    pairs, candidates = [], []
    for a,b in combinations(conformers,2):
        delta = abs(a["energy_hartree"]-b["energy_hartree"])*HARTREE_KCAL
        rmsd = xyz.kabsch_rmsd(a["coordinates_A"],b["coordinates_A"],symbols=a["symbols"],exclude_indices=excluded)
        heavy = xyz.kabsch_rmsd(a["coordinates_A"],b["coordinates_A"],symbols=a["symbols"],heavy_only=True)
        invariant = _invariant_heavy_distance_rmsd(a,b)
        fa,fb = a["frequencies_cm1"],b["frequencies_cm1"]
        fdiff = max((abs(x-y) for x,y in zip(fa,fb)),default=0.) if len(fa)==len(fb) else math.inf
        pair = {"conf_ids":[a["id"],b["id"]],"energy_gap_kcal_mol":delta,
                "fixed_map_nonmethyl_rmsd_A":rmsd,"heavy_rmsd_A":heavy,
                "element_pair_sorted_heavy_distance_rmsd_A":invariant if math.isfinite(invariant) else None,
                "max_frequency_difference_cm1":fdiff if math.isfinite(fdiff) else None}
        close = delta < selection["duplicate_energy_kcal"]
        pair["requires_review"] = bool(close and (rmsd < selection["dft_rmsd_A"] or
                                      invariant < selection["dft_rmsd_A"] or
                                      (delta < min(.001,selection["duplicate_energy_kcal"]) and fdiff<.5)))
        pair['merge_supported'] = bool(close and rmsd < selection['dft_rmsd_A'])
        pair['identity_evidence'] = ('fixed_original_map_geometry_and_energy' if pair['merge_supported']
                                     else 'screen_only_not_equivalence_proof')
        pairs.append(pair)
        if pair["requires_review"]:candidates.append(pair)
    signature = hashlib.sha256(_bytes([{k:c[k] for k in ["id","opt_log_sha256","energy_hartree"]} for c in conformers])).hexdigest()
    edges, retained_pairs, pending, applied = {},set(),[],[]
    entries = {}
    if decisions is not None:
        if decisions.get("source_signature") != signature:
            raise common.NeedsReview("Duplicate review decisions do not match current optimized outputs")
        for item in decisions.get("decisions",[]):
            ids = item.get("conf_ids",[])
            if len(ids)!=2 or len(set(ids))!=2 or not item.get("reason") or not item.get("reviewed_by"):
                raise common.NeedsReview("Duplicate decisions need ids, reason and reviewer")
            key=frozenset(ids)
            if key in entries:raise common.NeedsReview("Repeated duplicate pair decision")
            entries[key]=item
        known={frozenset(p["conf_ids"]) for p in candidates}
        if not set(entries)<=known:raise common.NeedsReview("Decision contains a pair not flagged by this review")
    for pair in candidates:
        key=frozenset(pair["conf_ids"]);item=entries.get(key)
        if item is None:pending.append(pair);continue
        action=item.get("action")
        if action=="retain_both":retained_pairs.add(key)
        elif action=="merge":
            representative=item.get("representative")
            if representative not in key:raise common.NeedsReview("Representative must be one member of the pair")
            duplicate=next(c for c in key if c!=representative)
            edges.setdefault(duplicate,set()).add(representative)
        else:raise common.NeedsReview("Unknown duplicate decision action")
        applied.append(item)
    def resolve(identifier, seen=None):
        seen=set() if seen is None else set(seen)
        if identifier in seen:raise common.NeedsReview("Cyclic duplicate decisions")
        if identifier not in edges:return identifier
        seen.add(identifier)
        roots={resolve(i,seen) for i in edges[identifier]}
        if len(roots)!=1:raise common.NeedsReview("Conflicting duplicate representatives")
        return next(iter(roots))
    drop={identifier:resolve(identifier) for identifier in edges}
    evidence={frozenset(p['conf_ids']):p for p in pairs}
    for identifier,representative in drop.items():
        proof=evidence.get(frozenset((identifier,representative)))
        if not proof or not proof['merge_supported']:
            raise common.NeedsReview('Merge lacks direct fixed-original-map evidence for final representative: '
                                     +identifier+' -> '+representative)
    for pair in retained_pairs:
        if len({resolve(i) for i in pair})!=2:raise common.NeedsReview("Retain-both decision conflicts with merges")
    report={"source_signature":signature,"all_pair_comparisons":pairs,"pending":pending,
            "applied_decisions":applied,"duplicates":[{"duplicate":i,"representative":resolve(i)} for i in sorted(drop)],
            "retained_ids":[c["id"] for c in conformers if c["id"] not in drop],"complete":not pending,
            "automatic_atom_permutations":False,"excluded_methyl_H_ids":excluded}
    report["invariant_distance_screen_is_equivalence_proof"] = False
    return report


def automatic_duplicate_review(conformers, reference, selection, decisions=None):
    """Retain the lowest-energy original ID using direct fixed-map evidence.

    A distance-screen hit alone is never equivalence proof. Unproven pairs are
    retained and disclosed, rather than stopping an otherwise valid ensemble.
    Existing explicit decisions remain authoritative. The ordinary scientific
    QC gates run before this function and are never waived by this policy.
    """
    known = {c['id']: c for c in conformers}
    if len(known) != len(conformers) or any(not math.isfinite(c['energy_hartree']) for c in conformers):
        raise common.NeedsReview('Invalid conformer identity or energy in automatic duplicate handling')
    report = duplicate_review(conformers, reference, selection, decisions)
    evidence = {frozenset(p['conf_ids']): p for p in report['all_pair_comparisons']}
    drop = {r['duplicate']: r['representative'] for r in report['duplicates']}
    # Do not rewrite a historical user's merge/retain decision. Automatic
    # selection acts on the remaining uncommitted candidates only.
    explicit = {i for item in report['applied_decisions'] for i in item['conf_ids']}
    selected = []
    for identifier in sorted(set(known) - explicit, key=lambda i: (known[i]['energy_hartree'], i)):
        representative = next((r for r in selected
            if evidence[frozenset((identifier, r))]['merge_supported']), None)
        if representative is None:
            selected.append(identifier)
        else:
            drop[identifier] = representative
    # Every discarded member has direct proof against its final representative;
    # never turn an A~B~C chain into an unsupported A~C merge.
    for identifier, representative in drop.items():
        if representative in drop or not evidence[frozenset((identifier, representative))]['merge_supported']:
            raise common.NeedsReview('Automatic duplicate representative lacks direct evidence')
    automatic, warnings = [], []
    for pair in report['pending']:
        a, b = pair['conf_ids']
        ra, rb = drop.get(a, a), drop.get(b, b)
        item = {'conf_ids': pair['conf_ids'], 'reviewed_by': 'NEFlow automatic deduplication',
                'decision_origin': 'automatic', 'energy_quantity': 'optimized electronic energy / Hartree'}
        if ra == rb:
            item.update(action='merge' if ra in (a, b) else 'same_representative', representative=ra,
                reason='Geometry under fixed atom numbering and optimization electronic energies support merging. The lower-energy conformer keeps its original identifier, with ties resolved by identifier order')
        else:
            reason = ('A recorded manual decision takes precedence. Remaining screened candidates are retained separately' if {a, b} & explicit else
                      'Screening flagged this pair. Both conformers are retained because equivalence under fixed atom mapping was not established' if not pair['merge_supported'] else
                      'Both conformers are retained because direct evidence of equivalence to the same lowest-energy representative is missing')
            item.update(action='retain_both', reason=reason)
            warnings.append({'conf_ids': pair['conf_ids'], 'reason': reason})
        automatic.append(item)
    report.update(complete=True, pending=[],
        applied_decisions=report['applied_decisions'] + automatic,
        duplicates=[{'duplicate': i, 'representative': drop[i]} for i in sorted(drop)],
        retained_ids=[c['id'] for c in conformers if c['id'] not in drop],
        duplicate_policy='automatic_direct_fixed_map_lowest_opt_energy',
        original_conformer_count=len(conformers), automatic_decisions=automatic,
        retained_screening_candidates=warnings,
        sampling_count_used_as_degeneracy=False,
        representative_identifiers_renamed=False)
    return report


def collect(project: Path, stage: str):
    if stage == "thermo":
        from . import post
        return post.collect(project,stage)
    config = common.load_config(project)
    tasks = _existing_tasks(project,stage)
    if tasks is None:raise common.WorkflowError("Stage was not prepared")
    done=[]
    for task in tasks:
        result=task_completion(project,stage,task)
        if result is None:raise common.NeedsReview("Native task lacks scientific completion receipt: "+task["tag"])
        done.append(result)
    folder=Path(project)/"stages"/stage
    existing=folder/"result.json"
    if existing.is_file():
        result=common.read_json(existing)
        if result.get("complete") is not True:raise common.NeedsReview("Partial frozen stage result")
        _check_manifest(result["sources"])
        return result
    sources={}
    for task, receipt in zip(tasks, done):
        sources.update(completion_manifest(project, task, receipt))
    if stage in ('gentor','starts'):
        from . import search_runtime
        result=search_runtime.collect(project,stage,tasks,done,sources)
    elif stage=="md":
        if 'stage_profiles' in config['resources']:
            check_runtime_pool(config, atom_count=len(_reference(project)['atoms']),
                               candidate_count=sum(x['qc'].get('observed_frames',0) for x in done))
        frames=[];origins=[]
        for task,receipt in zip(tasks,done):
            batch=xyz.read_xyz(receipt['trajectory']);frames.extend(batch)
            origins.extend({'kind':'md','start_id':task['tag'],'start_origin':task.get('start_origin',{'kind':'original'}),
                            'trajectory':receipt['trajectory'],'frame':i} for i in range(1,len(batch)+1))
        _immutable(folder/'trajectory.xyz',xyz.format_xyz(frames).encode())
        sources.update(_manifest([folder/'trajectory.xyz']))
        result={'complete':True,'sources':sources,'trajectory':str(folder/'trajectory.xyz'),
                'qc':{**(done[0]['qc'] if len(done)==1 else {}),
                      'passed':all(x['qc']['passed'] for x in done),'trajectory_count':len(done),
                      'expected_frames':sum(x['qc'].get('expected_frames',0) for x in done),
                      'native_total_time_ps':sum(x['qc'].get('native_md_time_ps',0) or 0 for x in done),
                      'observed_frames':len(frames),'per_trajectory':[x['qc'] for x in done]},'candidate_provenance':origins}
    elif stage in {"gfn0","gfn2"}:
        if 'stage_profiles' in config['resources']:
            check_runtime_pool(config, atom_count=len(_reference(project)['atoms']),
                               candidate_count=sum(t['input_count'] for t in tasks))
        frames=[]
        for task in tasks:frames.extend(xyz.read_xyz(Path(task["workdir"])/"isomers.xyz"))
        _immutable(folder/"isomers.xyz",xyz.format_xyz(frames).encode("utf-8"))
        selection=config["selection"]
        stdin=(f"\n{selection['isostat_energy_kcal']}\n{selection['isostat_geometry_A']}\n\n").encode("utf-8")
        _immutable(folder/"isostat.stdin",stdin)
        from .recovery import collection_folder
        native_folder = collection_folder(project, stage, folder)
        if native_folder != folder:
            _immutable(native_folder/'isomers.xyz', (folder/'isomers.xyz').read_bytes())
            _immutable(native_folder/'isostat.stdin', stdin)
        native=common.run_native(project,stage,"isostat",[str(Path(config["workspace_root"])/"bin/isostat")],native_folder,
                                 stdin_bytes=stdin,stdout_path=native_folder/"isostat.stdout",timeout=1800)
        clusters=xyz.read_xyz(native_folder/"cluster.xyz")
        if not clusters:raise common.NeedsReview("isostat produced no representatives")
        provenance=validate_cluster_representatives(clusters,frames)
        input_origins=[origin for task in tasks for origin in task.get('candidate_provenance',[])]
        if input_origins:
            if len(input_origins)!=len(frames):raise common.NeedsReview('Optimized candidate provenance count differs')
            for row in provenance:
                row['source_candidates']=[input_origins[i-1] for i in row['optimized_source_ordinals']]
        for i,frame in enumerate(clusters,1):
            _require_geometry(frame,_reference(project),f"{stage} cluster {i}")
            if frame.energy_hartree is None:raise common.NeedsReview("Cluster energy is missing")
        sources.update(_manifest([folder/"isomers.xyz",native_folder/"cluster.xyz",native_folder/"isostat.stdin",native_folder/"isostat.stdout"]))
        result={"complete":True,"sources":sources,"optimized_count":len(frames),"cluster_count":len(clusters),
                "cluster_xyz":str(native_folder/"cluster.xyz"),"isostat_native":native,
                "representative_provenance":provenance,
                "isostat_geometry_definition":"distance-matrix criterion, not Kabsch RMSD"}
        if stage == 'gfn0':
            screening_path = folder/'md_frame_screen.json'
            if screening_path.exists():
                # Only a report frozen in every actual task is authoritative.
                digest = common.sha256(screening_path)
                if any(t['inputs'].get(str(screening_path)) != digest for t in tasks):
                    raise common.NeedsReview('MD screening report differs from submitted GFN0 inputs')
                screen = common.read_json(screening_path)
                _check_manifest(screen['source_sha256'])
                if screen['accepted_count'] != len(frames):
                    raise common.NeedsReview('GFN0 output count differs from accepted MD candidates')
                sources.update({str(screening_path): digest, **screen['source_sha256']})
                result['md_frame_screen'] = str(screening_path)
                result['md_frame_screen_sha256'] = digest
        if stage=="gfn2":
            minimum=min(f.energy_hartree for f in clusters);conformers=[];all_energies=[]
            for ordinal,frame in enumerate(clusters,1):
                relative=(frame.energy_hartree-minimum)*HARTREE_KCAL
                all_energies.append({"cluster_ordinal":ordinal,"energy_hartree":frame.energy_hartree,"relative_kcal_mol":relative})
                if relative<=selection["window_kcal"]+1e-8:
                    conformers.append({"id":f"conf{ordinal:04d}","source_cluster_ordinal":ordinal,
                                       "symbols":list(frame.symbols),"coordinates_A":frame.coordinates.tolist(),
                                       "energy_hartree":frame.energy_hartree,'candidate_provenance':provenance[ordinal-1]})
            _save_json(folder/"selected.json",{"complete":True,"sources":sources,"conformers":conformers,
                                              "window_kcal":selection["window_kcal"],"all_cluster_energies":all_energies})
            sources.update(_manifest([folder/'selected.json']))
            result["selected_count"]=len(conformers)
    else:
        conformers=[]
        for task, receipt in zip(tasks, done):
            cwd=Path(task["workdir"])
            external = receipt.get('origin') == 'external_manual'
            p=receipt['parsed'] if external else common.read_json(cwd/"parsed.json")
            log = Path(receipt['log']) if external else cwd/'gaussian.log'
            row={"id":task.get("conformer_id",task["tag"]),"symbols":p["elements"],"coordinates_A":p["final_coordinates_A"],
                 "energy_hartree":p["final_scf_energy_hartree"],"log":str(log),
                 "log_sha256":common.sha256(log),"input_sha256":receipt['input_sha256'] if external else task["input_sha256"]}
            if external:
                row.update(opt_result_origin='external_manual', manual_import_id=receipt['import_id'],
                           manual_import_provenance=receipt['provenance'])
            if task.get('source_conformer',{}).get('candidate_provenance'):
                row['candidate_provenance']=task['source_conformer']['candidate_provenance']
            if stage=="opt":row.update(opt_log=row["log"],opt_log_sha256=row["log_sha256"],frequencies_cm1=p["frequencies_cm1"],frequency_count=len(p["frequencies_cm1"]))
            elif stage=="property" and config["workflow"]=="nmr":row["nmr_isotropic_rows"]=p["nmr_isotropic_rows"]
            if task.get('functional_id'):
                row.update(functional_id=task['functional_id'], functional_label=task['functional_label'], route=task['route'])
            conformers.append(row)
        result={"complete":True,"sources":sources,"conformers":conformers}
        if stage == 'property' and config['workflow'] == 'ecd':
            from .profiles import property_methods
            methods = property_methods(config)
            groups = []
            expected_ids = [row['id'] for row in common.read_json(Path(project)/'stages/opt/retained.json')['conformers']]
            for method in methods:
                rows = [row for row in conformers if row.get('functional_id') == method['id']]
                # Legacy tasks did not carry functional IDs.
                if not rows and len(methods) == 1 and all('functional_id' not in row for row in conformers):
                    rows = conformers
                if [row['id'] for row in rows] != expected_ids or any(row.get('route', method['route']) != method['route'] for row in rows):
                    raise common.NeedsReview('Incomplete or mismatched ECD functional branch: ' + method['id'])
                groups.append(dict(method, complete=True, conformers=rows))
            if sum(len(g['conformers']) for g in groups) != len(conformers):
                raise common.NeedsReview('Unrecognized ECD property task branch')
            result['functional_results'] = groups
            result['conformers'] = groups[0]['conformers']
        if stage=="opt":
            decisions_path=Path(project)/"audit/duplicate_decisions.json"
            decisions=common.read_json(decisions_path) if decisions_path.is_file() else None
            if decisions is not None and decisions.get('binding_signature'):
                from .duplicate_workflow import validate_decision_binding
                validate_decision_binding(project,config,tasks,conformers,decisions)
            reviewer = duplicate_review if config['selection'].get('duplicate_policy') == 'manual' else automatic_duplicate_review
            review=reviewer(conformers,_reference(project),config["selection"],decisions)
            if decisions and decisions.get('evidence'):
                review['evidence']=decisions['evidence']
                review['evidence_sha256']=decisions['evidence_sha256']
                review['binding_signature']=decisions['binding_signature']
            common.atomic_json(folder/"duplicate_review.json",review)
            if not review["complete"]:
                raise DuplicateReviewRequired("Optimization is complete. Confirm the duplicate conformers in the wizard. Evidence: "+str(folder/"duplicate_review.json"))
            ids=set(review["retained_ids"])
            if decisions_path.is_file():sources.update(_manifest([decisions_path]))
            sources.update(_manifest([folder/'duplicate_review.json']))
            if decisions and decisions.get('evidence'):
                sources.update(_manifest([common.project_path(project,p) for p in decisions['evidence'].values()]))
            _save_json(folder/"retained.json",{"complete":True,"sources":sources,"conformers":[c for c in conformers if c["id"] in ids],
                "duplicates":review["duplicates"],"duplicate_policy":review.get('duplicate_policy','explicit_manual'),
                "retained_screening_candidates":review.get('retained_screening_candidates',[]),
                "degeneracy":"one per retained minimum; only directly proven duplicates merged; not sampling count"})
            sources.update(_manifest([folder/'retained.json']))
            result["retained_count"]=len(ids)
    _save_json(existing,result)
    common.event(project,{"stage":stage,"event":"SCIENTIFIC_STAGE_COMPLETE","result":str(existing),"result_sha256":common.sha256(existing)})
    return result
