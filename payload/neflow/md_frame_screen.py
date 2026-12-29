"""Auditable screening of raw MD candidates, never of optimized conformers.

Rejected candidates remain in the original trajectory and a separate XYZ.
This is a fixed-constitution conformer search, not an MD population estimator.
"""
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from . import common, xyz_helpers as xyz

POLICY = 'quarantine_raw_md_geometry_v1'
REJECTABLE = frozenset({'reference_bond_length', 'new_heavy_covalent_contact',
                       'possible_proton_transfer', 'stereo_inversion', 'stereo_near_planar'})


def _ranges(numbers):
    result = []
    for n in sorted(numbers):
        if result and n == result[-1][1] + 1:
            result[-1][1] = n
        else:
            result.append([n, n])
    return result


def assess(frames, origins, reference, source_sha256, *, geometry=None):
    """Pure analysis; corruption and uncertain identity are never filterable."""
    geometry = geometry or (lambda f, r: xyz.validate_coordinates(f.coordinates, r, symbols=f.symbols))
    if not frames or len(frames) != len(origins):
        raise common.NeedsReview('MD candidate count/provenance differs or is empty')
    per_start = {}; accepted = []; invalid = []; blocked = []
    normalized = []
    for ordinal, (frame, origin) in enumerate(zip(frames, origins), 1):
        if not isinstance(origin, dict) or origin.get('kind') != 'md':
            raise common.NeedsReview('MD source identity is missing')
        origin = dict(origin)
        start = origin.get('start_id', 'run')
        local = origin.get('frame')
        if not isinstance(start, str) or not start or isinstance(local, bool) or not isinstance(local, int):
            raise common.NeedsReview('MD source trajectory/frame identity is malformed')
        group = per_start.setdefault(start, {'start_id': start, 'total_count': 0,
                                             'trajectory': origin.get('trajectory'), 'bad_frames': []})
        if local != group['total_count'] + 1 or group['trajectory'] != origin.get('trajectory'):
            raise common.NeedsReview('MD source frame sequence/trajectory differs: ' + start)
        group['total_count'] += 1
        origin['start_id'] = start
        origin['md_source_ordinal'] = ordinal
        normalized.append(origin)
        report = geometry(frame, reference)
        if report['valid']:
            accepted.append(ordinal)
            continue
        errors = report.get('errors', [])
        row = {'source_ordinal': ordinal, 'origin': origin, 'errors': errors}
        if not errors or any(e.get('type') not in REJECTABLE for e in errors):
            blocked.append(row)
        else:
            invalid.append(row)
            group['bad_frames'].append(local)
    if blocked:
        raise common.NeedsReview('MD frame integrity/identity error cannot be quarantined: ' +
                                 str([(r['source_ordinal'], [e.get('type') for e in r['errors']]) for r in blocked[:3]]))
    trajectories = []
    for group in per_start.values():
        bad = group.pop('bad_frames'); runs = _ranges(bad)
        group.update(rejected_count=len(bad), accepted_count=group['total_count']-len(bad),
                     rejected_frame_ranges=runs,
                     invalid_tail_start_frame=runs[-1][0] if runs and runs[-1][1] == group['total_count'] else None)
        trajectories.append(group)
    report = {'schema_version': 1, 'policy': POLICY, 'count': len(frames),
              'accepted_count': len(accepted), 'rejected_count': len(invalid),
              'accepted_source_ordinals': accepted, 'invalid': invalid,
              'per_trajectory': trajectories,
              'error_counts': dict(Counter(e['type'] for r in invalid for e in r['errors'])),
              'thresholds': asdict(xyz.GeometryThresholds()), 'source_sha256': dict(source_sha256),
              'coverage_warning': bool(invalid), 'sampling_convergence_claimed': False,
              'weights_from_md_frame_counts': False,
              'warning': ('Invalid MD frames were quarantined and the original trajectories were preserved. Effective sampling coverage is reduced. Frame counts alone cannot establish convergence.' if invalid else None)}
    return report, [frames[i-1] for i in accepted], [normalized[i-1] for i in accepted]


def prepare(project, frames, origins, reference, source_sha256, *, geometry=None):
    from . import stages
    folder = Path(project)/'stages/gfn0'
    report, valid, provenance = assess(frames, origins, reference, source_sha256, geometry=geometry)
    paths = []
    if report['invalid']:
        quarantine = folder/'quarantined_frames.xyz'
        stages._immutable(quarantine, xyz.format_xyz([frames[r['source_ordinal']-1] for r in report['invalid']]).encode('utf-8'))
        paths.append(quarantine)
        report['quarantine_xyz'] = str(quarantine)
        report['source_sha256'][str(quarantine)] = common.sha256(quarantine)
    # Preserve a previous-version diagnostic exactly, even when resuming it.
    legacy = folder/'input_geometry_screen.json'
    if not legacy.exists():
        stages._save_json(legacy, {'count': len(frames), 'invalid': [
            {'source_ordinal': r['source_ordinal'], 'errors': r['errors']} for r in report['invalid']],
            'thresholds': report['thresholds']})
    if legacy.is_symlink():
        raise common.NeedsReview('MD diagnostic may not be a symlink')
    report['source_sha256'][str(legacy)] = common.sha256(legacy)
    path = folder/'md_frame_screen.json'
    stages._save_json(path, report)
    paths.extend([legacy, path])
    if not valid:
        raise common.NeedsReview('All raw MD candidates failed geometry screening; preserved quarantine: ' + str(path))
    return valid, provenance, report['accepted_source_ordinals'], paths


def validated_report(project):
    """Read the frozen report only when linked to successful GFN0 receipts."""
    from . import stages
    path = Path(project)/'stages/gfn0/md_frame_screen.json'
    if not path.exists():
        return None
    result, verified = stages._validated_upstream(project, 'gfn0')
    stages._upstream_file(project, str(path), verified)
    report = common.read_json(path)
    if report.get('policy') != POLICY or report.get('accepted_count', 0) <= 0:
        raise common.NeedsReview('MD screening report policy/count differs')
    stages._check_manifest(report['source_sha256'])
    if report['count'] != report['accepted_count'] + report['rejected_count']:
        raise common.NeedsReview('MD screening report counts differ')
    if result['optimized_count'] != report['accepted_count']:
        raise common.NeedsReview('GFN0 candidate count differs from MD screening')
    return report


def recovery_preview(project, entry):
    """Read-only evidence for a never-submitted MD geometry preparation pause."""
    from . import stages
    project = Path(project)
    folder = project/'stages/gfn0'
    if ((folder/'tasks.json').exists() or entry.get('job_id') or entry.get('token')
            or entry.get('submission_started') or entry.get('submitted')):
        raise common.NeedsReview('MD rescreen recovery cannot replace submitted/frozen GFN0 work')
    result, verified = stages._validated_upstream(project, 'md')
    source = stages._upstream_file(project, result['trajectory'], verified)
    frames = xyz.read_xyz(source)
    origins = result.get('candidate_provenance', [{'kind': 'md', 'frame': i} for i in range(1, len(frames)+1)])
    paths = [project/'stages/md/result.json', source, project/'structure.json', project/'config.json']
    if (folder/'input_geometry_screen.json').exists():
        paths.append(folder/'input_geometry_screen.json')
    evidence = stages._manifest(paths)
    report, _, _ = assess(frames, origins, stages._reference(project), evidence)
    if not report['accepted_count']:
        raise common.NeedsReview('All raw MD candidates failed geometry screening; additional sampling/review is required')
    return {'policy': POLICY, 'count': report['count'], 'accepted_count': report['accepted_count'],
            'rejected_count': report['rejected_count'], 'coverage_warning': report['coverage_warning'],
            'per_trajectory': report['per_trajectory'], 'source_sha256': evidence}
