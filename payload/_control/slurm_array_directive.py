#!/usr/bin/env python3
"""Render NEFlow Slurm arrays without a local concurrency throttle."""
from pathlib import Path
import argparse
import json


def array_directive(task_count: int) -> str:
    if isinstance(task_count, bool) or not isinstance(task_count, int) or task_count < 1:
        raise ValueError('task_count must be a positive integer')
    return '#SBATCH --array=0-' + str(task_count - 1)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task_count', type=int)
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parents[1]
    config = json.loads((root / 'workspace.json').read_text(encoding='utf-8-sig'))
    if Path(config['workspace_root']).resolve() != root:
        raise ValueError('Array generator belongs to a different workspace')
    policy = config['scheduling_preferences']
    if (policy.get('array_concurrency_limit') is not None
            or policy.get('local_running_job_cap') is not None
            or policy.get('dispatch_mode') != 'slurm_scheduler'):
        raise ValueError('Scheduling policy changed; review before generating arrays')
    print(array_directive(args.task_count))


if __name__ == '__main__':
    main()
