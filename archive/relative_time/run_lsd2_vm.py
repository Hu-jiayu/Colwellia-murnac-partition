"""Run the authorized relative-time analysis on the existing Linux VM."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import platform
import re
import shlex
import shutil
import subprocess
import time


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--lsd2', type=Path, required=True)
    args = parser.parse_args()
    run = Path(__file__).resolve().parents[1]
    raw = run / 'raw'
    raw.mkdir(exist_ok=True)
    previous = raw / 'run_metadata.json'
    if previous.exists():
        previous_status = json.loads(previous.read_text())
        if previous_status['exit_code'] == 0:
            raise RuntimeError('Completed run already exists; do not rerun unnecessarily')
        archive = run / 'attempts' / '01_argument_validation'
        archive.mkdir(parents=True, exist_ok=False)
        for path in raw.iterdir():
            shutil.move(str(path), archive / path.name)
    binary = args.lsd2.resolve()
    source = binary.parent.parent
    version = subprocess.check_output([str(binary), '-V'], text=True).strip()
    commit = subprocess.check_output(['git', '-C', str(source), 'rev-parse', 'HEAD'], text=True).strip()
    source_status = subprocess.check_output(['git', '-C', str(source), 'status', '--porcelain'], text=True)
    helptext = subprocess.check_output([str(binary), '-h'], text=True)
    helptext = re.sub(r'\x1b\[[0-9;]*m', '', helptext)
    (raw / 'lsd2_help.txt').write_text(helptext, encoding='utf-8')
    shutil.copy2(source / 'README.md', raw / 'LSD2_official_README.md')
    shutil.copy2(source / 'LICENSE', raw / 'LSD2_LICENSE')
    offset = float((run / 'input' / 'variance_offset.txt').read_text())
    # Keep the native variance=1 and min-time-edge=0 defaults. Explicit -v or
    # -u unnecessarily triggers a sequence-length requirement in options.cpp,
    # even with fixed -b and zero minimum time edges. No alignment is invented.
    cmd = [str(binary), '-i', 'input/species_tree_113_lsd2.nwk',
           '-a', '-1', '-z', '0', '-l', '-1',
           '-b', format(offset, '.17g'), '-D', '1',
           '-o', 'raw/lsd2_relative']
    (raw / 'command.sh').write_text('#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "$0")/.."\n' + shlex.join(cmd) + '\n', encoding='utf-8')
    metadata = {
        'software': 'LSD2', 'version': version, 'source_commit': commit,
        'source_url': 'https://github.com/tothuhien/lsd2',
        'source_status_after_build': source_status,
        'binary': str(binary), 'binary_sha256': hashlib.sha256(binary.read_bytes()).hexdigest(),
        'platform': platform.platform(), 'python': platform.python_version(),
        'working_directory': str(run), 'command_argv': cmd, 'command_shell': shlex.join(cmd),
        'started_utc': datetime.now(timezone.utc).isoformat(),
        'root_date': -1, 'tips_date': 0, 'relative_age': '-date',
        'external_calibrations': [], 'temporal_constraints': True,
        'fixed_root': True, 'collapse_short_branches': False, 'minimum_time_edge': 0,
        'variance_mode': 1, 'variance_offset_b': offset,
        'rate_partitions': None, 'confidence_intervals': False,
        'alignment_length': None,
        'sequence_length_note': 'No sequence length supplied or claimed. Explicit -b, -l -1, default variance=1, default minimum time edge=0 and no -f avoid sequence-length-dependent weighting, collapsing, minimum-time constraints or simulations. Source checked: options.cpp, lsd.cpp, utils.cpp.',
    }
    start = time.monotonic()
    with (raw / 'stdout.log').open('w') as stdout, (raw / 'stderr.log').open('w') as stderr:
        result = subprocess.run(cmd, cwd=run, stdout=stdout, stderr=stderr, timeout=1800)
    metadata.update(exit_code=result.returncode, elapsed_seconds=time.monotonic() - start,
                    finished_utc=datetime.now(timezone.utc).isoformat())
    (raw / 'run_metadata.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(metadata, ensure_ascii=False, indent=2))
    print((raw / 'stdout.log').read_text())
    print((raw / 'stderr.log').read_text())
    if result.returncode:
        raise SystemExit(result.returncode)
    print('OUTPUT_FILES')
    for path in sorted(raw.iterdir()):
        print(path.name, path.stat().st_size)


if __name__ == '__main__':
    main()
