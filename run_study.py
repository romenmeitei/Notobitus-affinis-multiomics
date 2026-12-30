"""Run the integrated offline study from an unmodified checkout with Python 3.12."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile
import reproduce

ROOT = Path(__file__).resolve().parent
SUP = ROOT / 'publication' / 'Supplement'


def run(*args):
    print('Running', *args, flush=True)
    subprocess.run([sys.executable, *args], cwd=ROOT, check=True)


def assemble(out):
    dest = out / 'Supplement'
    shutil.copytree(SUP, dest, ignore=shutil.ignore_patterns('tables', 'trees', '__pycache__'))
    tables = dest / 'tables'
    tables.mkdir()
    with (SUP / 'Table_index.tsv').open(encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    for row in rows[:-1]:
        source, _, member = row['v6_source'].partition('!')
        if member:
            with ZipFile(ROOT / source) as archive:
                data = archive.read(member)
        else:
            data = (ROOT / source).read_bytes()
        if hashlib.sha256(data).hexdigest() != row['SHA256']:
            raise ValueError('Source mismatch for ' + row['Table'])
        (tables / row['Table']).write_bytes(data)
    for f in (ROOT / 'workflow' / 'GenomeAudit').glob('*/*.treefile'):
        p = dest / 'trees' / f.parent.name / f.name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(f, p)
        if p.read_bytes() != (SUP / p.relative_to(dest)).read_bytes():
            raise ValueError(p.name)
    for n in [2, 3]:
        for ext in ['png', 'svg']:
            (dest / 'figures' / f'Fig{n}.{ext}').unlink()
    for script in ['pathway.py', 'review.py', 'map.py', 'check.py']:
        run(dest / script)
    shutil.make_archive(str(out / 'Notobitus_Integrated_Supplement'), 'zip', out, 'Supplement')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=ROOT / 'results')
    out = parser.parse_args().out.resolve()
    if out.exists():
        parser.error('Output exists. Use --out with a new folder.')
    if not __debug__:
        parser.error('Run without Python optimization so all checks execute.')
    os.environ.pop('PYTHONOPTIMIZE', None)
    os.environ.update(PYTHONUTF8='1', MPLBACKEND='Agg', OPENBLAS_NUM_THREADS='1')
    reproduce.verify()
    out.mkdir(parents=True)
    run('-m', 'unittest', 'discover', '-s', 'tests', '-v')
    run("workflow/Discovery/verify.py")
    for script in ['provenance/verify_report.py','workflow/MZReplay/verify.py',
                   'workflow/AnnotationAudit/verify.py','workflow/GenomeAudit/verify.py']:
        run(script)
    assemble(out)
    reproduce.replay(out / 'replay')
    report = json.loads((out / 'replay/verified.json').read_text())
    if len(report) != 25 or sum(map(len, report.values())) != 95:
        raise ValueError('Incomplete replay')
    print('PASS integrated study | 25 stages | 95 replay tables | 40 supplement tables | 25 trees')


if __name__ == '__main__':
    main()
