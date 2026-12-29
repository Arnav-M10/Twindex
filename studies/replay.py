"""Replay certificates with both exact checkers and record verdict, size and time.

Run: PYTHONPATH=. python studies/replay.py main|second[:cells] out.json file.json.gz ...
With cells given, the second checker starts at that many cells per segment.
"""
import gzip
import json
import sys
import time
from pathlib import Path


def main():
    (checker, _, first), out = sys.argv[1].partition(':'), Path(sys.argv[2])
    if checker == 'main':
        from twindex.checker import check_certificate
    else:
        from twindex_ref import check_certificate as ref_check
    for name in sys.argv[3:]:
        path = Path(name)
        cert = json.loads(gzip.decompress(path.read_bytes()))
        start = time.time()
        row = {'file': f'{path.parent.name}/{path.name}', 'checker': checker,
               'leaves': len(cert['candidates']), 'kib': path.stat().st_size // 1024}
        if checker == 'main':
            rep = check_certificate(cert)
            row.update(verdict=rep.verdict.value, empty=rep.details.get('empty'),
                       hull=rep.details.get('hull'))
        else:
            for cells in (c for c in (2, 4, 8, 16, 32, 64, 128) if c >= int(first or 4)):
                row.update(verdict=ref_check(cert, cells)['verdict'], cells=cells)
                if row['verdict'] == 'VALID':
                    break
        row['seconds'] = round(time.time() - start, 1)
        rows = json.loads(out.read_text()) if out.exists() else []
        rows = [r for r in rows if (r['file'], r['checker']) != (row['file'], checker)]
        out.write_text(json.dumps(sorted([*rows, row], key=lambda r: (r['file'], r['checker'])),
                                  indent=1) + '\n')
        print(row, flush=True)


if __name__ == '__main__':
    main()
