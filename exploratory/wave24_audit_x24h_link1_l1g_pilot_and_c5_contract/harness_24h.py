"""Subprocess harness: run Track 24H's own classifier on a record list.

Invoked as `python -I -B harness_24h.py <24H folder> <records.json> <out.json>`
by audit code only.  It loads 24H's c5_interface_v2 from a git-archive
extraction of commit 76e0353 in a separate process; no 24H code is imported
into the audit's own modules.  Test-only admissions are installed one record
at a time and removed afterwards.
"""

import json
import sys


def main(folder, records_path, out_path):
    sys.path.insert(0, folder)
    import c5_interface_v2 as track          # 24H code, separate process

    with open(records_path, encoding='utf-8') as stream:
        items = json.load(stream)
    interface = track.Interface()
    out = []
    for item in items:
        key = None
        if item.get('admission'):
            key = track.payload_hash(item['record'])
            track.APPROVED_MATCHES[key] = item['admission']
        try:
            result = interface.classify(item['record'])
            row = {'name': item['name'], 'class': result['class'],
                   'scope': result.get('evidence_scope', result.get('reason', ''))}
        except Exception as error:           # an uncaught crash is itself a finding
            row = {'name': item['name'], 'class': 'CRASH', 'scope': f'{type(error).__name__}: {str(error)[:120]}'}
        finally:
            if key is not None:
                track.APPROVED_MATCHES.pop(key, None)
        out.append(row)
    assert not track.APPROVED_MATCHES
    with open(out_path, 'w', encoding='utf-8') as stream:
        json.dump(out, stream, indent=1, allow_nan=False)


if __name__ == '__main__':
    main(*sys.argv[1:4])
