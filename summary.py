import hashlib
import json
from pathlib import Path

SUBMISSION_SHA256 = '17ecc0868bb55090624be16ba4cda7468ee690dadf3c2c14d5797c6a1cf42516'


def summarize():
    data = Path('submission/orbits.json').read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != SUBMISSION_SHA256:
        raise ValueError('Submission differs from the documented certificate')
    entries = json.loads(data)['orbits']
    report = json.loads(Path('check_output.txt').read_text())
    results = report['orbits']
    if len(entries) != 33 or len(results) != 33 or len({entry['name'] for entry in entries}) != 33:
        raise ValueError('Expected 33 distinct entries and 33 results')
    segments = sum(len(entry['nodes']) + 1 for entry in entries)
    if segments > 192 or any(len(entry['nodes']) >= 64 for entry in entries):
        raise ValueError('Shooting segment limit exceeded')
    if report['valid'] is not True or report['level'] != 'A' or report['milestone'] != 'L4':
        raise ValueError('Expected valid level A, milestone L4')
    if report['parts'] != {'A': 30, 'B1': 42, 'B2': 28} or report['score'] != 100:
        raise ValueError(f"Unexpected score: {report['score']} {report['parts']}")
    print('SHA-256:', digest)
    print(report['message'])
    print(f"{report['milestone']} {report['score']} points, {segments} segments")
    print('| Orbit | Class | Segments | Period centre | Power | Krawczyk ratio |')
    print('|:--|:--|--:|--:|--:|--:|')
    for entry, result in zip(entries, results):
        name = entry['name']
        if result['name'] != name or result['certified'] is not True:
            raise ValueError(f"Missing certificate for {name}: {result['reason']}")
        if not result['root'] or not 0 <= result['krawczyk_ratio'] < 1:
            raise ValueError(f'Invalid identity or inclusion for {name}')
        if name.startswith('S'):
            if result['class'] != 'B2':
                raise ValueError(f'Expected B2 for {name}')
        elif result['reference'] != name:
            raise ValueError(f'Reference mismatch for {name}')
        print(f"| {name} | {result['class']} | {len(entry['nodes']) + 1} | "
              f"{result['T_center']} | {result['power']} | {result['krawczyk_ratio']:.6f} |")
    butterfly = next(result for result in results if result['name'] == 'butterfly IV')
    if butterfly['krawczyk_ratio'] >= 0.8:
        raise ValueError('Butterfly IV inclusion margin below target')
    print('\nbutterfly IV:', {key: butterfly[key] for key in
          ('T', 'Tstar', 'krawczyk_ratio', 'residual', 'steps', 'work')})


if __name__ == '__main__':
    summarize()
