"""Check the three files named by role in a v1 comparison receipt, offline."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys


ROLES = ('earlier_zip', 'later_zip', 'comparison_json')


def read_checksums(path):
    receipt = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(receipt, dict) or type(receipt.get('receipt_version')) is not int or receipt['receipt_version'] != 1:
        raise ValueError('Expected a version 1 comparison receipt.')
    checksums = receipt.get('sha256')
    if not isinstance(checksums, dict) or set(checksums) != set(ROLES):
        raise ValueError('Expected checksums for the earlier ZIP, later ZIP and comparison JSON.')
    for role, digest in checksums.items():
        if not isinstance(digest, str) or not re.fullmatch('[0-9a-fA-F]{64}', digest):
            raise ValueError(f'Invalid SHA-256 digest for {role}.')
    return {role: digest.lower() for role, digest in checksums.items()}


def check_file(path, expected):
    digest = hashlib.sha256()
    try:
        with path.open('rb') as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b''):
                digest.update(chunk)
    except OSError as error:
        return {'status': 'unreadable', 'error': str(error), 'expected': expected}
    actual = digest.hexdigest()
    return {'status': 'match' if actual == expected else 'mismatch',
            'expected': expected, 'actual': actual}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('receipt', type=Path)
    parser.add_argument('--earlier', dest='earlier_zip', required=True, type=Path)
    parser.add_argument('--later', dest='later_zip', required=True, type=Path)
    parser.add_argument('--comparison', dest='comparison_json', required=True, type=Path)
    parser.add_argument('--json', action='store_true', help='Print a machine-readable result.')
    args = parser.parse_args()
    try:
        checksums = read_checksums(args.receipt)
    except (OSError, ValueError) as error:
        if args.json:
            print(json.dumps({'verified': False, 'error': str(error)}))
        else:
            print(f'Receipt error: {error}', file=sys.stderr)
        return 2

    checks = {role: check_file(getattr(args, role), checksums[role]) for role in ROLES}
    verified = all(check['status'] == 'match' for check in checks.values())
    if args.json:
        print(json.dumps({'verified': verified, 'files': checks}, indent=2))
    else:
        for role, check in checks.items():
            print(f"{role}: {check['status']}")
            if check['status'] == 'mismatch':
                print(f"  Expected {check['expected']}\n  Received {check['actual']}")
            elif check['status'] == 'unreadable':
                print(f"  {check['error']}")
    return 0 if verified else 1


if __name__ == '__main__':
    sys.exit(main())
