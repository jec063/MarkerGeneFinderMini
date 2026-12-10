"""Describe the files and exported cluster coverage of one comparison."""
import hashlib


def comparison_receipt(markers, earlier_sha256, later_sha256, comparison_json):
    counts = {}
    for marker in markers:
        cluster = marker['cluster']
        if cluster not in counts:
            counts[cluster] = [0, 0]
        counts[cluster][0] += marker['rank_A'] is not None
        counts[cluster][1] += marker['rank_B'] is not None

    coverage = []
    for cluster, (earlier, later) in sorted(counts.items()):
        presence = 'both' if earlier and later else 'earlier_only' if earlier else 'later_only'
        coverage.append({'cluster': cluster, 'presence': presence,
                         'earlier_rows': earlier, 'later_rows': later})
    return {
        'receipt_version': 1,
        'sha256': {'earlier_zip': earlier_sha256, 'later_zip': later_sha256,
                   'comparison_json': hashlib.sha256(comparison_json).hexdigest()},
        'cluster_coverage': coverage,
    }
