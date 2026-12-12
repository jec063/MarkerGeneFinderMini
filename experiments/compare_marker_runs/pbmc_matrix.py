"""Compare the four bundled PBMC3k B-cell shortlists by gene identifier."""
import pandas as pd

from compare import load


BASELINE = 'extended/A.zip'
SCENARIOS = {
    'Raise minimum detection': 'sample/B.zip',
    'Shorten the shortlist': 'extended/top_n/B.zip',
    'Change both settings': 'extended/combined/B.zip',
}


def rank_matrix(root):
    rankings = {}
    for label, path in {'Baseline': BASELINE, **SCENARIOS}.items():
        markers = load(root / path)['markers']
        if set(markers['cluster']) != {'B cells'}:
            raise ValueError('Expected a single B-cell shortlist in each PBMC export.')
        rankings[label] = markers.set_index('gene')['rank']
    matrix = pd.DataFrame(rankings).astype('Int64')
    matrix.insert(0, 'Exports', matrix.count(axis=1))
    return matrix.sort_values(['Exports', 'Baseline', 'gene'], ascending=[False, True, True])
