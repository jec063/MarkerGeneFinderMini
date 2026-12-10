"""Rank agreement for paired exported shortlists."""


def rank_depth_profile(rows):
    """Compare equally sized prefixes of a single cluster's exported rankings."""
    ranks = [[row[key] for row in rows if row[key] is not None]
             for key in ('rank_A', 'rank_B')]
    for run in ranks:
        if set(run) != set(range(1, len(run) + 1)):
            raise ValueError('Rank-depth comparison requires consecutive ranks starting at 1 with no ties in each export.')

    depth = min(map(len, ranks))
    gains = [0] * (depth + 1)
    for row in rows:
        earlier, later = row['rank_A'], row['rank_B']
        if earlier is not None and later is not None:
            # A gene first belongs to both prefixes at the larger of its two ranks.
            first_shared = max(earlier, later)
            if first_shared <= depth:
                gains[first_shared] += 1

    shared = 0
    profile = []
    for cutoff in range(1, depth + 1):
        shared += gains[cutoff]
        profile.append({'cutoff': cutoff, 'shared_genes': shared, 'agreement': shared / cutoff})
    return profile
