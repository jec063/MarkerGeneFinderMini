"""Inspect which exported genes contribute to a validated rank-depth cutoff."""


def cutoff_membership(rows, cutoff):
    members = []
    for row in rows:
        earlier, later = row['rank_A'], row['rank_B']
        in_earlier = earlier is not None and earlier <= cutoff
        in_later = later is not None and later <= cutoff
        if in_earlier or in_later:
            if in_earlier and in_later:
                membership = 'both'
            elif in_earlier:
                membership = 'earlier_only'
            else:
                membership = 'later_only'
            members.append({'gene': row['gene'], 'earlier_rank': earlier,
                            'later_rank': later, 'membership': membership})
    return sorted(members, key=lambda item: (
        min(rank for rank in (item['earlier_rank'], item['later_rank']) if rank is not None),
        str(item['gene']),
    ))
