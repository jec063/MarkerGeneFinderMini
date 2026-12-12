"""Read-only upload/page tests using committed bundles, without expression data."""
import io
import json
from pathlib import Path
import zipfile

import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from upload import BundleError,compare_uploads,dataset_notice
from compare import compare

ROOT=Path(__file__).resolve().parent


def bundle(directory,changes=None,omit=()):
    output=io.BytesIO()
    with zipfile.ZipFile(output,'w') as archive:
        for p in directory.iterdir():
            if p.name not in omit:
                archive.writestr(p.name,(changes or {}).get(p.name,p.read_bytes()))
    return output.getvalue()


@pytest.mark.parametrize('later,expected',[
    ('sample/B',dict(added=7,removed=7,reranked=12,unchanged=1)),
    ('extended/top_n/B',dict(added=0,removed=10,reranked=0,unchanged=10)),
    ('extended/combined/B',dict(added=0,removed=10,reranked=9,unchanged=1)),
])
def test_upload_parity(later,expected):
    result,shared=compare_uploads(bundle(ROOT/'sample/A'),bundle(ROOT/later))
    assert result==compare(ROOT/'sample/A',ROOT/later)
    assert result['counts']==expected and shared==['B cells']


def test_metadata_and_validation():
    earlier=bundle(ROOT/'sample/A')
    for invalid in [b'not zip',bundle(ROOT/'sample/B',omit=['marker_gene_results.csv']),
                    bundle(ROOT/'sample/B',changes={'analysis_config.json':b'[]'})]:
        with pytest.raises(BundleError):compare_uploads(earlier,invalid)
    malicious=io.BytesIO()
    with zipfile.ZipFile(malicious,'w') as archive:archive.writestr('../bad','bad')
    with pytest.raises(BundleError,match='flat'):compare_uploads(earlier,malicious.getvalue())
    nohash=json.loads((ROOT/'sample/B/provenance.json').read_text());nohash.pop('input_sha256')
    report,_=compare_uploads(earlier,bundle(ROOT/'sample/B',{'provenance.json':json.dumps(nohash)}))
    assert 'cannot be verified' in dataset_notice(report)
    assert not any(row['explainable'] for row in report['markers'])


def test_page_counts_and_stale_clear(monkeypatch):
    uploads={'Earlier run':bundle(ROOT/'sample/A'),'Later run':bundle(ROOT/'sample/B')}
    def uploaded(label,**kwargs):
        x=io.BytesIO(uploads[label]);x.name=label+'.zip';return x
    monkeypatch.setattr(st,'file_uploader',uploaded)
    page=AppTest.from_file(ROOT/'streamlit_app.py').run(timeout=30)
    assert not page.exception and not page.error
    assert page.table[-1].value.iloc[0].to_dict()==dict(Added=7,Removed=7,Reranked=12,Unchanged=1)
    added=page.dataframe[0].value
    assert len(added)==7 and set(added.Evidence)=={'Cause unavailable from these exports'}
    assert set(added['Earlier rank'])=={'Unavailable'}
    uploads['Later run']=b'broken'
    # Changing bytes without widget callbacks also invalidates the cached result.
    page.run()
    assert page.error and not page.dataframe and not page.table


def test_page_initial():
    page=AppTest.from_file(ROOT/'streamlit_app.py').run()
    assert not page.exception
    assert 'Upload two existing MarkerGeneFinderMini export bundles to compare.' in [x.value for x in page.info]


def test_identical_and_no_shared_page(monkeypatch):
    earlier=bundle(ROOT/'sample/A')
    uploads={'Earlier run':earlier,'Later run':earlier}
    def uploaded(label,**kwargs):
        item=io.BytesIO(uploads[label]);item.name=label+'.zip';return item
    monkeypatch.setattr(st,'file_uploader',uploaded)
    page=AppTest.from_file(ROOT/'streamlit_app.py').run(timeout=30)
    assert not page.exception
    assert any('Identical exported runs' in x.value for x in page.info)
    assert any('No exported shortlist changes' in x.value for x in page.success)
    csv=(ROOT/'sample/B/marker_gene_results.csv').read_text().replace('B cells','Other cluster')
    uploads['Later run']=bundle(ROOT/'sample/B',{'marker_gene_results.csv':csv})
    page.run()
    assert not page.exception
    assert any('no shared clusters' in x.value for x in page.warning)
    assert not page.selectbox
    assert any('2 of 2 cluster labels' in message.value for message in page.info)
    coverage = page.table[-1].value.set_index('Cluster')
    assert coverage.loc['B cells'].to_dict() == {
        'Appears in': 'Earlier only', 'Earlier rows': 20, 'Later rows': 0}
    assert coverage.loc['Other cluster'].to_dict() == {
        'Appears in': 'Later only', 'Earlier rows': 0, 'Later rows': 20}


def test_plain_language_evidence_matches_engine():
    from upload import reason_label
    report,_=compare_uploads(bundle(ROOT/'sample/A'),bundle(ROOT/'extended/combined/B'))
    rows=[r for r in report['markers'] if r['change']!='unchanged']
    assert sum(reason_label(r)=='Below the new expression threshold' for r in rows)==7
    assert sum(reason_label(r)=='Outside the new top N' for r in rows)==3
    assert sum(reason_label(r)=='Rank changed after filtering earlier entries' for r in rows)==9
    mismatch,_=compare_uploads(bundle(ROOT/'sample/A'),bundle(ROOT/'extended/context_mismatch/B'))
    assert all(reason_label(r)=='Cause unavailable from these exports' for r in mismatch['markers'] if r['change']!='unchanged')


def test_pancreas_overview_and_layer(monkeypatch):
    paths={'Earlier run':ROOT/'pancreas/results/earlier.zip','Later run':ROOT/'pancreas/results/later.zip'}
    def uploaded(label,**kwargs):
        x=io.BytesIO(paths[label].read_bytes());x.name=label+'.zip';return x
    monkeypatch.setattr(st,'file_uploader',uploaded)
    page=AppTest.from_file(ROOT/'streamlit_app.py').run(timeout=30)
    assert not page.exception and not page.error
    overview=page.table[-2].value
    assert overview.Cluster.tolist()==['beta','duct','alpha']
    assert overview['Changed entries'].tolist()==[28,25,23]
    assert page.table[1].value.Layer.tolist()==['log1p_cp10k','log1p_cp10k']
    page.selectbox(key='shared_cluster').set_value('beta').run()
    assert not page.exception
    assert page.table[-1].value.iloc[0].to_dict()==dict(Added=9,Removed=9,Reranked=10,Unchanged=1)
    added=page.dataframe[0].value
    assert len(added)==9 and set(added.Evidence)=={'Cause unavailable from these exports'}
    glp1r=added[added.Gene=='GLP1R'].iloc[0]
    assert glp1r['Earlier rank']=='Unavailable' and glp1r['Later rank']=='12'
    captions=' '.join(x.value for x in page.caption)
    assert 'Earlier run export has no row' in captions
    assert 'earlier ranks and filter outcomes are unavailable' in captions
    assert 'Removed means removed from its exported shortlist, not absence of expression' in captions


def test_sample_button_uses_upload_comparator():
    page=AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.button[0].click().run(timeout=30)
    assert not page.exception and not page.error
    assert page.radio(key='input_mode').value=='Muraro sample'
    expected,shared=compare_uploads((ROOT/'pancreas/results/earlier.zip').read_bytes(),
                                  (ROOT/'pancreas/results/later.zip').read_bytes())
    assert page.session_state['comparison']==expected
    assert page.session_state['shared_clusters']==shared==['alpha','beta','duct']
    assert page.table[-2].value['Changed entries'].tolist()==[28,25,23]
    page.selectbox(key='shared_cluster').set_value('beta').run()
    added=page.dataframe[0].value.set_index('Gene')
    assert added.loc['GLP1R','Earlier rank']=='Unavailable'
    removed=page.dataframe[1].value.set_index('Gene')
    assert removed.loc['ZNF385D','Evidence']=='Below the new expression threshold'


def test_switch_sample_uploads_and_invalid_input(monkeypatch):
    uploads={}
    def uploaded(label,**kwargs):
        if label not in uploads:return None
        item=io.BytesIO(uploads[label]);item.name=label+'.zip';return item
    monkeypatch.setattr(st,'file_uploader',uploaded)
    page=AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.button[0].click().run(timeout=30)
    page.selectbox(key='shared_cluster').set_value('beta').run()
    page.radio(key='input_mode').set_value('Upload my bundles').run()
    assert not page.exception and not page.table and not page.dataframe
    assert 'comparison' not in page.session_state
    uploads.update({'Earlier run':bundle(ROOT/'sample/A'),'Later run':bundle(ROOT/'sample/B')})
    page.run(timeout=30)
    assert page.selectbox(key='shared_cluster').value=='B cells'
    assert page.table[-1].value.iloc[0].to_dict()==dict(Added=7,Removed=7,Reranked=12,Unchanged=1)
    page.button[0].click().run(timeout=30)
    assert page.selectbox(key='shared_cluster').value=='alpha'
    uploads['Later run']=b'broken'
    page.radio(key='input_mode').set_value('Upload my bundles').run()
    assert not page.exception and page.error and not page.dataframe
    assert 'comparison' not in page.session_state


def test_missing_sample_is_actionable(monkeypatch):
    original=Path.read_bytes
    def read(path):
        if path==ROOT/'pancreas/results/earlier.zip':raise FileNotFoundError(path)
        return original(path)
    monkeypatch.setattr(Path,'read_bytes',read)
    page=AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.button[0].click().run(timeout=30)
    assert not page.exception
    assert any('Switch to Upload my bundles' in error.value for error in page.error)
    assert not page.table and 'comparison' not in page.session_state


def test_overlap_against_exported_sets():
    from compare import load
    from upload import cluster_overview

    left = ROOT/'pancreas/results/earlier.zip'
    right = ROOT/'pancreas/results/later.zip'
    earlier = load(left)['markers']
    later = load(right)['markers']
    for row in cluster_overview(compare(left, right), ['alpha', 'beta', 'duct']):
        cluster = row['Cluster']
        a = set(earlier.loc[earlier.cluster == cluster, 'gene'])
        b = set(later.loc[later.cluster == cluster, 'gene'])
        assert row['In both'] == len(a & b)
        assert row['In either'] == len(a | b)
        assert row['Overlap'] == f'{len(a & b) / len(a | b):.1%}'


def test_gene_lookup_is_independent_of_selected_cluster():
    page = AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.button[0].click().run(timeout=30)
    assert page.selectbox(key='shared_cluster').value == 'alpha'
    search = page.text_input(key='gene_query')
    search.set_value(' glp1r ').run()
    hits = page.dataframe[0].value.set_index('Cluster')
    assert hits.loc['beta'].to_dict() == {
        'Gene': 'GLP1R', 'Shortlist change': 'added',
        'Earlier rank': 'Unavailable', 'Later rank': '12',
    }
    page.text_input(key='gene_query').set_value('glp').run()
    assert any('No matching gene identifier' in msg.value for msg in page.info)
    page.button[0].click().run()
    assert page.text_input(key='gene_query').value == ''


@pytest.mark.parametrize('earlier,later', [
    ('pancreas/results/earlier.zip', 'pancreas/results/later.zip'),
    ('sample/A', 'extended/top_n/B'),
    ('sample/A', 'sample/A'),
])
def test_rank_depth_against_exported_prefixes(earlier, later):
    from compare import load
    from rank_depth import rank_depth_profile

    left, right = (ROOT/earlier, ROOT/later)
    frames = [load(path)['markers'] for path in (left, right)]
    report = compare(left, right)
    for cluster in set(frames[0].cluster) & set(frames[1].cluster):
        lists = [frame[frame.cluster == cluster].sort_values('rank').gene.to_list()
                 for frame in frames]
        rows = [row for row in report['markers'] if row['cluster'] == cluster]
        points = rank_depth_profile(rows)
        assert len(points) == min(map(len, lists))
        for k, point in enumerate(points, 1):
            shared = len(set(lists[0][:k]) & set(lists[1][:k]))
            assert point == dict(cutoff=k, shared_genes=shared, agreement=shared/k)


@pytest.mark.parametrize('ranks', [[1, 1], [1, 3], [2]])
def test_rank_depth_rejects_ambiguous_prefixes(ranks):
    from rank_depth import rank_depth_profile

    rows = [dict(rank_A=rank, rank_B=i) for i, rank in enumerate(ranks, 1)]
    with pytest.raises(ValueError, match='consecutive ranks'):
        rank_depth_profile(rows)


def test_rank_depth_cutoff_in_selected_cluster():
    page = AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.button[0].click().run(timeout=30)
    page.selectbox(key='shared_cluster').set_value('beta').run()
    page.number_input[0].set_value(5).run()
    assert not page.exception
    assert any('Shared genes at top 5: 3 of 5 (60.0%).' in msg.value for msg in page.markdown)
    assert any(button.label == 'Download rank-depth CSV' for button in page.get('download_button'))

def test_receipt_counts_changed_genes_and_one_sided_clusters():
    from comparison_receipt import comparison_receipt

    rows = [
        dict(cluster='C', rank_A=None, rank_B=1),
        dict(cluster='A', rank_A=1, rank_B=2),
        dict(cluster='B', rank_A=1, rank_B=None),
        dict(cluster='A', rank_A=None, rank_B=1),
        dict(cluster='A', rank_A=2, rank_B=None),
    ]
    receipt = comparison_receipt(rows, 'earlier', 'later', b'abc')
    assert receipt['receipt_version'] == 1
    assert receipt['sha256'] == {
        'earlier_zip': 'earlier', 'later_zip': 'later',
        'comparison_json': 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad',
    }
    assert receipt['cluster_coverage'] == [
        dict(cluster='A', presence='both', earlier_rows=2, later_rows=2),
        dict(cluster='B', presence='earlier_only', earlier_rows=1, later_rows=0),
        dict(cluster='C', presence='later_only', earlier_rows=0, later_rows=1),
    ]


def test_offline_verifier_cli(tmp_path):
    import hashlib
    import subprocess
    import sys
    from comparison_receipt import comparison_receipt

    earlier, later = [(ROOT/'pancreas/results'/name).read_bytes()
                      for name in ('earlier.zip', 'later.zip')]
    report, _ = compare_uploads(earlier, later)
    comparison = (json.dumps(report, indent=2, allow_nan=False) + '\n').encode()
    receipt = comparison_receipt(report['markers'], hashlib.sha256(earlier).hexdigest(),
                                 hashlib.sha256(later).hexdigest(), comparison)
    for name, content in [('a.zip', earlier), ('b.zip', later), ('report.json', comparison)]:
        (tmp_path/name).write_bytes(content)
    receipt_path = tmp_path/'receipt.json'
    receipt_path.write_text(json.dumps(receipt))
    command = [sys.executable, '-I', '-S', str(ROOT/'verify_receipt.py'), 'receipt.json',
               '--earlier', 'a.zip', '--later', 'b.zip', '--comparison', 'report.json', '--json']

    def run():
        result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
        return result.returncode, json.loads(result.stdout)

    code, result = run()
    assert code == 0 and result['verified']
    (tmp_path/'a.zip').write_bytes(later)
    (tmp_path/'b.zip').unlink()
    (tmp_path/'report.json').write_bytes(comparison.rstrip())
    code, result = run()
    assert code == 1 and not result['verified']
    assert {key: value['status'] for key, value in result['files'].items()} == {
        'earlier_zip': 'mismatch', 'later_zip': 'unreadable', 'comparison_json': 'mismatch'}
    for invalid in [b'{', b'[]', b'{"receipt_version":true}', b'{"receipt_version":1}',
                    json.dumps({**receipt, 'sha256': {**receipt['sha256'], 'earlier_zip': 'bad'}}).encode()]:
        receipt_path.write_bytes(invalid)
        code, result = run()
        assert code == 2 and not result['verified'] and result['error']


@pytest.mark.parametrize('left,right', [
    ('pancreas/results/earlier.zip', 'pancreas/results/later.zip'),
    ('sample/A', 'extended/top_n/B'),
    ('sample/A', 'sample/A'),
])
def test_cutoff_members_against_original_rankings(left, right):
    from compare import load
    from cutoff_membership import cutoff_membership

    paths = [ROOT/left, ROOT/right]
    frames = [load(path)['markers'] for path in paths]
    report = compare(*paths)
    for cluster in set(frames[0].cluster) & set(frames[1].cluster):
        ranks = [dict(zip(group.gene, group['rank']))
                 for frame in frames for group in [frame[frame.cluster == cluster]]]
        rows = [row for row in report['markers'] if row['cluster'] == cluster]
        for k in range(1, min(map(len, ranks)) + 1):
            a, b = [{gene for gene, rank in run.items() if rank <= k} for run in ranks]
            members = cutoff_membership(rows, k)
            assert len(members) == len(a | b)
            assert {item['gene'] for item in members} == a | b
            for item in members:
                gene = item['gene']
                assert item['earlier_rank'] == ranks[0].get(gene)
                assert item['later_rank'] == ranks[1].get(gene)
                assert item['membership'] == ('both' if gene in a & b else
                                              'earlier_only' if gene in a else 'later_only')


def test_cutoff_inspector_updates_when_cutoff_changes():
    page = AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.button[0].click().run(timeout=30)
    page.selectbox(key='shared_cluster').set_value('beta').run()
    page.number_input[0].set_value(5).run()
    page.checkbox[0].check().run()
    table = page.dataframe[0].value.set_index('Gene')
    assert len(table) == 7
    assert table.loc['HHATL'].to_dict() == {
        'Earlier rank': '6', 'Later rank': '4', 'In top k': 'Later only'}
    assert table.loc['ZNF385D', 'Later rank'] == 'No exported row'
    page.number_input[0].set_value(1).run()
    assert page.dataframe[0].value.Gene.tolist() == ['INS']


def test_pbmc_scenarios_use_selected_exports_and_reset_views():
    from compare import load

    page = AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.radio(key='input_mode').set_value('PBMC scenarios').run(timeout=30)
    earlier = ROOT/'extended/A.zip'
    original = load(earlier)['markers'].set_index('gene')['rank']
    for label, path in [('Raise minimum detection', 'sample/B.zip'),
                        ('Shorten the shortlist', 'extended/top_n/B.zip'),
                        ('Change both settings', 'extended/combined/B.zip')]:
        page.selectbox(key='pbmc_scenario').set_value(label).run()
        assert not page.exception and not page.error
        assert page.text_input(key='gene_query').value == ''
        later = ROOT/path
        result = load(later)['markers'].set_index('gene')['rank']
        shared = original.index.intersection(result.index)
        expected = {
            'Added': len(result.index.difference(original.index)),
            'Removed': len(original.index.difference(result.index)),
            'Reranked': int((original[shared] != result[shared]).sum()),
            'Unchanged': int((original[shared] == result[shared]).sum()),
        }
        assert page.table[-1].value.iloc[0].to_dict() == expected
        assert page.selectbox(key='shared_cluster').value == 'B cells'
        assert page.session_state['comparison'] == compare(earlier, later)
        page.text_input(key='gene_query').set_value('example lookup').run()
    page.button[0].click().run()
    assert page.selectbox(key='shared_cluster').value == 'alpha'
    assert page.text_input(key='gene_query').value == ''


def test_pbmc_rank_matrix_and_filter():
    import csv

    originals = {}
    for label, path in [('Baseline', 'extended/A.zip'),
                        ('Raise minimum detection', 'sample/B.zip'),
                        ('Shorten the shortlist', 'extended/top_n/B.zip'),
                        ('Change both settings', 'extended/combined/B.zip')]:
        with zipfile.ZipFile(ROOT/path) as archive:
            rows = csv.DictReader(io.StringIO(archive.read('marker_gene_results.csv').decode()))
            originals[label] = {row['gene']: int(row['rank']) for row in rows}

    page = AppTest.from_file(ROOT/'streamlit_app.py').run()
    page.radio(key='input_mode').set_value('PBMC scenarios').run(timeout=30)
    genes = set().union(*originals.values())
    for minimum in range(1, 5):
        page.slider[0].set_value(minimum).run()
        assert not page.exception
        matrix = page.dataframe[0].value.set_index('Gene')
        expected = {gene: sum(gene in ranks for ranks in originals.values()) for gene in genes}
        assert matrix.Exports.to_dict() == {g: n for g, n in expected.items() if n >= minimum}
        for label, ranks in originals.items():
            assert matrix[label].dropna().to_dict() == {
                gene: ranks[gene] for gene in matrix.index if gene in ranks}
    page.radio(key='input_mode').set_value('Muraro sample').run()
    assert not page.slider
    assert all(button.label != 'Download filtered PBMC ranks' for button in page.get('download_button'))
