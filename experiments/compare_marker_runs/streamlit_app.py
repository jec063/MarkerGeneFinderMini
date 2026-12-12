"""Read-only experimental demo. Deploy separately from the stable app."""
from pathlib import Path
import hashlib
import json
import re
import sys
import zipfile

import pandas as pd
import streamlit as st

ROOT=Path(__file__).resolve().parent
# Community Cloud and local launches need not share a working directory.
sys.path.insert(0,str(ROOT.parents[1]))
sys.path.insert(0,str(ROOT))
from upload import BundleError,compare_uploads,dataset_notice,reason_label,cluster_overview
from comparison_receipt import comparison_receipt
from cutoff_membership import cutoff_membership
from pbmc_matrix import BASELINE, SCENARIOS, rank_matrix
from rank_depth import rank_depth_profile

st.set_page_config(page_title='CellCoPilot · Compare exported runs',layout='wide')
st.title('CellCoPilot · Compare exported runs')
st.write('Upload two MarkerGeneFinderMini export bundles to inspect changes in their exported marker shortlists and the evidence explaining them, or try the sample comparison below.')
st.caption('Experimental · read-only · no expression data upload, reanalysis, or annotation verdict')


def clear():
    for key in ['comparison','shared_clusters','upload_pair','shared_cluster','gene_query']:
        st.session_state.pop(key,None)


def use_sample():
    clear()
    st.session_state['input_mode']='Muraro sample'


st.button('Try sample comparison',on_click=use_sample)
mode=st.radio('Comparison inputs',['Upload my bundles','Muraro sample','PBMC scenarios'],
              key='input_mode',on_change=clear,horizontal=True)
if mode in ('Muraro sample', 'PBMC scenarios'):
    if mode == 'Muraro sample':
        st.info('Muraro pancreas sample: alpha, beta and duct versus the rest. Both runs use the same log1p_cp10k layer and Scanpy; min_pct changes from 0.10 to 0.25.')
        paths = ('pancreas/results/earlier.zip', 'pancreas/results/later.zip')
    else:
        scenario = st.selectbox('PBMC scenario', list(SCENARIOS), key='pbmc_scenario', on_change=clear)
        st.caption('All three scenarios start with the same PBMC3k B-cell export '
                   '(minimum detection 5%, top 20). The later export raises minimum '
                   'detection to 10%, shortens the list to 10 genes, or does both.')
        paths = (BASELINE, SCENARIOS[scenario])
    try:
        a, b = [(ROOT / path).read_bytes() for path in paths]
    except OSError:
        clear()
        st.error(f'The bundled {mode} could not be loaded. Switch to Upload my bundles to compare your own exports.')
        st.stop()
else:
    earlier=st.file_uploader('Earlier run',type=['zip'],key='earlier',on_change=clear)
    later=st.file_uploader('Later run',type=['zip'],key='later',on_change=clear)
    if earlier is None or later is None:
        st.info('Upload two existing MarkerGeneFinderMini export bundles to compare.')
        st.stop()
    a,b=earlier.getvalue(),later.getvalue()
pair=(mode,hashlib.sha256(a).hexdigest(),hashlib.sha256(b).hexdigest())
if st.session_state.get('upload_pair')!=pair:
    clear()
    try:
        report,shared=compare_uploads(a,b)
    except BundleError as error:
        st.error(str(error));st.stop()
    st.session_state['comparison']=report
    st.session_state['shared_clusters']=shared
    # Deleting a widget key alone can restore its previous frontend value.
    # Initialize the new comparison explicitly before rendering the selector.
    if shared:
        st.session_state['shared_cluster']=shared[0]
        st.session_state['gene_query']=''
    st.session_state['upload_pair']=pair
report=st.session_state['comparison']

if mode == 'PBMC scenarios':
    with st.expander('Compare ranks across all four PBMC exports'):
        try:
            matrix = rank_matrix(ROOT)
        except (OSError, ValueError, KeyError, AssertionError, zipfile.BadZipFile):
            st.warning('The four-export table is unavailable. The selected comparison is shown below.')
        else:
            count = len(SCENARIOS) + 1
            common = (matrix['Exports'] == count).sum()
            st.write(f'{common} of {len(matrix)} genes appear in all four B-cell exports.')
            minimum = st.slider('Minimum number of exports containing a gene', 1, count, 1)
            visible = matrix[matrix['Exports'] >= minimum].reset_index().rename(columns={'gene': 'Gene'})
            st.caption(f'Showing {len(visible)} genes. Each scenario column gives the exported rank. '
                       'A blank CSV cell means the gene has no row in that export.')
            st.dataframe(visible, hide_index=True, width='stretch')
            st.download_button('Download filtered PBMC ranks', visible.to_csv(index=False),
                               file_name=f'pbmc-ranks-min-{minimum}.csv', mime='text/csv', on_click='ignore')

# Changes precede shortlist counts; avoid A/B jargon in the visible headings.
st.header('Changed settings')
if report['config_changes']:
    st.table(pd.DataFrame([{'Setting':k,'Earlier run':json.dumps(v[0]),'Later run':json.dumps(v[1])} for k,v in report['config_changes'].items()]))
else:st.info('No exported configuration changes.')
st.subheader('Selected matrix and engine')
st.table(pd.DataFrame([{'Run':label,'Matrix':r['provenance'].get('expression_source','Unspecified'),
    'Layer':r['provenance'].get('layer') or 'None',
    'Engine':r['provenance'].get('resolved_engine','Unspecified'),'Engine version':r['provenance'].get('engine_version','Unspecified')}
    for label,r in zip(['Earlier run','Later run'],report['runs'])]))
notice=dataset_notice(report)
if 'cannot' in notice or 'differs' in notice:st.warning(notice)
else:st.caption(notice)
st.subheader('Analysis context')
if report['context_changes']:
    st.warning('Analysis contexts differ. Shortlist differences are shown without causal explanations.')
    st.table(pd.DataFrame([{'Field':k,'Earlier run':json.dumps(v[0]),'Later run':json.dumps(v[1])} for k,v in report['context_changes'].items()]))
elif not report['provenance_comparable']:
    st.warning('Required context metadata is incomplete. No causal explanations are assigned.')
else:st.caption('Recorded analysis contexts match. Only explanations supported by the comparison engine are shown.')
with st.expander('All exported settings and provenance'):
    st.json(report['runs'])

comparison_json = (json.dumps(report, indent=2, allow_nan=False) + '\n').encode('utf-8')
receipt = comparison_receipt(report['markers'], pair[1], pair[2], comparison_json)
coverage = receipt['cluster_coverage']
one_sided = sum(row['presence'] != 'both' for row in coverage)
with st.expander('Export coverage and file checksums', expanded=bool(one_sided)):
    if one_sided:
        st.info(f'{one_sided} of {len(coverage)} cluster labels appear in just one export. '
                'Only labels present in both exports are available for rank comparison.')
    st.caption('Counts are exported marker rows. A zero means the export has no marker rows for that label.')
    if coverage:
        frame = pd.DataFrame(coverage).rename(columns={
            'cluster': 'Cluster', 'earlier_rows': 'Earlier rows', 'later_rows': 'Later rows',
            'presence': 'Appears in',
        })
        frame['Appears in'] = frame['Appears in'].map({
            'both': 'Both exports', 'earlier_only': 'Earlier only', 'later_only': 'Later only',
        })
        st.table(frame)
    st.caption('The receipt records SHA-256 checksums for both ZIP files and the complete comparison JSON download.')
    st.download_button('Download comparison receipt', json.dumps(receipt, indent=2) + '\n',
                       file_name='comparison-receipt.json', mime='application/json', on_click='ignore')
    st.download_button('Download offline verifier', (ROOT / 'verify_receipt.py').read_bytes(),
                       file_name='verify_receipt.py', mime='text/plain', on_click='ignore')
    st.caption('Save the receipt and comparison JSON alongside your two ZIPs. Substitute your filenames in this command.')
    st.code('python verify_receipt.py comparison-receipt.json --earlier earlier.zip '
            '--later later.zip --comparison comparison.json', language='bash')

shared=st.session_state['shared_clusters']
if not shared:
    st.warning('These exported shortlists have no shared clusters. No cluster comparison can be shown.')
else:
    overview=cluster_overview(report,shared)
    st.header('Changes across shared clusters')
    st.table(pd.DataFrame(overview))
    st.caption('Overlap (Jaccard) divides the number of genes exported in both runs by the number exported in either run. A rank change still counts as overlap.')
    if len(shared)>1:
        top=overview[0]['Changed entries']
        leaders=', '.join(r['Cluster'] for r in overview if r['Changed entries']==top)
        st.caption(f'Most changed by exported entries: {leaders} ({top}).')
        st.caption('Changed entries = added + removed + reranked; membership changes = added + removed. Neither measures biological change.')
    query = st.text_input('Find a gene across shared clusters', key='gene_query',
                          help='Enter the full exported gene identifier. Capitalization is ignored.').strip()
    if query:
        shared_set = set(shared)
        identifier = query.casefold()
        matches = [
            {'Gene': row['gene'], 'Cluster': row['cluster'], 'Shortlist change': row['change'],
             'Earlier rank': str(row['rank_A']) if row['rank_A'] is not None else 'Unavailable',
             'Later rank': str(row['rank_B']) if row['rank_B'] is not None else 'Unavailable'}
            for row in report['markers']
            if row['cluster'] in shared_set and str(row['gene']).casefold() == identifier
        ]
        if matches:
            st.dataframe(pd.DataFrame(matches), hide_index=True, width='stretch')
        else:
            st.info('No matching gene identifier appears in the exported shortlists for shared clusters.')
    cluster=st.selectbox('Shared cluster',shared,key='shared_cluster')
    rows=[r for r in report['markers'] if r['cluster']==cluster]
    st.subheader('Agreement by rank cutoff')
    st.caption('At each cutoff k, agreement is the number of genes in both top-k lists divided by k. The chart ends at the shorter exported list.')
    try:
        profile = rank_depth_profile(rows)
    except ValueError as error:
        st.info(str(error))
    else:
        depths = pd.DataFrame(profile)
        st.vega_lite_chart(depths, {
            'mark': {'type': 'line', 'point': len(profile) <= 50},
            'encoding': {
                'x': {'field': 'cutoff', 'type': 'quantitative', 'title': 'Rank cutoff (k)',
                      'axis': {'tickMinStep': 1}},
                'y': {'field': 'agreement', 'type': 'quantitative', 'title': 'Top-k agreement',
                      'scale': {'domain': [0, 1]}, 'axis': {'format': '.0%'}},
                'tooltip': [
                    {'field': 'cutoff', 'type': 'quantitative', 'title': 'Cutoff'},
                    {'field': 'shared_genes', 'type': 'quantitative', 'title': 'Shared genes'},
                    {'field': 'agreement', 'type': 'quantitative', 'format': '.1%', 'title': 'Agreement'},
                ],
            },
        })
        cutoff = st.number_input('Inspect rank cutoff', min_value=1, max_value=len(profile),
                                 value=min(10, len(profile)), step=1)
        point = profile[cutoff - 1]
        st.write(f"Shared genes at top {cutoff}: {point['shared_genes']} of {cutoff} ({point['agreement']:.1%}).")
        cluster_slug = re.sub(r'[^a-zA-Z0-9_-]+', '_', cluster)[:80]
        st.download_button('Download rank-depth CSV', depths.to_csv(index=False),
                           file_name=f'rank-depth-{cluster_slug}.csv', mime='text/csv', on_click='ignore')
        if st.checkbox('Show genes at this cutoff'):
            members = cutoff_membership(rows, cutoff)
            labels = {'both': 'Both', 'earlier_only': 'Earlier only', 'later_only': 'Later only'}
            table = pd.DataFrame(members).rename(columns={
                'gene': 'Gene', 'earlier_rank': 'Earlier rank', 'later_rank': 'Later rank',
                'membership': 'In top k',
            })
            table['In top k'] = table['In top k'].map(labels)
            for column in ('Earlier rank', 'Later rank'):
                table[column] = table[column].astype('Int64').astype('string').fillna('No exported row')
            st.dataframe(table, hide_index=True, width='stretch')
            st.caption('A rank greater than the cutoff places the gene farther down that export. '
                       'A missing row leaves its rank unknown.')
            selection = {'cluster': cluster, 'cutoff': cutoff, 'shared_genes': point['shared_genes'],
                         'members': members}
            st.download_button('Download genes at cutoff', json.dumps(selection, indent=2) + '\n',
                               file_name=f'top-{cutoff}-{cluster_slug}.json',
                               mime='application/json', on_click='ignore')
    counts={k:sum(r['change']==k for r in rows) for k in ['added','removed','reranked','unchanged']}
    st.header('Exported shortlist changes')
    st.table(pd.DataFrame([{'Added':counts['added'],'Removed':counts['removed'],'Reranked':counts['reranked'],'Unchanged':counts['unchanged']}]))
    st.caption('Counts refer to exported shortlist membership and position, not expression absence or biological identity.')
    if not any(counts[k] for k in ['added','removed','reranked']):
        st.success('No exported shortlist changes for this cluster.')
    if a==b or report['runs'][0]==report['runs'][1]:st.info('Identical exported runs.')
    for kind,label in [('added','Added to exported shortlist'),('removed','Removed from exported shortlist'),('reranked','Reranked within exported shortlist')]:
        st.subheader(label)
        selected=[r for r in rows if r['change']==kind]
        if not selected:st.caption('None.');continue
        if kind=='added':
            st.caption('The Earlier run export has no row for these genes, so their earlier ranks and filter outcomes are unavailable. Added does not mean newly expressed.')
        elif kind=='removed':
            st.caption('The Later run export has no row for these genes. Removed means removed from its exported shortlist, not absence of expression.')
        display=[]
        for row in selected:
            display.append({'Gene':row['gene'],'Evidence':reason_label(row),
                'Earlier rank':str(row['rank_A']) if row['rank_A'] is not None else 'Unavailable',
                'Later rank':str(row['rank_B']) if row['rank_B'] is not None else 'Unavailable',
                'Earlier detection':row['pct_in_A'],'Later detection':row['pct_in_B'],
                'Earlier min_pct':row['min_pct_A'],'Later min_pct':row['min_pct_B'],
                'Later top N':report['runs'][1]['config'].get('top_n'),
                'Rank from earlier prefix after filtering':row['rank_from_exported_prefix_B'],
                'Explanation':row['explanation']})
        st.dataframe(pd.DataFrame(display),hide_index=True,width='stretch')
    st.caption('Detection/min_pct are fractions (0.10 = 10%). Missing ranks are unavailable, never zero. raw is a storage location; preprocessing depends on the file.')
st.download_button('Download comparison JSON',comparison_json,
                   file_name='comparison.json',mime='application/json',on_click='ignore')
st.caption('The download contains the complete existing diff for all clusters; the selector only filters this view.')
