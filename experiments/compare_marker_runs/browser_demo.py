"""Verify sample/upload mode parity against the retained bundles in Chromium."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

from compare import compare
from browser_support import open_app,wait_counts

ROOT=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument('--url',default='http://127.0.0.1:8510')
    parser.add_argument('--output',type=Path,default=Path('/tmp/comparison-demo-browser'))
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    earlier=ROOT/'pancreas/results/earlier.zip';later=ROOT/'pancreas/results/later.zip'
    expected=compare(earlier,later)
    checks=[]
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox'])
        page=browser.new_page(viewport={'width':1450,'height':1050},accept_downloads=True)
        app=open_app(page,args.url)
        app.get_by_role('button',name='Try sample comparison',exact=True).wait_for(timeout=120000)
        expect(app.locator('input[type=file]')).to_have_count(2,timeout=60000)
        assert 'inspect changes in their exported marker shortlists' in app.locator('body').inner_text()
        app.get_by_role('button',name='Try sample comparison',exact=True).click()
        app.get_by_role('heading',name='Changes across shared clusters',exact=True).wait_for()
        page.wait_for_timeout(800)
        expect(app.get_by_role('radio',name='Muraro sample',exact=True)).to_be_checked(timeout=60000)
        expect(app.locator('input[type=file]')).to_have_count(0,timeout=60000)
        settings=app.locator('[data-testid=stTable]').first
        for value in ['min_pct','0.1','0.25']:expect(settings).to_contain_text(value,timeout=60000)
        app.get_by_text('Most changed by exported entries: beta (28).',exact=True).wait_for()
        def select(cluster):
            box=app.get_by_role('combobox',name='Shared cluster',exact=True)
            box.scroll_into_view_if_needed();page.wait_for_timeout(300);box.click();page.wait_for_timeout(500)
            app.get_by_role('option',name=cluster,exact=True).click();page.wait_for_timeout(1000)
        def download(name):
            with page.expect_download() as pending:app.get_by_text('Download comparison JSON',exact=True).click()
            path=args.output/(name+'.json');pending.value.save_as(path)
            assert json.loads(path.read_text())==expected
            checks.append({'mode':name,'download_matches_comparator':True})
        select('beta')
        wait_counts(app,[9,9,10,1])
        app.get_by_text('The Earlier run export has no row for these genes',exact=False).wait_for()
        expect(app.get_by_text('Shared genes at top 10: 7 of 10 (70.0%).', exact=True)).to_be_visible()
        cutoff = app.get_by_role('spinbutton', name='Inspect rank cutoff')
        cutoff.fill('5')
        cutoff.press('Enter')
        expect(app.get_by_text('Shared genes at top 5: 3 of 5 (60.0%).', exact=True)).to_be_visible()
        app.get_by_text('Show genes at this cutoff', exact=True).click()
        with page.expect_download() as member_download:
            app.get_by_text('Download genes at cutoff', exact=True).click()
        member_path = args.output / 'top-5-beta.json'
        member_download.value.save_as(member_path)
        selection = json.loads(member_path.read_text())
        assert (selection['cluster'], selection['cutoff'], selection['shared_genes']) == ('beta', 5, 3)
        members = {row['gene']: row for row in selection['members']}
        assert len(members) == 7
        assert {gene for gene, row in members.items() if row['membership'] == 'both'} == {'INS', 'WSCD2', 'MAFA'}
        assert members['HHATL']['earlier_rank'] == 6 and members['ZNF385D']['later_rank'] is None
        checks.append({'cutoff_membership_download_verified': True})
        with page.expect_download() as depth_download:
            app.get_by_text('Download rank-depth CSV', exact=True).click()
        csv_path = args.output / 'rank-depth-beta.csv'
        depth_download.value.save_as(csv_path)
        with csv_path.open(newline='') as source:
            points = list(csv.DictReader(source))
        assert [int(point['cutoff']) for point in points] == list(range(1, 21))
        assert points[4] == {'cutoff': '5', 'shared_genes': '3', 'agreement': '0.6'}
        assert points[-1] == {'cutoff': '20', 'shared_genes': '11', 'agreement': '0.55'}
        download('sample-beta')
        app.get_by_text('Export coverage and file checksums', exact=True).click()
        with page.expect_download() as receipt_download:
            app.get_by_text('Download comparison receipt', exact=True).click()
        receipt_path = args.output / 'comparison-receipt.json'
        receipt_download.value.save_as(receipt_path)
        with page.expect_download() as verifier_download:
            app.get_by_text('Download offline verifier', exact=True).click()
        verifier_path = args.output / 'verify_receipt.py'
        verifier_download.value.save_as(verifier_path)
        assert verifier_path.read_bytes() == (ROOT / 'verify_receipt.py').read_bytes()
        receipt = json.loads(receipt_path.read_text())
        assert receipt['sha256'] == {
            label: hashlib.sha256(path.read_bytes()).hexdigest()
            for label, path in [('earlier_zip', earlier), ('later_zip', later),
                                ('comparison_json', args.output / 'sample-beta.json')]
        }
        assert receipt['cluster_coverage'] == [
            dict(cluster=name, earlier_rows=20, later_rows=20, presence='both')
            for name in ['alpha', 'beta', 'duct']
        ]
        checks.append({'receipt_checksums_and_cluster_counts_verified': True})
        app.get_by_role('heading',name='Added to exported shortlist',exact=True).scroll_into_view_if_needed()
        page.screenshot(path=str(args.output/'sample-beta.png'))
        select('duct')
        wait_counts(app,[5,5,15,0])
        download('sample-duct')
        upload_label=app.get_by_text('Upload my bundles',exact=True)
        upload_label.scroll_into_view_if_needed();page.wait_for_timeout(300);upload_label.click()
        page.wait_for_timeout(800)
        expect(app.get_by_role('radio',name='Upload my bundles',exact=True)).to_be_checked(timeout=60000)
        expect(app.locator('input[type=file]')).to_have_count(2,timeout=60000)
        expect(app.get_by_role('heading',name='Exported shortlist changes',exact=True)).to_have_count(0)
        expect(app.get_by_text('Download comparison JSON',exact=True)).to_have_count(0)
        for i, path in enumerate([earlier, later]):
            app.locator('input[type=file]').nth(i).set_input_files(str(path))
            expect(app.get_by_text(path.name, exact=True)).to_be_visible(timeout=60000)
        app.get_by_role('heading',name='Exported shortlist changes',exact=True).wait_for();page.wait_for_timeout(800)
        select('beta');wait_counts(app,[9,9,10,1]);download('uploaded-beta')
        # An invalid replacement must remove the uploaded result, not show the sample.
        app.locator('input[type=file]').nth(1).set_input_files({'name':'invalid.zip','mimeType':'application/zip','buffer':b'broken'})
        app.get_by_text('Invalid or incomplete export bundle:',exact=False).wait_for()
        expect(app.get_by_text('Download comparison JSON',exact=True)).to_have_count(0)
        app.get_by_role('button',name='Try sample comparison',exact=True).click()
        app.get_by_role('heading',name='Exported shortlist changes',exact=True).wait_for();page.wait_for_timeout(800)
        wait_counts(app,[4,4,15,1])
        expect(app.get_by_role('combobox',name='Shared cluster',exact=True)).to_have_value('alpha')
        expect(app.get_by_text('Invalid or incomplete export bundle:',exact=False)).to_have_count(0,timeout=60000)
        download('sample-after-invalid-upload')
        app.get_by_text('PBMC scenarios', exact=True).click()
        wait_counts(app, [7, 7, 12, 1])
        app.get_by_text('Compare ranks across all four PBMC exports', exact=True).click()
        expect(app.get_by_text('6 of 27 genes appear in all four B-cell exports.', exact=True)).to_be_visible()
        app.get_by_role('slider').first.press('End')
        expect(app.get_by_text('Showing 6 genes.', exact=False)).to_be_visible(timeout=15000)
        expect(app.get_by_text('Download filtered PBMC ranks', exact=True)).to_have_count(1)
        with page.expect_download() as matrix_download:
            app.get_by_text('Download filtered PBMC ranks', exact=True).click()
        matrix_path = args.output / 'pbmc-ranks.csv'
        matrix_download.value.save_as(matrix_path)
        with matrix_path.open(newline='') as source:
            genes = list(csv.DictReader(source))
        assert len(genes) == 6
        assert {row['Gene'] for row in genes} == {'AC079767.4', 'VPREB3', 'LINC00926', 'CD79A', 'TCL1A', 'FCER2'}
        checks.append({'filtered_pbmc_ranks_verified': True})
        for scenario, counts in [('Shorten the shortlist', [0, 10, 0, 10]),
                                 ('Change both settings', [0, 10, 9, 1])]:
            app.get_by_role('combobox', name='PBMC scenario', exact=True).click()
            app.get_by_role('option', name=scenario, exact=True).click()
            wait_counts(app, counts)
        with page.expect_download() as pbmc_download:
            app.get_by_text('Download comparison JSON', exact=True).click()
        pbmc_path = args.output / 'pbmc-combined.json'
        pbmc_download.value.save_as(pbmc_path)
        assert json.loads(pbmc_path.read_text()) == compare(ROOT/'extended/A.zip', ROOT/'extended/combined/B.zip')
        checks.append({'pbmc_scenario_switches_and_download_verified': True})
        browser.close()
    result={'checks':checks,'setting_and_cluster_overview_correct':True,
            'sample_upload_switch_clears_visible_results':True,'invalid_upload_does_not_reuse_sample':True,
            'sample_action_recovers_and_resets_cluster':True}
    (args.output/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
