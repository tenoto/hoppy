from pathlib import Path

import numpy as np
from astropy.io import fits

from hoppy.execution import workflow as w
from hoppy.missions.xrism.register import ensure_observation
from hoppy.missions.xrism.resolve import resolve_nxb
from hoppy.missions.xrism.resolve.pipeline_plots import pixel_rate_maps
from hoppy.missions.xrism.resolve.science_products import lc_arrays


def setup_project(tmp_path):
    root=tmp_path/'project';root.mkdir()
    w.save(root/'user_config.yaml',{'schema_version':1,'archive_root':str(tmp_path/'heasarc'),
        'paths':{'archive':'archive','process':'process','analysis':'analysis'}})
    return root


def test_missing_observation_uses_shared_archive(tmp_path,monkeypatch):
    root=setup_project(tmp_path);calls=[]
    def fake_download(obsid,archive,scope,dry_run,metadata_root):
        calls.append((obsid,archive,scope,dry_run,metadata_root));return {'status':'planned'}
    monkeypatch.setattr('hoppy.missions.xrism.archive.download',fake_download)
    assert ensure_observation(root,'300057020',dry_run=True)['status']=='planned'
    assert calls==[('300057020',tmp_path/'heasarc','all',True,root)]


def test_nxb_reuses_shared_file_without_network(tmp_path,monkeypatch):
    root=setup_project(tmp_path);external=tmp_path/'heasarc/xrism/nxb/v3';external.mkdir(parents=True)
    for ext,col in (('evt','PI'),('ehk','CORTIME')):
        fits.HDUList([fits.PrimaryHDU(),fits.BinTableHDU.from_columns(
            [fits.Column(name=col,format='D',array=np.array([1.]))])]).writeto(external/f'xrism_nxbdb_v3_rsl.{ext}')
    monkeypatch.setattr(resolve_nxb,'urlopen',lambda *a,**k: (_ for _ in ()).throw(AssertionError('network')))
    assert resolve_nxb.database(root)==[external/'xrism_nxbdb_v3_rsl.evt',external/'xrism_nxbdb_v3_rsl.ehk']


def test_english_step_html_and_pixel_rates(tmp_path):
    dest=tmp_path/'06_qlcheck';dest.mkdir();(dest/'output').mkdir()
    ctx={'gti':[(0,10)],'all_data':np.array([(0,),(1,),(1,)],dtype=[('PIXEL','i4')]),
         'hp_data':np.array([(1,)],dtype=[('PIXEL','i4')])}
    metrics=pixel_rate_maps(dest/'output',ctx)
    assert metrics['max_all_cts_s']==.2
    assert (dest/'output/pixel_rate_map.pdf').is_file()
    w.step_page(dest,{'status':'complete','target':'Vela X-1','observed_target':'Vela X-1',
        'observation_date':'2025-01-01','exposure_ks':12.3,'science_validation':'pending'})
    page=(dest/'index.html').read_text()
    assert 'lang="en"' in page and 'Vela X-1' in page and '12.3 ks' in page
    assert 'Scientific review' not in page and 'science_validation' not in page


def test_lightcurve_discards_events_outside_gti():
    _,exposure,counts,rate,_=lc_arrays(np.array([1.,5.,15.,21.]),[(0.,10.),(20.,30.)],10.)
    assert counts.tolist()==[2,0,1]
    assert exposure.tolist()==[10.,0.,10.]
    assert np.isnan(rate[1])
