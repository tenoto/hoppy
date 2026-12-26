from pathlib import Path
import numpy as np
import pytest
from astropy.io import fits
from hoppy.execution import workflow as w
from hoppy.missions.xrism.resolve import pipeline as p
from hoppy.missions.xrism.resolve import pipeline_plots as plots


def test_ids_and_collision(tmp_path):
    a=w.allocate(tmp_path,'01','2611061210');a.mkdir()
    b=w.allocate(tmp_path,'01','2611061210');b.mkdir()
    assert b.name=='01_reprocess_2611061210_02'
    assert w.allocate(tmp_path,'01','2611061210').name.endswith('_03')


def test_transitive_stale_rejected():
    wf=w.fresh('000145000','3C273')
    wf['adopted']={'01':{'directory':'a','dependencies':{}},'02':{'directory':'b','dependencies':{'01':'a'}},'03':{'directory':'c','dependencies':{'01':'a','02':'b'}}}
    assert w.adopted(wf,'03')['directory']=='c'
    wf['adopted']['01']['directory']='new'
    with pytest.raises(ValueError,match='stale'):w.adopted(wf,'03')


def test_failed_retry_keeps_adoption_and_html(tmp_path,monkeypatch):
    obs=tmp_path/'process/xrism/000145000/resolve';obs.mkdir(parents=True)
    wf=w.fresh('000145000','3C273');cfg={'obsid':'000145000','target':'3C273'}
    def success(root,obs,wf,cfg,num,dest,execute):
        dest.mkdir();(dest/'output').mkdir();(dest/'output/test.dat').write_text('data')
        w.save(dest/'step.yaml',{'status':'complete'})
    monkeypatch.setattr(p,'dispatch',success);p.run_step(tmp_path,obs,wf,cfg,'01',True)
    selected=wf['adopted']['01']['directory']
    def fail(*args):raise RuntimeError('fake internal failure')
    monkeypatch.setattr(p,'dispatch',fail)
    with pytest.raises(RuntimeError):p.run_step(tmp_path,obs,wf,cfg,'01',True)
    assert wf['adopted']['01']['directory']==selected
    assert [a['status'] for a in wf['attempts']]==['complete','failed']
    page=(obs/'index.html').read_text()
    assert '#166534' in page and '#B91C1C' in page and selected+'/index.html' in page
    assert str(tmp_path) not in page
    p.verify_step(obs,wf['adopted']['01'])
    (obs/selected/'output/test.dat').write_text('changed')
    with pytest.raises(ValueError,match='changed'):p.verify_step(obs,wf['adopted']['01'])


def test_reset_only_target_and_preflight_failure_preserves(tmp_path,monkeypatch):
    cfg={'obsid':'000145000','target':'3C273'}
    a=tmp_path/'archive/xrism/000145000/a';b=tmp_path/'process/xrism/201131010/b';c=tmp_path/'process/xrism/000145000/resolve/old'
    for f in (a,b,c):f.parent.mkdir(parents=True,exist_ok=True);f.write_text('keep')
    def fail(*args):raise RuntimeError('Missing CALDB')
    monkeypatch.setattr(p,'dispatch',fail)
    with pytest.raises(RuntimeError):p.reset(tmp_path,cfg,True)
    assert c.exists()
    monkeypatch.setattr(p,'dispatch',lambda *a:None)
    p.reset(tmp_path,cfg,False);assert c.exists()
    p.reset(tmp_path,cfg,True);assert not c.exists() and a.exists() and b.exists()


def test_reset_rejects_symlink(tmp_path,monkeypatch):
    target=tmp_path/'elsewhere';target.mkdir();obs=tmp_path/'process/xrism/000145000/resolve';obs.parent.mkdir(parents=True);obs.symlink_to(target)
    monkeypatch.setattr(p,'dispatch',lambda *a:None)
    with pytest.raises(ValueError):p.reset(tmp_path,{'obsid':'000145000','target':'3C273'},True)
    assert target.exists()


def test_caldb_missing_indexed_file(tmp_path,monkeypatch):
    directory=tmp_path/'data/xrism/resolve';directory.mkdir(parents=True)
    h=fits.BinTableHDU.from_columns([fits.Column(name='CAL_FILE',format='50A',array=['xa_rsl_rmfparam_test.fits']),fits.Column(name='CAL_DIR',format='50A',array=['data/xrism/resolve']),fits.Column(name='CAL_QUAL',format='I',array=[0])])
    fits.HDUList([fits.PrimaryHDU(),h]).writeto(directory/'caldb.indx')
    monkeypatch.setenv('CALDB',str(tmp_path))
    with pytest.raises(FileNotFoundError,match='missing RMF'):p.caldb_check()
    fits.HDUList([fits.PrimaryHDU(),fits.BinTableHDU(name='GAUSFWHM1')]).writeto(directory/'xa_rsl_rmfparam_test.fits')
    assert len(p.caldb_check()['rmf_files'])==1


def test_screen_plots_branch_and_unchanged_gti(tmp_path):
    (tmp_path/'output').mkdir()
    d=np.array([(600,),(12000,),(18000,)],dtype=[('PI','i4')])
    masks={'01_pi':np.array([1,1,1],bool),'02_rise':np.array([1,0,1],bool),'03_proximity':np.array([0,1,1],bool)}
    plots.screening_plots(tmp_path,d,masks,[[0,10],[20,30]],[[0,30]],[[0,10],[20,30]])
    s=w.read(tmp_path/'output/plot_data.yaml');assert s['final_GTI_changed'] is False
    assert s['parents']['03_proximity']=='01_pi'
    assert len(list((tmp_path/'output').glob('*.png')))==3


def test_gain_no_samples_and_valid_samples(tmp_path):
    source=tmp_path/'source';out=tmp_path/'output';source.mkdir();out.mkdir()
    cols=[fits.Column(name='TIME',format='D',array=[5.,25.]),fits.Column(name='PIXEL',format='I',array=[0,0]),fits.Column(name='COR_FIT',format='D',array=[1.,np.nan]),fits.Column(name='TELAPSE',format='D',array=[2.,2.])]
    h=fits.BinTableHDU.from_columns(cols,name='DRIFT_ENERGY');h.header.update(MJDREF=58484.,TIMEUNIT='s',TIMESYS='TT')
    fits.HDUList([fits.PrimaryHDU(),h]).writeto(source/'test.ghf')
    record=plots.gain_plots(source,out,{'MJDREF':58484.,'TIMEUNIT':'s','TIMESYS':'TT','TSTART':0.,'TSTOP':30.})
    pix=record['files'][0]['pixels'];assert pix[0]['invalid']==1 and pix[1]['valid']==0
    assert (out/'gain_time_01.png').exists()


def test_xspec_worker_one_spectrum_two_tied_models(tmp_path,monkeypatch):
    """API mock checks wiring only; does not validate real XSPEC physics."""
    import json,sys
    from types import SimpleNamespace
    from hoppy.missions.xrism.resolve import xspec_worker
    cfg={'model':'tbabs*powerlaw','abundance':'wilm','cross_section':'vern','energy_keV':[2,10],
         'pha_name':'xa000145000rsl_hp_spec.pi','response_stem':'xa000145000rsl_hp',
         'product_prefix':'xa000145000rsl_hp','metadata':{'obsid':'000145000'},
         'parameters':{str(i):{'values':[v,.01,0,0,100,1000],'frozen':False} for i,v in enumerate([.02,1.7,.01],1)},
         'iterations':100,'stability_delta_stat':.01,'errors':True,'error_delta_stat':2.706,'plot_sigma':5,'plot_max_bins':100}
    (tmp_path/'config.json').write_text(json.dumps(cfg));monkeypatch.chdir(tmp_path);monkeypatch.setattr(sys,'argv',['worker','config.json'])
    created=[];models=[]
    class Responses(dict):
        def __setitem__(self,key,value):super().__setitem__(key,SimpleNamespace(rmf=value,arf=None))
    def spectrum(name):
        s=SimpleNamespace(multiresponse=Responses(),ignore=lambda x:None);created.append(s);return s
    class Model:
        def __init__(self,expr,name,source):
            self.expr=expr;self.source=source;self.nParameters=3
            self.params={i:SimpleNamespace(name=str(i),values=[],frozen=False,link='',error=(0.,1.,'FFFFFFFFF')) for i in range(1,4)};models.append(self)
        def __call__(self,i):return self.params[i]
    class Plot:
        def __call__(self,*a):pass
        def setRebin(self,*a):pass
        def x(self,*a,**kw):return [3.,4.]
        xErr=y=yErr=model=x
    ignored=[]
    xs=SimpleNamespace(AllData=SimpleNamespace(clear=lambda:None,ignore=ignored.append),AllModels=SimpleNamespace(clear=lambda:None),Spectrum=spectrum,Model=Model,
        Fit=SimpleNamespace(perform=lambda:None,statistic=10.,dof=12,error=lambda x:None,testStatistic=11.),Plot=Plot(),
        Xset=SimpleNamespace(openLog=lambda x:None,closeLog=lambda:None,save=lambda *a,**kw:None,version=('2.2','12.15')))
    monkeypatch.setitem(sys.modules,'xspec',xs);xspec_worker.main()
    assert len(created)==1 and set(created[0].multiresponse)=={0,1}
    assert ignored==['bad']
    assert [m.source for m in models]==[1,2]
    assert all(models[1](i).link==f'source:{i}' for i in range(1,4))
    result=json.loads((tmp_path/'xa000145000rsl_hp_fit_result.json').read_text());assert result['statistic']==10.
    assert result['convergence']['status']=='stable_repeat_fit_review_required'
