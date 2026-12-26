"""Standalone worker: uses the HEASoft Python, not HOPPY's virtualenv."""
import json
import math
from pathlib import Path
import sys


def main():
    from xspec import AllData,AllModels,Spectrum,Model,Fit,Plot,Xset
    cfg=json.loads(Path(sys.argv[1]).read_text())
    Xset.allowPrompting=False;Xset.openLog('../logs/xspec.log')
    try:
        AllData.clear();AllModels.clear()
        Xset.abund=cfg['abundance'];Xset.xsect=cfg['cross_section']
        spectrum=Spectrum(cfg['pha_name'])
        spectrum.background=''
        spectrum.multiresponse[0]=cfg['response_stem']+'_core.rmf';spectrum.multiresponse[0].arf=cfg['response_stem']+'_core.arf'
        spectrum.multiresponse[1]=cfg['response_stem']+'_elc.rmf';spectrum.multiresponse[1].arf=cfg['response_stem']+'_elc.arf'
        Plot.xAxis='keV';AllData.ignore('bad')
        lo,hi=cfg['energy_keV'];spectrum.ignore(f'**-{float(lo)} {float(hi)}-**')
        core=Model(cfg['model'],'source',1);tail=Model(cfg['model'],'elc',2)
        if set(map(int,cfg['parameters']))!=set(range(1,core.nParameters+1)):
            raise ValueError('Provide every model parameter in fit.parameters, using 1-based indices')
        for i in range(1,core.nParameters+1):
            item=cfg['parameters'][str(i)]
            core(i).values=item['values'];core(i).frozen=item['frozen']
            tail(i).link=f'source:{i}'
        Fit.statTest='chi';Fit.statMethod='cstat';Fit.query='no';Fit.nIterations=cfg['iterations']
        Fit.perform();first=float(Fit.statistic)
        for attempt in range(2,31):
            Fit.perform();second=float(Fit.statistic)
            if abs(second-first)<cfg['stability_delta_stat'] or attempt==30:break
            first=second
        if not math.isfinite(second):raise ValueError('Non-finite fit statistic')
        stable=abs(second-first)<cfg['stability_delta_stat']
        errors={}
        if cfg['errors'] and stable:
            for i in range(1,core.nParameters+1):
                if not core(i).frozen:
                    try:
                        Fit.error(f"maximum 1000. {cfg['error_delta_stat']} source:{i}")
                        errors[str(i)]=list(core(i).error)
                    except Exception as exc:errors[str(i)]={'failure':str(exc)}
        parameters={str(i):{'name':core(i).name,'values':list(core(i).values),'frozen':core(i).frozen,
                           'error':errors.get(str(i)),'elc_link':tail(i).link} for i in range(1,core.nParameters+1)}
        stem=cfg['product_prefix']
        Xset.save(stem+'_best_fit.xcm',info='a')
        Plot.device='/null';Plot.setRebin(cfg['plot_sigma'],cfg['plot_max_bins'],-1)
        Plot('data','resid')
        arrays={'energy':Plot.x(),'energy_error':Plot.xErr(),'data':Plot.y(),'data_error':Plot.yErr(),
                'model':Plot.model(),'residual':Plot.y(plotWindow=2),'residual_error':Plot.yErr(plotWindow=2)}
        if not arrays['energy'] or any(len(v)!=len(arrays['energy']) for v in arrays.values()):raise ValueError('Unexpected plot arrays')
        result={'status':'complete','model':cfg['model'],'parameters':parameters,'statistic':float(Fit.statistic),'dof':int(Fit.dof),
          'statistic_name':Fit.statMethod,'xspec_version':list(Xset.version),'abundance':Xset.abund,'cross_section':Xset.xsect,
          'energy_keV':cfg['energy_keV'],'background':'not modeled or subtracted; quick check only',
          'convergence':{'status':'stable_repeat_fit_review_required' if stable else 'not_stable',
              'first_statistic':first,'second_statistic':second,'tolerance':cfg['stability_delta_stat'],
              'note':'Repeat-fit stability is not proof of a global optimum; review XSPEC log and error flags.'},
          'science_validation':'pending','plot':arrays}
        result['metadata']=cfg['metadata']
        result['test_statistic']={'name':Fit.statTest, 'value':float(Fit.testStatistic), 'dof':int(Fit.dof), 'note':'Diagnostic chi-square; not minimized; may be invalid for sparse bins.'}
        Path(stem+'_fit_result.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    finally:Xset.closeLog()

if __name__=='__main__':main()
