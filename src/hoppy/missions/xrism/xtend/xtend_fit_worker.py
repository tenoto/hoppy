"""Run one Xtend PHA with source RMF/ARF and measured local background.

This worker runs under the HEASoft Python that provides PyXspec. It never
changes the original step-05 spectra and writes a native XSPEC session.
"""
import json
import math
from pathlib import Path
import sys


def main():
    from xspec import AllData, AllModels, Spectrum, Model, Fit, Plot, Xset
    cfg=json.loads(Path(sys.argv[1]).read_text())
    Xset.allowPrompting=False
    Xset.openLog('../logs/xspec.log')
    try:
        AllData.clear();AllModels.clear()
        Xset.abund=cfg['abundance'];Xset.xsect=cfg['cross_section']
        spec=Spectrum(cfg['pha_name'])
        spec.background=cfg['background_name']
        spec.response=cfg['rmf_name'];spec.response.arf=cfg['arf_name']
        if not spec.background:raise RuntimeError('XSPEC background was not loaded')
        Plot.xAxis='keV';AllData.ignore('bad')
        lo,hi=cfg['energy_keV'];spec.ignore(f'**-{float(lo)} {float(hi)}-**')
        model=Model(cfg['model'])
        if set(map(int,cfg['parameters']))!=set(range(1,model.nParameters+1)):
            raise ValueError('Provide every model parameter with a 1-based index')
        for i in range(1,model.nParameters+1):
            item=cfg['parameters'][str(i)]
            model(i).values=item['values'];model(i).frozen=item['frozen']
        Fit.statTest='chi';Fit.statMethod='cstat';Fit.query='no';Fit.nIterations=cfg['iterations']
        first=None;second=None;attempt=0;stable=False
        for attempt in range(1,31):
            Fit.perform()
            second=float(Fit.statistic)
            if not math.isfinite(second):raise ValueError('Non-finite fit statistic')
            if first is not None and abs(second-first)<cfg['stability_delta_stat']:
                stable=True;break
            first=second
        errors={}
        if cfg['errors'] and stable:
            for i in range(1,model.nParameters+1):
                if not model(i).frozen:
                    try:
                        Fit.error(f"maximum 1000. {cfg['error_delta_stat']} {i}")
                        errors[str(i)]=list(model(i).error)
                    except Exception as exc:errors[str(i)]={'failure':str(exc)}
        parameters={str(i):{'name':model(i).name,'values':list(model(i).values),
                   'frozen':model(i).frozen,'error':errors.get(str(i))}
                   for i in range(1,model.nParameters+1)}
        stem=cfg['product_prefix']
        Xset.save(stem+'_best_fit.xcm',info='a')
        Plot.device='/null';Plot.background=True
        Plot.setRebin(cfg['plot_sigma'],cfg['plot_max_bins'],-1)
        Plot('data','resid')
        arrays={'energy':Plot.x(),'energy_error':Plot.xErr(),'data':Plot.y(),
                'data_error':Plot.yErr(),'model':Plot.model(),
                'background':Plot.backgroundVals(),
                'residual':Plot.y(plotWindow=2),'residual_error':Plot.yErr(plotWindow=2)}
        if not arrays['energy'] or any(len(v)!=len(arrays['energy']) for v in arrays.values()):
            raise ValueError('Unexpected XSPEC plot/background arrays')
        chi=float(Fit.testStatistic)
        if not math.isfinite(chi):chi=None
        record={'status':'complete','model':cfg['model'],'parameters':parameters,
                'statistic':float(Fit.statistic),'dof':int(Fit.dof),
                'fit_statistic':'W-stat (XSPEC cstat with Poisson background)',
                'xspec_stat_method':Fit.statMethod,'xspec_version':list(Xset.version),
                'abundance':Xset.abund,'cross_section':Xset.xsect,
                'energy_keV':cfg['energy_keV'],
                'background':'local Xtend background PHA loaded and used in XSPEC W-stat',
                'convergence':{'status':'stable_repeat_fit_review_required' if stable else 'not_stable',
                    'last_statistic':second,'previous_statistic':first,'attempts':attempt,
                    'tolerance':cfg['stability_delta_stat'],
                    'note':'Repeat-fit stability does not establish a global minimum.'},
                'science_validation':'pending',
                'test_statistic':{'name':Fit.statTest,'value':chi,
                    'dof':int(Fit.dof),'note':'Diagnostic chi-square only; may be invalid for sparse bins.'},
                'metadata':cfg['metadata'],'plot':arrays}
        Path(stem+'_fit_result.json').write_text(json.dumps(record,indent=2,allow_nan=False))
    finally:Xset.closeLog()

if __name__=='__main__':main()
