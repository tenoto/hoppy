#!/usr/bin/env python3
"""PyXspec worker; launch with the HEASoft Python, in an isolated output dir."""
import json
import math
from pathlib import Path
import sys


def main():
    from xspec import AllData,AllModels,Spectrum,Model,Fit,Plot,Xset
    cfg=json.loads(Path(sys.argv[1]).read_text())
    stem=cfg['stem']
    model_name=cfg.get('model','powerlaw+zbfeklor')
    if model_name not in ('powerlaw+zbfeklor','powerlaw+zbfekblor'):
        raise ValueError(f'Unsupported Fe line model: {model_name}')
    Xset.allowPrompting=False
    Xset.openLog('../logs/xspec.log')
    try:
        AllData.clear();AllModels.clear()
        spec=Spectrum(stem+'_src.pi')
        spec.background=''
        spec.multiresponse[0]=stem+'_core.rmf';spec.multiresponse[0].arf=stem+'_core.arf'
        spec.multiresponse[1]=stem+'_elc.rmf';spec.multiresponse[1].arf=stem+'_elc.arf'
        AllData.ignore('bad')
        lo,hi=cfg['energy_keV']
        spec.ignore(f'**-{lo} {hi}-**')
        core=Model(model_name,'source',1)
        tail=Model(model_name,'elc',2)
        names=[core(i).name.lower() for i in range(1,core.nParameters+1)]
        if core.nParameters!=5 or names[:2]!=['phoindex','norm'] or names[-1]!='norm':
            raise RuntimeError(f'Unexpected {model_name} parameters: {names}')
        redshift=[i for i in (3,4) if 'redshift' in names[i-1]]
        if len(redshift)!=1:raise RuntimeError(f'Cannot identify redshift: {names}')
        velocity=({3,4}-set(redshift)).pop()
        # Assign only the initial value to retain XSPEC's model-specific limits.
        core(1).values=1.85
        core(2).values=1.92
        core(redshift[0]).values=0.0
        core(velocity).values=300.0  # km/s, Gaussian sigma
        core(5).values=0.0007 if model_name.endswith('zbfekblor') else 0.0055
        # The XSPEC model defaults to frozen velocity/redshift; changing values
        # alone does not thaw them.  Fail rather than silently accepting a fit
        # with the wrong number of free parameters.
        core(velocity).frozen=False
        core(redshift[0]).frozen=False
        if core(velocity).frozen or core(redshift[0]).frozen:
            raise RuntimeError('Velocity or Redshift remained frozen')
        for i in range(1,6):tail(i).link=f'source:{i}'
        # 'yes' may continue beyond the limit and is unsuitable for unattended jobs.
        Fit.query='no';Fit.statMethod='cstat';Fit.nIterations=100
        statistics=[]
        for _ in range(3):
            Fit.perform()
            statistics.append(float(Fit.statistic))
            if len(statistics)>1 and abs(statistics[-1]-statistics[-2])<0.01:break
        if not math.isfinite(float(Fit.statistic)):raise ValueError('Nonfinite fit statistic')
        parameters=[{'name':core(i).name,'value':float(core(i).values[0]),'frozen':bool(core(i).frozen)} for i in range(1,6)]
        if parameters[velocity-1]['frozen'] or parameters[redshift[0]-1]['frozen']:
            raise RuntimeError('Velocity/Redshift was unexpectedly frozen after fit')
        Xset.save(stem+'_best_fit.xcm',info='a')
        Plot.device='/null';Plot.xAxis='keV';Plot.setRebin(5.,100,-1);Plot('data','resid')
        arrays={k:list(map(float,v)) for k,v in {
            'energy':Plot.x(),'energy_error':Plot.xErr(),
            'data':Plot.y(),'data_error':Plot.yErr(),
            'residual':Plot.y(plotWindow=2),'residual_error':Plot.yErr(plotWindow=2)}.items()}
        n=len(arrays['energy'])
        if not n or any(len(v)!=n for v in arrays.values()):raise ValueError('Invalid XSPEC plot arrays')
        if not all(math.isfinite(x) for v in arrays.values() for x in v):raise ValueError('Nonfinite plot arrays')
        result={'model':model_name,'energy_keV':[lo,hi],
                'statistic_name':Fit.statMethod,'statistic':float(Fit.statistic),'dof':int(Fit.dof),
                'parameters':parameters,'plot':arrays,'xspec_version':list(Xset.version),
                'background':'NXB comparison only; not subtracted or attached; gross spectrum C-stat fit',
                'fit_query':'no','maximum_iterations_per_fit':100,
                'fit_statistics':statistics,
                'repeat_fit_stable':len(statistics)>1 and abs(statistics[-1]-statistics[-2])<0.01,
                'velocity_parameter_index':velocity,
                'response':'two split components, core and ELC, linked parameters'}
        Path(stem+'_fit_result.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    finally:Xset.closeLog()


if __name__=='__main__':main()
