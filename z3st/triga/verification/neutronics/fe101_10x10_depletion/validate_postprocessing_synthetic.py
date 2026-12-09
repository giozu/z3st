"""Synthetic data only: validate 2100-row outputs, integrals and aggregations."""
import json
import runpy
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
import pandas as pd
import openmc
import openmc.deplete
from postprocess import postprocess_2d
from convergence import aggregate_history, aggregate_10x10_to_5x5, compare_convergence
ROOT=Path(__file__).resolve().parent
fixture=TemporaryDirectory(prefix='fe101_10x10_fixture_')
ns=runpy.run_path(str(ROOT/'validate_preparation.py'))['validate'](fixture.name)
audit_path=Path(fixture.name)/'prepared_inputs/preparation_audit.json'
meta=json.loads(audit_path.read_text())
domains=meta['domains']
ids=[d['material_id'] for d in domains]
times=np.arange(21)*175*3600.
rates={str(d['material_id']):float((d['radial_index']+d['axial_index'])*1e12) for d in domains}
heat=np.arange(1,101,dtype=float)*1e6
global_heat=1e9
class FakeResults:
    def __init__(self,*args): pass
    def __getitem__(self,index): return SimpleNamespace(index_mat={str(i):j for j,i in enumerate(ids)},rates=SimpleNamespace(index_nuc={'U235':0,'U238':1,'Pu239':2}),index_nuc={'U235':0,'U238':1,'Pu239':2,'Cs137':3})
    def get_times(self,**kwargs): return times
    def get_atoms(self,mid,nuc,**kwargs):
        d=domains[ids.index(int(mid))]
        initial=d['initial_atoms_by_nuclide'].get(nuc,0.)
        return times,np.full(21,initial)
    def get_reaction_rate(self,mid,nuc,reaction):
        share={'U235':.8,'U238':.15,'Pu239':.05}[nuc]
        return times,np.full(21,rates[mid]*share)
class FakeStatePoint:
    def __init__(self,*args): pass
    def __enter__(self): return self
    def __exit__(self,*args): pass
    def get_tally(self,name):
        if name=='factor-for-normalization': return SimpleNamespace(mean=np.array([global_heat]))
        if name=='FE101 B1 domain energy deposition': values=heat; score='heating-local'
        else:
            source=250000./(global_heat*openmc.data.JOULE_PER_EV)
            values=np.array([rates[str(mid)]/source for mid in ids]); score='fission'
        return SimpleNamespace(mean=values[:,None,None],scores=[score],filters=[SimpleNamespace(bins=ids)])
chain=SimpleNamespace(nuclides=[SimpleNamespace(name=n,reactions=[SimpleNamespace(type='fission')]) for n in ('U235','U238','Pu239')])
with TemporaryDirectory(prefix='fe101_10x10_synthetic_') as tmp:
    with patch.object(openmc,'StatePoint',FakeStatePoint),patch.object(openmc.deplete,'Results',FakeResults),patch.object(openmc.deplete.Chain,'from_xml',return_value=chain):
        frame=postprocess_2d(tmp,audit_path)
    final=frame[frame.time_h==3500].sort_values(['radial_index','axial_index'])
    expected=np.array([rates[str(d['material_id'])]*times[-1]/d['initial_U_Zr_atoms'] for d in domains])
    assert np.allclose(final.FIMA,expected,rtol=1e-14,atol=0)
    power=250000.*heat/global_heat
    expected_bu=power*times[-1]/(8.64e10*np.array([d['initial_U_mass_kg'] for d in domains]))
    assert np.allclose(final.BU_MWd_kgU,expected_bu,rtol=1e-14,atol=0)
    assert np.allclose(frame.fission_rate_per_s,frame.tally_fission_rate_per_s,rtol=1e-14)
    whole=aggregate_history(frame,['time_h'])
    rings=aggregate_history(frame,['time_h','radial_index'])
    axial=aggregate_history(frame,['time_h','axial_index'])
    assert len(whole)==21 and len(rings)==210 and len(axial)==210
    transfer=pd.read_csv(Path(tmp)/'postprocessing/zest_FIMA_2D_10x10.csv')
    assert set(['time_h','radial_index','axial_index','r_in_cm','r_out_cm','z_low_cm','z_high_cm','FIMA'])<=set(transfer.columns)
    assert np.allclose(transfer[transfer.time_h==0].FIMA,0)
    coarse=aggregate_10x10_to_5x5(frame)
    assert len(coarse)==525
    coarse_path=Path(tmp)/'coarse.csv'
    coarse.to_csv(coarse_path,index=False)
    benchmark=compare_convergence(tmp,audit_path,coarse_path)
    assert benchmark['coarse_comparison_rows']==525
    assert max(m['max_absolute_relative_difference'] for m in benchmark['metrics'] if m['time_h']>0)<1e-12
    # A deliberately 10% smaller reference must give 1/9 relative difference.
    perturbed=coarse.copy()
    for field in ['cumulative_fissions','cumulative_deposited_energy_J','FIMA','FIMA_percent','BU_MWd_kgU']:
        perturbed[field] *= 0.9
    perturbed.to_csv(coarse_path,index=False)
    benchmark=compare_convergence(tmp,audit_path,coarse_path)
    for metric in benchmark['metrics']:
        if metric['time_h']==0:
            assert metric['max_absolute_relative_difference'] is None
        else:
            for field in ['max_absolute_relative_difference','RMS_relative_difference','FE_mean_FIMA_relative_difference','FE_mean_BU_relative_difference']:
                assert np.isclose(metric[field],1/9,rtol=1e-12)
            assert metric['max_FIMA_positions_fine'] and metric['max_FIMA_positions_reference']
    pending=compare_convergence(tmp,audit_path)
    assert pending['future_5x5_status']=='missing; comparison pending'

fixture.cleanup()
print('PASS: SYNTHETIC ONLY — 2100 rows, all-nuclide fission sum, fixed-denominator FIMA, deposited-energy BU, transfer schema, weighted FE/radial/axial aggregation')
