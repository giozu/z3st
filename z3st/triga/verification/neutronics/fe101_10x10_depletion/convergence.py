"""Conservative fine/coarse comparison. No transport or depletion calls."""
import json
from pathlib import Path
import numpy as np
import pandas as pd


def aggregate_history(history, keys):
    columns = ['volume_cm3', 'initial_U_Zr_atoms', 'initial_U_mass_kg',
               'cumulative_fissions', 'cumulative_deposited_energy_J',
               'fission_rate_per_s', 'deposited_power_W',
               'U235_atoms', 'U238_atoms', 'Pu239_atoms', 'Cs137_atoms']
    columns += [c for c in ['tally_fission_rate_per_s', 'heating_local_eV_per_source'] if c in history]
    grouped = history.groupby(keys, as_index=False)[columns].sum()
    grouped['FIMA'] = grouped.cumulative_fissions/grouped.initial_U_Zr_atoms
    grouped['FIMA_percent'] = 100*grouped.FIMA
    grouped['BU_MWd_kgU'] = grouped.cumulative_deposited_energy_J/(8.64e10*grouped.initial_U_mass_kg)
    weighted = history.assign(weighted_FIMA=history.FIMA*history.initial_U_Zr_atoms,
                              weighted_BU=history.BU_MWd_kgU*history.initial_U_mass_kg)
    check = weighted.groupby(keys, as_index=False)[['weighted_FIMA', 'weighted_BU']].sum()
    assert np.allclose(grouped.FIMA, check.weighted_FIMA/grouped.initial_U_Zr_atoms, rtol=1e-12, atol=1e-18)
    assert np.allclose(grouped.BU_MWd_kgU, check.weighted_BU/grouped.initial_U_mass_kg, rtol=1e-12, atol=1e-15)
    return grouped


def aggregate_10x10_to_5x5(history):
    """Sum four extensive records, then recompute FIMA and BU denominators."""
    assert not history.duplicated(['time_h','radial_index','axial_index']).any()
    assert history.groupby('time_h').size().eq(100).all()
    assert set(history.radial_index)==set(range(1,11))
    assert set(history.axial_index)==set(range(1,11))
    fine = history.copy()
    fine.radial_index = (fine.radial_index+1)//2
    fine.axial_index = (fine.axial_index+1)//2
    keys = ['time_h','radial_index','axial_index']
    assert fine.groupby(keys).size().eq(4).all()
    result = aggregate_history(fine, keys)
    bounds = fine.groupby(keys, as_index=False).agg(
        r_in_cm=('r_in_cm','min'), r_out_cm=('r_out_cm','max'),
        z_low_cm=('z_low_cm','min'), z_high_cm=('z_high_cm','max'))
    return result.merge(bounds, on=keys, validate='one_to_one')


def relative_difference(actual, reference):
    actual, reference = np.asarray(actual), np.asarray(reference)
    return np.divide(actual-reference, reference,
                     out=np.full(actual.shape, np.nan), where=reference!=0)


def compare_convergence(run_directory, preparation_audit, five_by_five_history=None):
    """Produce available reference diagnostics; missing future 5x5 is explicit."""
    meta = json.loads(Path(preparation_audit).read_text())
    out = Path(run_directory)/'postprocessing'
    history = pd.read_csv(out/'domain_history.csv')
    assert len(history)==2100
    coarse = aggregate_10x10_to_5x5(history)
    coarse.to_csv(out/'aggregated_10x10_to_5x5.csv', index=False)
    axial = aggregate_history(history, ['time_h','axial_index'])
    radial = aggregate_history(history, ['time_h','radial_index'])
    whole = aggregate_history(history, ['time_h'])
    axial.to_csv(out/'axial_10_history.csv', index=False)
    radial.to_csv(out/'radial_10_history.csv', index=False)
    whole.to_csv(out/'FE_mean_history.csv', index=False)
    # Radial history exists only at five rings: preserve fine profile, compare pairs.
    radial5 = aggregate_history(coarse, ['time_h','radial_index'])
    ref_path = Path(preparation_audit).parent/meta['radial_benchmark']
    reference = pd.DataFrame(json.loads(ref_path.read_text())['history']).rename(columns={'ring':'radial_index'})
    comparison = radial5.merge(reference, on=['time_h','radial_index'], suffixes=('_fine','_reference'), validate='one_to_one')
    assert len(comparison)==105
    for field in ['FIMA','BU_MWd_kgU','fission_rate_per_s','deposited_power_W']:
        comparison[field+'_relative_difference'] = relative_difference(comparison[field+'_fine'], comparison[field+'_reference'])
    comparison.to_csv(out/'radial_pairs_vs_previous_5rings.csv', index=False)
    # Static profile comparison is at t=0, using rates/densities; FIMA(0)=0.
    static_path = Path(preparation_audit).parent/meta['static_benchmark']
    static = json.loads(static_path.read_text())
    static_rows = pd.DataFrame(static['axial_rows']).rename(columns={'axial_zone':'axial_index'})
    for frame, name in [(axial[axial.time_h==0].copy(),'axial_10_initial_normalized'),
                        (aggregate_history(coarse,['time_h','axial_index']).query('time_h==0').copy(),'axial_pairs_vs_static_5')]:
        frame['fission_density'] = frame.fission_rate_per_s/frame.volume_cm3
        frame['power_density'] = frame.deposited_power_W/frame.volume_cm3
        frame['initial_FIMA_slope_per_s'] = frame.fission_rate_per_s/frame.initial_U_Zr_atoms
        for field in ['fission_density','power_density','initial_FIMA_slope_per_s']:
            frame[field+'_normalized'] = frame[field]/np.average(frame[field],weights=frame.volume_cm3)
        if name=='axial_pairs_vs_static_5':
            frame = frame.merge(static_rows[['axial_index','fission/fission_mean','power/power_mean']], on='axial_index',validate='one_to_one')
            frame['fission_relative_difference'] = relative_difference(frame.fission_density_normalized,frame['fission/fission_mean'])
            frame['power_relative_difference'] = relative_difference(frame.power_density_normalized,frame['power/power_mean'])
        else:
            # Geometric zone mapping only; coarse values are not interpolated physics.
            frame['reference_axial_index'] = (frame.axial_index+1)//2
            frame = frame.merge(static_rows[['axial_index','fission/fission_mean','power/power_mean']].rename(columns={'axial_index':'reference_axial_index'}),on='reference_axial_index',validate='many_to_one')
        frame.to_csv(out/(name+'.csv'), index=False)
    summary = {'coarse_comparison_rows':0,'metrics':[],
               'future_5x5_status':'missing; comparison pending',
               'relative_difference':'(fine-reference)/reference; undefined at reference zero',
               'RMS_definition':'sqrt(mean(relative_difference**2)) over nonzero-reference domains; unweighted equal-area/equal-height domains',
               'uncertainties':'Diagnostic differences; Monte Carlo covariance and time integration errors are not propagated.'}
    if five_by_five_history is not None:
        ref = pd.read_csv(five_by_five_history)
        keys = ['time_h','radial_index','axial_index']
        assert len(ref)==525 and ref.groupby('time_h').size().eq(25).all()
        assert set(ref.radial_index)==set(range(1,6)) and set(ref.axial_index)==set(range(1,6))
        local = coarse.merge(ref,on=keys,suffixes=('_fine','_reference'),validate='one_to_one')
        assert len(local)==525
        for field in ['volume_cm3','initial_U_Zr_atoms','initial_U_mass_kg','r_in_cm','r_out_cm','z_low_cm','z_high_cm']:
            assert np.allclose(local[field+'_fine'],local[field+'_reference'],rtol=1e-12,atol=1e-14)
        for field in ['FIMA','BU_MWd_kgU']:
            local[field+'_difference'] = local[field+'_fine']-local[field+'_reference']
            local[field+'_relative_difference'] = relative_difference(local[field+'_fine'],local[field+'_reference'])
        local.to_csv(out/'local_5x5_resolution_differences.csv', index=False)
        # Resolve fine-scale variation relative to the corresponding coarse cell.
        expanded = history.assign(coarse_radial_index=(history.radial_index+1)//2,
                                  coarse_axial_index=(history.axial_index+1)//2)
        expanded = expanded.merge(ref[keys+['FIMA','BU_MWd_kgU']].rename(columns={'radial_index':'coarse_radial_index','axial_index':'coarse_axial_index','FIMA':'coarse_FIMA','BU_MWd_kgU':'coarse_BU'}),
                                  on=['time_h','coarse_radial_index','coarse_axial_index'],validate='many_to_one')
        expanded['FIMA_difference'] = expanded.FIMA-expanded.coarse_FIMA
        expanded['FIMA_relative_difference'] = relative_difference(expanded.FIMA,expanded.coarse_FIMA)
        expanded.to_csv(out/'fine_local_vs_coarse_cell.csv',index=False)
        ref_whole = aggregate_history(ref,['time_h'])
        means = whole.merge(ref_whole,on='time_h',suffixes=('_fine','_reference'),validate='one_to_one')
        for t, group in local.groupby('time_h'):
            fine_t = history[history.time_h==t]
            ref_t = ref[ref.time_h==t]
            cmax=group[group.FIMA_fine==group.FIMA_fine.max()]
            fmax=fine_t[fine_t.FIMA==fine_t.FIMA.max()]
            rmax=ref_t[ref_t.FIMA==ref_t.FIMA.max()]
            positions=lambda f:f[['radial_index','axial_index','r_in_cm','r_out_cm','z_low_cm','z_high_cm']].to_dict('records')
            mean = means[means.time_h==t].iloc[0]
            rel=group.FIMA_relative_difference.dropna().to_numpy()
            bu_rel=group.BU_MWd_kgU_relative_difference.dropna().to_numpy()
            summary['metrics'].append({'time_h':float(t),
                'nonzero_reference_domains':len(rel),
                'max_absolute_relative_difference':float(np.max(np.abs(rel))) if len(rel) else None,
                'RMS_relative_difference':float(np.sqrt(np.mean(rel**2))) if len(rel) else None,
                'BU_max_absolute_relative_difference':float(np.max(np.abs(bu_rel))) if len(bu_rel) else None,
                'BU_RMS_relative_difference':float(np.sqrt(np.mean(bu_rel**2))) if len(bu_rel) else None,
                'max_FIMA_fine':float(fine_t.FIMA.max()),'max_FIMA_aggregated':float(group.FIMA_fine.max()),
                'max_FIMA_reference':float(ref_t.FIMA.max()),
                'max_FIMA_difference':float(fine_t.FIMA.max()-ref_t.FIMA.max()),
                'max_aggregated_FIMA_difference':float(group.FIMA_fine.max()-ref_t.FIMA.max()),
                'max_FIMA_relative_difference':float(relative_difference([fine_t.FIMA.max()],[ref_t.FIMA.max()])[0]) if ref_t.FIMA.max()!=0 else None,
                'max_FIMA_positions_fine':positions(fmax),'max_FIMA_positions_reference':positions(rmax),
                'max_FIMA_positions_aggregated':positions(coarse[(coarse.time_h==t)&(coarse.FIMA==group.FIMA_fine.max())]),
                'FE_mean_FIMA_difference':float(mean.FIMA_fine-mean.FIMA_reference),
                'FE_mean_FIMA_relative_difference':float(relative_difference([mean.FIMA_fine],[mean.FIMA_reference])[0]) if mean.FIMA_reference!=0 else None,
                'FE_mean_BU_difference_MWd_kgU':float(mean.BU_MWd_kgU_fine-mean.BU_MWd_kgU_reference),
                'FE_mean_BU_relative_difference':float(relative_difference([mean.BU_MWd_kgU_fine],[mean.BU_MWd_kgU_reference])[0]) if mean.BU_MWd_kgU_reference!=0 else None})
        means.to_csv(out/'FE_mean_resolution_differences.csv',index=False)
        summary.update(coarse_comparison_rows=len(local),future_5x5_status='compared')
    (out/'convergence_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    return summary
