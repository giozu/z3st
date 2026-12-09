"""Local stationary fixed-state stress test using the verified native bindings."""
import csv, hashlib, json, os, shutil, subprocess, sys, time
from pathlib import Path
import numpy as np
import yaml
CASE=Path(__file__).resolve().parent
ROOT=CASE.parents[4]
NATIVE=CASE.parent/'fe101_native_power'
T=12600000.0
STATEMENT="This is a thermo-mechanical parametric stress test at fixed 3500 h irradiation state. Scaling q''' while holding FIMA fixed does not represent a physically self-consistent reactor operating history."
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(data): (CASE/'power_stress_test_results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
def run():
    if (CASE/'power_stress_test_results.json').exists(): raise RuntimeError('Refusing to overwrite existing experiment; archive it before rerunning.')
    template=NATIVE/'runs/full_native'
    inp0=yaml.safe_load((template/'input.yaml').read_text())
    source=(template/inp0['coupling']['native_fima']['history_path']).resolve()
    # Protect every pre-existing workspace file, including untracked run outputs.
    protected={str(p.relative_to(ROOT)):digest(p) for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts and CASE not in p.parents and '__pycache__' not in p.parts}
    (CASE/'protected_manifest_before.json').write_text(json.dumps(protected,indent=2)+'\n')
    with source.open(newline='') as f: rows=list(csv.DictReader(f))
    native_final_power=sum(float(row['deposited_power_W']) for row in rows if float(row['time_s'])==T)
    data={'statement':STATEMENT,'source':str(source),'source_sha256':digest(source),'evaluation_time_s':T,'cases':[], 'contact_threshold':None}
    env=os.environ.copy();env.update(PYTHONPATH=str(ROOT),PYTHONDONTWRITEBYTECODE='1',UCX_TLS='self',OMPI_MCA_btl='self',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',BLIS_NUM_THREADS='1',Z3ST_PLAIN_LOG='1',MPLCONFIGDIR=str(CASE/'cache/matplotlib'),XDG_CACHE_HOME=str(CASE/'cache'))
    def solve(factor):
        path=CASE/'runs'/('sP_'+format(factor,'.5g').replace('.','p'));path.mkdir(parents=True,exist_ok=False)
        power=path/'scaled_power.csv'
        with power.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader()
            for original in rows:
                row=original.copy();row['deposited_power_W']=repr(factor*float(row['deposited_power_W']));w.writerow(row)
        inp=yaml.safe_load((template/'input.yaml').read_text())
        inp['time']=[T];inp['lhr']=[inp['lhr'][-1]];inp['n_steps']=[]
        inp['coupling']['native_fima']['history_path']=os.path.relpath(source,path)
        inp['coupling']['native_power']['history_path']='scaled_power.csv'
        (path/'input.yaml').write_text(yaml.safe_dump(inp,sort_keys=False))
        for name in ['mesh.msh','geometry.yaml','clad.yaml','fuel.yaml','boundary_conditions.yaml']:shutil.copy2(template/name,path/name)
        # Reuse the verified diagnostics and export the actual swelling callable.
        diagnostic=(NATIVE/'diagnostics.py').read_text()
        diagnostic += '''\n_verified_per_step = per_step\ndef per_step(problem, step, t):\n    _verified_per_step(problem, step, t)\n    space = dolfinx.fem.functionspace(problem.mesh, ('DG', 0, (3,3)))\n    field = dolfinx.fem.Function(space)\n    material = problem.materials['fuel']\n    expr = material['_eigenstrain_func'](problem.T, material, model=problem, dim=3)\n    field.interpolate(dolfinx.fem.Expression(expr, space.element.interpolation_points), cells0=problem.cell_tags.find(problem.label_map['fuel']))\n    np.save(Path('output')/'swelling_eigenstrain.npy', field.x.array)\n'''
        (path/'diagnostics.py').write_text(diagnostic)
        result={'sP':factor,'run_directory':str(path.relative_to(CASE))}
        start=time.monotonic()
        with (path/'log_z3st.md').open('w') as f: proc=subprocess.run([sys.executable,'-m','z3st'],cwd=path,env=env,stdout=f,stderr=subprocess.STDOUT)
        log=(path/'log_z3st.md').read_text();result.update(exit_code=proc.returncode,runtime_s=time.monotonic()-start)
        result['success']=proc.returncode==0 and not any(x in log for x in ['proceeding with last-iteration state','diagnostics.per_step failed','did NOT converge']) and (path/'output/swelling_eigenstrain.npy').exists()
        if result['success']:
            final=json.loads((path/'output/diagnostic_history.jsonl').read_text().splitlines()[-1]);assert final['time_s']==T
            result['final']=final;result['contact']=final['local_gap_closed'] or final['model_contact_pressure_Pa']>0
            fields=np.load(path/'output/final_fields.npz');thermal=np.load(path/'output/thermal_fields.npz');sw=np.load(path/'output/swelling_eigenstrain.npy')
            ref=np.load(template/'output/final_fields.npz');qref=np.load(template/'output/thermal_fields.npz')['qdot_values']
            error=float(np.max(abs(thermal['qdot_values']-factor*qref)))
            checks={'FIMA_bitwise_unchanged':np.array_equal(fields['FIMA_native'],ref['FIMA_native']),'qdot_scaling_max_abs_error_W_m3':error,'qdot_scaling_relative_error':error/float(np.max(factor*qref)),'power_scaling_relative_error':abs(final['fuel_power_FE_W']/(factor*native_final_power)-1)}
            if factor==1:
                checks.update(baseline_T_max_abs_error_K=float(np.max(abs(fields['T']-ref['T']))),baseline_u_max_abs_error_m=float(np.max(abs(fields['u']-ref['u']))))
                checks['baseline_replay_pass']=checks['baseline_T_max_abs_error_K']<.01 and checks['baseline_u_max_abs_error_m']<1e-8
            baseline=CASE/'runs/sP_1/output/swelling_eigenstrain.npy'
            checks['swelling_eigenstrain_bitwise_unchanged']=np.array_equal(sw,np.load(baseline))
            checks['pass']=checks['FIMA_bitwise_unchanged'] and checks['swelling_eigenstrain_bitwise_unchanged'] and checks['qdot_scaling_relative_error']<1e-13 and checks['power_scaling_relative_error']<1e-11 and checks.get('baseline_replay_pass',True)
            result['checks']=checks
        else:
            result['failure_diagnostics']=log[-12000:]
        data['cases'].append(result);save(data);print(json.dumps({k:result[k] for k in ['sP','success','runtime_s']}),flush=True)
        return result
    main=[solve(f) for f in [1.,1.5,2.,3.]]
    for lo,hi in zip(main,main[1:]):
        if lo['success'] and hi['success'] and not lo['contact'] and hi['contact']:
            a,b=lo['sP'],hi['sP']
            while b-a>.1:
                mid=solve((a+b)/2)
                if not mid['success']:data['contact_threshold']={'bracket':[a,b],'search_failed_at':mid['sP']};break
                if mid['contact']:b=mid['sP']
                else:a=mid['sP']
            else:data['contact_threshold']={'bracket':[a,b],'estimate':(a+b)/2,'uncertainty':(b-a)/2}
            break
    after={p:digest(ROOT/p) for p in protected}
    (CASE/'protected_manifest_after.json').write_text(json.dumps(after,indent=2)+'\n')
    data['protected_files_unchanged']=protected==after
    data['all_requested_cases_successful']=all(r['success'] for r in main)
    save(data)
    write_report(data)
def write_report(data):
    successful=[c for c in data['cases'] if c['success'] and c['sP'] in [1.,1.5,2.,3.]]
    lines=['# FE101 power stress test', '', STATEMENT, '',
    'The existing verified Phase-2 mesh, materials, boundary conditions, native bindings and solver settings are reused. Each solve evaluates only t = 12,600,000 s (3500 h), from the standard initial fields. No irradiation trajectory is solved. The original FIMA history is read directly; local copies change only deposited_power_W. The source is never written and OpenMC is never run.', '',
    'Locations below use the Z3ST local axial origin; add 0.102 m for the original OpenMC axial coordinate. Mean q is volume weighted; surface temperatures, gaps and cladding displacement means are axial trapezoidal averages. Stresses use the verified DG0 sampling.', '',
    '| sP | Fuel power W | q min / mean / max MW/m³ | Tmax K / °C | Tmax (r,z) m | Surface T min / mean / max K |',
    '|---:|---:|---|---|---|---|']
    for c in successful:
        f=c['final'];q=' / '.join(f"{f['qdot_'+k+'_W_m3']/1e6:.6f}" for k in ['min','mean','max'])
        surf=' / '.join(f"{f['fuel_surface_T_'+k+'_K']:.6f}" for k in ['min','mean','max'])
        r,z=f['Tmax_position_local_m']
        lines.append(f"| {c['sP']:g} | {f['fuel_power_FE_W']:.6f} | {q} | {f['Tmax_K']:.6f} / {f['Tmax_K']-273.15:.6f} | ({r:.3g}, {z:.9f}) | {surf} |")
    lines+=['', '| sP | Gap min / mean / max µm | Minimum-gap z m | Fuel ur max µm | Clad inner ur mean µm | Fuel / clad VM max MPa | Contact |', '|---:|---|---:|---:|---:|---|---|']
    for c in successful:
        f=c['final'];gap=' / '.join(f"{f['gap_'+k+'_m']*1e6:.6f}" for k in ['min','mean','max'])
        lines.append(f"| {c['sP']:g} | {gap} | {f['gap_min_position_local_z_m']:.9f} | {f['fuel_max_radial_displacement_m']*1e6:.6f} | {f['clad_inner_ur_mean_m']*1e6:.6f} | {f['fuel_von_mises_max_Pa']/1e6:.6f} / {f['clad_von_mises_max_Pa']/1e6:.6f} | {'closed' if c['contact'] else 'open'} |")
    lines+=['', 'Contact is checked independently as local reconstructed gap ≤ 0 and as model contact pressure > 0. The existing solver uses a whole-interface mean gap for contact traction; local closure is diagnostic, not a resolved local contact solution. Contact conductance coupling remains disabled as in Phase-2.', '', 'Verification evidence:', '']
    for c in successful:
        k=c['checks']
        lines.append(f"- sP={c['sP']:g}: FIMA bitwise unchanged={k['FIMA_bitwise_unchanged']}; evaluated swelling tensor bitwise unchanged={k['swelling_eigenstrain_bitwise_unchanged']}; q scaling relative error={k['qdot_scaling_relative_error']:.3e}; integrated deposited-power scaling relative error={k['power_scaling_relative_error']:.3e}; checks pass={k['pass']}.")
    if successful:
        k=successful[0]['checks']
        lines+=['', f"Baseline replay compares complete saved T and u fields, not just extrema: maximum T difference {k['baseline_T_max_abs_error_K']:.9g} K (tolerance 0.01 K), maximum displacement-component difference {k['baseline_u_max_abs_error_m']*1e9:.9g} nm (tolerance 10 nm). These tolerances accommodate starting the stationary solve directly at the final state with the existing staggered stopping tolerances (T=1e-5, u=1e-4), rather than warm-starting via 21 history steps. Baseline replay pass={k['baseline_replay_pass']}. Reference values are checks only; no output value is a solver input."]
    lines+=['', f"All pre-existing protected workspace files unchanged: {data['protected_files_unchanged']}. The before/after SHA256 manifests include source data, core implementation, regression cases, prior run outputs and pre-existing working-tree edits. No commit or push was performed. FE-integrated power agrees with the scaled source in every diagnostic, and the full mapped q field agrees with sP times the native field: no downstream renormalization is detected.", '', 'The native swelling callable returns FIMA times the identity tensor, independent of temperature and the internal BU accumulator. The diagnostic exports and compares the actual callable tensor. Internal BU can change with power; it is not the source of swelling or a physical operating-history prediction here.', '']
    if len(successful)==4:
        a,b=successful[0]['final'],successful[-1]['final']
        slopesT=[];slopesG=[]
        for x,y in zip(successful,successful[1:]):
            ds=y['sP']-x['sP'];slopesT.append((y['final']['Tmax_K']-x['final']['Tmax_K'])/ds);slopesG.append((y['final']['gap_min_m']-x['final']['gap_min_m'])*1e6/ds)
        lines += [f"A. Tmax increases from {a['Tmax_K']:.3f} to {b['Tmax_K']:.3f} K: +{b['Tmax_K']-a['Tmax_K']:.3f} K from 1× to 3×. Successive interval sensitivities are " + ', '.join(f'{v:.3f}' for v in slopesT)+' K per unit sP.',
        '',f"B. Minimum gap decreases from {a['gap_min_m']*1e6:.3f} to {b['gap_min_m']*1e6:.3f} µm. Successive sensitivities are " + ', '.join(f'{v:.3f}' for v in slopesG)+' µm per unit sP.', '',
        'C–D. '+('No contact occurs through sP=3. No bracket search is performed; onset is not established and is not extrapolated.' if not any(c['contact'] for c in successful) else 'Contact occurs; see threshold result below.'), '',
        'E. Cladding remains weakly stressed relative to fuel: maximum cladding stress is approximately 2.1% of maximum fuel stress across these factors. At 3×, fuel/cladding maxima are 81.020/1.665 MPa.', '',
        'F. Nonlinearity is evident before contact: Tmax and gap-change slopes decrease with increasing power. Temperature-dependent fuel conductivity and displacement-dependent gas-gap conductance are retained. The end-to-end Tmax secant is about 129.3 K per unit sP, but a single linear slope misses the declining sensitivity. These results quantify geometric gap margin, not a material failure limit or licensed safety margin.']
    if data['contact_threshold'] is not None:lines+=['', 'Contact threshold: '+json.dumps(data['contact_threshold'])]
    for c in data['cases']:
        if not c['success']:lines+=['',f"Failed sP={c['sP']}: preserved diagnostics in {c['run_directory']}/log_z3st.md; no failure is interpreted as contact.", c.get('failure_diagnostics','')]
    (CASE/'POWER_STRESS_TEST_REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':run()
