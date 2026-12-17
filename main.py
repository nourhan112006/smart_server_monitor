"""H: one pipeline, all seven numerical stages, reproducible outputs."""
import csv, json, math
from pathlib import Path
from generate_data import generate,reference,P_MAX,K,ROOT
from methods.a_error import error_report
from methods.b_interpolation import interpolate
from methods.c_regression import fit_line
from methods.d_roots import bisection,newton
from methods.e_differences import forward,backward,central,second
from methods.f_integration import trapz,simpson
from methods.g_ode import solve_euler,solve_rk4

def run(root=ROOT, plots=True):
    root=Path(root); root.mkdir(parents=True,exist_ok=True); out=root/'outputs'; out.mkdir(exist_ok=True)
    raw=root/'data_raw.csv'
    if not raw.exists(): generate(raw)
    with raw.open() as f: rows=list(csv.DictReader(f))
    x=[float(r['time_min']) for r in rows]; ref=[float(r['reference_w']) for r in rows]
    observed=[float(r['power_w']) if r['power_w'] else None for r in rows]
    if x != [i*.5 for i in range(51)]:
        raise ValueError("This demonstration requires 51 samples on the 0–25 min grid")
    quality=[error_report(r,v) if v is not None else None for r,v in zip(ref,observed)]
    valid=[i for i,q in enumerate(quality) if q is not None and q['accepted']]
    vx=[x[i] for i in valid]; vy=[observed[i] for i in valid]
    if len(vx)<2: raise ValueError('Insufficient accepted data')
    y=[observed[i] if i in valid else interpolate(vx,vy,t)[0] for i,t in enumerate(x)]
    with (root/'data.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['time_min','power_w','reference_w','status'])
        for i,t in enumerate(x): w.writerow([t,y[i],ref[i],'accepted' if i in valid else 'estimated'])
    missing=[dict(time=x[i],estimated=y[i],reference=ref[i],absolute_error=abs(y[i]-ref[i])) for i in range(len(x)) if i not in valid]
    ext,kind=interpolate(x,y,26.0)
    a,b,pred,res,sse=fit_line(x,y)
    # Known synthetic dynamics, anchored to the first accepted measurement (not the hidden reference).
    if 0 not in valid: raise ValueError('Initial measurement must be accepted for this model')
    model=lambda t:P_MAX-(P_MAX-y[0])*math.exp(-K*t)
    dmodel=lambda t:K*(P_MAX-y[0])*math.exp(-K*t)
    d2model=lambda t:-K*dmodel(t)
    threshold=160.0; f=lambda t:model(t)-threshold
    br,bi=bisection(f,0,25); nr,ni=newton(f,dmodel,10)
    exact_root=-math.log((P_MAX-threshold)/(P_MAX-y[0]))/K
    crossing=next((x[i-1]+(threshold-y[i-1])*(x[i]-x[i-1])/(y[i]-y[i-1]) for i in range(1,len(x)) if y[i-1]<threshold<=y[i]),None)
    i=x.index(10.0); h=x[i+1]-x[i]; measured=lambda t:interpolate(x,y,t)[0]
    sampled={fn.__name__:fn(measured,10,h) for fn in [forward,backward,central,second]}
    diffs=[]
    for h in [.5,.1,1e-7]:
        row={'h':h}
        for fn in [forward,backward,central,second]:
            val=fn(model,10,h); exact=d2model(10) if fn==second else dmodel(10)
            row[fn.__name__]=val; row[fn.__name__+'_error']=abs(val-exact)
        diffs.append(row)
    te=trapz(x,y)/60; se=simpson(x,y)/60
    truth=(P_MAX*(x[-1]-x[0])-(P_MAX-reference(0))*(1-math.exp(-K*x[-1]))/K)/60
    # Forecast from the last cleaned value, using the same known dynamics.
    rhs=lambda t,p:K*(P_MAX-p); end=x[-1]+5
    exact=lambda t:P_MAX-(P_MAX-y[-1])*math.exp(-K*(t-x[-1]))
    ode=[]; paths=[]
    for h in [.5,.1]:
        for solver in [solve_euler,solve_rk4]:
            ts,ys=solver(rhs,x[-1],y[-1],end,h)
            errors=[abs(v-exact(t)) for t,v in zip(ts,ys)]
            ode.append(dict(method=solver.__name__,h=h,steps=len(ts)-1,final=ys[-1],exact=exact(end),final_error=errors[-1],max_error=max(errors)))
            paths.append((solver.__name__,h,ts,ys))
    summary=dict(count=len(x),accepted=len(valid),known_error=quality[20],missing=missing,extrapolation=dict(time=26,value=ext,kind=kind,reference=reference(26),error=abs(ext-reference(26))),fit=dict(a=a,b=b,sse=sse,rmse=math.sqrt(sse/len(x))),root=dict(threshold=threshold,bisection=br,bisection_iterations=bi,newton=nr,newton_iterations=ni,exact=exact_root,bisection_error=abs(br-exact_root),newton_error=abs(nr-exact_root),observed_crossing=crossing,true_crossing=-math.log((P_MAX-threshold)/(P_MAX-reference(0)))/K),sampled_derivatives=sampled,exact_derivatives=dict(first=dmodel(10),second=d2model(10)),differences=diffs,energy=dict(trapezoid_wh=te,simpson_wh=se,reference_wh=truth,trap_error=abs(te-truth),simpson_error=abs(se-truth)),forecast=ode,last_power=y[-1])
    (out/'results.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    for name,records in [('h_study',diffs),('forecast_comparison',ode)]:
        with (out/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=records[0].keys()); w.writeheader(); w.writerows(records)
    with (out/'fit_residuals.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['time_min','power_w','fitted_w','residual_w']);w.writerows(zip(x,y,pred,res))
    with (out/'forecast_paths.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['method','h_min','time_min','power_w','exact_w']);w.writerows((name,h,t,v,exact(t)) for name,h,ts,ys in paths for t,v in zip(ts,ys))
    if plots:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        def save(name): plt.tight_layout(); plt.savefig(out/(name+'.png'),dpi=160); plt.close()
        plt.figure(figsize=(8,3.6)); plt.plot(x,y,'.',label='Cleaned readings'); plt.plot(x,pred,label='Least-squares line'); plt.plot(x,[model(t) for t in x],'--',label='Dynamic model'); plt.axhline(threshold,color='firebrick',ls=':',label='160 W threshold'); plt.axvline(br,color='gray',ls=':'); plt.xlabel('Time (min)');plt.ylabel('Power (W)');plt.legend(fontsize=8);save('trend')
        plt.figure(figsize=(8,3.3));plt.plot(x,y,'o-',ms=3,label='Cleaned data');plt.scatter([m['time'] for m in missing],[m['estimated'] for m in missing],s=75,marker='x',label='Estimated');plt.xlabel('Time (min)');plt.ylabel('Power (W)');plt.legend();save('data')
        plt.figure(figsize=(8,3.3));plt.plot(x,[100*abs(v-q)/q for v,q in zip(y,ref)],'.-',label='Cleaned vs reference');plt.axhline(5,ls='--',color='firebrick',label='Tolerance');plt.scatter([10],[quality[20]['percent_error']] if quality[20] else [0],s=70,label='Known error');plt.xlabel('Time (min)');plt.ylabel('Absolute relative error (%)');plt.legend(fontsize=8);save('quality')
        plt.figure(figsize=(8,3.3));plt.plot([5.5,6.5],[y[11],y[13]],'o-',label='Accepted neighbors');plt.scatter([6],[y[12]],marker='x',s=90,label='Recovered value');plt.scatter([6],[ref[12]],marker='s',label='Reference');plt.xlabel('Time (min)');plt.ylabel('Power (W)');plt.legend(fontsize=8);save('interpolation')
        plt.figure(figsize=(8,3.3));hs=[d['h'] for d in diffs];plt.loglog(hs,[max(d['central_error'],1e-18) for d in diffs],'o-',label='First derivative (central)');plt.loglog(hs,[max(d['second_error'],1e-18) for d in diffs],'s-',label='Second derivative');plt.xlabel('Step h (min)');plt.ylabel('Absolute error (respective units)');plt.legend(fontsize=8);save('h_errors')
        plt.figure(figsize=(8,3.3));plt.plot(x,res,'.-');plt.axhline(0,color='gray');plt.xlabel('Time (min)');plt.ylabel('Residual (W)');save('residuals')
        plt.figure(figsize=(8,3.3));plt.fill_between(x,y,alpha=.3);plt.plot(x,y);plt.xlabel('Time (min)');plt.ylabel('Power (W)');save('energy')
        plt.figure(figsize=(8,3.3));
        for name,h,ts,ys in paths: plt.plot(ts,[max(abs(v-exact(t)),1e-15) for t,v in zip(ts,ys)],label=f'{name[6:]} h={h}')
        plt.yscale('log');plt.xlabel('Time (min)');plt.ylabel('Absolute error (W; floor 1e-15)');plt.legend(fontsize=8);save('forecast')
    return summary
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
