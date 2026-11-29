"""Dual CO2 band-envelope filter demo, using SciPy and the Rust design worker.

The normal-incidence model uses ideal, lossless, nondispersive indices 4/1.5,
not a claim about measured coating materials or fabrication-ready performance.
NIST absorbance is baseline-corrected and smoothed (sigma=12 cm^-1), then
normalised separately in each selected band. Concentration is not known.
"""
import argparse
import hashlib
import json
import subprocess
import time
import urllib.request
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

SOURCE='https://webbook.nist.gov/cgi/cbook.cgi?Index=0&JCAMP=C124389&Type=IR'
BANDS=((590.,750.),(2250.,2450.))
DOMAIN=(500.,3950.)
SIGMA_CM=12.


def load_reference(path):
    text=Path(path).read_text();metadata={};points=[];data=False
    for line in text.splitlines():
        if line.startswith('##'):
            key,_,value=line[2:].partition('=');metadata[key.strip()]=value.strip()
            data=key.strip()=='XYDATA'
        elif data and line.strip():
            values=[float(v) for v in line.split()];x=values[0]
            points.extend((x+i*float(metadata['DELTAX']),y*float(metadata['YFACTOR'])) for i,y in enumerate(values[1:]))
    assert metadata['XUNITS']=='1/CM' and metadata['YUNITS']=='ABSORBANCE'
    assert len(points)==int(metadata['NPOINTS'])
    return np.array(points),metadata


def target(nu,data):
    x,y=data.T;step=np.median(np.diff(x));radius=int(np.ceil(4*SIGMA_CM/step))
    kernel=np.exp(-0.5*(np.arange(-radius,radius+1)*step/SIGMA_CM)**2);kernel/=sum(kernel)
    result=np.zeros_like(nu,dtype=float)
    for lo,hi in BANDS:
        mask=(x>=lo)&(x<=hi);baseline=np.percentile(y[mask],5)
        smooth=np.convolve(np.where(mask,np.maximum(y-baseline,0.),0.),kernel,mode='same')
        taper=lambda q:np.minimum(np.clip((q-lo)/15.,0.,1.),np.clip((hi-q)/15.,0.,1.))
        fine=np.linspace(lo,hi,1601);peak=max(np.interp(fine,x,smooth)*taper(fine))
        assert peak>0
        inside=(nu>=lo)&(nu<=hi)
        result[inside]=np.interp(nu[inside],x,smooth)*taper(nu[inside])/peak
    return result


def weights(nu):
    cell=np.empty_like(nu);cell[1:-1]=(nu[2:]-nu[:-2])/2;cell[0]=(nu[1]-nu[0])/2;cell[-1]=(nu[-1]-nu[-2])/2
    result=np.zeros_like(nu);stop=np.ones(len(nu),bool)
    for lo,hi in BANDS:
        mask=(nu>=lo)&(nu<=hi);stop&=~mask
        result[mask]=cell[mask]/sum(cell[mask])
    result[stop]=2*cell[stop]/sum(cell[stop])
    return result/sum(result)


def reference_transmission(nu,width_um,indices):
    wavelength=1e4/nu
    matrix=np.broadcast_to(np.eye(2,dtype=complex),(len(nu),2,2)).copy()
    for width,index in zip(width_um,indices):
        phase=2*np.pi*index*width/wavelength;c=np.cos(phase);s=np.sin(phase)
        local=np.empty_like(matrix);local[:,0,0]=local[:,1,1]=c
        local[:,0,1]=-1j*s/index;local[:,1,0]=-1j*s*index
        matrix=matrix@local
    a=matrix[:,0,0]+matrix[:,0,1];b=matrix[:,1,0]+matrix[:,1,1]
    t=2/(a+b);r=(a-b)/(a+b)
    assert max(abs(abs(t)**2+abs(r)**2-1))<2e-10
    return abs(t)**2


def metrics(nu,transmission,desired):
    w=weights(nu);result={'weighted_mse':float(w@(transmission-desired)**2)}
    stop=np.ones(len(nu),bool)
    for label,(lo,hi) in zip(('15um','4.26um'),BANDS):
        mask=(nu>=lo)&(nu<=hi);stop&=~mask
        result[label+'_weighted_throughput']=float(np.trapezoid(transmission[mask]*desired[mask],nu[mask])/np.trapezoid(desired[mask],nu[mask]))
        result[label+'_peak_transmission']=float(max(transmission[mask]))
    # Region-specific quadrature weights, rather than integrating across passband gaps.
    sw=w[stop]/sum(w[stop]);result['out_of_band_mean']=float(sw@transmission[stop]);result['out_of_band_max']=float(max(transmission[stop]))
    return result


class Worker:
    def __init__(self,binary):
        self.process=subprocess.Popen([str(binary)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
    def evaluate(self,message):
        self.process.stdin.write(json.dumps(message,allow_nan=False)+'\n');self.process.stdin.flush()
        line=self.process.stdout.readline()
        if not line:raise RuntimeError('Rust worker terminated')
        result=json.loads(line)
        if 'error' in result:raise RuntimeError(result['error'])
        return result
    def close(self):
        self.process.stdin.close();self.process.wait(timeout=30)


def optimise(args):
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    source=Path(args.reference) if args.reference else out/'co2-nist.jdx'
    if not source.exists():urllib.request.urlretrieve(SOURCE,source)
    data,metadata=load_reference(source)
    nu=np.unique(np.concatenate([np.arange(500.,3950.1,5.),*[np.arange(lo,hi+0.1,2.) for lo,hi in BANDS]]))
    desired=target(nu,data);weight=weights(nu)
    fine=np.arange(500.,3950.1,0.5);fine_target=target(fine,data)
    indices=np.tile([4.,1.5],args.layers//2)
    centres=np.linspace(4.26,15.,args.layers//2)
    initial=np.array([[wave/16,wave/6] for wave in centres]).ravel()
    rng=np.random.default_rng(20261128);worker=Worker(Path(args.binary))
    base={'wavelength_um':(1e4/nu).tolist(),'indices':indices.tolist(),'fixed_width_um':initial.tolist(),
          'target':desired.tolist(),'weights':weight.tolist(),'derivatives':True}
    records=[];previous=initial.copy()
    try:
        # Verify the composed optimiser gradient against an independent optical reference.
        checks=[]
        for count in args.free:
            point=initial[:count].copy();message=base|{'free_layers':list(range(count)),'u':point.tolist()}
            response=worker.evaluate(message);analytic=np.array(response['gradient']);max_error=0.
            assert max(abs(np.array(response['transmission'])-reference_transmission(nu,initial,indices)))<2e-9
            errors=[]
            for h in [1e-5,3e-6,1e-6,3e-7]:
                step_error=0.
                for i in range(count):
                    plus=initial.copy();minus=initial.copy();plus[i]+=h;minus[i]-=h
                    a=reference_transmission(nu,plus,indices);b=reference_transmission(nu,minus,indices)
                    slope=(weight@(a-desired)**2-weight@(b-desired)**2)/(2*h)
                    step_error=max(step_error,abs(slope-analytic[i]))
                errors.append(step_error)
            assert errors[-1]<2e-6,errors
            assert errors[-1]<errors[0]/20 or errors[0]<1e-9,errors
            checks.append({'free_layers':count,'max_gradient_error':errors[-1],'step_um':[1e-5,3e-6,1e-6,3e-7],'errors':errors})

        for count in args.free:
            start_time=time.monotonic();trial_records=[];best=None
            starts=[previous[:count].copy()]
            for trial in range(1,args.starts):
                starts.append(np.clip(starts[0]+rng.normal(0.,0.35,count),0.05,3.) if trial==1 else rng.uniform(0.05,3.,count))
            for trial,start in enumerate(starts):
                calls=0;local_best=None
                def fun(x):
                    nonlocal calls,local_best
                    calls+=1
                    response=worker.evaluate(base|{'free_layers':list(range(count)),'u':x.tolist()})
                    if not response['in_bounds']:raise RuntimeError('external optimiser violated thickness bounds')
                    if local_best is None or response['objective']<local_best[0]:local_best=(response['objective'],x.copy())
                    return response['objective'],np.array(response['gradient'])
                result=minimize(fun,start,method='L-BFGS-B',jac=True,bounds=[(0.05,3.)]*count,
                                options={'maxiter':args.iterations,'maxfun':args.evaluations,'maxls':20,'ftol':1e-11,'gtol':1e-6})
                trial_records.append({'trial':trial,'success':bool(result.success),'status':int(result.status),'message':str(result.message),'evaluations':calls,'iterations':int(result.nit),'best_training_loss':local_best[0]})
                if best is None or local_best[0]<best[0]:best=local_best
            widths=initial.copy();widths[:count]=best[1];previous=widths.copy()
            trans=reference_transmission(fine,widths,indices)
            # Compare Rust values on an offset independent grid as well as the training grid.
            check_grid=np.linspace(501.25,3948.75,181)
            check_message=base|{'wavelength_um':(1e4/check_grid).tolist(),'target':[0.]*len(check_grid),'weights':[1.]*len(check_grid),
                               'free_layers':list(range(count)),'u':widths[:count].tolist(),'derivatives':False}
            core=np.array(worker.evaluate(check_message)['transmission']);independent=reference_transmission(check_grid,widths,indices)
            disagreement=float(max(abs(core-independent)));assert disagreement<2e-9,disagreement
            record={'free_layers':count,'physical_layers':args.layers,'training_loss':best[0],
                    'validation':metrics(fine,trans,fine_target),'core_reference_max_error':disagreement,
                    'total_thickness_um':float(sum(widths)),'width_um':widths.tolist(),'trials':trial_records,'wall_seconds':time.monotonic()-start_time}
            records.append(record)
            np.savez(out/f'spectrum-{count}.npz',wavenumber_cm=fine,target=fine_target,transmission=trans)
            print(json.dumps(record),flush=True)
            payload={'source':SOURCE,'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'reference_metadata':metadata,
                     'model':'ideal lossless nondispersive alternating n=4/1.5, vacuum ports, normal incidence',
                     'target':'separately normalised baseline-corrected NIST absorbance envelopes, Gaussian sigma 12 cm^-1, dual passbands; zero elsewhere',
                     'frequency_range_cm':list(DOMAIN),'training_points':len(nu),'validation_points':len(fine),
                     'free_layers':'first N of a fixed physical stack; remaining thicknesses fixed at the common chirped initial design',
                     'bounds_um':[0.05,3.],'starts':args.starts,'maxiter':args.iterations,'maxfun':args.evaluations,
                     'gradient_checks':checks,'baseline':metrics(fine,reference_transmission(fine,initial,indices),fine_target),'results':records}
            (out/'results.json').write_text(json.dumps(payload,indent=2)+'\n')
    finally:worker.close()
    return out


def plot_results(directory):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out=Path(directory);record=json.loads((out/'results.json').read_text())
    fig,axes=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
    colours=plt.cm.viridis(np.linspace(0.1,0.9,len(record['results'])))
    for result,colour in zip(record['results'],colours):
        data=np.load(out/f"spectrum-{result['free_layers']}.npz");wavelength=1e4/data['wavenumber_cm'];order=np.argsort(wavelength)
        for ax in axes.flat[:3]:ax.plot(wavelength[order],data['transmission'][order],color=colour,lw=1.1,label=f"{result['free_layers']} free layers")
    for ax in axes.flat[:3]:
        ax.plot(wavelength[order],data['target'][order],color='black',ls='--',lw=1.2,label='CO2 band-envelope target')
        ax.set(xlabel='Vacuum wavelength (µm)',ylabel='Power transmission',ylim=(-0.02,1.04));ax.grid(alpha=0.2)
    axes[0,0].set_xlim(2.5,20);axes[0,0].set_title('Full window — narrow out-of-band leaks remain');axes[0,0].legend(fontsize=8)
    axes[0,1].set_xlim(4.0,4.6);axes[0,1].set_title('4.26 µm band')
    axes[1,0].set_xlim(12.5,17.5);axes[1,0].set_title('15 µm band')
    x=[r['free_layers'] for r in record['results']];ax=axes[1,1]
    ax.plot(x,[r['validation']['15um_weighted_throughput'] for r in record['results']],'-o',label='15 µm weighted throughput')
    ax.plot(x,[r['validation']['4.26um_weighted_throughput'] for r in record['results']],'-o',label='4.26 µm weighted throughput')
    ax.plot(x,[r['validation']['out_of_band_mean'] for r in record['results']],'-o',label='Mean out-of-band transmission')
    ax.set(xlabel='Free thickness variables in a 16-layer stack',ylabel='Transmission metric',xticks=x,ylim=(0,1));ax.grid(alpha=0.2);ax.legend(fontsize=8)
    fig.suptitle('CO2 dual-band filter optimisation — ideal lossless n=4/1.5, normal incidence',fontsize=13)
    fig.savefig(out/'comparison.png',dpi=180);fig.savefig(out/'comparison.svg');plt.close(fig)
    return out/'comparison.png'


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--binary');parser.add_argument('--reference');parser.add_argument('--plot-only',action='store_true');parser.add_argument('--output',required=True)
    parser.add_argument('--layers',type=int,default=16);parser.add_argument('--free',type=int,nargs='+',default=[4,8,12,16]);parser.add_argument('--starts',type=int,default=3)
    parser.add_argument('--iterations',type=int,default=150);parser.add_argument('--evaluations',type=int,default=220)
    args=parser.parse_args()
    if args.layers<=0 or args.layers%2 or any(n<=0 or n>args.layers for n in args.free) or args.free!=sorted(set(args.free)):parser.error('even physical layer count and sorted positive free counts within it required')
    if args.plot_only:print(plot_results(args.output))
    else:
        if not args.binary:parser.error('--binary is required for optimisation')
        optimise(args)
