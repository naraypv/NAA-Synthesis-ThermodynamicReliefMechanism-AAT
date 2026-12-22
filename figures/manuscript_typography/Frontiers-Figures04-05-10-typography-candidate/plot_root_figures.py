# Author: Narayanan Puthillathu
"""Editorial plots of accepted native Antimony outputs. No simulation code."""
from pathlib import Path
import json,hashlib,argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,LogNorm
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description='Regenerate native source-data figures R1-R3 and S1-S4.')
parser.add_argument('--data-root',type=Path,default=ROOT/'data')
parser.add_argument('--output',type=Path,default=ROOT/'reproduced')
args=parser.parse_args()
DATA=args.data_root.resolve();OUT=args.output.resolve()
if OUT.exists():raise FileExistsError('Output directory must be new: '+str(OUT))
OUT.mkdir(parents=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':12,'axes.labelsize':11,'xtick.labelsize':10,'ytick.labelsize':10,'legend.fontsize':9.5,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'black','text.color':'black','savefig.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none'})
BLUE='#1f5a85';ORANGE='#b85f2f';OLIVE='#627d38';PURPLE='#775c93';GRAY='#6c747a'
C=pd.read_csv(DATA/'core/paired_fluxes.csv');A=pd.read_csv(DATA/'assay/paired_fluxes.csv')
CAPTIONS={};SOURCES={}
UNITS=r'nmol min$^{-1}$ mg$^{-1}$ reference protein'

def save(fig,name,title,caption,source):
    fig.savefig(OUT/f'{name}.png',dpi=300,bbox_inches='tight')
    fig.savefig(OUT/f'{name}.pdf',bbox_inches='tight')
    fig.savefig(OUT/f'{name}.svg',bbox_inches='tight')
    plt.close(fig)
    source.to_csv(OUT/f'{name}_source.csv',index=False)
    CAPTIONS[name]={'title':title,'caption':caption,'png':f'{name}.png','pdf':f'{name}.pdf','svg':f'{name}.svg','source_csv':f'{name}_source.csv'}

def panel(ax,label,title):
    ax.set_title(f'{label}  {title}',loc='left',fontweight='bold',pad=10)
    ax.grid(False)

def scalar(x):return float(x)

# R1. Exact matched reference and independently transferred assay-capacity cases.
r=C[C.family=='matched_reference'].copy();r['capacity_case']='Reference 29';a=A.copy();a['capacity_case']=a.parameter_Vmax_ASPNAT.map(lambda v:'23/60' if v<.4 else '27/60');rs=pd.concat([r,a],ignore_index=True)
forms=[('effective','first_order','Effective / linear'),('pingpong','first_order','Ping-pong / linear'),('effective','bilateral','Effective / bilateral'),('pingpong','bilateral','Ping-pong / bilateral')]
fig,ax=plt.subplots(1,2,figsize=(8.3,4.6),layout='constrained')
for j,(law,tr,label) in enumerate(forms):
    d=rs[(rs.law==law)&(rs.transport==tr)].set_index('capacity_case').loc[['23/60','27/60','Reference 29']]
    xx=np.arange(3)+(j-1.5)*.13
    ax[0].scatter(xx,d.aat_difference,s=36,color=[BLUE,ORANGE,OLIVE,PURPLE][j],marker=['o','s','^','D'][j],label=label,zorder=3)
    ax[1].scatter(xx,d.relief_pct,s=36,color=[BLUE,ORANGE,OLIVE,PURPLE][j],marker=['o','s','^','D'][j],zorder=3)
for q in ax:
    q.set_xticks(range(3),['0.383','0.450','29.0']);q.set_xlabel('Assigned ASPNAT capacity\n('+'nmol min⁻¹ mg⁻¹ reference protein'+')');q.set_ylim(bottom=0)
ax[0].set_ylabel('AAT ON − OFF\n('+'nmol min⁻¹ mg⁻¹ reference protein'+')');ax[1].set_ylabel('AAT change relative to OFF (%)')
panel(ax[0],'A','Absolute change');panel(ax[1],'B','Relative change')
ax[0].set_ylim(top=.085)
ax[0].legend(loc='upper right',frameon=False,fontsize=10.3,handletextpad=.35)
for axis in ax:
    axis.tick_params(labelsize=10.3)
    axis.xaxis.label.set_linespacing(1.5)
    axis.yaxis.label.set_linespacing(1.5)
save(fig,'R1','Figure R1. Capacity transfer changes the size of the reference response',
'Each point is a deterministic native Antimony comparison, not a biological replicate. Four AAT/transport formulations share the freshly calculated OFF flux of 0.140953 nmol min−1 mg−1 reference protein. The reference capacity is 29. The two lower capacities are 23/60 and 27/60, converted from separate apparent hourly maxima in partially purified rat-brain assay protein (Madhavarao et al., 2003). Assigning those values to the reference-protein denominator and to a multiplicative two-substrate law are additional sensitivity assumptions. The cases do not identify a neuronal Vmax. Panels A and B show the absolute and relative changes. The four formulations give nearly overlapping points; their separate values are retained in the source table. The original uncertainty prior of 5–100 excludes both lower cases.',rs)

# R2. Matched OAA/export grids.
g=C[C.family=='oaa_export_grid'].copy();forms3=[('effective','first_order','Effective / linear'),('pingpong','first_order','Ping-pong / linear'),('pingpong','bilateral','Ping-pong / bilateral')]
fig,axs=plt.subplots(2,3,figsize=(8.3,6.5),layout='constrained')
for j,(law,tr,label) in enumerate(forms3):
    d=g[(g.law==law)&(g.transport==tr)]
    for i,col in enumerate(['aat_difference','relief_pct']):
        p=d.pivot(index='parameter_OAA',columns='parameter_k_export',values=col).sort_index().sort_index(axis=1)
        xx=p.columns.to_numpy();yy=p.index.to_numpy()*1000;zz=p.to_numpy()
        im=axs[i,j].pcolormesh(xx,yy,zz,shading='nearest',cmap='viridis' if i==0 else 'magma',norm=Normalize(0,.13) if i==0 else LogNorm(2,500),rasterized=True)
        if i==1:
            ct=axs[i,j].contour(xx,yy,zz,levels=[30],colors='white',linewidths=2.5);axs[i,j].clabel(ct,fmt={30:'30%'},fontsize=10.3,manual=[(.15,5.)])
        axs[i,j].scatter([1],[.16],facecolors='none',edgecolors='cyan' if i==0 else 'white',marker='o',s=38,linewidths=2.5)
        axs[i,j].set_xscale('log');axs[i,j].set_yscale('log');axs[i,j].set_title(f'{chr(65+i*3+j)}  {label}',loc='left',fontsize=10.5,fontweight='bold')
        axs[i,j].set_xlabel('Reference export setting\n(min⁻¹)',fontsize=10.3)
        if j==0:axs[i,j].set_ylabel('Clamped OAA (µM)')
    if j==2:
        # Colorbars use a representative mesh from each row with the common scale.
        pass
fig.colorbar(axs[0,0].collections[0],ax=axs[0,:],shrink=.8,label='AAT ON − OFF\n(nmol min⁻¹ mg⁻¹)')
cb=fig.colorbar(axs[1,0].collections[0],ax=axs[1,:],shrink=.8,label='AAT change relative to OFF (%)',ticks=[2,5,10,30,100,300,500]);cb.set_ticklabels(['2','5','10','30','100','300','500'])
for axis in fig.axes:
    axis.tick_params(labelsize=10.3)
    axis.xaxis.label.set_linespacing(1.5)
    axis.yaxis.label.set_linespacing(1.5)
    if axis.get_xscale()=='log':axis.xaxis.set_major_formatter(lambda value, position: f"{value:g}")
    if axis.get_yscale()=='log':axis.yaxis.set_major_formatter(lambda value, position: f"{value:g}")
save(fig,'R2','Figure R2. OAA supply assumptions and export setting determine the response',
'The 31 × 31 grids span clamped OAA from 0.01 to 10 µM and a reference first-order export setting from 0.05 to 5 min−1. Each of three formulations is matched only at its own freshly calculated OFF state. For the bilateral exchanger, the horizontal coordinate is the reference setting used to match OFF export, not a first-order coefficient in the bilateral law. The top row shows absolute AAT ON-minus-OFF differences on a shared scale. The bottom row shows relative differences on a shared logarithmic color scale. White contours mark 30%; circles mark the original reference coordinates. All 2,883 pairs pass the numerical gate and the prespecified denominator criterion. These maps describe assumed boundary conditions, not measured physiological distributions.',g)

# R3. Rate conditioning summaries and independent isolated preparation scale.
g=C[(C.family=='rate_conditioned')&C.accepted].copy();iso=C[(C.family=='isolated_efflux_scale')&C.accepted].copy()
fig,axs=plt.subplots(1,3,figsize=(8.3,4.5),layout='constrained')
summary=[]
for law,color,shift,label in [('effective',BLUE,.97,'Effective'),('pingpong',ORANGE,1.03,'Ping-pong')]:
 d=g[g.law==law]
 for k,col in enumerate(['aat_difference','relief_pct']):
  grp=d.groupby('meta_off_target')[col].agg(['min','median','max']).reset_index()
  xx=grp.meta_off_target*shift
  axs[k].vlines(xx,grp['min'],grp['max'],color=color,lw=2.5,alpha=.8)
  axs[k].scatter(xx,grp['median'],color=color,s=28,label=label)
  for _,z in grp.iterrows():summary.append({'law':law,'quantity':col,**z.to_dict()})
 central=iso[(iso.law==law)&np.isclose(iso.meta_off_target,54)&np.isclose(iso.meta_naa_target,8.6)].sort_values('parameter_k_NAA')
 axs[2].plot(central.parameter_k_NAA,central.aat_difference,color=color,marker='o',lw=2.5,label=label)
for k in [0,1]:
 axs[k].set_xscale('log');axs[k].set_yscale('log');axs[k].set_xlabel('Prescribed OFF throughput\n(nmol min⁻¹ mg⁻¹)')
axs[0].set_ylabel('AAT ON − OFF\n(nmol min⁻¹ mg⁻¹)');axs[1].set_ylabel('AAT change relative to OFF (%)')
axs[2].set_xscale('log');axs[2].set_xlabel('Effective NAA removal\n(min⁻¹)');axs[2].set_ylabel('AAT ON − OFF\n(nmol min⁻¹ mg⁻¹)')
axs[2].set_ylim(top=.76)
axs[2].legend(loc='upper right',frameon=False,fontsize=10.3)
for ax in axs:
 ax.tick_params(labelsize=10.3)
 ax.xaxis.label.set_linespacing(1.5)
 ax.yaxis.label.set_linespacing(1.5)
 ax.xaxis.set_major_formatter(lambda value, position: f"{value:g}")
for ax in axs[:2]:
 ax.yaxis.set_major_formatter(lambda value, position: f"{value:g}")
for ax,l,t in zip(axs,'ABC',['Tissue-rate mapping','Relative comparison','Isolated efflux scale']):panel(ax,l,t)
save(fig,'R3','Figure R3. Rate conditioning separates throughput from percentage change',
'Panels A and B summarize 333 accepted conditions out of 360 prescribed tissue-rate mappings. Points show medians and vertical segments show the full deterministic scenario range, not confidence intervals. OFF AAT throughput, assumed reference protein per gram of tissue (3, 10, 30 or 100 mg g−1), tissue NAA synthesis (5.3, 9.2 or 13.1 nmol min−1 g−1) and effective NAA removal (0.001, 0.01 or 0.1 min−1) define the design. The 27 infeasible requests exceed native production at nonnegative Asp and are retained in the source table. ON-minus-OFF change is not a fitting target. Panel C shows the central isolated-efflux-scale case with OFF throughput 54 and NAA synthesis 8.6 nmol min−1 mg−1 over four removal settings. Those two reported efflux values were measured under different pyruvate conditions; this panel is an assay-scale counterfactual, not an observed OFF/ON experiment or a measurement of net GOT2. All fluxes use the explicitly assumed reference-protein normalization.',C[C.family.isin(['rate_conditioned','isolated_efflux_scale'])])
pd.DataFrame(summary).to_csv(OUT/'R3_range_summary.csv',index=False)

# S1. Dense source trajectories; quotient instead of a fixed aspartate threshold.
tr=[];fig,axs=plt.subplots(2,2,figsize=(8.3,6.8),layout='constrained')
for b,color in [('off',BLUE),('on',ORANGE)]:
 d=pd.read_csv(DATA/f'source_gate/original_{b}_trajectory.csv');d['branch']=b.upper();d['Q_over_Keq']=d['[Asp]']*d['[aKG]']/(10*.00016*6.6);d['Asp_reversal_mM']=6.6*10*.00016/d['[aKG]'];tr.append(d)
 early=d[d.time<=.1]
 axs[0,0].plot(early.time,1000*early['[Asp]'],color=color,label=b.upper())
 axs[0,1].plot(early.time,early.J_AAT,color=color,label=b.upper())
 axs[1,0].plot(d.time,d.Q_over_Keq,color=color,label=b.upper())
 axs[1,1].plot(d.time,d['[NAA]'],color=color,label=b.upper())
for a in axs.flat:a.legend(frameon=False)
axs[0,0].set(xlabel='Time (min)',ylabel='Matrix aspartate (µM)');axs[0,1].set(xlabel='Time (min)',ylabel='AAT flux\n(nmol min$^{-1}$ mg$^{-1}$)')
axs[1,0].axhline(1,color=GRAY,ls='--',lw=1);axs[1,0].set(xlabel='Time (min)',ylabel=r'$Q/K_{eq}$')
axs[1,1].set(xlabel='Time (min)',ylabel='Matrix NAA (mM)')
for a in axs[1,:]:a.set_xscale('symlog',linthresh=.01);a.set_xlim(0,10000)
for a,l,t in zip(axs.flat,'ABCD',['Resolved early aspartate','Resolved early flux','Instantaneous reversal criterion','Reference NAA accumulation']):panel(a,l,t)
save(fig,'S1','Figure S1. Native source trajectories and the state-dependent equilibrium criterion',
'Both branches start at the original 0.050 mM Asp, 0.050 mM alpha-ketoglutarate and 0.010 mM NAA. Panels A and B resolve the first 0.1 min. An independently configured native Runge–Kutta 4/5 calculation agrees with native CVODE over this interval; the early behavior is not a plotting interpolation artifact. Panels C and D use 1,201 saved points through 10,000 min, with a linear region at zero and a logarithmic time scale thereafter. Forward AAT has Q/Keq below one. The aspartate reversal concentration is Keq[Glu][OAA]/[alpha-ketoglutarate] and therefore changes with time and branch; a common 115 µM threshold is not used. The small initial OFF NAA pool decays. The plotted long endpoint is distinct from the common 4,000-min accepted reference comparison.',pd.concat(tr,ignore_index=True))

# S2. OAA/acetyl-CoA grid, all units and reference coordinates explicit.
g=C[C.family=='oaa_accoa_grid'].copy();fig,axs=plt.subplots(2,2,figsize=(8.3,6.9),layout='constrained')
for ax,l,col,title in zip(axs.flat,'ABCD',['aat_off','aat_on','aat_difference','relief_pct'],['AAT OFF','AAT ON','AAT ON − OFF','Relative AAT change']):
 p=g.pivot(index='parameter_OAA',columns='parameter_AcCoA',values=col).sort_index().sort_index(axis=1)
 norm=LogNorm(max(p.min().min(),1e-5),p.max().max()) if col in ['aat_off','aat_on'] else Normalize(0,p.max().max())
 if col in ['aat_off','aat_on']:norm=LogNorm(min(g.aat_off.min(),g.aat_on.min()),max(g.aat_off.max(),g.aat_on.max()))
 im=ax.pcolormesh(p.columns*1000,p.index*1000,p,shading='nearest',norm=norm,cmap='magma' if col=='relief_pct' else 'viridis',rasterized=True)
 ax.scatter([14],[.16],s=40,facecolors='none',edgecolors='white');ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Clamped acetyl-CoA (µM)');ax.set_ylabel('Clamped OAA (µM)');panel(ax,l,title)
 fig.colorbar(im,ax=ax,shrink=.85,label='%' if col=='relief_pct' else 'nmol min$^{-1}$ mg$^{-1}$')
save(fig,'S2','Figure S2. OAA and acetyl-CoA grid under the original effective law',
'All 441 pairs use the same physical units and coordinates. OAA spans 0.01–10 µM and acetyl-CoA spans 1–100 µM. Circles identify the original 0.16 µM OAA and 14 µM acetyl-CoA coordinates. Panels A and B share a logarithmic absolute-flux color scale. Panels C and D show absolute and relative changes. Aspartate export is 1 min−1 and effective NAA removal is 0.01 min−1. Clamped inputs and the 1 µL mg−1 reference volume are model assumptions.',g)

# S3. Graded perturbations, no categorical joining.
fig,axs=plt.subplots(3,2,figsize=(8.3,8.1),layout='constrained');ss=[]
for i,(fam,xcol,den,xlab) in enumerate([('aspnat_capacity','parameter_Vmax_ASPNAT',29,'ASPNAT capacity (% of reference)'),('agc_restriction','parameter_k_export',1,'Aspartate export (% of reference)'),('clearance','parameter_k_NAA',.01,'Effective NAA removal (% of reference)')]):
 d=C[C.family==fam].copy();d['percent_of_reference']=d[xcol]/den*100;ss.append(d)
 for law,color in [('effective',BLUE),('pingpong',ORANGE)]:
  a=d[d.law==law].sort_values('percent_of_reference')
  axs[i,0].plot(a.percent_of_reference,a.aat_on,color=color,lw=2.5,label=f'{law}: ON')
  axs[i,0].plot(a.percent_of_reference,a.aat_off,color=color,lw=2.5,ls='--',label=f'{law}: OFF')
  axs[i,1].plot(a.percent_of_reference,a.relief_pct,color=color,lw=2.5,label=law)
 for j in [0,1]:
  axs[i,j].set_xlabel(xlab);axs[i,j].axvline(100,color=GRAY,ls=':',lw=2.5)
  if i>0:axs[i,j].set_xscale('log')
 axs[i,0].set_ylabel('AAT flux\n(nmol min⁻¹ mg⁻¹)');axs[i,1].set_ylabel('AAT change relative to OFF (%)')
 panel(axs[i,0],chr(65+i*2),['Capacity titration','Export restriction','Effective removal'][i]);panel(axs[i,1],chr(66+i*2),'Relative comparison')
axs[1,1].set_yscale('log')
axs[0,0].set_ylim(top=.29);axs[0,1].set_ylim(top=90)
axs[0,0].legend(loc='upper right',frameon=False,fontsize=10.3);axs[0,1].legend(loc='upper right',frameon=False,fontsize=10.3)
for axis in axs.flat:
    axis.tick_params(labelsize=10.3)
    axis.xaxis.label.set_linespacing(1.5)
    axis.yaxis.label.set_linespacing(1.5)
    if axis.get_xscale()=='log':axis.xaxis.set_major_formatter(lambda value, position: f"{value:g}")
    if axis.get_yscale()=='log':axis.yaxis.set_major_formatter(lambda value, position: f"{value:g}")
save(fig,'S3','Figure S3. Graded perturbations with absolute and denominator-qualified responses',
'Capacity is expressed as percent of the original setting of 29; the sampled absolute capacity range is 0–100 nmol min−1 mg−1 reference protein. Export and effective NAA removal use their respective original coefficients of 1 and 0.01 min−1 as 100%. These are continuous parameter titrations, not categorical disease conditions. OFF and ON absolute fluxes appear at left. Panel D uses a logarithmic response axis. Relative values at right are omitted when OFF flux is below 1% of the freshly calculated original OFF flux; raw values and reasons remain in the source table. Zero ASPNAT capacity makes the two model branches identical. The NAA coefficient describes effective removal from the modeled matrix pool and is not equated with neuronal ASPA activity or a specific transporter.',pd.concat(ss,ignore_index=True))

# S4. Centered sensitivities at two step sizes, derived from fresh native pairs.
s=C[C.family=='local_sensitivity'];sr=[]
for (law,p,h),d in s.groupby(['law','meta_parameter','meta_step']):
 minus=d[d.meta_sign==-1].iloc[0];plus=d[d.meta_sign==1].iloc[0]
 ref=C[(C.family=='matched_reference')&(C.law==law)&(C.transport=='first_order')].iloc[0]
 for metric in ['aat_difference','relief_pct']:
  val=(plus[metric]-minus[metric])/(2*h*ref[metric]);sr.append({'law':law,'parameter':p,'step':h,'quantity':metric,'elasticity':val})
ss=pd.DataFrame(sr);params=['OAA','AcCoA','k_export','k_aKG','Vmax_ASPNAT','IC50_NAA','IC50_CoA','Keq_AAT','Km_OAA','k_NAA'];labels=['OAA','Acetyl-CoA','Asp export','αKG removal','ASPNAT capacity','NAA inhibition','CoA inhibition','AAT Keq','AAT OAA affinity','NAA removal']
fig,axs=plt.subplots(1,2,figsize=(8.3,5.7),layout='constrained')
for j,metric in enumerate(['aat_difference','relief_pct']):
 for law,color,shift in [('effective',BLUE,-.12),('pingpong',ORANGE,.12)]:
  for h,marker,filled in [(.01,'o',True),(.005,'x',False)]:
   vals=ss[(ss.law==law)&(ss.step==h)&(ss.quantity==metric)].set_index('parameter').loc[params].elasticity
   axs[j].scatter(vals,np.arange(len(params))+shift,marker=marker,s=35,color=color,label=f'{law}, ±{100*h:g}%')
 axs[j].set_yticks(range(len(params)),labels if j==0 else []);axs[j].invert_yaxis();axs[j].axvline(0,color=GRAY,lw=.8);axs[j].set_xlabel('Centered normalized sensitivity');panel(axs[j],'AB'[j],['Absolute AAT change','Relative AAT change'][j])
axs[1].legend(frameon=False,loc='lower left',fontsize=8)
save(fig,'S4','Figure S4. Local sensitivity to the perturbation size',
'The normalized centered sensitivity is [F(p(1+h))−F(p(1−h))]/[2hF(p)], with h=0.01 and 0.005. F is the absolute AAT change in panel A and its relative percentage in panel B. Both effective and matched ping-pong AAT use first-order export. Every endpoint is independently integrated and accepted through the native runner. Thermodynamically dependent quantities are recalculated by Antimony assignment rules. Overlapping points show agreement of the two finite-difference steps, not statistical precision. Parameter names denote model parameters, not measured control coefficients in tissue.',ss)
s.to_csv(OUT/'S4_native_endpoints.csv',index=False)

(OUT/'captions.json').write_text(json.dumps(CAPTIONS,indent=2)+'\n')
manifest={'basis':'Fresh accepted Antimony/Tellurium results only','simulation_performed':False,'source_files':{},'assets':[]}
for p in [DATA/'core/paired_fluxes.csv',DATA/'assay/paired_fluxes.csv',DATA/'source_gate/original_off_trajectory.csv',DATA/'source_gate/original_on_trajectory.csv']:
 manifest['source_files'][str(p.relative_to(DATA))]=hashlib.sha256(p.read_bytes()).hexdigest()
for p in sorted(OUT.iterdir()):
 if p.is_file() and p.name != 'manifest.json':manifest['assets'].append({'path':p.name,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
(OUT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps({'figures':list(CAPTIONS),'assets':len(manifest['assets']),'output':str(OUT)}))
