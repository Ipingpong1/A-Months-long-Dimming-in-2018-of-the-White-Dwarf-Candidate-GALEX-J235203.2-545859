"""Figure 1 (v7: broken top axis, legend above panel, no shading, comp panel to 2020.2) for the RNAAS note. Usage: python figure/make_figure_v7.py data <out.png>
Changes from make_figure.py: u and v dropped, comparison panel on the same x-range as the top panel,
y-range unclipped, legend moved, and an inset showing the 2018 May SkyMapper g/r epochs with Gaia."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); matplotlib.rcParams['font.family'] = ['Inter', 'DejaVu Sans']  # the published figure uses Inter (SIL OFL); without it, text falls back to DejaVu Sans
import matplotlib.pyplot as plt
from astropy.time import Time
d=sys.argv[1]; out=sys.argv[2]
A=np.loadtxt(d+'/gaia_lc.txt'); t=A[:,0]; g=A[:,2]; ge=A[:,3]
tt=Time(2455197.5+t,format='jd',scale='tcb'); yr=tt.decimalyear; gmjd=tt.utc.mjd
base=yr<2018.0; gm=np.median(g[base]); f=g/gm; fe=ge/gm
unused=np.isin(np.round(t,2),[3124.57,3124.82,3124.89,3142.58,3426.89])  # 5 transits excluded from DPAC's G FoV variability photometry (vari_epoch_flags g_rfov_ccd_used all False, checked 2026-12-07)
E=np.loadtxt(d+'/gaia_comp_ensemble.txt')
S=[l.split() for l in open(d+'/skymapper_lc.txt') if not l.startswith('#')]
mjd=np.array([float(s[0]) for s in S]); band=np.array([s[1] for s in S]); m=np.array([float(s[2]) for s in S])
e=np.array([float(s[3]) for s in S]); flg=np.array([int(s[7]) for s in S])
syr=Time(mjd,format='mjd').decimalyear
excl=(flg>=4)|(e>=0.08)                            # rule stated in the text: flags >= 4 or error >= 0.08 mag
sty={'g':('#1f77b4','s'),'r':('#d62728','D'),'i':('#8c564b','^')}
norm={}
for b in sty:
    bb=(band==b)&(mjd<58200)&~excl; mb=np.median(m[bb]); norm[b]=mb
from matplotlib.gridspec import GridSpec
fig=plt.figure(figsize=(7,7.6))
gs=GridSpec(3,2,figure=fig,height_ratios=[1,1.25,0.45],width_ratios=[13,1.4],wspace=0.04,hspace=0.32)
a0=fig.add_subplot(gs[0,0]); a0b=fig.add_subplot(gs[0,1],sharey=a0)
a1=fig.add_subplot(gs[1,:]); a2=fig.add_subplot(gs[2,0],sharex=a0)
def plot_all(a):
    a.errorbar(yr[~unused],f[~unused],fe[~unused],fmt='o',ms=3.5,color='k',ecolor='0.5',lw=0.8,label='Gaia DR4 $G$ (per transit)',zorder=3)
    a.errorbar(yr[unused],f[unused],fe[unused],fmt='o',ms=4,mfc='w',color='k',ecolor='0.6',lw=0.8,label='Gaia, excluded by DPAC variability',zorder=3)
    for b,(c,mk) in sty.items():
        sb=(band==b); fl=10**(-0.4*(m-norm[b])); fle=0.921*e*fl
        s=sb&~excl; a.errorbar(syr[s],fl[s],fle[s],fmt=mk,ms=4.5,mfc='none',color=c,lw=0.8,label='SkyMapper DR4 $%s$'%b,zorder=4)
        s=sb&excl
        if s.any(): a.errorbar(syr[s],fl[s],fle[s],fmt=mk,ms=4.5,mfc='none',color=c,alpha=0.35,lw=0.6,zorder=2)
    a.axhline(1,color='0.6',lw=0.7,ls='--')
for a in (a0,a0b,a1): plot_all(a)
# top: Gaia DR4 span on the left, axis break, then the single 2021 SkyMapper i epoch
a0.set_xlim(2014.5,2020.2); a0b.set_xlim(2021.35,2021.85); a0b.set_xticks([2021.6]); a0b.set_xticklabels(['2021.6'])
a0.set_ylim(0.45,1.2); a0.set_ylabel('Relative flux')
a0.spines['right'].set_visible(False); a0b.spines['left'].set_visible(False)
a0b.tick_params(axis='y',left=False,labelleft=False)
k=dict(color='k',clip_on=False,lw=0.8)
for a,xs in ((a0,(1,)),(a0b,(0,))):
    for x in xs:
        dx=0.012 if a is a0 else 0.11
        for y in (0,1): a.plot([x-dx,x+dx],[y-0.025,y+0.025],transform=a.transAxes,**k)
a0.legend(fontsize=7,loc='lower left',bbox_to_anchor=(0,1.01),ncol=3,frameon=False,borderaxespad=0,columnspacing=1.2,handletextpad=0.4)
a1.set_xlim(2018.2,2020.05); a1.set_ylim(0.30,1.16); a1.set_ylabel('Relative flux')
# inset: 2018 May, days since May 0 UT
ins=a1.inset_axes([0.50,0.17,0.47,0.30])
may0=58238.0   # MJD of 2018 April 30 0h UT, so x = day of May
s=(gmjd>58238)&(gmjd<58262)
ins.errorbar(gmjd[s]-may0,f[s],fe[s],fmt='o',ms=3.5,color='k',ecolor='0.5',lw=0.8)
for b in 'gr':
    c,mk=sty[b]; sb=(band==b)&(mjd>58238)&(mjd<58262)&~excl
    fl=10**(-0.4*(m-norm[b])); fle=0.921*e*fl
    ins.errorbar(mjd[sb]-may0,fl[sb],fle[sb],fmt=mk,ms=4,mfc='none',color=c,lw=0.8)
ins.set_xlim(2.5,21); ins.set_ylim(0.48,0.80); ins.set_xticks([5,10,15,20]); ins.tick_params(labelsize=6)
ins.set_xlabel('Day of 2018 May (UT)',fontsize=6,labelpad=1); ins.set_ylabel('Rel. flux',fontsize=6,labelpad=1)
ey=Time(2455197.5+E[:,0],format='jd',scale='tcb').decimalyear
a2.plot(ey,E[:,1],'.',color='0.3',ms=4); a2.axhline(1,color='0.6',lw=0.7,ls='--')
a2.set_ylim(0.95,1.05); a2.set_ylabel('Comp.\nflux',fontsize=8); a2.set_xlabel('Year')
fig.suptitle('GALEX J235203.2$-$545859 (Gaia DR4 6497287883844626688)',fontsize=9,y=0.99)
fig.subplots_adjust(left=0.1,right=0.98,top=0.905,bottom=0.07); fig.savefig(out,dpi=200); fig.savefig(out.replace('.png','.pdf'))
