#!/usr/bin/env python3
"""Team NOVA LPDA. Run with the openEMS Python environment and matplotlib.
Install plotly first. PyNEC is only needed for --wire.
python nova_patterns.py --preview    # geometry only, needs numpy and matplotlib
python nova_patterns.py --count      # mesh check, no time stepping
python nova_patterns.py --view       # inspect XML in AppCSXCAD, then exit
python nova_patterns.py              # openEMS, S11 + interactive viewer
python nova_patterns.py --wire  # approximate PyNEC viewer
--coax adds the as-built RG58 square equivalent in the gap.
The Ø13 exit and lug A are mechanical references in feed_detail.png.
The solid PEC boom has no internal cavity. The shield contacts A along
its top face. The lumped excitation stays at lug B, x=967 mm.
All geometry in mm. Frequencies passed to openEMS are in Hz.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile
import numpy as np

POS = [0,140,262,369,462,544,615,678,733,781,822,859,891,919,944]
HALF = [485.,426.8,368.1,330.5,290.9,255.9,225.2,198.2,174.4,153.5,
        135.1,118.9,104.6,92.,81.]
CB = [522,404,320,248,192,149,115,89,69,53]
E, C = 12.7/1.18, 11/1.18  # equivalent square sides
F = np.linspace(100e6,310e6,421)
PORT = ([965,-2,-4],[969,2,4])
REAR = ([13,-2,-4],[17,2,4])


EXIT = (935.,-3.)  # Ø13 hole centre, 955 mm from rear
LUG_A, LUG_B = 961.,967.  # braid and centre, 981/987 from rear
SHIELD = ([935.,-5.12,-0.24],[955.,-0.88,4.])  # 4.24 mm square

def geometry(coax):
    """Each entry holds a label and two ordered box corners."""
    boxes = []
    for sign, name in [(1,'A'),(-1,'B')]:
        lo, hi = sorted([4*sign,54.8*sign])
        boxes.append(('boom'+name, [-20,-12.7,lo], [979,12.7,hi]))
        z = sign*29.4
        for k,(x,h) in enumerate(zip(POS,HALF)):
            s = sign*(-1)**k
            tip = s*h
            y0,y1 = sorted([-s*12.7,tip])
            boxes.append(('arm'+name,[x-E/2,y0,z-E/2],[x+E/2,y1,z+E/2]))
            if k < len(CB):
                a = CB[k]/2
                boxes.append(('tee'+name,[x-C/2,tip-C/2,z-a],[x+C/2,tip+C/2,z+a]))
    if coax:
        boxes.append(('coax',*SHIELD))
    assert sum(t.startswith('arm') for t,*_ in boxes)==30
    assert sum(t.startswith('tee') for t,*_ in boxes)==20
    return boxes


def grid(boxes, smooth):
    # Preserve the element faces. Crossbar x edges are only 0.72 mm
    # inside the arm faces, so they snap to the closest FDTD lines.
    axes = []
    for i,d in enumerate('xyz'):
        fixed, free = set(), set()
        for kind,p,q in boxes + [('feed',*PORT),('load',*REAR)]:
            a,b = p[i],q[i]
            if not kind.startswith('tee'):
                fixed.update([a,b])
            else:
                free.update([a,b])
            if b-a < 60:
                free.update(np.linspace(a,b,int(np.ceil((b-a)/5))+1))
            else:
                for j in range(1,4):
                    free.update([a+5*j,b-5*j])
        if d=='z':
            # Three gap cells. With coax the shield underside is also fixed.
            if -0.24 in fixed:
                fixed.update([-2.12,1.88])  # forced local refinement
            else:
                fixed.update([-4/3,4/3])
        fixed.update([min(fixed|free)-600,max(fixed|free)+600])
        lines = set(fixed)
        # Insert mirrored pairs together for a symmetric y/z mesh.
        for v in sorted(free,key=abs):
            if min(abs(v-u) for u in lines) >= 2.5-1e-9:
                lines.add(v)
        g = np.asarray(smooth(np.array(sorted(lines)),35.,1.35))
        if any(np.min(abs(g-v))>1e-7 for v in fixed):
            raise RuntimeError('Lost mandatory '+d+' mesh line')
        # The -0.88 shield edge is 1.12 mm from the mandatory -2 port line.
        # Only these fixed lines may violate the usual free-line spacing.
        minimum = 1.12 if d=='y' and -0.88 in fixed else 1.8
        if np.diff(g).max()>35.0001 or np.diff(g).min()<minimum-1e-7:
            raise RuntimeError('Unexpected mesh spacing on '+d)
        axes.append(g)
        print(f'{d}: {len(g)-1} cells, {np.diff(g).min():.3f} to {np.diff(g).max():.3f} mm')
    n = [len(g)-1 for g in axes]
    print(f'Mesh {n[0]} x {n[1]} x {n[2]} = {np.prod(n):,} cells',flush=True)
    return axes


def pyplot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def preview(boxes,out):
    from matplotlib.patches import Rectangle
    plt = pyplot()
    fig,axs = plt.subplots(1,2,figsize=(12,6),layout='constrained')
    for ax,i in zip(axs,[1,2]):
        for kind,p,q in boxes:
            color = '#166e9e' if kind.endswith('A') else '#df752a'
            ax.add_patch(Rectangle((p[0],p[i]),q[0]-p[0],q[i]-p[i],color=color))
        for label,(p,q),color in [('68 Ω',REAR,'purple'),('Feed',PORT,'crimson')]:
            x = (p[0]+q[0])/2
            ax.scatter(x,0,color=color,s=32,zorder=4)
            ax.annotate(label,(x,0),xytext=(x,110),ha='center',color=color,
                        arrowprops=dict(arrowstyle='->',color=color))
        ax.set(xlabel='x (mm)',ylabel='xyz'[i]+' (mm)',aspect='equal',xlim=(-45,1020))
        ax.set_ylim((-515,515) if i==1 else (-320,320))
    fig.suptitle('NOVA LPDA   |   A upper (blue)   B lower (orange)   |   front →')
    fig.savefig(out/'geometry.png',dpi=160)
    plt.close(fig)


def feed_detail(out):
    """Plan and section. Dashed features are build references only."""
    from matplotlib.patches import Circle, Rectangle
    plt=pyplot()
    fig,(ax,side)=plt.subplots(2,1,figsize=(10,5.6),height_ratios=[2,1],layout='constrained')
    ax.set(title='Boom A inner face   /   dashed features are mechanical references',
           ylabel='y (mm)',ylim=(-14,14),aspect='equal')
    ax.axhspan(-12.7,12.7,color='#e3eef6')
    ax.axhline(0,color='#728398',linestyle=':')
    ax.add_patch(Circle(EXIT,6.5,fill=False,ls='--',ec='#203956',lw=1.6))
    ax.annotate('Ø13 exit (935, −3)',EXIT,xytext=(925,8),arrowprops=dict(arrowstyle='->'))
    ax.annotate('Braid lug A', (LUG_A,0),xytext=(952,8),arrowprops=dict(arrowstyle='->'))
    ax.axvline(LUG_A,ls='--',color='#763e84')
    ax.text(LUG_B,5,'Feed B',ha='center')
    ax.text(947,-10.5,'RG58   935–955 mm',ha='center',color='#005e5a')
    side.set(ylabel='z (mm)',xlabel='x from E1 (mm)    •    add 20 mm for distance from rear',ylim=(-7,7),aspect='equal')
    side.axhspan(4,7,color='#4781aa')
    side.axhspan(-7,-4,color='#d07931')
    for panel,i in [(ax,1),(side,2)]:
        panel.set_xlim(922,979)
        for (a,b),color in [(SHIELD,'#008479'),(PORT,'#c33b46')]:
            panel.add_patch(Rectangle((a[0],a[i]),b[0]-a[0],b[i]-a[i],color=color))
    fig.savefig(out/'feed_detail.png',dpi=160)
    plt.close(fig)


def results(out,gamma,zin):
    if not (np.isfinite(gamma).all() and np.isfinite(zin).all()):
        raise ValueError('Invalid port spectra. Check solver logs and excitation.')
    f = F/1e6
    db = 20*np.log10(np.maximum(abs(gamma),1e-15))
    np.savetxt(out/'s11.csv',np.c_[f,zin.real,zin.imag,db],delimiter=',',
               header='f_MHz,R_ohm,X_ohm,S11_dB',comments='',fmt='%.10g')
    idx = np.flatnonzero((f>=108)&(f<=300))
    w = idx[np.argmax(db[idx])]
    j = np.searchsorted(f,256)
    print(f'Worst in band: {db[w]:.2f} dB at {f[w]:.1f} MHz')
    print(f'256 MHz: {db[j]:.2f} dB, Zin = {zin[j].real:.3f} {zin[j].imag:+.3f}j ohm')
    print(f'108–300 MHz samples <= -10 dB: {100*np.mean(db[idx]<=-10):.2f}%')
    print('All 100–310 MHz samples pass:',bool(np.all(db<=-10)))
    plt = pyplot()
    fig,ax = plt.subplots(figsize=(10,5),layout='constrained')
    ax.axvspan(108,300,color='#dcefe8',label='108–300 MHz')
    ax.axhline(-10,color='#c34139',ls='--',label='−10 dB')
    ax.plot(f,db,color='#164c80',lw=1.7)
    ax.scatter(f[w],db[w],color='#c34139',zorder=3)
    ax.set(xlim=(100,310),xlabel='Frequency (MHz)',ylabel='S11 (dB)',
           title='NOVA LPDA  |  Free-space reflection coefficient, 50 Ω')
    ax.grid(alpha=.25)
    ax.legend()
    fig.savefig(out/'s11.png',dpi=180)
    plt.close(fig)


def patterns(out,run,nf,port):
    # At r=1 m, realized gain = 4*pi*r^2*S / incident port power.
    # This includes mismatch and dissipation in the 68 ohm termination.
    mhz = np.array(FREQ)
    all_gain=[]
    theta = np.arange(181.)
    phi = np.arange(360.)
    far = nf.CalcNF2FF(run,mhz*1e6,theta,phi,radius=1.,
                       center=[0.480,0.,0.],read_cached=False)
    plt = pyplot()
    for k,f in enumerate(mhz):
        i = np.searchsorted(F,f*1e6)
        pinc = 0.5*abs(port.uf_inc[i])**2/50
        gain = 10*np.log10(np.maximum(4*np.pi*far.P_rad[k]/pinc,1e-20))
        # Angles increase from +x toward +y (E) or toward +z (H).
        all_gain.append(gain[::2,::2])
        e = gain[90,:]
        h = np.r_[gain[90::-1,0],gain[1:,180],gain[179:90:-1,0]]
        t,p = np.unravel_index(gain.argmax(),gain.shape)
        print(f'{f} MHz: +x {e[0]:.2f} dBi, F/B {e[0]-e[180]:.2f} dB, '
              f'peak {gain[t,p]:.2f} dBi at theta={t}°, phi={p}°')
        np.savetxt(out/f'pattern_{f}MHz.csv',np.c_[phi,e,h],delimiter=',',
                   header='deg_from_x,E_dBi,H_dBi',comments='')
        fig,ax = plt.subplots(subplot_kw={'projection':'polar'},figsize=(6,6))
        for cut,label in [(e,'E (xy)'),(h,'H (xz)')]:
            ax.plot(np.deg2rad(np.arange(361)),np.maximum(-25,np.r_[cut,cut[0]]),label=label)
        ax.set_ylim(-25,max(10,np.ceil(gain.max())))
        ax.set_title(f'{f} MHz realized gain (dBi)   •   0° = +x',pad=18)
        ax.legend(loc='lower right',bbox_to_anchor=(1.14,-.1))
        fig.savefig(out/f'pattern_{f}MHz.png',dpi=160,bbox_inches='tight')
        plt.close(fig)


    return np.stack(all_gain)

FREQ = [108,110,145.5,150,200,256,300]

def boom_z():
    # Quasi-static capacitance of two infinitely long PEC rectangles in air.
    # Uniform perimeter panels, midpoint collocation, image in z=0.
    corners=np.array([[-12.7,4],[12.7,4],[12.7,54.8],[-12.7,54.8],[-12.7,4]])
    xy=np.vstack([np.linspace(a,b,int(round(np.linalg.norm(b-a)/.635)),endpoint=False)
                  for a,b in zip(corners,corners[1:])])
    xy=(xy+np.roll(xy,-1,axis=0))/2
    dist=np.linalg.norm(xy[:,None]-xy[None,:],axis=2)
    np.fill_diagonal(dist,.635/(2*np.e))
    image=np.linalg.norm(xy[:,None]-xy[None,:]*[1,-1],axis=2)
    q=np.linalg.solve(np.log(image/dist),np.ones(len(xy)))
    return 376.7303/(np.pi*q.sum())


def wire_pattern(f,z0,seg=25):
    # Screening approximation: planar dipoles with vertical loading wires.
    # A crossed line represents the balanced booms and alternating connections.
    from PyNEC import nec_context
    n=nec_context()
    geo=n.get_geometry()
    ports=[]
    tag=0
    for k,(x,h) in enumerate(zip(POS,HALF)):
        ns=int(np.ceil(2*h/seg))|1
        tag+=1
        geo.wire(tag,ns,x/1000,-h/1000,0,x/1000,h/1000,0,.00635,1,1)
        ports.append((tag,ns//2+1))
        if k<len(CB):
            for y in [-h,h]:
                for s in [-1,1]:
                    tag+=1
                    geo.wire(tag,int(np.ceil(CB[k]/2/seg)),x/1000,y/1000,0,
                             x/1000,y/1000,s*CB[k]/2000,.0055,1,1)
    # Electrically short auxiliary feed segment, isolated from the array.
    geo.wire(99,1,-3,-.001,0,-3,.001,0,.0001,1,1)
    n.geometry_complete(0)
    n.set_extended_thin_wire_kernel(True)
    n.fr_card(0,1,float(f),0)
    beta=2*np.pi*f*1e6/299792458
    # First line section split at the 68 ohm shunt 15 mm from E1.
    def line(mm):
        a=beta*mm/1000
        return np.array([[np.cos(a),1j*z0*np.sin(a)],[1j*np.sin(a)/z0,np.cos(a)]])
    (a,b),(_,d)=line(15)@np.array([[1,0],[1/68,1]])@line(125)
    # Short open boom extensions contribute shunt susceptance.
    y11=d/b+1j*np.tan(beta*.020)/z0
    y12=1/b  # crossed
    y22=a/b
    n.nt_card(*ports[0],*ports[1],y11.real,y11.imag,y12.real,y12.imag,y22.real,y22.imag)
    for k in range(1,14):
        n.tl_card(*ports[k],*ports[k+1],-z0,(POS[k+1]-POS[k])/1000,0,0,0,0)
    n.tl_card(99,1,*ports[-1],z0,.023,0,np.tan(beta*.012)/z0,0,0)
    n.ex_card(0,99,1,0,1,0,0,0,0,0)
    n.rp_card(0,91,180,0,0,0,0,0,0,2,2,0,0)
    pat=n.get_radiation_pattern(0)
    z=n.get_input_parameters(0).get_impedance()[0]
    g=np.asarray(pat.get_gain()).copy()
    assert g.shape==(91,180)
    gain=g+10*np.log10(1-abs((z-50)/(z+50))**2)
    print(f,z,gain[45,0],gain[45,0]-gain[45,90],pat.get_frequency(),flush=True)
    return gain

def viewer(out,boxes,gains,wire=False):
    """Self-contained WebGL viewer. Angular grid: theta 0..180, phi 0..358."""
    import json
    from plotly.offline import get_plotlyjs
    assert gains.shape==(len(FREQ),91,180) and np.isfinite(gains).all()
    label = 'NEC-2  /  wire approximation' if wire else 'openEMS  /  full geometry'
    note = ('The overlay shows the physical design. NEC-2 uses coplanar dipoles, vertical loading wires, '
            'a %.2f Ω crossed transmission line and a 68 Ω shunt. It omits boom radiation and vertical arm offsets.'
            % boom_z()) if wire else ('PEC square bars, twin booms and 68 Ω termination. '
            'Check the openEMS log for convergence before reporting results.')
    page = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>NOVA • LPDA radiation patterns</title>
<style>
*{box-sizing:border-box}body{background:#08121e;color:#e7f3fc;margin:0;font:15px system-ui,sans-serif}
main{max-width:1480px;margin:auto;padding:24px 3%}header,nav,.tools,.metrics{display:flex;align-items:center;flex-wrap:wrap;gap:9px}
header{justify-content:space-between}h1{font-size:clamp(22px,3vw,35px);letter-spacing:-1px;margin:5px 0 8px}
small,b{font-size:11px;letter-spacing:1.6px;text-transform:uppercase;color:#62ddd8;font-weight:650}
em{color:#ffcc87;background:#382b20;padding:7px 12px;border-radius:5px;font:600 13px system-ui}
nav{margin:15px 0}button{background:#172b40;color:#cde0f2;border:1px solid #294259;padding:9px 15px;border-radius:7px;cursor:pointer;font:600 14px system-ui}
button:hover{border-color:#70e1dd}.on{background:#78e6d8;color:#082130}
article{display:grid;grid-template-columns:minmax(0,1fr) 325px;gap:14px}
section,aside{background:#0d1d2e;border:1px solid #21364b;border-radius:14px;overflow:hidden}
aside{padding:19px}.metrics{gap:18px;justify-content:space-between;margin-bottom:18px}
strong{font-size:25px;display:block;margin-top:4px;font-variant-numeric:tabular-nums}
#scene{height:clamp(430px,62vh,780px)}.tools{padding:12px 16px;background:#11253a}
.tools button{padding:6px 10px;font-size:12px}label{font-size:13px;display:flex;align-items:center;gap:4px}input{accent-color:#5bdbcd;width:83px}
p,footer{color:#a5bdd1;font-size:13px;line-height:1.55}footer{margin:14px 0}p{margin:8px 0}
#cuts{width:100%;display:block}.key{font-size:13px;display:flex;justify-content:space-around}
a{color:#69e7dc;cursor:pointer}hr{border:0;border-top:1px solid #233a51;margin:16px 0}
@media(max-width:860px){article{grid-template-columns:1fr}#cuts{max-width:330px;margin:auto}main{padding:14px}#scene{height:450px}button{padding:8px}}
</style>
<main><header><div><small>Team NOVA &nbsp; / &nbsp; SPECTRA 2026</small>
<h1>LPDA radiation patterns</h1></div><em>__LABEL__</em></header>
<nav id="freq"><b>MHz</b></nav>
<article><section><div id="scene"></div><div class="tools">
<button id="iso">3D</button><button id="top">Top · XY</button><button id="side">Side · XZ</button>
<button id="metal" class="on">Antenna</button><button id="field" class="on">Pattern</button>
<label>Opacity <input type="range" id="alpha" min="10" max="100" value="68"></label>
<button id="snap">Save PNG</button></div></section>
<aside><div class="metrics"><div><b>+X gain · dBi</b><strong id="gain"></strong></div><div><b>Front/back · dB</b><strong id="fb"></strong></div></div>
<b id="cutTitle"></b><svg id="cuts" viewBox="0 0 300 300"></svg>
<div class="key"><span style="color:#6de7d8">━ E plane · XY</span><span style="color:#ffb462">┄ H plane · XZ</span></div>
<hr><p id="peak"></p><p>Drag to rotate, scroll to zoom. The short elements face +X. Hover over the surface for realized gain.</p>
<a id="csv" download>Export spherical grid ↓</a></aside></article>
<footer>__NOTE__ <br>50 Ω reference · 2° sampling · 0° points along +X. Radius maps −25 to +10 dBi on a fixed scale. The overlay is centered at x = 480 mm. Pattern radius does not represent distance.</footer></main>
<script>__PLOT__</script><script>
const G=__DATA__,B=__BOXES__,F=__FREQ__,el=id=>document.getElementById(id),r=Math.PI/180;
let ix=5,showA=true,showP=true;
const eye={x:1.12,y:-1.75,z:1.06},axis={visible:false,range:[-1,1]},scene=el('scene');
const layout={paper_bgcolor:'#0d1d2e',font:{color:'#caddf1'},margin:{t:0,r:0,b:0,l:0},showlegend:false,
 scene:{uirevision:'nova',aspectmode:'manual',aspectratio:{x:1.62,y:1.62,z:1.62},xaxis:axis,yaxis:axis,zaxis:axis,camera:{eye,projection:{type:'orthographic'}}}};
function hardware(){
 const m={type:'mesh3d',x:[],y:[],z:[],i:[],j:[],k:[],facecolor:[],hoverinfo:'skip',flatshading:true,lighting:{ambient:.85},visible:showA};
 for(const [name,a,b] of B){
 let n=m.x.length;
 for(let i=0;i<8;i++){m.x.push(((i&1?b:a)[0]-480)/1320);m.y.push((i&2?b:a)[1]/1320);m.z.push((i&4?b:a)[2]/1320)}
 for(let [i,j,k] of [[0,2,1],[1,2,3],[4,5,6],[5,7,6],[0,1,4],[1,5,4],[2,6,3],[3,6,7],[0,4,2],[2,4,6],[1,3,5],[3,7,5]]){
 m.i.push(n+i);m.j.push(n+j);m.k.push(n+k);m.facecolor.push(name.endsWith('A')?'#ffffff':'#fbc780')}
 }return m
}
function render(){
 const g=G[ix],x=[],y=[],z=[],c=[],customdata=[];let max=-Infinity,at;
 for(let i=0;i<=90;i++){
 let t=i*2*r;for(let a of [x,y,z,c,customdata])a.push([]);
 for(let j=0;j<=180;j++){
 let p=j*2*r,v=g[i][j%180],s=Math.max(0,(v+25)/35);
 if(v>max){max=v;at=[2*i,2*j]}
 x[i].push(s*Math.sin(t)*Math.cos(p));y[i].push(s*Math.sin(t)*Math.sin(p));z[i].push(s*Math.cos(t));c[i].push(v);customdata[i].push([2*i,2*j,v])
 }}
 const surf={type:'surface',x,y,z,surfacecolor:c,customdata,cmin:-25,cmax:10,visible:showP,
 colorscale:[[0,'#38348f'],[.25,'#2767da'],[.46,'#00b9be'],[.66,'#73d385'],[.81,'#ffd353'],[1,'#f44337']],
 opacity:+el('alpha').value/100,lighting:{ambient:.86,diffuse:.5,specular:.1},colorbar:{title:{text:'dBi'},len:.65,thickness:11,x:.91,tickvals:[-25,-20,-15,-10,-5,0,5,10]},
 hovertemplate:'θ %{customdata[0]}° · φ %{customdata[1]}°<br>%{customdata[2]:.2f} dBi<extra></extra>'};
 const arrows=['+X','+Y','+Z'].map((s,i)=>({type:'scatter3d',mode:'lines+text',x:[0,i==0?.94:0],y:[0,i==1?.94:0],z:[0,i==2?.94:0],text:['',s],textposition:'top center',textfont:{color:'#e6f2ff'},line:{color:'#7894b3',width:2},hoverinfo:'skip'}));
 Plotly.react(scene,[surf,hardware(),...arrows],layout,{displayModeBar:false,responsive:true,scrollZoom:true});
 el('gain').textContent=g[45][0].toFixed(2);el('fb').textContent=(g[45][0]-g[45][90]).toFixed(2);
 el('peak').textContent='Peak '+max.toFixed(2)+' dBi at θ = '+at[0]+'°, φ = '+at[1]+'°. θ starts at +Z and φ runs from +X toward +Y.';
 el('cutTitle').textContent=F[ix]+' MHz · realized gain (dBi)';
 let svg='<g fill="none" stroke="#34516a"><path d="M30 150H270M150 30V270"/>';
 for(let v of [-20,-10,0,10]){let rad=(v+25)*120/35;svg+='<circle cx="150" cy="150" r="'+rad+'"/><text x="155" y="'+(148-rad)+'" stroke="none" fill="#a6bed3" font-size="10">'+v+'</text>'}
 for(let h of [0,1]){let pts=[];for(let a=0;a<180;a++){
 let v=h?(a<=45?g[45-a][0]:a<=135?g[a-45][90]:g[225-a][0]):g[45][a],d=Math.max(0,(v+25)*120/35);
 pts.push((150+d*Math.sin(2*a*r))+','+(150-d*Math.cos(2*a*r)))}
 svg+='<polygon points="'+pts.join(' ')+'" stroke="'+(h?'#ffb462':'#6de7d8')+'" stroke-width="2" stroke-dasharray="'+(h?'5 3':'none')+'"/>'}
 el('cuts').innerHTML=svg+'</g><g fill="#cedfed" font-size="11" text-anchor="middle"><text x="150" y="16">0°</text><text x="286" y="154">90°</text><text x="150" y="290">180°</text><text x="15" y="154">270°</text></g>';
 document.querySelectorAll('nav button').forEach((b,i)=>b.classList.toggle('on',ix===i));
}
F.forEach((v,i)=>{let b=document.createElement('button');b.textContent=v;b.onclick=()=>{ix=i;render()};el('freq').append(b)});
function view(eye,up={x:0,y:0,z:1}){Plotly.relayout(scene,{'scene.camera':{eye,up,projection:{type:'orthographic'}}})}
el('iso').onclick=()=>view(eye);el('top').onclick=()=>view({x:0,y:0,z:2},{x:0,y:1,z:0});el('side').onclick=()=>view({x:0,y:-2,z:0});
el('metal').onclick=()=>{showA=!showA;el('metal').classList.toggle('on',showA);Plotly.restyle(scene,{visible:showA},[1])};
el('field').onclick=()=>{showP=!showP;el('field').classList.toggle('on',showP);Plotly.restyle(scene,{visible:showP},[0])};
el('alpha').onchange=()=>Plotly.restyle(scene,{opacity:+el('alpha').value/100},[0]);
el('snap').onclick=()=>Plotly.downloadImage(scene,{format:'png',width:1500,height:1100,filename:'NOVA___MODEL___'+F[ix]+'MHz'});
el('csv').onclick=function(){let lines=['MHz,theta_deg,phi_deg,realized_gain_dBi'];G[ix].forEach((row,i)=>row.forEach((v,j)=>lines.push([F[ix],2*i,2*j,v].join(','))));
 this.download='NOVA___MODEL___'+F[ix]+'MHz.csv';this.href=URL.createObjectURL(new Blob([lines.join('\\n')],{type:'text/csv'}))};
render();
</script></html>"""
    if any(k=='coax' for k,_,_ in boxes):
        note += ' RG58 equivalent at x = 935–955 mm, y = −3 mm. Port at lug B. Hole and lug A omitted.'
    path=out/('NOVA_wire.html'  if wire else 'NOVA_openEMS.html')
    path.write_text(page.replace('__LABEL__',label).replace('__NOTE__',note)
        .replace('__MODEL__','wire' if wire else 'openEMS').replace('__BOXES__',json.dumps(boxes))
        .replace('__FREQ__',json.dumps(FREQ)).replace('__DATA__',json.dumps(gains.round(4).tolist()))
        .replace('__PLOT__',get_plotlyjs()),encoding='utf-8')
    print('Open in a browser:',path)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group()
    for flag in ('preview','count','view','wire'):
        mode.add_argument('--'+flag,action='store_true')
    parser.add_argument('--out',type=Path,default=Path('nova_results'))
    parser.add_argument('--s11-only',action='store_true',help='skip far fields')
    parser.add_argument('--coax',action='store_true',help='include exposed shield, finer gap mesh')
    parser.add_argument('--engine',default='cpu',choices=['cpu','multithreaded','auto'])
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    boxes = geometry(args.coax)
    preview(boxes,out)
    if args.coax:
        feed_detail(out)
    print('Geometry preview:',out/'geometry.png')
    if args.wire:
        if args.coax:
            parser.error('The wire approximation does not model coax.')
        z0=boom_z()
        gain=np.stack([wire_pattern(f,z0) for f in FREQ])
        viewer(out,boxes,gain,True)
        return
    if args.preview:
        return
    from CSXCAD.SmoothMeshLines import SmoothMeshLines
    axes = grid(boxes,SmoothMeshLines)
    if args.count:
        return
    if not args.s11_only:
        import plotly.offline  # fail before a long solve if unavailable
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    fdtd = openEMS(NrTS=400000,EndCriteria=1e-3)
    fdtd.SetGaussExcite(205e6,135e6)
    fdtd.SetBoundaryCond(['PML_8']*6)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    for d,g in zip('xyz',axes):
        mesh.AddLine(d,g)
    pec = csx.AddMetal('aluminium')
    for _,p,q in boxes:
        pec.AddBox(p,q,priority=10)
    load = csx.AddLumpedElement('Rrear',ny='z',caps=True,R=68)
    load.AddBox(*REAR,priority=20)
    port = fdtd.AddLumpedPort(1,50,PORT[0],PORT[1],'z',1.0,priority=20)
    if not args.s11_only:
        # Pick actual mesh nodes well inside the PML interface, in free space.
        start = [float(g[np.searchsorted(g,g[0]+360)]) for g in axes]
        stop = [float(g[np.searchsorted(g,g[-1]-360)-1]) for g in axes]
        nf = fdtd.CreateNF2FFBox(start=start,stop=stop,opt_resolution=[35.]*3)
    xml = str(out/'model.xml')
    csx.Write2XML(xml)
    if args.view:
        app = shutil.which('AppCSXCAD') or shutil.which('AppCSXCAD.sh')
        if not app:
            for name in ('AppCSXCAD.sh','AppCSXCAD'):
                path = Path.home()/'opt/openEMS/bin'/name
                if path.is_file():
                    app = str(path)
                    break
        if not app:
            raise SystemExit('Open this file manually in AppCSXCAD: '+xml)
        subprocess.run([app,xml],check=True)
        return
    # Keep raw traces separate on every run. Never clean the user's directory.
    run = tempfile.mkdtemp(prefix='fdtd_',dir=str(out))
    print('Raw solver output:',run,flush=True)
    opts = {} if args.engine=='auto' else {'engine':args.engine}
    fdtd.Run(run,cleanup=False,numThreads=0,**opts)
    port.CalcPort(run,F,ref_impedance=50)
    results(out,port.uf_ref/port.uf_inc,port.uf_tot/port.if_tot)
    print('Saved',out/'s11.csv','and',out/'s11.png',flush=True)
    if not args.s11_only:
        gain=patterns(out,run,nf,port)
        np.savez_compressed(out/"sphere.npz",gain_dBi=gain,f_MHz=FREQ)
        viewer(out,boxes,gain)


if __name__=='__main__':
    main()
