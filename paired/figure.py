"""Typeset the new Figure 8 using the archived full-precision prediction."""
from compare import pyramid,stats,circle,np,HERE,METHODS
import csv,subprocess

def draw():
    pred=np.loadtxt(HERE/'prediction128.csv',delimiter=',',skiprows=1)
    trig,d=pyramid(pred,'trigonometric',3)
    _,b=pyramid(pred,'cubic',3)
    pts=pred-[4,6]
    out=[r"""\documentclass[tikz,border=2pt]{standalone}
\usepackage{lmodern,amsmath}
\definecolor{trig}{HTML}{0068A4}
\definecolor{cubic}{HTML}{BF4911}
\definecolor{axis}{HTML}{495460}
\begin{document}
\begin{tikzpicture}[x=1pt,y=1pt,font=\small,line join=round,line cap=round]
\draw[axis!75,line width=.55pt] (77,94) circle[radius=79pt];
"""]
    for x,y in pts:
        out.append(r'\fill[cubic] (%.6f,%.6f) circle[radius=1.05pt];'%(77+x*79,94+y*79))
    for x,y in (trig-[4,6]):
        out.append(r'\draw[black,line width=.72pt] (%.6f,%.6f) rectangle ++(4.2,4.2);'%(77+x*79-2.1,94+y*79-2.1))
    out.append(r"""
\node at (77,197) {Network prediction};
\node[font=\footnotesize] at (77,-2) {128 samples and 16 coarse points};
\draw[trig, line width=.9pt] (238,197)--++(0,6);
\fill[trig] (238,203) circle[radius=1.45pt];
\node[anchor=west] at (242,199) {Trigonometric};
\draw[cubic,line width=.9pt] (357,197)--++(0,6);
\draw[cubic,fill=white,line width=.7pt] (355.6,201.6) rectangle ++(2.8,2.8);
\node[anchor=west] at (361,199) {Cubic B-spline};
\node[rotate=90] at (171,94) {$10^2\,\|\boldsymbol d_{2j+1}^{(\ell)}\|_2$};
""")
    rows=[]
    for k in [1,2,3]:
        y0=143-64*(k-1)
        norms=np.stack([np.linalg.norm(e[k][1::2],axis=1) for e in (d,b)],axis=1)
        m=len(norms)
        assert 100*norms.max()<=4
        for tick in [0,2,4]:
            y=y0+10*tick
            out.append(r'\draw[axis!%d,line width=.35pt] (228,%d)--(466,%d);'%(85 if tick==0 else 27,y,y))
            out.append(r'\node[anchor=east,font=\footnotesize] at (226,%d) {%d};'%(y,tick))
        out.append(r'\node[anchor=east,font=\footnotesize] at (211,%d) {$N=%d$};'%(y0+20,2*m))
        for j,v in enumerate(norms):
            x=232+j*(230/(m-1))
            dx=min(2.5,.21*(230/(m-1)))
            if j in [0,m//2-1,m-1]:
                out.append(r'\draw[axis,line width=.4pt] (%.4f,%d)--++(0,-2.5);'%(x,y0))
                out.append(r'\node[anchor=north,font=\footnotesize,inner sep=1pt] at (%.4f,%d) {%d};'%(x,y0-3,j))
            rows.append((k,2*m,j,2*j+1,*v))
            for i,value in enumerate(v):
                xx=x+(2*i-1)*dx
                col=['trig','cubic'][i]
                y=y0+1000*value
                out.append(r'\draw[%s,line width=.68pt] (%.6f,%d)--(%.6f,%.6f);'%(col,xx,y0,xx,y))
                if i==0:
                    out.append(r'\fill[trig] (%.6f,%.6f) circle[radius=%.2fpt];'%(xx,y,[1.3,1.1,.65][k-1]))
                else:
                    sz=[2.4,1.9,1.15][k-1]
                    out.append(r'\draw[cubic,fill=white,line width=.45pt] (%.6f,%.6f) rectangle ++(%.2f,%.2f);'%(xx-sz/2,y-sz/2,sz,sz))
    out.append(r"""\node[font=\footnotesize] at (347,-2) {Odd-site index $j$};
\end{tikzpicture}
\end{document}""")
    with (HERE/'plotted_data.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['display_level','N','j','site','trigonometric','cubic'])
        writer.writerows(rows)
    (HERE/'paired_prediction.tex').write_text('\n'.join(out))
    subprocess.run(['pdflatex','-halt-on-error','-interaction=batchmode','paired_prediction.tex'],cwd=HERE,check=True)

if __name__=='__main__':draw()
