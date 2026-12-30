"""Recreate Figure 9 from the two analytic perturbations and the Figure 8 array."""
import csv, subprocess
from compare import np, HERE

def draw():
    i=np.arange(1,129)
    t=(i-64)*2*np.pi/128
    # The original two analytical examples follow run_fig9.m and NSP_2D_get_samples.m.
    curves=[np.c_[np.cos(t),np.sin(t)+a*np.cos(i/b)] for a,b in [(.7,20),(.3,5)]]
    curves.append(np.loadtxt(HERE/'prediction128.csv',delimiter=',',skiprows=1)-[4,6])
    out=[r"""\documentclass[tikz,border=1pt]{standalone}
\usepackage{lmodern,amsmath}
\definecolor{line}{HTML}{0068A4}
\definecolor{point}{HTML}{BF4911}
\definecolor{axis}{HTML}{495460}
\begin{document}
\begin{tikzpicture}[x=1pt,y=1pt,font=\small,line join=round,line cap=round]
"""]
    data=[]
    for k,xy in enumerate(curves):
        s=xy[:,0]**2+xy[:,1]**2-1
        title=['Slow perturbation','Faster perturbation','Network prediction'][k]
        out.append(r'\begin{scope}[xshift=%dpt]'%(k*166))
        out.append(r'\node at (69,229) {%s};'%title)
        out.append(r'\draw[line,line width=.8pt] (69,155) circle[radius=48pt];')
        for j,((x,y),d) in enumerate(zip(xy,s),1):
            out.append(r'\fill[point] (%.5f,%.5f) circle[radius=.95pt];'%(69+x*48,155+y*48))
            data.append([title,j,x,y,d])
        ymin,ymax,ticks=(-.60,1.16,[-.5,0,.5,1]) if k<2 else (-.06,.06,[-.05,0,.05])
        assert ymin<min(s) and ymax>max(s)
        def yy(v): return 72*(v-ymin)/(ymax-ymin)
        for v in ticks:
            out.append(r'\draw[axis!%d,line width=.4pt] (6,%.4f)--(132,%.4f);'%(27 if v else 80,yy(v),yy(v)))
            out.append(r'\node[anchor=east,font=\footnotesize,inner sep=1pt] at (5,%.4f) {$%g$};'%(yy(v),v))
        for j in (1,32,64,96,128):
            xx=6+126*(j-1)/127
            out.append(r'\draw[axis,line width=.4pt] (%.4f,0)--++(0,-2);'%xx)
            out.append(r'\node[anchor=north,font=\footnotesize,inner sep=1pt] at (%.4f,-2.5) {$%d$};'%(xx,j))
        out.append(r'\draw[axis,line width=.45pt] (6,72)--(6,0)--(132,0);')
        out.append(r'\draw[line,line width=.8pt] '+'--'.join('(%.5f,%.5f)'%(6+126*j/127,yy(v)) for j,v in enumerate(s))+';')
        out.append(r'\end{scope}')
    out.append(r"""\node[font=\footnotesize] at (235,-21) {Sample index $i$};
\end{tikzpicture}
\end{document}""")
    with (HERE/'radial_data.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['series','i','x','y','squared_radius_minus_one'])
        w.writerows(data)
    (HERE/'radial.tex').write_text('\n'.join(out))
    subprocess.run(['pdflatex','-halt-on-error','-interaction=batchmode','radial.tex'],cwd=HERE,check=True)

if __name__=='__main__': draw()
