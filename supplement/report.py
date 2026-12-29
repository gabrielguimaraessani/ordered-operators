"""Render the English experiment note with recorded numbers for the supplied panel."""
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as color
import pandas as pd
from PIL import Image
P=Path(__file__).parent;R=P/'results'
for short,font in [('reg','Regular'),('bold','Bold'),('semi','Semibold')]:
    pdfmetrics.registerFont(TTFont(short,f'/usr/share/fonts/truetype/open-sans/OpenSans-{font}.ttf'))
pdfmetrics.registerFont(TTFont('math','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
NAVY='#112E46';GREY='#445E71'; TEAL='#00796F';ORANGE='#B54821';LIGHT='#E8F5F2'
w,h=A4;L=39; W=w-2*L
c=Canvas(str(P/'ordered-operators.pdf'),pagesize=A4)
c.setTitle('Identifying ordered differential operators')
c.setAuthor('Gabriel Magalhães Nunes Guimarães')
c.setSubject('Supplementary research note for version 1.0.0. License: CC-BY-4.0')
def txt(x,y,t,sz=10.3,f='reg',col=NAVY,align='left'):
    c.setFillColor(color(col));c.setFont(f,sz)
    if align=='right':c.drawRightString(x,h-y,t)
    else:c.drawString(x,h-y,t)
def rect(x,y,width,height,fill):
    c.setFillColor(color(fill));c.rect(x,h-y-height,width,height,stroke=0,fill=1)
def flow(y,t,sz=10.6,x=L,width=W,lead=15.1,col=NAVY,font='reg'):
    line=''
    for word in t.split():
        nxt=(line+' '+word).strip()
        if pdfmetrics.stringWidth(nxt,font,sz)>width:
            txt(x,y,line,sz,font,col);line=word;y+=lead
        else:line=nxt
    if line:txt(x,y,line,sz,font,col)
    return y+lead
def page(n,k,title):
    txt(L,32,'ORDERED OPERATORS     /     '+k,8.5,'bold',TEAL)
    txt(w-L,32,'SUPPLEMENT     •     27 DEC 2026',8,'semi',GREY,'right')
    rect(L,42,W,1,'#AAC8CB')
    txt(L,79,title,21,'bold')
    rect(L,794,W,1,'#CADCDD')
    txt(L,812,'Gabriel Magalhães Nunes Guimarães     /     Supplementary material for v1.0.0     /     CC-BY-4.0',8.3,'semi',GREY)
    txt(w-L,812,f'{n}    /    5',9,'bold',TEAL,'right')
def table(y,rows,widths,sz=9.35,ht=21,highlight=()):
    assert sum(widths)<=W+.1
    for i,row in enumerate(rows):
        rect(L,y,W,ht,NAVY if i==0 else LIGHT if i in highlight else '#F3F6F9' if i%2 else '#FFFFFF')
        x=L
        for j,(val,width) in enumerate(zip(row,widths)):
            font='bold' if not i or i in highlight else 'reg'
            assert pdfmetrics.stringWidth(val,font,sz)<width-9,(val,width)
            txt(x+6 if not j else x+width-6,y+ht/2+sz*.34,val,sz,font,'#FFFFFF' if not i else NAVY,'left' if not j else 'right')
            x+=width
        y+=ht
    return y
def pic(y,name):
    p=R/name;im=Image.open(p);height=im.height/im.width*W
    c.drawImage(str(p),L,h-y-height,width=W,height=height,mask='auto')
    return y+height
def sub(y,t):txt(L,y,t,13,'bold',TEAL)
def box(y,title,body):
    rect(L,y,W,69,LIGHT);txt(L+11,y+18,title,10.8,'bold',TEAL)
    end=flow(y+35,body,9.6,L+11,W-22,13.3)
    assert end-12<y+68
def eq(y,t,sz=12.2):
    assert pdfmetrics.stringWidth(t,'math',sz)<W-15,t
    rect(L,y,W,32,'#EEF4F8')
    txt(L+10,y+21,t,sz,'math')
def par(y,t):
    return flow(y,t,10.95,lead=16.25)
def done(y):
    print('bottom',round(y,1));assert y<789
    c.showPage()
page(1,'01   /   SAMPLING','When do samples determine the response?')
y=par(110,'A chain of m first-order differential operators with positive monic quadratic fields has 4m real parameters when the initial states are unknown. With two or more stages, 4m exact values can identify a nearby solution while leaving at least m! different functions compatible with all observations.')
y=pic(y+2,'ambiguity.png')
sub(y+17,'A certified failure of exact replacement')
y=par(y+39,'Two second-order systems agree exactly at the odd multiples of 1/7 in [−1, 1]. At x = 0.315 the second output exceeds the first by more than 0.02537028 and less than 0.02537029. The curves are computed numerically. Directed interval arithmetic and a contraction argument certify both the coincidence and the separate test value.')
y=par(y+8,'Any deterministic rule using just these samples makes the same prediction in both cases. Its worst absolute error at that test point must exceed 0.01268514 for at least one of the two systems. This lower bound is specific to the two targets and their output units.')
box(y+6,'One more exact value can change the conclusion','For any prescribed first 4m distinct positions, almost every target parameter is identified globally by almost every additional position. This conclusion assumes the model class on page 2. It gives no guarantee of stability with noise.')
done(y+75)

page(2,'02   /   THEOREM','A sharp threshold for generic identification')
y=par(110,'Use D for differentiation and write a factor as T = pD − λ, with λ real and p a positive monic quadratic. The rightmost factor acts first. Each stage has two field coefficients, one shift and one real initial state at zero. All coordinates vary freely subject to positivity.')
eq(y+1,'pᵢ(x) = x² + bᵢ x + cᵢ     •     pᵢ uᵢ′ = λᵢ uᵢ + uᵢ₋₁     •     u₀ = 0,   y = uₘ',11.7)
y+=55
sub(y,'Ordinary scalar values, with the order bounded by m')
y=table(y+12,[['Order m','Local count','Possible functions at that count','Generic global count'],['1','4','1 for a nonzero generic response','4'],['2','8','At least 2','9'],['3','12','At least 6','13'],['4','16','At least 24','17'],['5','20','At least 120','21']], [73,85,210,149],9.25,21,(2,3))
y=par(y+18,'For every fixed design of 4m distinct points, the evaluation Jacobian is invertible almost everywhere. For m ≥ 2 an open set of data has at least the indicated multiplicity. The table gives lower bounds on some fibers. Other data can have fewer or more solutions.')
sub(y+14,'Why the factorial appears')
y=par(y+36,'First give every factor the same field 1 + x² and use distinct nonzero shifts. A sum of exponentials of arctan(x) is one common solution for every permutation. At each of the m! parameter lists the 4m sensitivity functions are independent, even though the fields coincide. A single affine change of input makes all evaluation Jacobians nonsingular at the prescribed nodes.')
y=par(y+10,'The inverse function theorem then produces m! local inverses on a common open set. Moving the data separates the fields. A rank condition and the residue formula on page 4 imply the resulting functions are distinct. The common solution alone would only establish a relabeling ambiguity.')
sub(y+12,'Why an additional point suffices')
y=par(y+34,'For almost every target the candidates left by the first 4m values form a discrete, hence countable set. Two different analytic functions can agree only at isolated points. A countable union of these exceptional sets has measure zero. Almost any new point separates the target from every other candidate. A second proof treats a fixed target and almost every design.')
y=flow(y+8,'SAMPLING.md gives both proofs. A common design separating all different responses at once has a sufficient bound of 8m points. Its optimal size is unknown here.',9.3,col=GREY,lead=13.1)
done(y)

page(3,'03   /   MEASUREMENT DESIGN','Which extra input is most informative?')
y=par(110,'Take twelve values at the odd multiples of 1/11 in [−1, 1]. Six different three-stage systems reproduce the same exact table. The following offsets show their extremely small differences at the unsampled point x = 0. Initial shift orders name the six starting points of the search.')
from fractions import Fraction as F
import json
s=json.loads((R/'certified_six.json').read_text())
u=pd.read_csv(R/'six.csv');rows=[['Starting shifts','Offset from 3.99 in trillionths','Center residual bound']]
for j,z in enumerate(s['boxes']):
    val=float((F(z['y0'])-F(399,100))*10**12)
    rows.append([u.seed.iloc[j].replace('-','−'),f'{val:.6f}','< 4.06e−67'])
y=table(y+3,rows,[128,201,188],9.8,21,(1,3))
y=par(y+20,'The residuals describe the rational starting centers. Each center lies within a parameter box of radius 1e−32 containing an exact interpolant. The separation at zero exceeds the box uncertainty by many orders of magnitude. SIX.md gives the bounds and both checkers are in the archive.')
sub(y+13,'Separate the closest pair')
y=par(y+34,'For a finite list of exact candidate responses, choose a test point where even the closest two predictions are far apart. This criterion depends on output units and assumes a common bound on absolute measurement error.')
eq(y+2,'Δ(x) = min over i < j of  | yᵢ(x) − yⱼ(x) |',12.2)
y=table(y+46,[['Extra point','Minimum pairwise gap','Safe absolute noise below'],['0','2.126 to 2.127e−12','1.063e−12'],['0.95','4.74 to 4.76e−11','2.37e−11']], [99,208,210],9.6,22,(2,))
y=par(y+20,'At x = 0.95 the minimum gap is more than 22 times its value at zero. The comparison uses outward-rounded intervals. We chose 0.95 after a numerical scan of the interval. We did not establish global optimality or exclude additional interpolants.')
box(y+6,'How to interpret the noise column','A nearest-prediction decision is correct among the six if only the new value is noisy and its absolute error is below half the minimum gap. Uncertainty in the first twelve observations requires a new calculation over sets of admissible functions.')
done(y+75)

page(4,'04   /   COMPUTATION','Recovering the factors in their written order')
y=par(110,'Suppose the expanded differential operator is known. Its highest coefficient is the product of its fields. Each distinct irreducible quadratic gives one conjugate pair of roots. For a field (x − a)² + b² in position j, take the residue of the ratio of the two highest coefficients at the upper root.')
eq(y+2,'Res at a + ib of  Aₘ₋₁ / Aₘ  =  (j − 1) + i λⱼ / (2b)',12.3)
y=par(y+55,'The real part gives the position and the imaginary part gives the shift. For repetitions the local indicial roots count the different fields to the right. All remaining ambiguity comes from commuting shifts within adjacent equal-field runs. This result uses positive quadratics and real shifts.')
y=table(y+1,[['Exact experiment','Result','What was supplied'],['Product reconstruction','252 / 252','Polynomial coefficients'],['Unique written lists','138 / 252','Same panel'],['Unknown order, one output','32 / 32','Rational Taylor derivatives'],['Held-out residuals equal zero','256 / 256','Eight per recovered word']], [189,104,224],9.45,21,(1,3))
y=par(y+19,'The linear Taylor method tested orders 2 through 5 and excluded 80 lower-order alternatives. It needs derivatives up to order 3m(m + 1)/2 + 1 at a generic point for order selection. These are different measurements from the ordinary scalar values on page 2.')
sub(y+14,'The rational neuron banks require a different family')
y=par(y+36,'All 20 frozen Digits students span the eight-dimensional family P(x)/(x² + 4)⁴ with numerator degree at most seven. A nonreal pole survives every allowed first-order factor with real shift. Therefore no such finite real chain annihilates even one of these nonzero profiles.')
y=par(y+4,'Allowing conjugate complex shifts yields real second-order factors. With H = (x² + 4)D, one common shortest product on each full bank is the following operator.')
eq(y+1,'H (H² + 16) (H² + 64) (H² + 144) (H² + 256)',12.9)
y=par(y+55,'The shortest order is nine before and eight after angular centering in this factor class. For each of the 1,472 individual profiles the same counts hold among polynomials in the fixed H. Outside the class, multiplying by the denominator before taking eight derivatives already annihilates the bank.')
y=flow(y+6,'See INVERSION.md for the classification and proofs. The students were trained in a rational basis. Their exact identities do not establish a speedup for an arbitrary neural network.',9.35,col=GREY,lead=13.4)
done(y)

page(5,'05   /   NUMERICAL STABILITY','Prediction can survive poor identification')
y=par(110,'We compared a linear fit of the differential equation with a joint nonlinear fit of its factors. Both use integrated equations on 257 nodes. The order was supplied. The full experiment uses m independent solutions of the same equation. The single-channel fit sees just the first one.')
y=pic(y,'recovery.png')
y=par(y+13,'Success requires the correct factor assignment and relative parameter error below 1%. The right panel shows median relative errors. Outputs are tested at 42 locations just outside the training interval. Gaussian noise is scaled relative to training responses of unit root mean square.')
sub(y+12,'Order four with four channels')
y=table(y+24,[['Noise SD','Recovered','Order matched','Parameter error','Output error'],['0','20 / 20','20 / 20','2.53e−7%','4.73e−10%'],['0.00000001','20 / 20','20 / 20','0.000224%','3.25e−7%'],['0.00001','8 / 20','17 / 20','3.13%','0.000825%'],['0.001','0 / 20','14 / 20','45.7%','0.172%']], [93,85,106,123,110],9.35,20,(3,))
y=par(y+17,'The synthetic systems have deliberately separated fields. The same twenty systems per order are reused across noise settings. These small paired panels do not establish general recovery probabilities. A low prediction error on this finite test set gives no guarantee of zero loss throughout the domain.')
sub(y+10,'Related work and limits')
y=flow(y+30,'Sontag (2002, Section 6.10) already gave the r + 1 bound for a fixed target with r parameters. Batenkov (2009) derived moment equations for piecewise D-finite functions. Abramov and Ryabenko (2025) studied indicial polynomials of operator products. The archive links the sources. The arguments here have not undergone peer review or an exhaustive priority search.',9.3,lead=13.3,col=GREY)
for j,(name,url) in enumerate([('Sontag   /   2002','https://sontaglab.org/FTPDIR/ident-experiments.pdf'),('Batenkov   /   2009','https://arxiv.org/abs/0901.4665'),('Abramov & Ryabenko   /   2025','https://journals.rcsi.science/0132-3474/article/download/287079/264547')]):
    left=L+(0,139,293)[j]
    txt(left,y+12,name,9.25,'bold',TEAL)
    c.linkURL(url,(left,h-y-15,left+pdfmetrics.stringWidth(name,'bold',9.25),h-y+2),relative=0)
done(y+18);c.save()
