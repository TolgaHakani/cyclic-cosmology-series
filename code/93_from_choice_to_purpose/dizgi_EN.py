from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from xml.sax.saxutils import escape
import csv, sys
from pathlib import Path
import os
import reportlab.rl_config
reportlab.rl_config.warnOnMissingFontGlyphs=1
os.chdir(Path(__file__).resolve().parent)
W,H=A4
L=43;R=W-L;W0=R-L
c=Canvas('H93_EN.pdf',pagesize=A4,pageCompression=1)
c.setTitle('From Choice to Purpose, from Purpose to Source | Paper 93 • Version 1.0')
c.setAuthor('Tolga Hakani')
c.setSubject('TH-000 • Sixth step | Literature review, exhaustive enumeration and a proposed experiment • DOI 10.5281/zenodo.25483030')
for name,font in [('N','noto/NotoSans-Regular'),('NB','noto/NotoSans-Bold'),('T','liberation/LiberationSerif-Regular'),('TB','liberation/LiberationSerif-Bold'),('M','dejavu/DejaVuSans')]:
 fm.registerFont(TTFont(name,'/usr/share/fonts/truetype/'+font+'.ttf'))
fm.registerFontFamily('N',normal='N',bold='NB')
fm.registerFontFamily('T',normal='T',bold='TB')
ink='#152D42';fg='#20374A';teal='#006B64';mute='#4D6576';line='#CBD9DF';green='#EAF6F3';rust='#A54727';yellow='#FFF1E9';white='#FFFFFF'; pale='#F3F6F8'
def panel(x,y,w,h,color):
 c.setFillColor(HexColor(color));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def label(x,y,s,font='N',fs=10,col=ink,align='l'):
 c.setFont(font,fs);c.setFillColor(HexColor(col))
 if align=='c' and (x-fm.stringWidth(s,font,fs)/2<L-1 or x+fm.stringWidth(s,font,fs)/2>R+1): print('Centered label',s)
 if align=='r': c.drawRightString(x,H-y,s)
 elif align=='c':c.drawCentredString(x,H-y,s)
 else:c.drawString(x,H-y,s)
 if align=='l' and x+fm.stringWidth(s,font,fs)>R+1: print('Wide text',s)
def rule(x,y,x1,y1,color=line,w=.7):
 c.setStrokeColor(HexColor(color));c.setLineWidth(w);c.line(x,H-y,x1,H-y1)
def para(t,x,left,width,fs=10.4,lh=15.4,col=fg,font='N',dry=False):
 s=ParagraphStyle('p',fontName=font,fontSize=fs,leading=lh,textColor=HexColor(col),spaceBefore=0,spaceAfter=0,splitLongWords=False,allowWidows=1)
 for ch in '−≤≥θτΔβδ²→λ∈≠×≈∫√∑αργε±ₙ₊₀₁₂ₐₛₘ₋ℤμηℓᵣ': t=t.replace(ch,'<font name="M">'+ch+'</font>')
 obj=Paragraph(t,s);_,h=obj.wrap(width,1000)
 if not dry:obj.drawOn(c,x,H-left-h)
 return h
def body(t,fs=10.7,lh=16.25,after=11,col=fg):
 global y
 y+=para(t,L,y,W0,fs,lh,col)+after
def head(t):
 global y
 y+=17;label(L,y,t,'NB',12,teal);y+=8
def math(t):
 global y
 panel(L,y,W0,32,pale);label(W/2,y+21,t,'M',11.6,ink,'c');y+=41
def note(title,t,kind=0):
 global y
 color=teal if not kind else rust
 h=para(t,L+14,y+25,W0-28,10.1,14.8,fg,'N',True)+39
 panel(L,y,W0,h,green if not kind else yellow);panel(L,y,2.8,h,color)
 label(L+14,y+17,title,'NB',10.5,color)
 para(t,L+14,y+24,W0-28,10.1,14.8,fg);y+=h+10
def table(widths,rows,fs=9.6,gap=6):
 global y
 fs+=0.23;gap+=0.75
 assert abs(sum(widths)-W0)<.01
 for j,row in enumerate(rows):
  hh=max(para(a,0,0,w-14,fs,fs*1.4,font='NB' if not j else 'N',dry=True) for a,w in zip(row,widths))+gap*2
  panel(L,y,W0,hh,ink if j==0 else (pale if j%2 else white))
  x=L
  for k,(a,w) in enumerate(zip(row,widths)):
   para(a,x+7,y+gap-1,w-14,fs,fs*1.4,white if not j else teal if k==0 else fg,'NB' if not j or k==0 else 'N')
   x+=w
  y+=hh
  if j:rule(L,y,R,y)
 y+=10
def start(n,sub,title):
 global y,pn
 pn=n;c.bookmarkPage('p'+str(n));c.addOutlineEntry(title,'p'+str(n))
 label(L,34,'CYCLIC COSMOLOGY SERIES    /    PAPER 93','NB',8.3,teal)
 label(R,34,'TH-000     •     SIXTH STEP','NB',8.3,mute,'r');rule(L,46,R,46)
 label(L,72,sub.upper().replace('İ','İ'),'NB',9,rust)
 label(L,106,title,'TB',min(23.3,23.3*(W0-2)/fm.stringWidth(title,'TB',23.3)),ink)
 y=121
def done():
 print('page',pn,round(y))
 rule(L,H-45,R,H-45);label(L,H-26,'Tolga Hakani     /     21 December 2026     /     Version 1.0     /     DOI 10.5281/zenodo.25483030','N',8.6,mute)
 label(R,H-26,str(pn)+'   /   31','NB',9,teal,'r')
 c.showPage()
def lead(t):
 body(t,13.3,18.4,14,ink)
def small(t):
 body(t,9.6,14,10,mute)
def title(t):
 global y
 label(L,y+9,t,'NB',9.2,mute);y+=26
def proof(t):
 body(t,10.65,15.9,10)
start(1,'RESEARCH ARTICLE    /    VERSION 1.0','From choice to purpose, from purpose to source')
title('Tolga Hakani    •    The source of partial memory and the auditability of a record')
lead('Consider an archive. We can no longer change the answer it gave. Would we still pay to learn under which conditions that answer can be trusted?')
body('It tests two separate inferences. A person may value auditing a past error; a fixed rule that maximises the information about the error could produce the same preference. Starting from Kıymaz’s objection of an impersonal designer [51], we examine these two inferences separately.')
head('Abstract')
proof('We compare two equally frequent questions, a binary warning and an error indicator for the answer. In the first model 24 of 256 codes give the same success rate and warning frequency. Two subclasses of this group carry different warning values under squared loss. Changing the decision threshold can reverse this ranking.')
proof('In the second model we also hold fixed the pairwise distributions of the three variables. A single identity gives the added value of seeing the question together with the warning. This value is 9/4100 in one arrangement and zero in the other. A rule that uses only the marginal totals and a rule that values information according to context therefore make different predictions.')
note('Main claim','A proposed purpose is testable to the extent that it specifies in advance the conditions under which it leads to a different choice. Separating personal and impersonal explanations that produce the same choice distribution under every condition requires a further observation.')
proof('A sign intervention separates transfer and common-cause models that leave the same trace in two records. Under ideal conditions the value that knowledge of the intervention adds to the old record is proportional to the square of the transfer effect. A label error, or a selective loss of 1/32 in each arm, can give the appearance of transfer in our example.')
head('Connection to TH-000')
proof('Paper 92 [75] separated the inferences from a preference to a purpose and to a source. Here we examine the sixth step, the question “Why this purpose?”, through error auditing. Six propositions (pp. 12–21) let us reassess the conditions of explanation between the Rule Priority Hypothesis [76] and the source of partial memory [77].')
small('<b>Level of evidence.</b> Theoretical model, algebraic derivation and finite enumeration. No human experiment, qubit measurement or cosmological data analysis was performed. No probability was assigned to the existence or absence of a creator.')
small('<b>Keywords</b> &nbsp; Partial memory, verifiability, purpose inference, value of information, quantum records, design argument.')
done()
start(2,'01    /    PHILOSOPHICAL FRAME','What changes if design is granted?')
lead('One of the hardest tests for defending a personal creator is to grant the design assumption to the other side as well.')
head('View')
proof('The possibility of recognising that a trace of the past may be wrong is as valuable as the trace itself. For a fallible observer, error auditing is one of the means of forming justified belief [16, 46]. If a creator intends limited observers to be able to seek the truth, one may expect it to prefer, at equal accuracy and resource cost, an order in which they can audit their errors. We propose this expectation as an additional premise.')
proof('To strengthen this claim one must explain why verifiability is valuable without looking at the outcome. Premises about divine action [52–54] exemplify this strategy. Donahue [54] appeals to the objective value of life. It does not follow from the value of life that every record must be verifiable. Privacy, resource limits and other purposes can change this expectation.')
head('Counter-view')
proof('<a color="#006B64" href="https://dergipark.org.tr/tr/download/article-file/1491122"><b>Tufan Kıymaz [51, pp. 4, 6]</b></a> takes consciousness as a necessary condition of personhood. The impersonal superior designer he develops through an analogy with artificial intelligence leaves a logical gap between the designing of a universe and the designer being a person. This does not require the claim that present-day software built the universe.')
proof('Kıymaz [51, pp. 9–10] also addresses why an impersonal source would create anything. This question moves the debate from fine-tuning to the origin of existence. Leaving the reasons of a personal source unexplained while demanding every reason of an impersonal source places different burdens on the two sides. The author’s conditional reply concerning substance dualism and simple souls [51, p. 12] is not assumed here.')
note('The question this paper adds','If both sides can explain the same order, under which of the conditions fixed in advance do they predict a different choice? We adapt Kıymaz’s thought experiment to this question. The equations below belong to the model of this paper.')
small('For the Turkish-language discussion in favour of design see [50]; for alternatives see [47, 48, 55]. Kıymaz’s objection does not yield the conclusion that there is no personal creator either.')
done()
start(3,'02    /    PURPOSE INFERENCE','The explanatory power of a preference')
lead('Two systems making the same choice can have different reasons. Designing a second condition helps only if we constrain the rivals’ answers in advance.')
proof('Inverse planning and reward learning make visible the assumptions used when a goal is inferred from observed behaviour [10, 12, 13, 40, 41, 45]. In particular, a false belief, a different utility and a different decision procedure can produce the same action. Auxiliary observations and interventions on the consequences of actions reduce this ambiguity in some models [42–44].')
head('A criterion for separating two models')
proof('Let e denote a test condition. Let two models, constrained by mutually independent reasons, give values p₁(e) and p₂(e) for the probability of buying the warning. On a finite set of conditions the discriminating power of the single most favourable test is as follows.')
math('L = maxₑ |p₁(e) − p₂(e)|       •       Best classification success = (1 + L) / 2')
proof('In the classification calculation one of the two artificial models is chosen with equal probability. If p₁ is larger under a condition, assigning a purchase to the first model and no purchase to the second gives an average success of [p₁ + (1 − p₂)]/2. In the reverse ordering the labels swap. This is the total variation distance of two Bernoulli distributions. The frequency of the model labels in the experiment is not a metaphysical prior.')
table([137,W0-137],[['Model difference','What conclusion does it allow?'],['L = 0','If the choice distributions are equal, the best single-observation success in this experiment is 50%. Independent repetitions under the same law preserve the equality.'],['L &gt; 0','At least one condition separates the two models. Sample size, effect and measurement error still matter.'],['Free rival','If the rival can copy the same p for each condition, the separation closes. The scope and adjustable parameters of the models must be written down first.']],9.4,5)
proof('Measuring how much information a warning yields and predicting the decision to pay for that information are different tasks. Error probabilities suffice for the first. The second also requires specifying how a person or a program responds to this gain.')
note('A testable counterpart of Kıymaz’s objection','If a person and a program value the same information gain with the same pricing rule, L = 0. This equality holds for the two models we built. It does not show that all possible sources are equivalent in every respect.',1)
done()
start(4,'03    /    PARTIAL MEMORY','Why is equal success not enough?')
proof('X and Y are two independent, equiprobable bits. Each of two cells flips independently with probability 10%. After recording, the bit to be asked is chosen with equal probability. The reader gives the most probable answer for the received word and the question. Ties may be broken by a fair lottery. The auditor knows the code and the error model. It sees neither the cells nor the answer given.')
proof('Following the literature on error detection and coding [1, 2], we choose two codes. B writes X twice. C writes twice the logical AND, which is 1 only when both bits are 1. The warning F is 1 when the copies disagree. Let W = 1 denote a wrong answer. In both arrangements the probability of a correct answer is 70%, of a warning 18%, and of a warning together with an error 9%.')
table([104,111,111,W0-326],[['Code and question','Initial error risk','With warning','Without warning'],['B, X','10%','50%','1/82  ≈  1.22%'],['B, Y','50%','50%','1/2  =  50%'],['C, X or Y','30%','50%','21/82  ≈  25.61%']],9.65,5)
proof('The squared loss of an error estimate q is (W − q)². If q and q′ are the estimates before and after the warning, computed from the true conditional probabilities, the expected reduction in loss is G = E[(q′ − q)²]. The cross term vanishes because W − q′ has mean zero given the later observations [3, 4, 20, 21, 24].')
proof('For example, if X was asked in B and there is no warning, both copies are correct or both are wrong. The conditional probability of the second case is 0.01 / (0.81 + 0.01) = 1/82. The copies give no information about Y.')
head('What did we see across all 256 codes?')
proof('Each of the four inputs can be written to one of four words. For all 4⁴ codes the warning is that the received word cannot be produced by the error-free code. Of the 24 codes with the same 70% success and 18% warning rate, 8 give the same risks as B up to swapping X and Y. The remaining 16 give the same risks as C. With the question hidden, G = 9/1025 in both groups. With the question known we find 18/1025 and 9/1025 respectively.')
note('Limit of the first example','When the initial risks per question are also matched within these 24 codes, the twofold separation disappears. A simple rule sensitive only to the inequality of these risks can also choose B. The second arrangement on page 6 controls for this explanation.')
small('The binary loss is written for a single component. G is not a percentage increase in correct answers. Rewarding an error alarm on its own can also reward an empty archive that always writes 00 and gives a 19% warning rate [11].')
done()
start(5,'04    /    THE COST OF A DECISION','At which point does the value of the warning reverse?')
proof('Decision theory ties the value of a signal to the decision it changes [18, 19, 22, 25–28, 72]. Let the past answer stay fixed. In a separate evaluation task, missing the error costs one unit and setting the record aside for inspection costs τ units. The lowest expected loss is m(q) = min(q, τ). The added value of the warning is the expected reduction of this loss.')
math('V(τ) = E[min(q, τ) − min(q′, τ)]       •       G = 2 ∫₀¹ V(τ) dτ')
proof('The integral identity follows because the double integral gives 2q − q² for a single q and because the mean prior and posterior risks are equal. When the question identity is already known, the curves below are obtained for a fully matched warning.')
import sina as sim
from fractions import Fraction as Q
zb,zc=map(sim.joint,(sim.B,sim.C))
def gplot():
 global y
 x0=L+48;x1=R-13;bot=y+157;ht=134
 def cx(u):return x0+(x1-x0)*float(u)*2
 def cy(u):return bot-ht*float(u)/.04
 for i in range(5):
  yy=cy(i*.01);rule(x0,yy,x1,yy);label(x0-7,yy+3,('%.2f'%(i*.01)),'N',8.2,mute,'r')
 for i in range(6):label(cx(i/10),bot+15,str(i*10)+'%','N',8.7,mute,'c')
 pts=list(map(Q,['0','1/82','1/10','1/5','21/82','51/182','3/10','2/5','1/2']))
 u=Q(51,182);c.setDash(2,2);rule(cx(u),cy(.04),cx(u),bot,mute,1);c.setDash()
 for z,color in [(zb,teal),(zc,rust)]:
  def val(t):return sim.values(z,t)[1]
  for a,b in zip(pts,pts[1:]):rule(cx(a),cy(val(a)),cx(b),cy(val(b)),color,2)
  for k in pts[1:-1]:c.setFillColor(HexColor(color));c.circle(cx(k),H-cy(val(k)),2.35,fill=1,stroke=0)
 label(x0,y+9,'Added value of the warning','NB',9,ink)
 label(x1,y+9,'B   /   X twice','NB',9.1,teal,'r');label(x1-101,y+9,'C   /   AND twice','NB',9.1,rust,'r')
 label(cx(u)-6,cy(.0365),'28.02%','NB',8.8,mute,'r')
 label((x0+x1)/2,bot+32,'Ratio of the inspection cost to the cost of missing the error','NB',8.5,mute,'c')
 y=bot+43
gplot()
small('<b>Figure 1.</b> At a threshold of 20% the added value is 0.027 for B and zero for C. At 40% we find 0.009 for B and 0.018 for C. Because the largest risk is 50%, both curves stay at zero beyond this threshold.')
proof('Between 21/82 and 0.30 we obtain 0.045 − 0.09τ for B and 0.82τ − 0.21 for C. Equality gives τ = 51/182. Between 1/82 and this crossing B leads. From the crossing up to 1/2 C leads. Let an inspection take place if the reported risk r exceeds the threshold. If we add 0.1 × (W − r)² to the loss of this decision, honest probability reporting becomes the unique best choice and the rankings in both examples are preserved.')
note('Why do total information and added value differ?','The joint value of the question and the warning is measured from an initial risk of 30%. In B, deleting the question label and adding an independent label reproduces the observation of C together with W [23]. So the total value of B cannot be lower. At the 40% threshold the totals are 0.059 and 0.018. What reverses is the added value of the warning once the question is known.')
done()
start(6,'05    /    AN EQUAL-RISK TEST','A difference that pairwise comparisons cannot see')
lead('Let the initial error risk be 30% for every question in both archives. Let the warning arrive with frequency 18% in both, and let the mean error risk be 40% when it does. Does a measurable difference still remain?')
proof('Add an external status indicator for D and E. This second model requires a physical arrangement different from the disagreement warning of the two earlier cells. F is produced first. X and Y are stored in their own cells. Given F, the cells are flipped independently with the probabilities in the table. The reader returns the cell asked for. Only the auditor sees the warning, afterwards.')
table([101,95,99,115,W0-410],[['Arrangement','Question','Initial risk','F = 1','F = 0'],['D','X','30%','50%','25.61%'],['D','Y','30%','30%','30%'],['E','X','30%','40%','27.80%'],['E','Y','30%','40%','27.80%']],9.6,5.4)
proof('Without a warning the risks are exactly 21/82, 3/10 and, in the two rows of E, 57/205. For example, for X in D: 0.18 × 0.50 + 0.82 × (21/82) = 0.30. In both arrangements the joint frequency of warning and error is 0.072. Let the question S take the value +1 for X and −1 for Y.')
head('Three equalities and one difference')
proof('In D and E each of the pairs (S, W), (S, F) and (W, F) has the same distribution. The question alone gives no information about the error. The warning alone gives the same information in both archives. In D the auditor can tell, when a warning arrives, for which question the risk has risen. In E knowing the question brings no extra benefit.')
proof('Consider the expected counts for 10,000 trials. In each arrangement there are 1,800 warnings and 720 wrong answers accompanying them. In D, 450 of these are on question X and 270 on question Y. In E, 360 errors fall on each question. When we remove the question label we see only the 720.')
note('A result that survives a change of measure','Deleting the label S in D and adding another fair, independent label reproduces the observation of E exactly. The initial risks are also equal. Hence an auditor whose loss depends only on W and its decision can always decide at least as well in D as in E. Ties are possible at some thresholds.')
small('The literature on jointly acquired information [70, 71] provides the general frame of this structure. In the numerical example I(W, S | F) is about 0.006876 bit in D and zero in E. The squared gain below is a separate measure.')
done()
start(7,'06    /    THE SEPARATING EQUATION','What do the question and the warning say together?')
proof('Let S be +1 or −1 with equal probability. Let F be a binary warning, W a binary error, d = P(F = 1) and q = P(W = 1), with 0 &lt; d &lt; 1. Let S and F be independent. Consider first the general case. Let qₛ be the initial risk given S = s, aₛ the risk at a warning for the same question, and δₛ = aₛ − qₛ.')
math('K = E[S(F − d)(W − q)] = d (δ₊ − δ₋) / 2')
proof('When F = 1 arrives for a question, the risk changes by δₛ. When F = 0 arrives, the change must be −dδₛ/(1 − d) for the risk to keep its mean. The weighted sum of the squares of the two changes is dδₛ²/(1 − d). With the question hidden, we do the same calculation with the mean change. Subtracting the two gains leaves the variance.')
panel(L,y,W0,63,green);label(L+12,y+17,'Change in the gain of the warning once the question is known','NB',10.3,teal)
label(W/2,y+43,'ΔG = G(F | S) − G(F) = d Var(δₛ)/(1 − d) = K² / [d(1 − d)]','M',12,ink,'c');y+=74
proof('Hence ΔG = 0 if and only if the warning causes the same change for both questions. If the initial risks are also equal, this is equivalent to the question giving no further information about the error after the warning. The sign of K shows which question’s risk responds more to the warning. Squaring loses the direction.')
head('Direction and partial matching')
proof('When a true warning arrives, let the risks for X and Y be 0.40 + 0.10θ and 0.40 − 0.10θ, with θ between −1 and +1. We set the risks without a warning so that the initial risk stays at 30%. θ = 1 for D and θ = 0 for E. Let a true warning be given with probability t and an independent warning of the same frequency otherwise. The auditor knows t but does not see the individual matching.')
math('K(θ,t) = 0.018 θ t                 ΔG(θ,t) = (9/4100) θ² t²')
proof('An independent warning contributes zero to K. So half matching halves K and reduces ΔG to a quarter. Under full matching ΔG = 0.00219512 for D and zero for E. In D the total squared gain of the warning is 9/4100 with the question hidden and 9/2050 with the question known.')
note('Domain of validity','This is an exact identity for single-component squared loss and the binary experiment described. If the question distribution is unbalanced or the warning frequency depends on the question, the formula cannot be used in the same form. The same coefficient is not claimed for logarithmic loss either.',1)
done()
start(8,'07    /    SEPARATION FROM A SINGLE RECORD','Which missing information makes the separation vanish?')
lead('We have three signals for recognising an archive: which question was asked, whether the warning lit, and whether the answer was wrong. With any two of them we cannot separate D from E.')
proof('Unlike the auditor of the behavioural experiment, a researcher here can verify the outcome afterwards and match S, F and W for the same trial. In the equal-prior-risk model let P be the distribution of the triple (S, F, W) under the chosen θ and t, and P₀ the θ = 0 distribution for the same t. F now denotes the warning shown.')
math('Z = S(2F − 1)(2W − 1)       •       P(s,f,w) − P₀(s,f,w) = Z(s,f,w) K / 2')
proof('For the proof take question X together with a warning and an error. The probability difference in this cell is 0.5 × 0.18 × 0.10θt = 0.009θt, that is K/2. Since every pairwise distribution is fixed, changing a single label reverses the sign of the difference. All eight cells are thereby determined. This structure connects with the literature on three-way interaction [70, 71, 73, 74].')
head('The limit attainable from a single observation')
proof('The total variation distance TV is half the sum of the eight absolute differences. To separate two equiprobable archives, choose the one giving the larger probability; summing the cell-wise maxima gives the following result.')
math('TV(P,P₀) = 2|K|       •       Pₘₐₓ = 1/2 + |K| = 1/2 + √[d(1 − d) ΔG]')
table([196,91,85,W0-372],[['Observed record','TV','Best success','Condition'],['Any two variables','0','50%','D and E'],['All three together','0.036','51.8%','D and E'],['All three together, t = 0.50','0.018','50.9%','D and E'],['All three, two opposite directions','0.072','53.6%','θ = +1 and −1']],9.15,4.4)
small('Sources are equiprobable in each row; t = 1 unless stated. For the two opposite directions ΔG is equal; the signed K difference separates them. The square-root identity above holds for the family whose reference is θ = 0.')
small('<b>Second check.</b> We counted all 256 binary decision rules on the eight cells. In the combined probability table of the two archives, 20,000 units in total, the best correct classification is 10,360 units.')
note('What was measured?','51.8% is the success of telling two recording arrangements apart. It must not be confused with the 70% accuracy of the answers or with any probability concerning the existence of a creator.',1)
done()
start(9,'08    /    TESTING PARTIAL MEMORY','What remains if the direction is forgotten?')
lead('Let the warning be more informative sometimes for X and sometimes for Y. Let no one see this direction. Keeping the direction across two records can leave information that a single record cannot give.')
head('A new direction in every trial')
proof('Choose the two directions θ = +1 and θ = −1. When the two directions are mixed with equal weight in a single record, the signed differences on page 8 cancel. If the direction is chosen independently in every trial, the joint law equals the independent-record law of E at every sample size. With these observations the best separation stays at 50%.')
head('A direction shared by two trials')
proof('Now keep the same direction over two trials. Given the direction, let the trials be independent, and let k = 0.018t. In each direction the conditional mean of Z is +4k and −4k respectively. So under a shared direction E[Z₁Z₂] = 16k², whereas it is zero when a new direction is chosen each time.')
math('Pₛₕₐᵣₑ(a,b) − P₀(a)P₀(b) = (k²/4) Z(a) Z(b)')
proof('Here a and b are two separate triple records. Expanding the two products and adding them with equal weight removes the linear terms. Half the sum of the absolute differences over the 64 cells is 8k², and the best two-record success is 1/2 + 4k². For t = 1 this is 50.1296%. The trace accumulated through a shared direction is extremely small.')
head('A control calculation when the direction is known in advance')
proof('In independent trials, test θ = +1 against θ = 0. Fix the direction of the one-sided test in advance. The probabilities of Z = +1 per trial are 0.50 and 0.50 + 0.036t. For the fixed designs below we summed the binomial upper tails in integer arithmetic.')
table([56,86,142,107,W0-391],[['t','Trials','Min. +1 count to reject','False positive','Power'],['1','1,196','627','4.964%','80.071%'],['0.50','4,783','2,449','4.963%','80.009%']],9.15,4.8)
small('These are sufficient samples for the stated sign counter. No claim of a smallest sample is made. The numbers do not carry over to the hidden shared-direction experiment or to research on human behaviour. If the direction is chosen afterwards by looking at the same data, the error guarantee of the one-sided test is lost.')
done()
start(10,'09    /    A PROPOSED BEHAVIOURAL EXPERIMENT','Do people pay for this separation?')
proof('There are studies showing that people pay for information that does not change the outcome [5–9, 30, 37]. Early resolution, trust, curiosity and avoidance of bad news can affect the same behaviour [31–36, 39]. Information seeking in animal experiments [29, 38] does not directly determine human reasons either. We have not yet run the experiment proposed here.')
head('Which decision is made when?')
proof('<b>1.</b> Assign an independent participant an archive record whose answer and basic reward are already settled. Keep the answer and the true state hidden. Teach the probabilities with examples. Randomise the archive, the matching rate and whether the question will be revealed afterwards. The participant knows these three conditions but not yet the question identity.')
proof('<b>2.</b> The participant states a maximum price for the warning alone. If an independently drawn price does not exceed this amount, the warning is bought at that price. In the open arm the question identity is revealed independently of the purchase decision. The warning must not change a later reward or decision. Use a single binding choice.')
proof('<b>3.</b> In the main group assign the archive externally; give a separate group a right of choice. Restrict the primary comparison to the assignment group. Balance waiting time and the emotional tone of messages. In a separate group measure comprehension, risk estimates and baseline trust. Teach the difference between a warning and knowing for certain that the answer is wrong.')
head('The comparison to be preregistered')
proof('Let A(θ,t) be the difference in mean willingness to pay between the arm in which the question will be revealed and the arm in which it stays hidden. At each matching level subtract the value for θ = 0. Then subtract the same difference at the level t = 0, where the warning is independent.')
math('T(θ,t) = A(θ,t) − A(0,t) − A(θ,0) + A(0,0)')
proof('If the squared gain is valued linearly with a common positive coefficient β and the remaining effects cancel in this comparison, T = β × (9/4100) θ²t² is expected. We estimate β under full matching and keep the t = 0.50 arm for the test. The same value is expected when the more useful question is reversed.')
proof('The prediction concerns only preference data. For example, a program that computes the same ΔG and states the same price also reproduces the outcome of this comparison. On the other hand, a rule using only the initial risks or the number of warnings gives T = 0 when the other effects are balanced.')
note('Limit of the behavioural prediction','The payment model gives the one-quarter ratio only under these additional assumptions. The price ceiling, the smallest meaningful effect, multiple comparisons and the precision target must be fixed before data collection. Failing to detect a difference does not provide evidence of equivalence.')
done()
start(11,'10    /    PHYSICAL LIMITS','When does a cosmological record count as evidence?')
lead('Does the fact that two observers read the same trace mean that they verified the past along two independent routes? Both may be reading information that came from the same faulty source.')
proof('The recording of the same physical property in different parts of the environment is a subject of quantum Darwinism [14, 17, 60, 61, 69]. Photonic simulator and diamond experiments study the spreading of information in particular set-ups [59, 62]. The two classical cells here do not represent those experiments.')
proof('A correction about the independence condition matters. The objection [57] to the work of Le and Olaya-Castro [56] shows that pairwise checks may not suffice to determine multipartite structure. The authors accept that the condition they wrote is necessary but not sufficient and defend their qualitative definition and evidence [58]. Our pairwise tables are a classical analogue of this debate.')
head('What does a common error change?')
proof('Let the corruption probability of each cell remain 10%. Let b be the probability that both are corrupted together. In the first model the probability that the copies disagree is d = 2(0.10 − b). A preprint treating common errors in the device and separate errors in the environment also points to the physical importance of this distinction [68].')
table([138,99,125,W0-362],[['Joint corruption','Warning','G(F | S) in B','G(F | S) in C'],['1%, independent','18%','0.017561','0.008780'],['5%','10%','0.008889','0.004444'],['10%, fully common','0%','0','0']],9.35,4.8)
proof('In the last row the warning is constant. The error risk persists; the indicator teaches nothing. In this extreme case the direct definition is used. The denominator of the fraction on page 7 is zero.')
head('Towards a test across cycles')
proof('Cosmological decoherence [15, 63, 64], fluctuations carried from one cycle to the next [65] and physical memory [66, 67] answer different questions. A model that also explains observational selection [49] must state which quantity stands in for S, F and especially W. If we cannot label the error of the past independently, we must make do with two observable variables. D and E are equivalent exactly in this situation.')
small('The next physical step would be to define an independent verification channel whose common systematic errors are bounded in advance. This paper contains no trace shown to come from a previous cycle.')
done()
start(12,'11    /    SUPPORTING PROPOSITIONS     •     P1','Where should we look for the source of partial memory?')
lead('An archive preserves an old distinction. Did the distinction stay in the archive, did it come from the environment, or were the two records arranged from the start according to the same information?')
note('P1   •   A fixed rule does not require that a particular record be kept.','The same transition may draw an independent value each time. Conversely, in a system that preserves some components at every step, the environment can forget its earlier choice entirely.')
head('Two separate memory questions in one qubit')
proof('Return to the example of Paper 83 [77, §2]. Let the environment apply the Pauli operations X and Y with probabilities (1 + p)/2 and (1 − p)/2. Here X and Y denote two Pauli operations, independent of the question names on earlier pages. The mean transformation of the Bloch vector in the first step is as follows.')
math('(x, y, z)  →  (px, −py, −z)                  0 ≤ p ≤ 1')
proof('Since both operations reverse z, z returns after two steps. In the second step let the environment reuse its earlier choice with probability h and draw independently otherwise. For x the product of signs is 1 under reuse and p² on average under an independent draw. If we prepare +X and measure X only at the end,')
math('P(+X | two steps) = [1 + p² + h(1 − p²)] / 2.')
table([105,107,103,W0-315],[['p = 1/2','h','P(+X)','What was preserved?'],['New draw','0','5/8','z returns, x partly remains.'],['Partial reuse','1/2','13/16','The effect of the first choice on the second grows.'],['Full reuse','1','1','Two equal operations cancel.']],9.1,4)
proof('Knowing the first step does not determine h. If p is known and smaller than 1, the second measurement determines h in this model. For p = 1 all values of h give the same result. Moreover, a source that draws the pair of operations in advance from the same joint distribution reproduces the final measurements exactly.')
small('On defining process memory by interventions and on testing the quantum nature of memory separately see [78, 80]. Classical choices suffice here. Operating on a qubit does not show that the environment stores a qubit.')
done()
start(13,'12    /    SUPPORTING PROPOSITIONS     •     P2','Two separate histories that leave the same trace')
lead('Does the fact that two clocks always run late by the same amount show that one set the other? Both may have been set from the same faulty clock.')
head('Two set-ups that produce the same observations')
proof('Return to the archive on page 9. For each new pair let C be a fair sign and N an independent sign with E[N] = ρ, so that P(N = +1) = (1 + ρ)/2. Call H₁ and H₂ the hidden directions that determine which question is more sensitive to the warning. The first direction is H₁ = C. We take 0 ≤ ρ ≤ 1 and t = 1.')
table([113,100,W0-213],[['Set-up','Second direction','Physical assumption'],['Transfer','H₂ = N H₁','The sign of the first stage goes to the second. This copy is accessible.'],['Common cause','H₂ = N C','The source sends the second sign along a separate arm. The copy leaving the first stage does not enter this arm.']],9.3,5)
proof('Although H₁ and C have equal values, the routes they are attached to differ [79]. Each pair is produced independently. Within a pair each record depends only on its own direction, and the records are independent given the two directions. Let a record be a = (s,f,w), its sign Z(a) = s(2f − 1)(2w − 1), and k = 0.018. P₀ is the distribution of archive E on page 6.')
math('P(a | H = h) = P₀(a) + hk Z(a)/2           h ∈ {−1, +1}')
note('P2   •   Without an intervention the two explanations are exactly equivalent.','In both models E[H₁] = E[H₂] = 0 and E[H₁H₂] = ρ. Multiplying the conditional probabilities and averaging leaves only the constant term and the product of the two signs.')
math('P(a,b) = P₀(a)P₀(b) + (ρk²/4) Z(a)Z(b)')
proof('For ρ = 1 the success against independent pairs is 50.1296%. Between transfer and common cause, however, with equal initial weights, the success is 50%. Independent repetitions of the same pair experiment do not break the equality. Indeed, if every finite sign sequence can be drawn from the same joint law from the start, a longer sequence of observations does not by itself resolve the question.')
small('This counterexample does not claim that all source models are indistinguishable. A new operation carrying information about the route of the effect is needed.')
done()
start(14,'13    /    SUPPORTING PROPOSITIONS     •     P3','Flipping the route to the second record')
lead('After the first record has closed, toss a coin. On one outcome keep the outgoing copy; on the other flip it. Does the second record follow this change?')
proof('Let R = +1 mean keep and R = −1 flip. R is fair. C, N, the route choice and R are mutually independent. The experimenter records R for every pair; revealing it to the receiver is a separate decision. It acts only on the outgoing copy. The common-cause arm, the measurement and the question labels are unaffected. Under transfer H₂ = N R H₁, under common cause H₂ = N C. Which physical operation realises R in a device must be defined separately.')
math('B = E[Z₁Z₂]           M = E[R Z₁Z₂]           D₀ = 16k² = 0.005184')
proof('Here B is the mean of the product of the signs of the two records. Since E[Z | H] = 4kH given the direction, in the arm R = r we have E[Z₁Z₂ | r] = D₀ E[H₁H₂ | r]. B is the mean of the two arms, and M is half the difference between the keep and flip arms.')
table([157,95,95,81,W0-428],[['Source','Keep','Flip','B','M'],['Transfer','D₀ρ','−D₀ρ','0','D₀ρ'],['Common cause','D₀ρ','D₀ρ','D₀ρ','0'],['Independent directions','0','0','0','0']],9.3,4.3)
note('P3   •   Sensitivity tests along which route the trace came.','In each pair let transfer be used with probability α and common cause otherwise. Under the same ρ, B = D₀ρ(1 − α) and M = D₀ρα. If the sum is positive, ρ = (B + M)/D₀ and α = M/(B + M).')
proof('If ρ = 0, α cannot be found. If the two routes have different values of ρ, the ratio gives only their weight in the total trace. The ideal models also require B ≥ 0, M ≥ 0 and B + M ≤ D₀. A violation exceeding the measurement uncertainty contradicts at least one of the model’s assumptions.')
small('For ρ = 1 the success of separating the two pure models from one pair is 50% in the keep arm, 50.2592% in the flip arm and 50.1296% in the balanced design where R is recorded. Although the last value equals the number on page 9, the models compared are different. The operation here is a sign flip. It is not identical to the measure-and-reprepare operation in [78].')
done()
start(15,'14    /    CAUSAL CONTROL','Can a measurement error imitate transfer?')
lead('Yes. Even for two records coming from a common cause, a device that misreads the second question label can produce all 128 probabilities of transfer.')
head('Counterexample')
proof('Let the two signs come from a common source. In the arm R = −1 let the device swap the labels X and Y, so that the observer sees R S₂ instead of S₂. Since P₀ is the same for both questions, this change preserves P₀. Z₂, however, is multiplied by R. The second term of the joint probability on page 13 is then also multiplied by R.')
math('P(a,b | r, common cause and label error) = P(a,b | r, transfer)')
proof('This equality holds for every a, b and r. Enlarging the sample does not help. One must separately test that, inside a device, the operation is applied only to the output route.')
head('Which controls help?')
table([132,W0-132],[['Control','Check fixed in advance'],['Label swap','Record S₂ in an unalterable log separate from the device. Compare the readings of the two R arms with known X and Y inputs.'],['Side route','Physically separate the transfer copy. Apply the same R command. If the relation persists, the command may be reaching another channel.'],['Error label','Verify W₁ and W₂ by an independent measurement that does not know R. Separately check for selective loss of records between the R arms.']],9.15,4.3)
proof('If the true common-cause law is at most ε in total variation distance from the ideal, then |M| ≤ 2ε, because RZ₁Z₂ takes only the values ±1. This bound adds to the sampling error. ε must come from an independent calibration.')
note('Why does calibration come before sampling?','If two mechanisms give the same probabilities, a larger sample only measures more precisely the distribution produced by the wrong label. One must first establish where the intervention reaches, and then which pairs enter the evaluation.',1)
small('The next three sections examine, in turn, the sample calculation under complete recording, the information that can be preserved with incomplete records, and the equivalence that selective loss can create.')
done()
start(16,'15    /    SENSITIVITY OF THE TECHNICAL EXPERIMENT','How many pairs are needed if the effect halves?')
lead('The sample size found for full transfer does not guarantee that a weaker effect will be detected. When the effect halves, the sufficient number of pairs roughly quadruples.')
head('Which experiment are we counting?')
proof('For each pair the experimenter draws an independent, fair sign R and records the pair whatever its outcome. The pairs are produced independently from the same law. Each pair gives a single value X = RZ₁Z₂. This X is a ±1-valued measurement, unrelated to the question name. The sample mean estimates M.')
proof('Under the null hypothesis M = 0. Let the smallest target effect fixed in advance be δ = D₀|ρα| &gt; 0. Since ρ ≥ 0 in the model, we test only a positive deviation. In an extension where the sign is also unknown we use the absolute value of the mean. Write m = 1 and m = 2 respectively.')
math('a = √ln(20m)          b = √ln(5)          threshold = δa/(a + b)')
proof('Hoeffding’s inequality [82] bounds a one-sided deviation u from the mean by exp(−nu²/2). Calling the threshold h, the probability of a false alarm is at most m exp(−nh²/2) and the probability of missing the target effect at most exp[−n(δ − h)²/2]. For bounds of 5% and 20% respectively, a sufficient condition is')
math('n ≥ 2(a + b)² / δ²')
table([101,119,145,W0-365],[['|ρα|','Target effect δ','One-sided pairs','Two-sided pairs'],['1','0.005184','669,553','756,983'],['1/2','0.002592','2,678,210','3,027,930'],['1/4','0.001296','10,712,840','12,111,720'],['1/10','0.0005184','66,955,245','75,698,245']],9.35,4.3)
note('Scope of the numbers','These are sufficient numbers. A sharper probability calculation might allow a smaller design. This table gives neither the number of human participants nor the uncertainty of the difference of arm means in a lossy sample.',1)
small('In the calculation the one-sided threshold at full effect is about 0.00299140. The eight conditions tested with unrounded thresholds are in orneklem.csv.')
done()
start(17,'16    /    LOST RECORDS','Is it enough to know the loss rates?')
lead('If loss depends only on the sign arm, evaluating the two arms separately helps. If it also matters which outcomes are lost, even knowing the loss rate of each arm may be insufficient.')
head('If the weight of the arms changes')
proof('Let Y = Z₁Z₂. In the loss-free experiment μ₊ and μ₋ are the means of Y in the keep and flip arms. Under fair assignment M = (μ₊ − μ₋)/2 and B = (μ₊ + μ₋)/2. Let the decision to keep a record within each arm be independent of Y. Call p the share of the keep arm among the kept records.')
math('E[RY | kept] = pμ₊ − (1 − p)μ₋ = M + (2p − 1)B')
proof('Take pure common cause with ρ = 1. Keep 11/12 of the pairs in the keep arm and 9/12 in the flip arm without looking at the outcomes. In the long run 55% of the remaining pairs are in the keep arm. The expected value of the raw mean is 0.0005184 while the true M is zero. If both arms have observations, halving the difference of the arm means removes this weighting error.')
head('If the loss also depends on the outcome')
proof('In one arm let the loss share be ℓ and the mean of Y among the kept records y. The unknown mean of the lost records lies between −1 and +1. So the complete mean lies between (1 − ℓ)y − ℓ and (1 − ℓ)y + ℓ. Apply this to the two arms and subtract.')
math('C = [(1 − ℓ₊)y₊ − (1 − ℓ₋)y₋]/2          L = (ℓ₊ + ℓ₋)/2')
math('C − L ≤ M ≤ C + L')
proof('Here C is the centre of the interval and L its half-width. These bounds hold for known loss shares and distributions of the kept records. When inferring from a finite sample, the estimation error of these quantities must also be taken into account.')
note('How is it checked?','Record the identity and R assignment of every pair before the outcome. Report the loss and its causes separately in the two arms. If possible, recover a randomly chosen part of the lost pairs by an independent method that does not see R. If the interval contains zero, no conclusion of transfer can be drawn from these bounds alone.')
done()
start(18,'17    /    COUNTEREXAMPLE BY EXHAUSTIVE ENUMERATION','Equal loss in both arms, apparent transfer')
lead('Selectively exclude on average 1/32 of the record pairs in each arm. Without any transfer we can obtain all observation probabilities of a model in which half the pairs involve transfer.')
head('Constructing the two distributions')
proof('Given R = r, for a record pair (a,b) write P = P₀(a)P₀(b) and u = k²Z(a)Z(b)/8. Let Q be pure common cause (ρ = 1/2, α = 0) and T the target mixture (ρ = 1, α = 1/2). With the relations on pages 13–14,')
math('Qᵣ = P + u               Tᵣ = P + (1 + r)u')
proof('After the records are produced, keep each pair with the probability below, which depends on R and on the content of both records. Since the smallest value of P₀ is 0.036, |u|/P ≤ 1/32. Hence Tᵣ/Qᵣ = 1 + ru/(P + u) ≤ 32/31 and the keeping probability lies between zero and one.')
math('wᵣ(a,b) = (31/32) Tᵣ / Qᵣ          Qᵣ wᵣ = (31/32) Tᵣ')
proof('In each arm the total over 64 cells is 31/32. Dividing the kept probability mass of every cell by this number gives Tᵣ. Because the two arms keep the same weight, all 128 cells including R also match. As a control, if every pair is kept with probability 31/32 independently of its content, Q does not change.')
table([220,102,89,W0-411],[['Observed distribution','Loss per arm','B','M'],['Common cause, complete record','0','0.002592','0'],['Content-independent loss','1/32','0.002592','0'],['Selective loss','1/32','0.002592','0.002592'],['Target mixture, complete record','0','0.002592','0.002592']],9.2,3.1)
note('What can we not separate in this example?','The ΔV computed from the remaining records is also the same as the target, V₀/4 (pp. 19–20). The bounds for M in the complete data are −0.028739 and 0.033761. Zero lies in this interval. Separating the two distributions needs additional information about the loss process.',1)
proof('If in the target mixture we also delete each pair with probability 1/32 independently of its content, then in the two scenarios both the loss indicator by R and the joint distribution of the remaining cells are the same. This result assumes that a lost pair is entirely inaccessible.')
small('1/32 is specific to these two models and this selection method. It is neither a universal threshold nor a measured loss rate. kayip_128.csv gives the keeping probability and conditional mass of every cell.')
done()
start(19,'18    /    SUPPORTING PROPOSITIONS     •     P4','What does verifying the past gain today?')
lead('Suppose the second answer has already been given. When does learning whether the first answer really was wrong correct our judgement about the second answer?')
proof('Return to the loss-free model. The receiver sees S₂ and F₂ and estimates the probability of the second error W₂. We look for the reduction in squared loss when the first record a = (S₁,F₁,W₁) is presented. No pair of components of the first record gives information about the direction. For the complete record Bayes’ rule gives the following.')
math('m(a) = E[H₁ | a] = k Z(a) / [2P₀(a)]        J = E[m(a)²] = 213/22496')
proof('For an observer who does not know the direction, p(1) = d and p(0) = 1 − d are the warning probabilities, and q(1) = 2/5 and q(0) = 57/205 the error risks conditional on the warning. Summing the square of m over the eight cells gives J = k² ∑ 1/[p(f) q(f)(1 − q(f))] (f = 0, 1). J shows, in this squared measure, how much information the first record carries about the hidden direction.')
head('The effect of the first record on the second risk')
proof('Let γ = E[H₁H₂ | R]. Conditional independence within the pair gives E[H₂ | a,R] = γm(a). Summing over W₂ removes the sign term. So the probability of (S₂,F₂) = (s,f) is p(f)/2 even given H₂, a and R. This pair does not change the direction estimate.')
math('P(W₂ = 1 | a,s,f,R) − q(f) = γ m(a) k s(2f − 1) / p(f)')
proof('The reduction in squared loss is the mean square of this change in risk. The square of s is 1, and the sum over f gives 1/d + 1/(1 − d). The result does not specify an amount of benefit that must be realised in any single record.')
math('V(γ) = V₀ γ²         V₀ = J k²/[d(1 − d)] = 1917/92233600 ≈ 0.0000207842')
note('P4   •   Which information reveals the value of an old record?','For ρ = α = 1, if R is known, the flip changes the direction of the relation and preserves the value of information. If R is hidden, the two directions cancel. Under common cause, hiding R does not change the value. R alone does not announce the second error.')
proof('<b>Example.</b> Let X be asked in both records and let a warning arrive. If an error is verified in the first answer, m = 1/4. For ρ = 1 and pure transfer the second error risk is 42.5% when the sign is kept, 37.5% when it is flipped, and 40% if R is hidden. Under common cause it is 42.5% in all three cases.')
small('V₀ is about 0.947% of the value ΔG(1,1) on page 7. This ratio is not a measured willingness to pay.')
done()
start(20,'19    /    SUPPORTING PROPOSITIONS     •     P5','The strength of the trace and the value of auditing')
lead('Suppose we have identified a transfer route. Can the trace carried by this route also predict the value of reaching the old record?')
proof('If R is revealed, γ is ρ and ρ(1 − 2α) in the two arms respectively. The squared value is averaged over the two arms. If R is hidden, the joint probabilities are averaged first and γ = ρ(1 − α) remains. The first case contains the mean of the squares, the second the square of the mean.')
math('V(open) = V₀ ρ² [(1 − α)² + α²]         V(hidden) = V₀ ρ²(1 − α)²')
panel(L,y,W0,63,green);label(L+12,y+17,'P5   •   The value that knowledge of the flip adds to the old record','NB',10.3,teal)
label(W/2,y+43,'ΔV = V(open) − V(hidden) = V₀ (ρα)² = V₀ [M / (16k²)]²','M',12.2,ink,'c');y+=75
proof('For example, for ρ = 1 let the transfer share rise from zero to one. The trace between the two records before the intervention is constant. The value that knowing R adds to the old record, however, rises from zero to V₀.')
def memory_plot():
 global y
 x0=L+47; x1=R-13; bot=y+149; ht=121
 cx=lambda f:x0+(x1-x0)*f
 cy=lambda f:bot-ht*f
 label(x0,y+9,'Added value / V₀','NB',9.2,ink)
 label(x1,y+9,'Transfer share varying at fixed ρ = 1','N',9,mute,'r')
 for j in range(5):
  u=j/4;v=u*u
  rule(x0,cy(u),x1,cy(u))
  label(x0-7,cy(u)+3,('%.2f'%u),'N',8.3,mute,'r')
  label(cx(u),bot+14,('%.2f'%u),'N',8.3,mute,'c')
 for j in range(120):
  u=j/120;v=(j+1)/120
  rule(cx(u),cy(u*u),cx(v),cy(v*v),teal,1.9)
 for j in range(5):
  u=j/4;v=u*u
  c.setFillColor(HexColor(teal));c.circle(cx(u),H-cy(v),2.7,fill=1,stroke=0)
 c.setDash(3,2);rule(cx(.5),bot,cx(.5),cy(.25),rust,1);c.setDash()
 label(cx(.5)-6,cy(.25)-10,'half transfer, one-quarter value','NB',8.8,rust,'r')
 label((x0+x1)/2,bot+31,'Transfer share (α)','NB',8.8,mute,'c')
 y=bot+42
memory_plot()
small('<b>Figure 2.</b> The curve is drawn from the model. The points are the five conditions compared by exhaustive enumeration. For α = 1/2, V(hidden) = V₀/4 and V(open) = V₀/2. The difference is about 0.000005196. The share on the horizontal axis is not a probability assigned to the existence of a will.')
proof('M can be measured in a separate group of devices and used for ΔV in a second group. The square of a sample mean is biased upwards. The product of M estimates from two independent groups is unbiased for M² if both target the same mean.')
note('Limit of the identity','The label-swap and selective-loss examples produce both M and ΔV. Computing both from the same records does not provide a second, independent piece of evidence for the causal route.',1)
done()
start(21,'20    /    SUPPORTING PROPOSITIONS     •     P6','Why pay a price for this purpose?')
lead('If an observer can no longer change its decision, why would it want the old record? Perhaps it values learning where it may have been mistaken. Perhaps it is simply curious.')
head('View')
proof('Learning where an error may lie makes it possible to revise a belief together with its justification. This reason does not require keeping every old record. The expectation is narrower. Under the condition that the first record sheds light on the reliability of the second judgement, we expect it to be valued more than a similar-looking record that does not carry this link.')
head('An offer that separates the value of information from behaviour')
proof('<b>1.</b> First validate the device. Give the participant a single, binding purchase opportunity. The second answer and the basic reward do not change. α, ρ and the policy for revealing R are known. The value of R and the contents of the two records stay hidden during the offer.')
proof('<b>2.</b> Offer one group the verified first record, and the control group the same first question and warning together with an error label drawn independently given F₁ alone. Explain how the label was produced. This artificial record has the single-record distribution of the real record. It has no further link with the second error.')
proof('<b>3.</b> After the offer show S₂ and F₂ to everyone, and R in the revealing arm independently of the purchase. Match price and timing as on page 10. Give no other reward or feedback. In a separate sample test that the participant understands the probabilities and updates the risk correctly.')
proof('For each R policy subtract the control offer from the mean offer for the real record. Call T₂ the difference of these differences between the open and the hidden policy. If irrelevant effects cancel and the β fixed on page 10 stays the same,')
math('T₂ = β ΔV           T₂ / T(1,1) = J (ρα)²        [T(1,1) > 0]')
note('P6   •   A conditional prediction about behaviour','Even under full transfer the expected ratio is about 0.947%. For a small difference the measurement resolution must be tried first. If β is allowed to vary freely across conditions, the ratio test is lost. A clear deviation calls into question the common coefficient and the squared-value assumption together.')
small('ΔV is the gain of the receiver. A protocol that reveals R automatically provides the same gain. The price paid by the receiver does not by itself determine the purpose of whoever provides the information.')
done()
start(22,'21    /    TH-000     •     EXPLANATORY PRIORITY','Can memory also store the rule?')
lead('Consider an infinite past. Let each cycle leave to the next a state and a description of the method it is to apply. Is this enough to explain the source of the rule?')
head('A command and the set-up that executes it')
proof('The command “flip the sign” may be written in the memory of a device. Another device may read the same string as “keep the sign”. The physical effect of the string is fixed both by the state of the carrier and by the set-up that interprets it. It is possible to show that the earlier record selects the next operation.')
math('xₙ₊₁ = F(cₙ, xₙ)                 cₙ₊₁ = U(cₙ, xₙ)               n ∈ ℤ')
proof('Here x is the tracked part of the physical state and c the command carried along. F applies the command and U updates it. For example, let x and c be signs, F(c,x) = cx and U(c,x) = c. With the same F and U, c = +1 gives keeping at every step and c = −1 gives flipping. Both histories can be built without a beginning.')
proof('That we can change the output by changing the command shows the effect of c. This example grants that an effective rule can come from an earlier record. Why F and U work in this way, however, is given in the example. If they too have a record, the same question turns to the relation that processes that record.')
note('The condition of TH-000 used here','A rule that we count as valid in computing a transition does not, by that computation, gain an independent justification of its own validity. This condition does not require that a temporally earlier event exist [76, §§11–12].')
head('Counter-view')
proof('On the Humean view, laws are the generalisations of the best system that summarises all events, including the past, in a simple and strong way [84]. Then no rule that comes into force over and above the events is sought. This approach changes the direction of the demand for explanation. The record experiment does not by itself choose between the views that laws govern events or that they summarise them.')
head('When is infinite data not enough?')
proof('Let c = x = +1 throughout the whole past. There are 16 rules assigning ±1 to the four possible inputs (c,x). The past fixes the output of a single input. Two outcomes are possible for each of the other three. Thus 2 × 2 × 2 = 8 rules remain. Take two of them, F(c,x) = cx and G(c,x) = x. If we set c to −1 and leave x at +1, we find −1 for F and +1 for G. This intervention separates the two. It does not single out one rule among the eight, nor does it by itself explain why a rule is valid.')
done()
start(23,'22    /    TH-000     •     CONDITIONAL INFERENCE','What can a trace say about its origin?')
lead('Under which conditions does knowing how a trace was carried support one of two views about its origin? Here we apply the distinction of Paper 83 [77, §6] to a measurable example.')
proof('Let two higher-level views U and V accept the same two lower-level mechanisms. For an event E, let the higher-level view have no further effect once the mechanism is given. If the transfer weights are u and v, total probability gives')
math('P(E | U) − P(E | V) = (u − v) [P(E | transfer) − P(E | common cause)].')
proof('For example, let E be the event RZ₁Z₂ = +1. The difference between the lower-level models is D₀ρ/2. So the difference at the higher level is (u − v)D₀ρ/2. If we observe only the keep arm, the bracket on the right is zero. Even with an intervention it is again zero if the two views assign the same mechanism weights.')
note('Two separate justifications are needed','First, the physical mechanisms must be separated in observation. Second, why the higher-level views expect those mechanisms to different degrees must be defended without looking at the data. The partial-memory calculation does not supply this second justification. No numbers were chosen here for u and v.')
head('Premises leading from rule priority to will')
table([116,195,W0-311],[['Additional premise [76]','What does it assume?','Counter-view'],['Contingency','The concrete physical order could have been otherwise.','There is a deeper necessity.'],['Sufficient reason','The demand for explanation extends to the order as a whole [81].','The whole may be an unexplained brute fact.'],['Independence','The sum of internal relations does not by itself ground the whole.','Explaining the parts is enough.'],['Termination','A chain of purely contingent reasons gives no ultimate explanation [83].','Infinite grounding may be possible.'],['Will','A free choice better explains why this order is realised.','An impersonal determining principle may suffice.']],8.95,3.3)
small('The first four premises together offer a conditional argument for a non-contingent ground. The fifth row is a separate explanatory proposal. This inference does not fix a first moment of time or that the laws arose at an instant.')
done()
start(24,'23    /    VIEW AND COUNTER-VIEW','What have we gained in the face of Kıymaz’s objection?')
lead('There is a difference between a finding that supports a particular purpose and a finding that determines whose purpose it is. Two separate experiments show it.')
head('The strongest form of the view')
proof('Being able to test a wrong judgement later is a benefit separate from answering correctly more often from the start. D and E separate these two benefits. A conception of a creator who values observers being able to notice their own errors offers, other things being equal, a reason to expect this possibility to be preserved. Its philosophical basis is the epistemic value of a subject able to revise its reasons [16, 46].')
proof('For this premise to have a testable counterpart, its cost, its alternatives and the expected preference must be constrained from the outset. Choosing a new purpose whatever the result removes the proposal’s power to exclude an observation. The same rule applies to impersonal explanations.')
table([150,W0-150],[['Rival view','What do we expect in the equal-risk arrangements?'],['Success, warning or pairwise rates only','The pairwise rates in D and E are equal, so such a rule rates the two arrangements alike.'],['A subject who values error auditing','If the squared-value model holds, the difference varies with θ²t². The choice rule must be sensitive to this value.'],['An automatic rule computing the same value','A program with the same information, β and price response reproduces every choice prediction of the second row.']],9.45,5.15)
proof('<b>A bound that can be set in advance.</b> Let c be the additional cost of preserving the possibility of auditing. If the only additional benefit of this possibility is ΔV and the weight given to the benefit is β, then for 0 &lt; c &lt; βΔV the model that cares about auditing pays the price. The model that cares only about initial success does not. This comparison can separate purposes. It does not eliminate an impersonal principle that uses the same benefit and weight.')
head('The ground the counter-view protects')
proof('Kıymaz’s [51] impersonal superior designer can take into account both the three-way relation and the transfer operation. A program that computes ΔV reproduces the behaviour in P6 exactly. Donahue [55], comparing the alternatives, reaches a conclusion in favour of theism. That conclusion rests on his own assumptions. The probability tables here do not confirm that philosophical judgement.')
note('The decisive distinction','While TV = 0.036 in the archive experiment, L = 0 is possible in the choice experiment for two decision makers using the same value. The first number measures the difference in the record, the second the power to tell apart the source of the observed preference.')
done()
start(25,'24    /    CONCLUSION AND METHOD','Showing what a purpose excludes')
proof('In both archives the rate of correct answers can be 70% and the warning frequency 18%. Moreover, in D and E the pairwise distributions are also equal. Even so, an auditor who sees the question, the warning and the verified error together can separate these two arrangements from a single record with 51.8% success. We have thus identified which information this comparison requires.')
proof('In the controlled model, when the sign effect halves, ΔV falls to a quarter. However, an equal rate of selective loss in both arms can produce the same effect without transfer. In our example a loss of 1/32 matched all 128 cells of the target distribution. Without testing which pairs were lost we cannot interpret the transfer share.')
head('With respect to the thesis of creative will')
proof('That an observer can later notice its own error is a particular purpose that the view of creative will can defend. We can give reasons for valuing this purpose. To show that an order in nature was set up for that purpose, however, requires real carriers, verifiable errors and a prediction that differs from the rivals’.')
note('Conclusion for TH-000','Memory can carry the description of a rule. The question why the relation that makes that description effective is valid remains open. Finding the transfer of a trace does not by itself provide the independent justification that would link that route to a creative will. On its own, the test proves neither will nor its absence.')
proof('Suppose we have shown that information is carried from one cycle to the next. If the impersonal source discussed by Kıymaz [51] can preserve the same information by the same route, this trace does not separate the two views. The step that would strengthen the argument for creative will is to justify, before observation, under which condition the two views expect a different record.')
head('Search and reproduction')
proof('The targeted search dated 21 December 2026 includes 17 earlier records, 64 additional external sources and three works of the series. The full text of Kıymaz was examined. For some publications an abstract or index was used. The search does not show that the model is a first in the literature.')
small('The supplementary package contains 91 queries and 84 annotated sources. The command <b>python3 kontrol.py</b> checks the 256 codes, single and paired records, 25 transfer arrangements, 25 Pauli conditions and 18 computational tables.')
small('Artificial intelligence tools were also used in preparing this paper.')
done()
refs=list(csv.reader(open('kaynaklar.csv',encoding='utf-8-sig'),delimiter=';'))[1:]
_T={'75':('Tolga Hakani (2026) · Cyclic Cosmology Series, 92, v1.0','The First Physical Law, Choice and Purpose — What Does a Choice Reveal About Its Source?'),
 '76':('Tolga Hakani (2026) · Cyclic Cosmology Series, 82','If the Rule Is the Same in Every Cycle: Chance or Creation?'),
 '77':('Tolga Hakani (2026) · Cyclic Cosmology Series, 83','The Source of Partial Memory')}
_U={'76':'Using a transition rule versus grounding its validity. Will needs an additional premise. The DOI in the series index was used.',
 '77':'Pauli operations, the environment storing a choice and the weights of two mechanisms. The DOI in the series index was used.',
 '78':'Tests the influence of the past by measurement and repreparation. Our sign-flip proposal is not the whole of this protocol.',
 '79':'Separating common cause from direct influence. Quantum set-ups offer further possibilities; the classical counterexample in the text does not generalise to them.',
 '80':'Distinguishing classical and quantum memory. Classical memory suffices for the hidden signs here.',
 '81':'The changing scope of the principle of sufficient reason. Applying it to the whole is an additional premise.',
 '82':'One-sided error bound for independent, bounded variables. The sufficient number of pairs is this paper’s calculation.',
 '83':'Separates grounding from temporal order. Excluding an infinite chain must be defended separately.',
 '84':'The Humean conception of law is an alternative to the premise that laws must govern events.'}
for _r in refs:
 _r[1]=_r[1].replace(' ve ',' and ').replace('Döngüsel Kozmoloji Serisi','Cyclic Cosmology Series').replace(' vd.',' et al.').replace('çevrimiçi','online').replace('yaz 2025 arşivi','Summer 2025 archive')
 if _r[0] in _T: _r[1],_r[2]=_T[_r[0]]
 if _r[0] in _U: _r[5]=_U[_r[0]]
for i,sec in enumerate(['Coding, behaviour and partial memory','Value of information and measurement','Demand for information and purpose inference','Philosophy and quantum records','Memory, information theory and cosmology','Rule, transfer and grounding']):
 start(26+i,'REFERENCES    /    '+str(15*i+1).zfill(2)+'–'+str(min(15*i+15,len(refs))),sec)
 small('Titles link to the source page. For arXiv records the year of first submission is used.' if i==0 else 'Click a title to reach the publication or its record.')
 for num,who,what,url,scope,use,section,area,q in refs[i*15:(i+1)*15]:
  starty=y;label(L,y+10,'['+num+']','NB',9,teal)
  y+=para(escape(who),L+30,y,W0-30,9.2,12,ink,'NB')
  y+=para(escape(what),L+30,y+1,W0-30,9.55,12.6,teal)+3
  c.linkURL(url,(L,H-y,R,H-starty),relative=0,thickness=0)
  if num=='51':
   label(L+30,y+9,'Full text   /   especially pp. 4, 6, 9–10 and 12','NB',8.4,rust)
   c.linkURL('https://dergipark.org.tr/tr/download/article-file/1491122',(L+30,H-y-14,R,H-y),relative=0,thickness=0)
   y+=14
  if i==5:
   y+=para(escape(use),L+30,y+1,W0-30,9.35,12.7,mute)+8
  y+=3;rule(L+30,y,R,y,line,.38);y+=5.7
 if i==5:
  small('Section numbers of Papers 82 and 83 in the series refer to the Turkish second drafts examined in the private archive. Links follow the publication numbers in the series index.')
 done()
c.save()
