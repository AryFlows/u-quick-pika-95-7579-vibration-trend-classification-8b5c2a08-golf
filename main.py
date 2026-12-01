import json,math,os
from bisect import bisect_left as BL
def M(a):
 a=sorted(a);n=len(a);return a[n//2] if n%2 else (a[n//2-1]+a[n//2])/2
def P(a,q):
 a=sorted(a);return a[min(len(a)-1,int(q*len(a)))]
def C(t,v):
 x=[math.log(z) for z in v];n=len(x);s=sorted(x)
 bi=-1;br=0
 for i in range(n-3):
  g=s[i+1]-s[i]
  if g>br:br,bi=g,i
 h=-1e18
 if bi>=1 and br>.92 and M(s[bi+1:])>s[bi]+1.0986:
  h=(s[bi]+s[bi+1])/2
  up=[i for i in range(n) if x[i]>h];lo=[i for i in range(n) if x[i]<=h]
  if len(up)>=8 and lo and min(up)>0 and max(up)<n-1 and max(up)-min(up)<.45*n and any(i<min(up) for i in lo) and any(i>max(up) for i in lo):h=-1e18
  elif br<=1.6 and up and lo and (max(lo)<min(up) or min(lo)>max(up)):h=-1e18
 if h<-1e17:
  c=P(s,.95)-1.8971
  if .02<=sum(z<=c for z in s)/n<=.6 and c<M(s)-1.2:h=c
 T=[t[i] for i in range(n) if x[i]>h];X=[x[i] for i in range(n) if x[i]>h]
 A=0
 def rc(t,x,bc,loose=0):
  n=len(x)
  if n<3 or x[-1]<=bc+.38:return 0
  fi=n-1
  while fi>0 and x[fi-1]>bc+.38:fi-=1
  if fi>=2 and x[fi-1]>bc+.2 and x[fi-2]>bc+.38:
   fj=fi-1
   while fj>0 and x[fj-1]>bc+.38:fj-=1
   if sum(z>bc+.38 for z in x[fj:])<=5:fi=fj
  if not 2<=sum(z>bc+.38 for z in x[fi:])<=5:return 0
  tail=x[fi:]
  if M(tail)<=bc+.45:return 0
  if M(tail[len(tail)//2:])<M(tail[:len(tail)//2])-.2852:return 2
  if M(tail)<=P(x[:fi],.9)+.2231:return 3
  if loose:return 1
  fe=fi
  while fe<n and x[fe]<=bc+.45:fe+=1
  if fe>=n:return 0
  return 1 if t[-1]-(t[fe]+(T[BL(T,t[fe])-1] if BL(T,t[fe])>0 else t[fe]))/2<7 else 0
 if len(T)<15 or T[-1]-T[0]<14:return 'insufficient_data',None
 t,x=T,X;n=len(t)
 k=[i for i in range(n) if i<1 or i>n-2 or abs(x[i]-(x[i-1]+x[i]+x[i+1]-min(x[i-1],x[i],x[i+1])-max(x[i-1],x[i],x[i+1])))<=.9 or abs(x[i-1]-(x[i-1]+x[i]+x[i+1]-min(x[i-1],x[i],x[i+1])-max(x[i-1],x[i],x[i+1])))>.35 or abs(x[i+1]-(x[i-1]+x[i]+x[i+1]-min(x[i-1],x[i],x[i+1])-max(x[i-1],x[i],x[i+1])))>.35]
 if len(k)>=15:t=[t[i] for i in k];x=[x[i] for i in k];n=len(t)
 e=x[:max(8,BL(t,t[0]+.33*(t[-1]-t[0])))]
 bq=P(e,.75);bc=P(e,.6)
 per=5 if n>=40 else 3
 if n>750:per=n//150
 ct=[];cm=[];cw=[];fi=[0]
 for a in range(0,n,per):
  b=min(a+per,n);ct.append(M(t[a:b]));cm.append(M(x[a:b]));cw.append(b-a);fi.append(b)
 b=len(ct)
 # spike
 lv=bq+.3365;i=0
 while i<n:
  if x[i]<=lv:i+=1;continue
  a=i
  while i<n and x[i]>lv:i+=1
  b2=i
  if b2-a>=3 and t[b2-1]-t[a]>=1.5 and M(x[a:b2])>lv+.05:
   pk=M(sorted(x[a:b2])[-3:])
   sus=[j for j in range(a,b2) if x[j]>bq+.7*(pk-bq)]
   late=M(x[-3:])
   if len(sus)>=3 and t[sus[-1]]-t[sus[0]]>=1.5 and late<pk-.55*(pk-bq) and pk>=bq+.48 and b2<n-2 and P(x[b2:],.25)-P(x[:a],.25)<.5*(pk-bq) and a>=6 and t[a-1]-t[0]>=10 and n-a>=7 and t[-1]-t[a]>=14:
    j=a
    while j>0 and x[j-1]>bq+.15:j-=1
    return 'spike_recovery',(t[j-1]+t[j])/2 if j>0 else t[0]
 # change detector: quantile shift on chunks
 import bisect as _bs
 pre_s=[];suf_s=[]
 _a=[]
 for z in cm:_bs.insort(_a,z);pre_s.append(list(_a))
 _a=[]
 for z in reversed(cm):_bs.insort(_a,z);suf_s.append(list(_a))
 suf_s=suf_s[::-1]
 def PQ(a,q):return a[min(len(a)-1,int(q*len(a)))]
 def MQ(a):return (a[len(a)//2]+a[(len(a)-1)//2])/2
 best=(0,-1)
 for kk in range(1,b):
  if fi[kk]<6 or n-fi[kk]<7 or t[fi[kk]-1]-t[0]<10 or t[-1]-t[fi[kk]]<14:continue
  d75=PQ(suf_s[kk],.75)-PQ(pre_s[kk-1],.75);d25=PQ(suf_s[kk],.25)-PQ(pre_s[kk-1],.25);sh=.5*(d75+d25)
  if sh>=.1398 and min(d75,d25)>=.03 and MQ(suf_s[kk])-MQ(pre_s[kk-1])>=.08 and sh>best[0]:best=(sh,kk)
 if best[1]<0:
  st=rc(t,x,bc)
  return ('insufficient_data',None) if st==1 else ('no_change',None)
 k=best[1];coarse=(ct[k-1]+ct[k])/2
 # chunk fits: step SSE vs hockey SSE (weighted, prefix sums)
 W=[0.];S1=[0.];S2=[0.];SX=[0.];STX=[0.];SXX=[0.]
 for j in range(b):
  w=cw[j];tt=ct[j];mm=cm[j]
  W.append(W[-1]+w);S1.append(S1[-1]+w*tt);S2.append(S2[-1]+w*tt*tt);SX.append(SX[-1]+w*mm);STX.append(STX[-1]+w*tt*mm);SXX.append(SXX[-1]+w*mm*mm)
 def step_sse(kk):
  w1=W[kk];w2=W[b]-w1
  if w1<=0 or w2<=0:return 1e18
  return SXX[b]-SX[kk]**2/w1-(SX[b]-SX[kk])**2/w2
 def hockey_sse(kk):
  c=ct[kk];n2=W[b]-W[kk]
  if n2<=0:return 1e18
  su=(S1[b]-S1[kk])-c*n2;suu=(S2[b]-S2[kk])-2*c*(S1[b]-S1[kk])+c*c*n2;sux=(STX[b]-STX[kk])-c*(SX[b]-SX[kk])
  a11=W[b];a12=su;a22=suu
  d=a11*a22-a12*a12
  if abs(d)<1e-9:return 1e18
  b0=(SX[b]*a22-a12*sux)/d;b1=(a11*sux-SX[b]*a12)/d
  if b1*(t[-1]-c)<.1 or b1<=0:return 1e18
  return SXX[b]-(b0*SX[b]+b1*sux)
 cbs=(1e18,-1);cbh=(1e18,-1)
 for kk in range(1,b):
  if fi[kk]<6 or n-fi[kk]<7 or t[fi[kk]-1]-t[0]<10 or t[-1]-t[fi[kk]]<14:continue
  e1=step_sse(kk)
  if e1<cbs[0]:cbs=(e1,kk)
  e2=hockey_sse(kk)
  if e2<cbh[0]:cbh=(e2,kk)
 end_level=M(cm[-2:])
 pre_lv=M(cm[:k])
 rise=0
 if cbh[1]>0 and cbs[1]>0:
  rise=1 if cbh[0]<.95*cbs[0] else 0
  if not rise and cbh[0]<1.15*cbs[0]:
   kk=cbh[1];tot=end_level-M(cm[:kk]);i23=kk+(2*(b-kk))//3
   xs=ct[i23:];ys=cm[i23:];nn=len(xs);f3=0
   if nn>=3:
    st=sum(xs);stt=sum(z*z for z in xs);sy=sum(ys);sty=sum(a2*b2 for a2,b2 in zip(xs,ys));det=nn*stt-st*st
    if abs(det)>1e-9:f3=((nn*sty-st*sy)/det)*(ct[-1]-ct[i23])
   if f3>=.12*tot and f3>=.05:rise=1
 def raw_step():
  # two-mean split near coarse
  lo=BL(t,coarse-30);hi=BL(t,coarse+30)
  ps=[0.]
  for z in x:ps.append(ps[-1]+z)
  ps2=[0.]
  for z in x:ps2.append(ps2[-1]+z*z)
  bj=-1;be=1e18
  for j in range(max(1,lo),min(n,hi+1)):
   if j<6 or n-j<7 or t[j-1]-t[0]<10 or t[-1]-t[j]<14:continue
   e=ps2[n]-ps[j]**2/j-(ps[n]-ps[j])**2/(n-j)
   if e<be:be,bj=e,j
  return bj
 acc=0
 if rise:
  # quad kink (chunk Huber-lite: plain SSE quad) + raw refine
  P9=[[0.]*1 for _ in range(9)]
  for j in range(b):
   w=float(cw[j]);tt=ct[j];mm=cm[j];t2=tt*tt
   vals=(w,w*tt,w*t2,w*t2*tt,w*t2*t2,w*mm,w*tt*mm,w*t2*mm,w*mm*mm)
   for i2 in range(9):P9[i2].append(P9[i2][-1]+vals[i2])
  def qev(kk):
   c=ct[kk];n2=P9[0][b]-P9[0][kk]
   s1=P9[1][b]-P9[1][kk];s2=P9[2][b]-P9[2][kk];s3=P9[3][b]-P9[3][kk];s4=P9[4][b]-P9[4][kk]
   sx2=P9[5][b]-P9[5][kk];stx=P9[6][b]-P9[6][kk];st2x=P9[7][b]-P9[7][kk]
   Su=s1-c*n2;Suu=s2-2*c*s1+c*c*n2;Suuu=s3-3*c*s2+3*c*c*s1-c**3*n2;Suuuu=s4-4*c*s3+6*c*c*s2-4*c**3*s1+c**4*n2
   Sux=stx-c*sx2;Suux=st2x-2*c*stx+c*c*sx2
   a11,a12,a13=P9[0][b],Su,Suu;a22,a23,a33=Suu,Suuu,Suuuu
   d=a11*(a22*a33-a23*a23)-a12*(a12*a33-a23*a13)+a13*(a12*a23-a22*a13)
   if abs(d)<1e-9:return None
   b0=(P9[5][b]*(a22*a33-a23*a23)-a12*(Sux*a33-a23*Suux)+a13*(Sux*a23-a22*Suux))/d
   b1=(a11*(Sux*a33-a23*Suux)-P9[5][b]*(a12*a33-a23*a13)+a13*(a12*Suux-Sux*a13))/d
   b2=(a11*(a22*Suux-Sux*a23)-a12*(a12*Suux-Sux*a13)+P9[5][b]*(a12*a23-a22*a13))/d
   eu=t[-1]-c
   if b1*eu+b2*eu*eu<.1 or b1+b2*eu<=0:return None
   ac=1 if b2>0 and b1*eu<.35*(b1*eu+b2*eu*eu) else 0
   sc=0.
   for j in range(b):
    u=ct[j]-c;pred=b0+(b1*u+b2*u*u if u>0 else 0);r=abs(cm[j]-pred)
    sc+=cw[j]*(r*r if r<=.08 else .16*r-.0064)
   return sc,ac
  scored=[]
  for kk in range(1,b):
   if fi[kk]<6 or n-fi[kk]<7 or t[fi[kk]-1]-t[0]<10 or t[-1]-t[fi[kk]]<14:continue
   r=qev(kk)
   if r:scored.append((r[0],kk,r[1]))
  onset=coarse
  if scored:
   bs0=min(z[0] for z in scored);bz=[z for z in scored if z[0]<=bs0*1.02][-1]
   kk=bz[1];acc=bz[2];onset=ct[kk]
   # raw quad refine in neighbor chunks
   lo_j=fi[kk-1] if kk>0 else 1;hi_j=fi[kk+1] if kk+1<b else n-1
   t2s=[z*z for z in t]
   def ACC(a):
    return [0.]+list(__import__('itertools').accumulate(a))
   P2=[ACC(t),ACC(t2s),ACC([a2*b2 for a2,b2 in zip(t2s,t)]),ACC([z*z for z in t2s]),ACC(x),ACC([a2*b2 for a2,b2 in zip(t,x)]),ACC([a2*b2 for a2,b2 in zip(t2s,x)]),ACC([z*z for z in x])]
   sc2=[]
   for j in range(max(1,lo_j),min(n,hi_j+1)):
    if j<6 or n-j<7 or t[j-1]-t[0]<10 or t[-1]-t[j]<14:continue
    c=t[j];n2=n-j
    s1=P2[0][n]-P2[0][j];s2=P2[1][n]-P2[1][j];s3=P2[2][n]-P2[2][j];s4=P2[3][n]-P2[3][j]
    sx2=P2[4][n]-P2[4][j];stx=P2[5][n]-P2[5][j];st2x=P2[6][n]-P2[6][j]
    Su=s1-c*n2;Suu=s2-2*c*s1+c*c*n2;Suuu=s3-3*c*s2+3*c*c*s1-c**3*n2;Suuuu=s4-4*c*s3+6*c*c*s2-4*c**3*s1+c**4*n2
    Sux=stx-c*sx2;Suux=st2x-2*c*stx+c*c*sx2
    a11,a12,a13=float(n),Su,Suu;a22,a23,a33=Suu,Suuu,Suuuu
    d=a11*(a22*a33-a23*a23)-a12*(a12*a33-a23*a13)+a13*(a12*a23-a22*a13)
    if abs(d)<1e-9:continue
    b0=(P2[4][n]*(a22*a33-a23*a23)-a12*(Sux*a33-a23*Suux)+a13*(Sux*a23-a22*Suux))/d
    b1=(a11*(Sux*a33-a23*Suux)-P2[4][n]*(a12*a33-a23*a13)+a13*(a12*Suux-Sux*a13))/d
    b2=(a11*(a22*Suux-Sux*a23)-a12*(a12*Suux-Sux*a13)+P2[4][n]*(a12*a23-a22*a13))/d
    eu=t[-1]-c
    if b1*eu+b2*eu*eu<.1 or b1+b2*eu<=0:continue
    sc2.append((P2[7][n]-(b0*P2[4][n]+b1*Sux+b2*Suux),j))
   if sc2:
    bs0=min(z[0] for z in sc2);jj=[z for z in sc2 if z[0]<=bs0*1.02][-1][1]
    onset=(t[jj-1]+t[jj])/2
  j=raw_step()
  pre75=P(x[:j],.75) if j>0 else bq
  def exceed():
   pm=M(x[j:]) if j>0 else end_level
   thr=pre75+.05*(pm-pre75)
   st=max(1,n//3000)
   for i2 in range(0,n-2,st):
    if sorted(x[i2:i2+7])[3]>thr:
     jj=i2
     while jj>0 and sorted(x[jj-1:jj+6])[3]>thr:jj-=1
     return (t[jj-1]+t[jj])/2 if jj>0 else t[0]
   return None
  if not acc:
   exc=exceed()
   if exc is not None:
    ex=exc-2
    if ex<onset-12:
     ej=BL(t,exc)
     ej2=ej
     while ej2<n and t[ej2]<t[ej]+12:ej2+=1
     if ej2<n and M(x[ej2:ej2+7])>pre75+.1:onset=ex
    elif ex>onset:onset+=min(ex-onset,2)
  kind='sustained_rise';pl=end_level
 else:
  j=raw_step()
  if j<0:j=fi[k]
  pre75=P(x[:j],.75);pm=M(x[j:])
  thr=pre75+.05*(pm-pre75)
  jj=j;limit=t[j]-max(15.,.4*(t[-1]-t[j]))
  while jj>=4 and t[jj-1]>=limit and M(x[jj-4:jj])>thr:jj-=1
  onset=(t[jj-1]+t[jj])/2 if jj>0 else t[0]
  kind='step_stable';pl=pm
 ei=BL(t,max(onset-2,t[-1]-21))
 ets=[tt for tt,zz in zip(t[ei:],x[ei:]) if zz>bc+.55]
 if len(ets)<=5 and not (kind=='sustained_rise' and acc and len(ets)>=2 and ets[-1]-ets[0]>12):
  st=rc(t,x,bc,1)
  if st==1:return 'insufficient_data',None
  if st in (2,3):return 'no_change',None
 pi=BL(t,onset)
 conf=n-pi>=7 and t[-1]-t[pi]>=14 and pi>=6 and t[pi-1]-t[0]>=10
 seg=[z for tt,z in zip(t,x) if t[-1]-14<=tt<=t[-1]-7]
 tail_only=len(seg)>=3 and M(seg)<bc+.1398
 def is_ret():
  pre=[m for tt,m in zip(ct,cm) if tt<onset];pre_t=[tt for tt in ct if tt<onset]
  if len(pre)<4:return 0
  earlier=[m for tt,m in zip(ct,cm) if tt<onset-10]
  if len(earlier)<2:return 0
  eh=max(earlier)
  if sum(m>=eh-.1823 for m in earlier)<2:return 0
  di=-1
  for i2 in range(len(pre)-1):
   if pre[i2]<eh-.12 and pre[i2+1]<eh-.12:di=i2;break
  if di<2:return 0
  if pre_t[di-1]-pre_t[0]<7 or onset-pre_t[di]<7:return 0
  regime=sorted(pre[:di])
  if P(regime,.75)<eh-.1823:return 0
  hi_t=[pre_t[i2] for i2 in range(di) if pre[i2]>=eh-.1823]
  if len(hi_t)<2 or hi_t[-1]-hi_t[0]<7:return 0
  if M(pre[di:di+3])>eh-.2231:return 0
  post=sorted(m for tt,m in zip(ct,cm) if tt>=onset)
  if not post:return 0
  return abs(P(post,.25)-P(regime,.25))<=.2231 and abs(P(post,.75)-P(regime,.75))<=.2231
 if not conf:
  if is_ret():return 'no_change',None
  st=rc(t,x,bc,1)
  return ('no_change',None) if st in (2,3) else ('insufficient_data',None)
 if is_ret():return 'no_change',None
 if kind=='step_stable':
  pre_lv2=M(x[:j]) if j>0 else bc
  post_cm=sorted(m for tt,m in zip(ct,cm) if tt>=onset)
  pl2=M(post_cm[-3:]) if post_cm else pl
  if M(x[-3:])<pre_lv2+.45*(pl2-pre_lv2) and end_level<pl2-.15:return 'spike_recovery',onset
 return kind,onset
def process_case(d):
 try:
  t=d['timestamps'];v=d['values']
  lab,on=C(t,v)
  if lab in ('step_stable','sustained_rise','spike_recovery'):
   on=min(max(on,t[0]),t[-1]);on=round(on,4)
  else:on=None
  return {'label':lab,'onset_time':on}
 except Exception:
  return {'label':'insufficient_data','onset_time':None}
def main():
 I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(O,exist_ok=True)
 for f in sorted(os.listdir(I)):
  if not f.endswith('.in'):continue
  d=json.load(open(os.path.join(I,f)))
  o=process_case(d)
  with open(os.path.join(O,f[:-3]+'.out'),'w') as fh:fh.write(json.dumps(o)+'\n')
if __name__=='__main__':main()
