# ---- the settings a designer can switch on, the same list people know from the big system fonts
UPC=' '.join(list(CAPS)+[n for c in CAPS for n in bcl.get(c,[]) if n in COMP or n in names]+['AE','OE','uni1E9E','Thorn']+[un(d) for d in DIG]+[un(d)+'.tf' for d in DIG])
cl_=[un(c) for c in '-–—)]}»›' if un(c) in DROP];op_=[un(c) for c in '([{«‹¡¿' if un(c) in DROP]
DA,DB=' '.join(cl_),' '.join(n+'.case' for n in cl_);OA,OB=' '.join(op_),' '.join(n+'.case' for n in op_)
D_=[un(d) for d in DIG];osf=[(n[:-4],n) for n in DF if n.endswith('.osf')];tfs=[(n,n+'.tf') for n in DF];j_=lambda q:' '.join(q)
lowof=lambda n:[cm[ord(l)] for u in REVC.get(n,[]) for l in[chr(u).lower()] if len(l)==1 and l!=chr(u) and ord(l) in cm]
REVC={}
for u,n in cm.items():REVC.setdefault(n,[]).append(u)
sm=[];cs=[]
for n,w in SCM.items():
    if n not in REVC and n not in CAPS:continue
    cs.append((n,w));sm+=[(l,w) for l in lowof(n) if (l,w) not in sm]
sm+=[('uni0237','J.sc')]+[('dotlessi','I.sc')] if 'dotlessi' not in [a for a,_ in sm] else []
sm=list({a:(a,b) for a,b in sm}.values());cs+=[('E.alt','E.alt.sc'),('I.alt','I.alt.sc')]
FR=''.join(f"sub @D' {'@D '*i}[slash fraction] @D by @NU; " for i in range(5))
SS=[('ss02','Straight 6 and 9',[('six','six.alt'),('nine','nine.alt')]),('ss03','Open 4',[('four','four.alt')])]+[(t,nm,list(ALS[v].items())) for t,nm,v in(('ss04','Straight E','E.alt'),('ss05','Two-story a','a.alt'),('ss06','I with serifs','I.alt'))]
ft=lambda t,q,pre='':f"feature {t} {{{pre}{sb(q)}}} {t};"
nmz=lambda x:f'featureNames {{ name "{x}"; }}; '
SETS='\n'.join([f"@D=[{j_(D_)}];@NU=[{j_(d+'.numr' for d in D_)}];@DN=[{j_(d+'.dnom' for d in D_)}];",
 ft('ordn',[]).replace('{}',"{sub @D a' by ordfeminine; sub @D o' by ordmasculine;}"),
 f"feature frac {{lookup F1 {{{FR}}} F1; lookup F2 {{sub @NU slash' @D by fraction;}} F2; lookup F3 {{sub [fraction @DN] @D' by @DN;}} F3;}} frac;",
 ft('numr',[(d,d+'.numr') for d in D_]),ft('dnom',[(d,d+'.dnom') for d in D_]),ft('sups',list(zip(D_,SUP))),ft('subs',list(zip(D_,SUB))),ft('sinf',list(zip(D_,SUB))),
 *[ft(t,q,nmz(x)) for t,x,q in SS],
 ft('ss07',DOL,nmz('Round dots' if FACE else 'DO dots')),
 ft('case',[(n,n+'.case') for n in DROP]+[(un(':'),cc)]),
 ft('onum',osf),ft('lnum',[(b_,a_) for a_,b_ in osf]),ft('zero',[('zero','zero.slash')]),ft('tnum',tfs),ft('pnum',[(b_,a_) for a_,b_ in tfs])])

SMALLC=ft('smcp',sm)+'\n'+ft('c2sc',cs)
