"""Eleven observed dose-rate shapes from the Fukushima plume passage of 15 March 2011 -> work/shapes.json"""
import json,os,re,subprocess
import numpy as np,pandas as pd,pdfplumber
os.makedirs('work',exist_ok=True); RAW='raw/fukushima/'
def zone():   # 20-50 km zone, hourly table with a clean text layer
    N=['Tamakawa (airport)','Iitate','Iwaki Chuodai','Tamura gym','Tamura Tokiwa','Kawauchi office','Kawauchi clinic','Kawauchi Wariyama','Katsurao']; R={}; day=None
    for l in subprocess.run(['pdftotext','-layout',RAW+'20-50km0312-0331.pdf','-'],capture_output=True,text=True).stdout.replace('\f','\n').split('\n'):
        m=re.match(r'\s*(3月\s*(\d+)日)?\s*(?:[(（].[)）])?\s*(\d{1,2}):(\d\d)\s+(.*)$',l)
        if not m: continue
        day=int(m[2]) if m[2] else day; v=m[5].split()
        if len(v)==9 and all(re.fullmatch(r'[*]?[\d.]+|[－―-]',x) for x in v): R[pd.Timestamp(2011,3,day,int(m[3]),int(m[4]))]=[np.nan if x in '－-―' else float(x.lstrip('*')) for x in v]
    return pd.DataFrame.from_dict(R,orient='index',columns=N)
def cities():  # seven cities: columns by horizontal position; the second Koriyama column is not used
    C=['Fukushima City','Koriyama',None,'Shirakawa','Aizuwakamatsu','Minamiaizu','Minamisoma','Iwaki']; X=np.array([158,195,235,274,311,348,385,421]); R={}; day=pd.Timestamp('2011-03-11'); last=None
    for p in pdfplumber.open(RAW+'7houbu36.pdf').pages:
        rows=[]
        for w in sorted(p.extract_words(),key=lambda w:w['top']):
            if rows and w['top']-rows[-1][0]['top']<4: rows[-1].append(w)
            else: rows.append([w])
        for r in rows:
            r.sort(key=lambda w:w['x0']); t=[w for w in r if re.fullmatch(r'\d{1,2}:\d\d',w['text'])]
            if not t: continue
            h,m=map(int,t[0]['text'].split(':')); now=day+pd.Timedelta(hours=h,minutes=m)
            if last is not None and now<last: day+=pd.Timedelta(days=1); now+=pd.Timedelta(days=1)
            last=now
            for w in r:
                if w['x0']>t[0]['x1'] and re.fullmatch(r'\d+(\.\d+)?',w['text']):
                    c=C[int(abs(X-(w['x0']+w['x1'])/2).argmin())]
                    if c: R.setdefault(now,{})[c]=float(w['text'])
    return pd.DataFrame.from_dict(R,orient='index').sort_index()
def shape(s):
    s=s.dropna(); b0=s['2011-03-13':'2011-03-14 21:00']
    if len(b0)<12 or b0.median()>.2: return None                       # no clean background before the main passage
    b=float(b0.median()); g=(s-b).resample('h').mean()['2011-03-14 22:00':'2011-03-16 23:00']; w=g[:'2011-03-16 06:00']
    if w.count()<16: return None
    P=w.max(); f=g.interpolate(limit=4,limit_area='inside'); v=f.values; i=f.index.get_loc(w.idxmax()); a=l=r=i
    while a>0 and v[a-1]>=.05*P: a-=1
    while l>0 and v[l-1]>=P/2: l-=1
    while r<len(v)-1 and v[r+1]>=P/2: r+=1
    q=v[a:a+24]; return None if np.isnan(q).any() else dict(background=round(b,3),peak=round(float(P),2),h_half=r-l+1,shape=[round(float(max(x,0)/P),3) for x in q])
S={c:shape(D[c]) for D in(zone(),cities()) for c in D}; S={c:z for c,z in S.items() if z}; json.dump(S,open('work/shapes.json','w'),indent=1); print(len(S),{c:z['h_half'] for c,z in S.items()})
