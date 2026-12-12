"""Chromatographic and spectral operators shared by targeted and reverse scans."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import math
from statistics import median


def bounds(xs,mz,ppm):
    delta=mz*ppm*1e-6
    return bisect_left(xs,mz-delta),bisect_right(xs,mz+delta)


def intensity_at(spectrum,mz,ppm):
    xs,ys=spectrum
    lo,hi=bounds(xs,mz,ppm)
    return sum(ys[lo:hi])


def pearson(a,b):
    if len(a)<3 or len(a)!=len(b):
        return None
    ca=sum(a)/len(a);cb=sum(b)/len(b)
    x=[v-ca for v in a];y=[v-cb for v in b]
    norm=math.sqrt(sum(v*v for v in x)*sum(v*v for v in y))
    return sum(v*w for v,w in zip(x,y))/norm if norm else None


def at_time(rt,values,t):
    i=bisect_left(rt,t)
    if i<len(rt) and rt[i]==t:
        return values[i]
    if i==0 or i==len(rt):
        return 0.0
    w=(t-rt[i-1])/(rt[i]-rt[i-1])
    return values[i-1]*(1-w)+values[i]*w


def detect_features(rt,y,widths_seconds=(3,6,12,24,48),min_height=0.0):
    """Find persistent Gaussian-scale maxima, delineate on raw trace, then integrate."""
    if len(y)<3 or not any(y):
        return []
    differences=[b-a for a,b in zip(rt,rt[1:]) if b>a]
    dt=median(differences) if differences else 1/60
    residual=[b-a for a,b in zip(y,y[1:])]
    center=median(residual)
    noise=1.4826*median(abs(x-center) for x in residual)/math.sqrt(2)
    floor=max(min_height,3*noise,max(y)*.0001)
    raw_peaks=[i for i,value in enumerate(y) if value>=floor and value>0
               and (i==0 or value>y[i-1]) and (i==len(y)-1 or value>=y[i+1])]
    if not raw_peaks:
        return []
    support=defaultdict(int)
    used=set()
    for width in widths_seconds:
        sigma=max(dt/3,(width/60)/2.355)
        window=round(sigma/dt,7)
        if window in used:
            continue
        used.add(window)
        smooth=[]
        for i,t in enumerate(rt):
            lo,hi=bisect_left(rt,t-3*sigma),bisect_right(rt,t+3*sigma)
            weights=[math.exp(-.5*((rt[j]-t)/sigma)**2) for j in range(lo,hi)]
            smooth.append(sum(y[j]*w for j,w in zip(range(lo,hi),weights))/sum(weights))
        for i, v in enumerate(smooth):
            if (i==0 or v>smooth[i-1]) and (i==len(y)-1 or v>=smooth[i+1]):
                lo,hi=bisect_left(raw_peaks,bisect_left(rt,rt[i]-sigma)),bisect_right(raw_peaks,bisect_right(rt,rt[i]+sigma)-1)
                if lo<hi:
                    seed=max(raw_peaks[lo:hi],key=lambda k:(y[k],-abs(k-i)))
                    support[seed]+=1
    candidates=[]
    for i in raw_peaks:
        local=range(bisect_left(rt,rt[i]-max(dt,.04)),bisect_right(rt,rt[i]+max(dt,.04)))
        base=min(y[j] for j in local)
        if support.get(i,0)>0 or (y[i]-base)>=max(floor,0.12*y[i]):
            candidates.append(i)
    apexes=[]
    for i in candidates:
        if apexes:
            last=apexes[-1]
            valley=min(y[last:i+1])
            if valley>0.70*min(y[last],y[i]) or i-last<2:
                if y[i]>y[last]:
                    apexes[-1]=i
                continue
        apexes.append(i)
    valleys=[min(range(a,b+1),key=y.__getitem__) for a,b in zip(apexes,apexes[1:])]
    features=[]
    for j,i in enumerate(apexes):
        left_limit=valleys[j-1] if j else 0
        right_limit=valleys[j] if j<len(valleys) else len(y)-1
        threshold=max(.015*y[i],noise)
        lo=hi=i
        while lo>left_limit and y[lo]>threshold:
            lo-=1
        while hi<right_limit and y[hi]>threshold:
            hi+=1
        if hi-lo<2:
            continue
        area=sum((rt[k+1]-rt[k])*(y[k+1]+y[k])/2 for k in range(lo,hi))
        if area>0:
            features.append(dict(rt_start=rt[lo],rt_apex=rt[i],rt_end=rt[hi],area=area,height=y[i],
                                 apex_index=i,left_index=lo,right_index=hi,scale_support=support[i]))
    return features


def clean_spectrum(spectrum,mode):
    mz,y=spectrum
    maximum=max(y,default=0.0)
    if maximum<=0:
        return []
    if mode!="EAD":
        return [(m,i) for m,i in zip(mz,y) if i>0 and i>=.005*maximum]
    output=[]
    for k,(m,i) in enumerate(zip(mz,y)):
        # Local centroid amplitudes provide a baseline proxy where enough neighbors exist.
        lo,hi=bisect_left(mz,m-10),bisect_right(mz,m+10)
        local=[v for v in (*y[max(lo,k-20):k],*y[k+1:min(hi,k+21)]) if v>0]
        noise=median(local) if len(local)>=6 else None
        if i>0 and (i>=.0005*maximum or (noise and i/noise>=3)):
            output.append((m,i))
    return output


def merge_spectra(spectra,ppm):
    """Intensity-weighted centroids and summed signal with bounded cluster span."""
    clusters=[]
    for m,i in sorted(point for spectrum in spectra for point in spectrum if point[1]>0):
        if clusters and m-clusters[-1][0]<=clusters[-1][0]*ppm*1e-6:
            clusters[-1][1]+=m*i;clusters[-1][2]+=i
        else:
            clusters.append([m,m*i,i])
    return [(w/i,i) for _,w,i in clusters]


def localize_chimeric(spectra,rt,xic,ppm,min_r=.75):
    """Correlation filter for chromatographic fragment traces. Retain unassessable spectra for inspection."""
    if len(spectra)<4 or len(set(rt))<4 or pearson(xic,xic) is None:
        return None,{"status":"insufficient_scans","scans":len(spectra)}
    merged=merge_spectra(spectra,ppm)
    arrays=[tuple(zip(*s)) if s else ((),()) for s in spectra]
    kept=[]
    for mz,_ in merged:
        trace=[intensity_at(p,mz,ppm) for p in arrays]
        r=pearson(xic,trace)
        if r is not None and r>=min_r and sum(value>0 for value in trace)>=3:
            kept.append((mz,r))
    masses=sorted(m for m,_ in kept)
    filtered=[[point for point in spectrum if bounds(masses,point[0],ppm)[0]!=bounds(masses,point[0],ppm)[1]] for spectrum in spectra]
    return filtered,{"status":"correlation_filtered","scans":len(spectra),"kept":len(kept),"considered":len(merged),"min_r":min_r}


def score_fragments(theory,peaks,ppm):
    """One observed peak per theoretical m/z cluster plus spectral entropy similarity."""
    groups=[]
    for f in sorted(theory,key=lambda f:float(f["exact_mz"])):
        m=float(f["exact_mz"])
        if groups and m-groups[-1][0]<=m*ppm*1e-6:
            groups[-1][1].append(f)
        else:
            groups.append((m,[f]))
    xs=[x for x,_ in peaks]
    used=set()
    hits=[]
    for m,frags in groups:
        lo,hi=bounds(xs,m,ppm)
        indices=[i for i in range(lo,hi) if i not in used]
        if indices:
            i=min(indices,key=lambda i:(abs(xs[i]-m),-peaks[i][1]))
            used.add(i)
            hits.append({"mz":xs[i],"intensity":peaks[i][1],"error_ppm":(xs[i]-m)/m*1e6,
                         "fragments":frags})
    def weight(node):
        if node.get("weight"):
            return node["weight"]
        return 2 if node.get("layer") in ("headgroup","regio","lcb") or node.get("kind") in ("head","rcoo","acylium") else 1
    n=len(groups)
    total=sum(max(weight(f) for f in fs) for _,fs in groups)
    weighted=sum(max(weight(f) for f in hit["fragments"]) for hit in hits)/total if total else 0
    # Normalize both distributions, then use Jensen–Shannon divergence on their union.
    obs=sum(i for _,i in peaks)
    if hits and obs:
        entropy=0.0
        # Entries present on one side only contribute their own probability times ln(2).
        paired={id(f):hit for hit in hits for f in hit["fragments"]}
        for _,fs in groups:
            a=max(weight(f) for f in fs)/total
            hit=paired.get(id(fs[0]))
            b=hit["intensity"]/obs if hit else 0.0
            c=(a+b)/2
            entropy+=a*math.log(a/c)+(b*math.log(b/c) if b else 0.0)
        entropy+=sum(i/obs for j,(_,i) in enumerate(peaks) if j not in used)*math.log(2)
        similarity=max(0.0,min(1.0,1-entropy/(2*math.log(2))))
    else:
        similarity=0.0
    return dict(hits=hits,theoretical_count=n,matched_count=len(hits),score_matched=len(hits)/n if n else 0.,
                score_weighted=weighted,score_entropy=similarity)
