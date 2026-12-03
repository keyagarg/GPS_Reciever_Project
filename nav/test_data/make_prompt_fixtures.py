# How test_data/ was made (Python, uses the GPS-Tutorial library; not part of the MATLAB receiver).
# python3 make_prompt_fixtures.py <GPS-Tutorial>/pycode <GPS-Tutorial>/data/230914_data_24s.bin <outdir>
# then the real part of each prompt_prnXX.txt was saved as prompt_prnXX_I.txt.
# Headless copy of the tutorial E07 tracking loop: saves 1 ms prompt values and the
# tutorial's own subframe decode for each satellite, as test fixtures.
import sys, json, numpy as np
sys.path.insert(0, sys.argv[1])          # tutorial pycode dir
import gpslib_tutorial as gpslib
from scipy.fft import fft, ifft
DATA_FILE, OUT = sys.argv[2], sys.argv[3]
SAMPLE_RATE=2.048e6; N_CYC=32; CS=2048; NGPS=N_CYC*CS; CORR_AVG=8
SEC_TIME=np.linspace(1,NGPS,NGPS,endpoint=True)/SAMPLE_RATE
IT_SWEEP=16; MIN_FREQ=-5000.; MAX_FREQ=5000.; STEP=200; CORR_MIN=8
G1=10; G2=1; THR=0.3
raw=np.fromfile(DATA_FILE,dtype=np.uint16)
im,re=np.divmod(raw,256)
ALL=(re+1j*im).astype(np.complex64)/127.5-(1+1j)
del raw,im,re
def run(sat):
    fftC=fft(gpslib.GPSCacode(sat,CS))
    locked=False; prev=np.array([],dtype=np.complex64)
    def corr(data):
        df=0
        for i in range(CORR_AVG): df=df+fft(data[i*CS:(i+1)*CS])
        c=np.abs(ifft(df/CORR_AVG*np.conj(fftC)))
        mx=np.argmax(c); n=(c[mx]-c.mean())/c.std()
        return (int(mx) if n>CORR_MIN else -1)
    def demod(data,f,ph,N):
        fac=np.exp(-1j*(ph+2*np.pi*f*SEC_TIME[:N])); ph+=2*np.pi*f*SEC_TIME[N-1]
        return fac*data[:N], np.remainder(ph,2*np.pi)
    sweep=True; ph=0; f=MIN_FREQ; cp=0; out=[]; smp=0; msst=[]
    for b in range(len(ALL)//NGPS):
        data=ALL[b*NGPS:(b+1)*NGPS]; smp+=NGPS
        if sweep:
            k=0; d=-1; ph0=0
            while d<0 and k<IT_SWEEP:
                nd,_=demod(data,f,0,CORR_AVG*CS); d=corr(nd)
                if d<0:
                    f+=STEP
                    if f>MAX_FREQ: f-=MAX_FREQ-MIN_FREQ
                k+=1
            sweep=d<0; continue
        data,ph=demod(data,f,ph,NGPS)
        d=corr(data)
        if d>=0: cp=d
        y=gpslib.GPSCacodeRep(sat,CS,N_CYC,cp)*data
        nps=len(prev)
        if nps>0: y=np.append(prev,y)
        ns=NGPS+nps; n0=0; n1=nps+cp
        if n1==0: n1=CS
        g=[]
        while n1<=ns:
            g.append(np.mean(y[n0:n1])); n0=n1; n1+=CS
        prev=y[n0:ns]
        g=np.asarray(g,dtype=np.complex64)
        if locked: out.extend(g)
        # PLL
        p=np.arctan(g.imag/g.real); dp=0; rp=p.copy()
        for i in range(1,len(g)):
            dl=p[i]-p[i-1]; dp-=np.sign(dl) if abs(dl)>2.0 else 0; rp[i]+=dp*np.pi
        off=np.mean(rp[-4:]); dev=np.mean(rp)
        if abs(dev)<THR: locked=True
        f+= (G2 if locked else G1)*dev; ph+=off
    return np.asarray(out)
res={}
for sat in (24,19,12,15,13,17,22,25,23,10,32):
    p=run(sat)
    # tutorial reference decode: sign -> bits by 20 ms runs, as in logicalBits/evalGpsBits
    s=np.sign(p.real); s[s==0]=1
    edges=np.flatnonzero(np.diff(s))+1
    bits=[]
    for a,b in zip(edges[:-1],edges[1:]):
        m,r=divmod(b-a,20); m+= r>17
        bits+= [int(s[a])]*m
    gb=np.array(bits,dtype=np.int8)
    frames=[]
    pre=np.array([1,-1,-1,-1,1,-1,1,1])
    lb=(gb>0).astype(np.int8)
    for st in range(len(gb)-300):
        if abs(np.dot(gb[st:st+8],pre))==8:
            sf=gpslib.Subframe()
            if sf.Extract(lb[st:st+300])==0:
                d={'bitIndex':st,'ID':sf.ID,'tow':sf.tow}
                for k in ['weekNum','Tgd','IODC','Toc','af2','af1','af0','satHealth','satAcc'] if sf.ID==1 else \
                         ['Crs','deltaN','M0','Cuc','e','Cus','sqrtA','Toe','IODE2'] if sf.ID==2 else \
                         ['Cic','omegaBig','Cis','i0','Crc','omegaSmall','omegaDot','IDOT','IODE3'] if sf.ID==3 else []:
                    d[k]=getattr(sf,k)
                frames.append(d)
    print(sat,len(p),'ms', [(fr['ID'],fr['tow']) for fr in frames], flush=True)
    res[sat]=frames
    np.savetxt(f'{OUT}/prompt_prn{sat:02d}.txt', np.c_[p.real,p.imag], fmt='%.7e')
json.dump(res,open(f'{OUT}/tutorial_decode_24s.json','w'),indent=1)
