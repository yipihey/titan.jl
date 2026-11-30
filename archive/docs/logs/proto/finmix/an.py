import sys,re,statistics as st
f=sys.argv[1]
L=[l for l in open(f,errors='replace') if l.startswith('MIXLOG')]
g=lambda l,k:float(re.search(k+r' (\S+)',l).group(1))
dt=[g(l,'dt') for l in L];de=[g(l,'dEmax') for l in L];lam=[g(l,'lambda') for l in L];cons=[g(l,'cons') for l in L];nc=[int(g(l,'nconv')) for l in L]
print('steps',len(L),'dt med %.4g min %.4g | dEmax med %.3g max %.3g | lambda min %.3g med %.3g frac<1 %.2f | cons max %.2e | nconv %d..%d'%(st.median(dt),min(dt),st.median(de),max(de),min(lam),st.median(lam),sum(x<0.999 for x in lam)/len(lam),max(cons),min(nc),max(nc)))
D=[l for l in open(f,errors='replace') if l.startswith('DTERR jstep')]
print(re.findall(r'rej (\d+) fail (\d+)',D[0]),re.findall(r'rej (\d+) fail (\d+)',D[-1]))
H=[l for l in open(f,errors='replace') if 'hot: t' in l]
print(H[0][:230]);print(H[-1][:230])
