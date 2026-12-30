# Illustrative bus-manufacturing data of Fathollahi-Fard & Averbakh (2027), Tables 14-16
A=[1.0,1.2,1.2,.8,.8,1.1,.9,1.0]; B=[.6,.6,1.2,1.2,.8,.8,1.1,.9,1.3,1.0]; C=A
an=['A-roof','A-left','A-right','A-front','A-rear','A-floor','A-batt','A-cab'];bn=['B-roofF','B-roofR','B-left','B-right','B-front','B-rear','B-floor','B-batt','B-artic','B-cab'];cn=[x.replace('A-','C-').replace('batt','H2') for x in an]
g=A+B+C; nm=an+bn+cn; prod=[0]*8+[1]*10+[2]*8; b=[2.5,4,3,2]; r=[1,.75,.55]; al=[20,11,16,43]; pb=[9,14,10]
def elig(x):  # Winnipeg, Crookston, Wausaukee, Anniston
    if 'artic' in x: return [1,1,0,0]
    if 'cab' in x or 'batt' in x or 'H2' in x: return [1,1,0,1]
    return [1,1,1,1]
cost=[[6,14,28],[8,18,36],[7,15,30],[4,9,18]];en=[[180,450,900],[220,520,1000],[300,600,950],[100,250,500]];wk=[[3,2,1]]*4
def comp(gn): return ' '.join(repr(round(bm*gn*rt,6)) for bm in b for rt in r)
def write(fn):
    with open(fn,'w') as o:
        o.write(f'4 3 26 4 3\n'+' '.join(map(str,prod))+'\n'); o.write('\n'.join(comp(x) for x in g)+'\n'); o.write('\n'.join(' '.join(map(str,elig(x))) for x in nm)+'\n')
        for q in (cost,en,wk): o.write('\n'.join(' '.join(map(str,a)) for a in q)+'\n')
        o.write('94.6 2840 6\n'+' '.join(map(str,al))+'\n'+' '.join(map(str,pb))+'\n')
if __name__=='__main__':
    write('../inst/CASE.txt')
