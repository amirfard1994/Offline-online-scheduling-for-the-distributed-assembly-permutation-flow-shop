from case import *
# new order: one more unit of product A (40-ft battery-electric), after baseline release
ev=[f'0 4.0 0 1 6.0', '2 8.0 0 10.0', '1 12.0 8 9\n'+'\n'.join(comp(x)+' '+' '.join(map(str,elig(n))) for x,n in zip(A,an))]
open('../ev/CASE.ev','w').write(f'{len(ev)}\n'+'\n'.join(ev)+'\n')
