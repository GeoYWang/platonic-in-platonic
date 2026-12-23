import mpmath as mp
mp.mp.dps = 40
q = [mp.mpf(x) for x in ['-0.3007504775037728368279987794224038248643', '0.6724985119639573269600589688857487558768', '-0.07099755695641165330406141004094110614827', '0.6724985119639573269600589688857487558768']]
w,x,y,z = q
R = [[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],[2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],[2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]]
for r in R:
    print([mp.nstr(c, 25) for c in r], [mp.identify(c, ['sqrt(5)']) for c in r])
for c in q:
    print(mp.nstr(c,30), mp.identify(c**2, ['sqrt(5)']))
