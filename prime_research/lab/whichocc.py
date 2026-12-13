from occupancy import *
t=read("checks/tilt55.txt")
l=[]
for z in range(1,4):
 for p in parts(55-z,4):
    if len(p)==4:
       u=-sum(t.get(a,0)*w for a,w in choices(p))/1e8
       if u>0.001:l.append((pd_upper(p,z,55,3)*1e-17*u,p,u))
l.sort(reverse=True)
print(l[:50])
for i in [0,1,2,3]:
 print(i,[round(sum(x for x,p,u in l if p[i]==j),4) for j in range(4,25)])
