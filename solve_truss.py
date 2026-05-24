import sympy as sp
coords = {0:(0,0),1:(100,100),2:(100,0),3:(0,100)}
members = [(0,2),(0,1),(1,2),(1,3),(2,3)]
F = sp.symbols('F02 F01 F12 F13 F23')
R = sp.symbols('Rx0 Ry0 Rx3 Ry3')
unknowns = F + R
u = {}
for name,(i,j) in zip(['F02','F01','F12','F13','F23'], members):
    x1,y1 = coords[i]
    x2,y2 = coords[j]
    dx,dy = x2-x1,y2-y1
    L = sp.sqrt(dx*dx+dy*dy)
    u[(i,j)] = (dx/L, dy/L)
    u[(j,i)] = (-dx/L, -dy/L)

eqs = []
# node 0
sumx = R[0]
sumy = R[1]
for (i,j),force in [((0,2),F[0]),((0,1),F[1])]:
    ux,uy = u[(i,j)]
    sumx += force*ux
    sumy += force*uy
eqs += [sumx, sumy]
# node 1
sumx = 0
sumy = 0
for (i,j),force in [((1,0),F[1]),((1,2),F[2]),((1,3),F[3])]:
    ux,uy = u[(i,j)]
    sumx += force*ux
    sumy += force*uy
eqs += [sumx, sumy]
# node 2
sumx = 0
sumy = -1000
for (i,j),force in [((2,0),F[0]),((2,1),F[2]),((2,3),F[4])]:
    ux,uy = u[(i,j)]
    sumx += force*ux
    sumy += force*uy
eqs += [sumx, sumy]
# node 3
sumx = R[2]
sumy = R[3]
for (i,j),force in [((3,1),F[3]),((3,2),F[4])]:
    ux,uy = u[(i,j)]
    sumx += force*ux
    sumy += force*uy
eqs += [sumx, sumy]
sol = sp.solve(eqs, unknowns, dict=True)
print(sol)
