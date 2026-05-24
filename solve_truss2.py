from fractions import Fraction
coords = {0:(0,0),1:(100,100),2:(100,0),3:(0,100)}
members = [(0,2),(0,1),(1,2),(1,3),(2,3)]
u = {}
for (i,j) in members:
    x1,y1 = coords[i]
    x2,y2 = coords[j]
    dx,dy = x2-x1, y2-y1
    L = (dx*dx + dy*dy) ** 0.5
    u[(i,j)] = (Fraction(dx,1)/Fraction(L), Fraction(dy,1)/Fraction(L))
    u[(j,i)] = (Fraction(-dx,1)/Fraction(L), Fraction(-dy,1)/Fraction(L))
A = []
b = []
# node 0
rowx = [Fraction(0)] * 8; rowy = [Fraction(0)] * 8
rowx[5] = Fraction(1); rowy[6] = Fraction(1)
for (i,j),idx in [((0,2),0),((0,1),1)]:
    ux,uy = u[(i,j)]
    rowx[idx] = ux
    rowy[idx] = uy
A.append(rowx); b.append(Fraction(0))
A.append(rowy); b.append(Fraction(0))
# node 1
rowx = [Fraction(0)] * 8; rowy = [Fraction(0)] * 8
for (i,j),idx in [((1,0),1),((1,2),2),((1,3),3)]:
    ux,uy = u[(i,j)]
    rowx[idx] = ux
    rowy[idx] = uy
A.append(rowx); b.append(Fraction(0))
A.append(rowy); b.append(Fraction(0))
# node 2
rowx = [Fraction(0)] * 8; rowy = [Fraction(0)] * 8
rowy[7] = Fraction(-1)
for (i,j),idx in [((2,0),0),((2,1),2),((2,3),4)]:
    ux,uy = u[(i,j)]
    rowx[idx] = ux
    rowy[idx] = uy
A.append(rowx); b.append(Fraction(0))
A.append(rowy); b.append(Fraction(-1000))
# node 3
rowx = [Fraction(0)] * 8; rowy = [Fraction(0)] * 8
rowx[6] = Fraction(1); rowy[7] = Fraction(1)
for (i,j),idx in [((3,1),3),((3,2),4)]:
    ux,uy = u[(i,j)]
    rowx[idx] = ux
    rowy[idx] = uy
A.append(rowx); b.append(Fraction(0))
A.append(rowy); b.append(Fraction(0))
# gaussian elimination
n = 8
for i in range(n):
    # find pivot
    piv = i
    for j in range(i,n):
        if A[j][i] != 0:
            piv = j; break
    if A[piv][i] == 0:
        raise ValueError('singular')
    if piv != i:
        A[i], A[piv] = A[piv], A[i]
        b[i], b[piv] = b[piv], b[i]
    diag = A[i][i]
    A[i] = [x/diag for x in A[i]]
    b[i] /= diag
    for j in range(n):
        if j != i:
            factor = A[j][i]
            A[j] = [A[j][k] - factor*A[i][k] for k in range(n)]
            b[j] -= factor*b[i]
x = b
print([float(v) for v in x])
print(x)
