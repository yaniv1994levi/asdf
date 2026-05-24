from math import sqrt

coords = {0:(0.0,0.0), 1:(100.0,100.0), 2:(100.0,0.0), 3:(0.0,100.0)}
members = [(0,2),(0,1),(1,2),(1,3),(2,3)]
A = (0.002)**2  # cross-sectional area in m^2 for 2mm square
E = 200e9      # Young's modulus in Pa
n_dof = 8
K = [[0.0]*n_dof for _ in range(n_dof)]

for (i,j) in members:
    x1,y1 = coords[i]
    x2,y2 = coords[j]
    dx = x2-x1; dy = y2-y1
    L = sqrt(dx*dx + dy*dy)
    c = dx / L; s = dy / L
    k = A * E / L
    ke = [
        [ c*c, c*s,-c*c,-c*s],
        [ c*s, s*s,-c*s,-s*s],
        [-c*c,-c*s, c*c, c*s],
        [-c*s,-s*s, c*s, s*s]
    ]
    dofs = [2*i, 2*i+1, 2*j, 2*j+1]
    for a in range(4):
        for b in range(4):
            K[dofs[a]][dofs[b]] += k * ke[a][b]

fixed = {0, 1, 6, 7}  # both x and y DOFs of nodes 0 and 3 fixed at the left wall
free = [i for i in range(n_dof) if i not in fixed]
F = [0.0]*n_dof
F[5] = -1000.0  # downward load at node 2 in y

Kff = [[K[i][j] for j in free] for i in free]
Ff = [F[i] for i in free]

# Gaussian elimination
n = len(free)
A_mat = [row[:] for row in Kff]
b_vec = Ff[:]
for i in range(n):
    piv = i
    for j in range(i, n):
        if abs(A_mat[j][i]) > abs(A_mat[piv][i]):
            piv = j
    if abs(A_mat[piv][i]) < 1e-18:
        raise RuntimeError('singular matrix')
    if piv != i:
        A_mat[i], A_mat[piv] = A_mat[piv], A_mat[i]
        b_vec[i], b_vec[piv] = b_vec[piv], b_vec[i]
    diag = A_mat[i][i]
    A_mat[i] = [x/diag for x in A_mat[i]]
    b_vec[i] /= diag
    for j in range(n):
        if j == i:
            continue
        factor = A_mat[j][i]
        if factor != 0.0:
            A_mat[j] = [A_mat[j][k] - factor*A_mat[i][k] for k in range(n)]
            b_vec[j] -= factor * b_vec[i]

uf = b_vec
u = [0.0]*n_dof
for idx, val in zip(free, uf):
    u[idx] = val

R = [0.0]*n_dof
for i in fixed:
    R[i] = sum(K[i][j] * u[j] for j in range(n_dof)) - F[i]

print('Left wall reactions:')
print('Node 0: Rx =', R[0], 'N, Ry =', R[1], 'N')
print('Node 3: Rx =', R[6], 'N, Ry =', R[7], 'N')
print('Total left wall reactions: Rx =', R[0] + R[6], 'N, Ry =', R[1] + R[7], 'N')
print('\nDisplacements (free DOFs):')
for dof, val in zip(free, uf):
    print(dof, val)
