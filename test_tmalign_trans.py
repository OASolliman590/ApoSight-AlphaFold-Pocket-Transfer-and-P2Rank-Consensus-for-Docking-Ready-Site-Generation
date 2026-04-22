import numpy as np
import tmtools

x = np.random.rand(10, 3)
u_true = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) # 90 deg rot
t_true = np.array([1, 2, 3])
y = x @ u_true.T + t_true
res = tmtools.tm_align(x, y, "A"*10, "A"*10)

pred_y = x @ res.u + res.t
pred_y2 = x @ res.u.T + res.t
pred_y3 = np.dot(res.u, x.T).T + res.t

print("RMSD to true y with x @ u + t:", np.sqrt(np.mean((pred_y - y)**2)))
print("RMSD to true y with x @ u.T + t:", np.sqrt(np.mean((pred_y2 - y)**2)))
print("RMSD to true y with u @ x.T + t:", np.sqrt(np.mean((pred_y3 - y)**2)))
