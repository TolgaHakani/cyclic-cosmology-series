"""Paper 92. Direct matrix multiplication for the three-point contrast
and the residual source contrast under a fixed, invariant measurement."""
import numpy as np
I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
r1=(I+0.06*X)/2
r0=I/2
M=(I+X)/2
p=lambda rho:np.trace(M@rho)
mix=lambda t:(1-t)*r0+t*r1
assert np.allclose(X@M@X,M) and np.allclose([p(r1),p(r0)],[.53,.50])
assert np.allclose([p(mix(.8)),p(mix(.2))],[.524,.506])
print("command 1,0:",format(p(r1),'.3f'),format(p(r0),'.3f'))
print("source 1,0:",format(p(mix(.8)),'.3f'),format(p(mix(.2)),'.3f'))
print("gap:",format(p(mix(.8))-p(mix(.2)),'.3f'))
