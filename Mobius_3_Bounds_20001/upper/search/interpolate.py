import numpy as np
from scipy.interpolate import CubicSpline
data=np.loadtxt('seed.txt')
u=data[0];g=data[1::2];b=data[2::2]
N=len(g);M=8*N
target=(np.arange(M)+1)/8
ref_g=CubicSpline(np.arange(N)+.5,g)(target-1/16)
ref_b=CubicSpline(np.arange(N+1),np.r_[2.5879844053,b])(target)
np.savetxt('interpolated.txt',np.r_[u,np.stack([ref_g,ref_b],axis=1).ravel()],fmt='%.17g')
