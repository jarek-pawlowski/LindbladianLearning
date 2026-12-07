"""Differentiable five-channel Lindblad model and measurement operators."""
import math
import torch
from config import HBAR_MEV_PS, PSI_NP


def build_system(device, J_meV=0.0):
    cd = torch.complex64
    I = torch.eye(2, dtype=cd, device=device)
    Z = torch.tensor([[1, 0], [0, -1]], dtype=cd, device=device)
    SM = torch.tensor([[0, 1], [0, 0]], dtype=cd, device=device)

    Lops = torch.stack((
        torch.kron(SM, I),
        torch.kron(I, SM),
        torch.kron(Z, I),
        torch.kron(I, Z),
        torch.kron(Z, I) + torch.kron(I, Z),
    ))

    Hs = torch.tensor([1., 0.], dtype=cd, device=device)
    Vs = torch.tensor([0., 1.], dtype=cd, device=device)
    Ds = torch.tensor([1., 1.], dtype=cd, device=device) / math.sqrt(2)
    Rs = torch.tensor([1., -1j], dtype=cd, device=device) / math.sqrt(2)

    projectors = []
    for a in (Hs, Vs, Ds, Rs):
        for b in (Hs, Vs, Ds, Rs):
            q = torch.kron(a, b)
            projectors.append(torch.outer(q, q.conj()))
    projectors = torch.stack(projectors)

    psi = torch.tensor(PSI_NP, dtype=cd, device=device)
    psi /= torch.linalg.vector_norm(psi)
    rho0 = torch.outer(psi, psi.conj())

    M = torch.tensor(
        [[1, 0, 0, 0], [0, -1, 2, 0], [0, 2, -1, 0], [0, 0, 0, 1]],
        dtype=cd, device=device,
    )
    H = (J_meV / (4 * HBAR_MEV_PS)) * M
    return H, Lops, projectors, rho0


def theta_to_gamma(theta):
    """
    Cache convention:
      gamma_T1 = 1/T1
      gamma_Z  = 1/(2 Tphi), because D[Z] damps coherence at 2 gamma
      gamma_corr = 1/tau_corr
    """
    g = torch.empty_like(theta)
    g[:, 0] = 1 / theta[:, 0]
    g[:, 1] = 1 / theta[:, 1]
    g[:, 2] = 1 / (2 * theta[:, 2])
    g[:, 3] = 1 / (2 * theta[:, 3])
    g[:, 4] = 1 / theta[:, 4]
    return g


class Physical:
    def __init__(self,dev):
        H,L,P,rho=tuple(x.to(torch.complex128) for x in build_system(dev,0)); E=torch.eye(16,device=dev,dtype=H.dtype).reshape(16,4,4)
        self.D=torch.stack([(l@E@l.mH-.5*((l.mH@l)@E+E@(l.mH@l))).reshape(16,16).T for l in L]); X=H.new_tensor([[0,1],[1,0]]); Y=H.new_tensor([[0,-1j],[1j,0]]); Z=H.new_tensor([[1,0],[0,-1]]); hs=[torch.kron(v,v)/(4*HBAR_MEV_PS) for v in (X,Y,Z)]; self.C=torch.stack([(-1j*(h@E-E@h)).reshape(16,16).T for h in hs]); self.P=P.transpose(-1,-2).reshape(16,16); self.states=rho.reshape(16,1); self.t=torch.tensor([5,10,20,40,80],device=dev,dtype=torch.float64); self.lo=torch.tensor([16,16,20,20,50,.01,.01,.01],device=dev,dtype=torch.float64).log(); self.hi=torch.tensor([24,24,80,80,200,.5,.5,.5],device=dev,dtype=torch.float64).log()
    def p(self,x):
        G=torch.einsum('bk,kij->bij',theta_to_gamma(x[:,:5].exp()).to(self.D.dtype),self.D)+torch.einsum("bk,kij->bij",x[:,5:].exp().to(self.C.dtype),self.C); U=torch.matrix_exp(G[:,None]*self.t[None,:,None,None]); return torch.einsum('btis,ki->bstk',U@self.states,self.P).real.reshape(len(x),80).clamp(1e-9,1-1e-9)
    @torch.no_grad()
    def pf(self,x):
        ps=[]; fs=[]
        for y in x.split(16):
            p=self.p(y); j=[]
            for d in torch.eye(8,device=y.device,dtype=y.dtype)*1e-4: j.append((self.p(y+d)-self.p(y-d))/2e-4)
            j=torch.stack(j,-1); ps.append(p); fs.append(j[...,None]*j[...,None,:]/(p*(1-p))[...,None,None])
        return torch.cat(ps),torch.cat(fs)
    def sample(self,n): return self.lo+(self.hi-self.lo)*torch.rand(n,8,device=self.lo.device,dtype=self.lo.dtype)

