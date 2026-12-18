"""Independent finite-Fock and algebraic checks for the four-label example.
Run: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python reproducibility/verify.py
No random input is required. Numerical checks do not prove the exact claims.
"""
from pathlib import Path
import csv, json, platform
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.optimize import minimize
ROOT = Path(__file__).resolve().parent
B=np.array([[1,0],[0,1],[1/np.sqrt(2),1/np.sqrt(2)],[1/np.sqrt(2),1j/np.sqrt(2)]],complex)
P=B@np.linalg.inv(B.conj().T@B)@B.conj().T
X=B@B.conj().T
t=0.25
D0=np.diag(P.diagonal())
G=np.eye(4)+t*(P-D0)
Y=np.eye(4)+t*(np.eye(4)-D0)
n=np.array([[0,0],[1,0],[0,1],[2,2]])
ks=np.array([(k1,k2) for k2 in range(8) for k1 in range(8)])
ps=-np.pi*ks/8
u=np.exp(2j*np.pi*ks@n.T/8)
w=np.array([(1+2*sum((G[b,c]*z[b].conjugate()*z[c]).real for b in range(4) for c in range(b+1,4)))/64 for z in u])
G_fourier=np.einsum('k,kb,kc->bc',w,u,u.conj())
diffs={tuple((n[b]-n[c])%8) for b in range(4) for c in range(4) if b!=c}
assert len(diffs)==12 and (0,0) not in diffs
assert abs(w.sum()-1)<1e-12 and min(w)>0
assert np.max(np.abs(G-G_fourier))<1e-12
assert np.max(np.abs(P@P-P))<1e-12
assert np.max(np.abs(np.diag(X)-1))<1e-12
assert np.linalg.eigvalsh(G).min()>=.75-1e-12
assert np.linalg.eigvalsh(Y-G).min()>=-1e-12
assert np.max(np.abs((Y-G)@X))<1e-12
F_star=np.trace(G@X).real/16
assert abs(F_star-9/32)<1e-12
# Check trace-preserving recovery and its fidelity directly using Kraus traces.
A=[np.diag(B[:,j].conj()) for j in range(2)]
assert np.allclose(sum(a.conj().T@a for a in A),np.eye(4))
F_kraus=sum(wk*abs(np.trace(a@np.diag(uk)))**2 for wk,uk in zip(w,u) for a in A)/16
assert abs(F_kraus-F_star)<1e-12
# An attained unitary fidelity is a lower bound on the optimum, not a certificate.
def objective(z):
    v=np.exp(1j*np.r_[0,z])
    return -(v.conj()@G@v).real/16
rng=np.random.default_rng(20261218)
best=min((minimize(objective,z,method='BFGS',options={'gtol':1e-10}) for z in rng.uniform(-np.pi,np.pi,(64,3))), key=lambda r:r.fun)
f_candidate=-best.fun
assert f_candidate < 1799/6400
with open(ROOT/'kick_probabilities.csv','w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['k1','k2','p1','p2','probability'])
    for k,p,wk in zip(ks,ps,w):writer.writerow([*k,*p,wk])
def direct(N):
    a=np.diag(np.sqrt(np.arange(1,N)),1)
    Q=(a+a.T)/np.sqrt(2)
    H0=np.diag(np.arange(N)+.5)
    vac=np.eye(N,dtype=complex)[:,0]
    # Direct matrix exponential of each truncated Hamiltonian and kick.
    # The same single-mode operators are reused when a force or kick repeats.
    E={v:expm(-1j*np.pi*(H0+(.1+v/np.sqrt(2))*Q)) for v in [0,1,2]}
    K=[expm(1j*np.sqrt(2)*(-np.pi*k/8)*Q) for k in range(8)]
    resid={(v,k):E[v].conj().T@K[k]@E[v]@vac for v in E for k in range(8)}
    Gnum=np.zeros((4,4),complex)
    for (k1,k2),wk in zip(ks,w):
        # Products of single-mode Gram entries equal tensor-product overlaps.
        R1=np.stack([resid[v,k1] for v in n[:,0]])
        R2=np.stack([resid[v,k2] for v in n[:,1]])
        Gnum+=wk*(R1@R1.conj().T)*(R2@R2.conj().T)
    return Gnum
rows=[]
for N in [8,16,24,32,48,64]:
    Gnum=direct(N)
    Fe=np.trace(Gnum@X).real/16
    rows.append([N,np.max(np.abs(Gnum-G)),Fe,abs(Fe-F_star),np.max(np.abs(np.diag(Gnum)-1))])
    print(rows[-1],flush=True)
assert rows[-1][1]<1e-11
with open(ROOT/'convergence.csv','w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['cutoff','max_entry_error','recovery_fidelity','fidelity_abs_error','max_diagonal_error']);writer.writerows(rows)
with open(ROOT/'verification.json','w') as f:
    json.dump(dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,min_probability=float(min(w)),max_probability=float(max(w)),weights_sum=float(w.sum()),fourier_max_error=float(np.max(np.abs(G-G_fourier))),primal_value=float(F_star),dual_value=float(np.trace(Y).real/16),kraus_trace_fidelity=float(F_kraus),unitary_candidate_fidelity=float(f_candidate),unitary_candidate_phases=best.x.tolist(),unitary_certified_upper=1799/6400,certified_gap_lower=1/6400),f,indent=2)
print('PASS: channel, primal/dual, Kraus and finite-basis checks.')
