"""Independent five-state Lindblad calculation for the public Fig. 4(a) setup."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).parent
GC, GS = 2*np.pi*29.13e6, 3e7
KC = 2*np.pi*100*25068.222
Q = np.array([[1,1j,0],[0,0,np.sqrt(2)],[-1,1j,0]])/np.sqrt(2)
DT = 100*GS/GC
DG = -.5
M = np.arange(-1,2)
POSITION = np.array([-.00155,.00285,-.000423])
W = .01
SAT = .01

def rotation(theta, phi):
    c,s=np.cos(theta),np.sin(theta)
    a,b=np.cos(phi),np.sin(phi)
    return np.array([[a*c,-b,a*s],[b*c,a,b*s],[-s,0,c]])

def auxiliary():
    rmat=rotation(np.pi/4,0)
    x,y,_=POSITION@rmat/W
    envelope=np.exp(-x*x-y*y)*np.sqrt(500*GS/(8*GC))
    local_axes=rmat[:,:2]
    def drive(t):
        cart=2*envelope*(local_axes@np.array([np.cos(DT*t),x*np.sin(DT*t)]))
        return (Q@cart)[::-1]*np.array([1,-1,1])*np.sqrt(GS/(3*GC))
    return drive

def cooling(theta, phi, helicity):
    frame=rotation(theta,phi)
    q=Q@(frame@np.array([1,1j*helicity,0]))*np.sqrt(SAT/16)
    return q, frame[2,2]

def rhs(t, y, amp, aux, kz):
    rho=y[:25].reshape(5,5)
    u=amp*np.exp(-1j*DG*t)
    a=aux(t)
    ham=np.zeros((5,5),complex)
    ham[0,1:4],ham[1:4,0]=u,u.conj()
    ham[1:4,4],ham[4,1:4]=a,a.conj()
    decay=np.array([0,1,1,1,GS/GC])
    dr=-1j*(ham@rho-rho@ham) -(decay[:,None]+decay[None,:])/2*rho
    dr[0,0]+=np.trace(rho[1:4,1:4])
    dr[1:4,1:4]+=np.eye(3)*rho[4,4]*GS/(3*GC)
    force=2*np.real(1j*kz*np.dot(u,rho[1:4,0]))
    return np.r_[dr.ravel(),force]

def compute(step):
    time=np.linspace(0,1000,10000)
    start=np.zeros(26,complex)
    start[0]=1
    aux=auxiliary()
    integral=np.zeros_like(time)
    # The other four cooling beams have zero axial momentum. The archive
    # evolves each cooling beam independently before adding the forces.
    for theta in (0,np.pi):
        u,kz=cooling(theta,0,1)
        sol=solve_ivp(rhs,(0,time[-1]),start,args=(u,aux,kz),t_eval=time,
                      max_step=step,rtol=2e-8,atol=1e-10,method="DOP853")
        assert sol.success
        assert np.max(np.abs(np.sum(sol.y[[0,6,12,18,24]],axis=0)-1))<1e-7
        integral+=sol.y[-1].real
    mean=np.divide(integral,time,out=np.zeros_like(time),where=time>0)
    return time/GC,mean

def archive_denominator():
    b=np.zeros(3)
    for phi in np.arange(4)*np.pi/2:
        frame=rotation(np.pi/4,phi)
        x,y,_=POSITION@frame/W
        b+=frame[:,2]*2*x*np.exp(-2*(x*x+y*y))*GS/GC*500/(24*100)
    unit=b/np.linalg.norm(b)
    x=np.linalg.norm(b)
    # The archive uses a 1 m waist in the rate denominator.
    result=0.
    for kz in (1,-1):
        p=kz*unit[2]
        weights=np.array([(1+p)**2/4,(1-p*p)/2,(1-p)**2/4])
        result+=kz*SAT/2*np.sum(weights/(1+6*SAT+4*(DG-M*x)**2))
    return result/4

if __name__=="__main__":
    t, f=compute(.1)
    _, fine=compute(.05)
    ref=np.loadtxt(ROOT/"archive_obe.csv",delimiter=",",skiprows=1)
    source_denom=archive_denominator()
    saved_denom=float((ROOT/"archive_obe_normalization.txt").read_text())
    independent=fine/saved_denom
    np.savetxt(ROOT/"independent_obe.csv",np.c_[t,independent,ref[:,1],fine/source_denom],
               delimiter=",",header="time_s,independent_saved_reference,archive_force_ratio,independent_source_reference",comments="")
    with (ROOT/"obe_validation.txt").open("w") as out:
        print("source-derived and saved denominators",source_denom,saved_denom,file=out)
        print("seconds, independent (saved reference), archive, independent (source-derived reference)",file=out)
        for sec in (1e-7,1e-6,t[-1]):
            print(sec,np.interp(sec,t,independent),np.interp(sec,t,ref[:,1]),
                  np.interp(sec,t,fine/source_denom),file=out)
        sel=t>=1e-7
        print("maximum ratio error above 100 ns using saved reference",
              np.max(abs(independent[sel]-ref[sel,1])),file=out)
        print("maximum change halving max step using saved reference",
              np.max(abs(f-fine))/abs(saved_denom),file=out)
