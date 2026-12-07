"""
Script to order one or more three wave interaction simulations from submitruns.py
"""


from dna2mhd import DNA2MHD
import numpy as np
import os
import sys
import h5py
from scipy.fft import irfftn,ifftn
import dna2mhd_utils as dn

N = 128
nkx0 = N
nky0 = N
nkz0 = N//2

kxmin = 0.05
kymin = 0.05
kzmin = 0.01

dtlist = []
energylist = []
energy2list = []
enfieldlist = []

blist = []
vlist = []
hlist = []
chlist = []

iterations = 100
#triplet = triplets.tolist()

triplet = [-0.05,0.0,-0.02,0.05,0.05,0.01,0.0,0.05,-0.01,0,0,0]
nu = 0.0
eta = 0.0
ene = 0

lpath_base = "/pscratch/sd/e/echansen/entest"+str(N)+"/"
if not os.path.exists(lpath_base):
    os.makedirs(lpath_base)

def alpha(k):
    return((k+np.sqrt(4+k**2))/2)

dt = (nkz0 * kzmin * alpha(nkx0*kxmin*2))**(-1) / 4


def enfromarray(a):

        zeros = np.sum(np.abs(a[:,:,:,:,0])**2,axis=(1,2,3))
        nonzeros = 2*np.sum(np.abs(a[:,:,:,:,1:])**2,axis=(1,2,3,4))
        # print("Zero energies ",zeros)
        # print("Nonzero energies ",nonzeros)

        return(4*np.pi**3 *(zeros+nonzeros))

def enfromarray2(a):

    # Check Hermitian symmetry of a
    print("Nz/2 start", np.amax(np.abs(a[0,:,:,:,nkz0//2:])))
    print("Nz/2 late", np.amax(np.abs(a[1:,:,:,:,nkz0//2:])))

    ncheckx = np.shape(a)[2]
    nchecky = np.shape(a)[3]
    maxdiff = 0
    for i in range(ncheckx):
        for j in range(nchecky):
            maxdiff = max(maxdiff, np.amax(np.abs(a[:,:,i,j,0]-np.conj(a[:,:,-i,-j,0]))))
    print("0 ",maxdiff)
            
    areal = irfftn(a,axes=(2,3,4))
    print(np.amax(np.abs(np.imag(areal))))
        # if np.any(np.imag(areal)> 0):
        #     print("Irfft returns imaginary")
        #     quit()

    en = np.sum(np.abs(areal)**2,axis=(1,2,3,4))*nkx0*nky0*nkz0 *(3/2)**3
    en *= 4*np.pi**3 

    return(en)

for opt in [2,4,"2s"]:

    for dti in range(0,4):
        
        dt_now = dt / (2**dti)
        it_now = iterations * 2**dti

        lpath = lpath_base+str(opt)+str(dti)
        if not os.path.exists(lpath):
            os.makedirs(lpath)

        solver = DNA2MHD(nkx0,nky0,nkz0,kxmin,kymin,kzmin,nu,eta,
                     dt_now,it_now,lpath,
                     initcond="threewave",energystart=0.1,init_kolm=0,hmhdwave=[1,0,0,0],
                     forcetype="threewave",
                     solveprec=16,maxwallclock=170000,triplet=triplet,records=100,bittype=64,exactnueta=ene)

        if opt == 2:
            solver.explicit(order=2)
        elif opt == 4:
            solver.explicit(order=4)
        elif opt == "2s":
            solver.dissgauss2()

        with h5py.File(lpath+"/output.hdf5","a") as f:
            energy = f["enval"][:,0]
            b = f["magneticfields"][:,:,:,:,:]
            v = f["velocityfields"][:,:,:,:,:]
            helicity = f["enval"][:,1]
            chelicity = f["enval"][:,2]
            mhelcorr = f["enval"][:,-1]

        dn.plot_energy(lpath)

        energy2 = enfromarray(b)+enfromarray(v)
        energyfield = enfromarray2(b)+enfromarray2(v)

        dtlist.append(dt_now)

        energylist.append(np.amax(np.abs(energy-energy[0])))
        energy2list.append(np.amax(np.abs(energy2-energy2[0])))
        enfieldlist.append(np.amax(np.abs(energyfield-energyfield[0])))
        hlist.append(np.amax(np.abs(helicity+mhelcorr-helicity[0])))
        chlist.append(np.amax(np.abs(chelicity+mhelcorr-chelicity[0])))

def makeplot(enlist,varname):
    plt.figure()
    plt.loglog(dtlist[0:3],enlist[0:3],"k+",label="Ralston RK2")
    plt.loglog(dtlist[4:7],enlist[4:7],"kd",label="RK4")
    plt.loglog(dtlist[8:11],enlist[8:11],"k*",label="Gauss 2")
    plt.title(varname+" Conservation Time Step Convergence")
    plt.xlabel("Time Step")
    plt.ylim(10**(-20),10**0)
    plt.ylabel("Max "+varname+" Conservation Error")
    plt.legend()
    plt.savefig(varname.lower()+"convergence")
    plt.close()

makeplot(energylist,"Energy")
makeplot(hlist,"Magnetic Helicity")
makeplot(chlist,"Canonical Helicity")

    #Loop to test time step convergence

    # for dti in range(0,4):
        
    #     blist.append(b)
    #     vlist.append(v)
    #     finenlist.append(energy[-1])
        
    # diffblist = []
    # diffvlist = []
    # diffenlist = []

    # # for i in range(0,3):
    # #     diffblist.append(np.amax(np.abs(blist[i]-blist[-1])))
    # #     diffvlist.append(np.amax(np.abs(vlist[i]-vlist[-1])))
    # #     diffenlist.append(np.amax(np.abs(finenlist[i]-finenlist[-1])))
