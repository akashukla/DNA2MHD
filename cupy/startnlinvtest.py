"""
Script to turn off and compare nonlinearites and compare invariants
"""

from dna2mhd import DNA2MHD
import numpy as np
import os
import sys
import h5py

start = np.int32(sys.argv[1])
nlinv = np.int32(sys.argv[2])
checkpoint = np.int32(sys.argv[3])

N = 128
nkx0 = N
nky0 = N
nkz0 = N//2

kxmin = 0.05
kymin = 0.05
kzmin = 0.01

iterations = 5*10**5

test_iterations = iterations//200

#iterations = test_iterations

#triplet = triplets.tolist()

#    # Adjust viscosities from N = 256 value if needed - place microscale at N/3
#    nu *= 1/((N/256 * np.sqrt(2)/3)**(4/3))
#    eta *= 1/((N/256 * np.sqrt(2)/3)**(4/3))

# There was a problem in the spreadsheet producing time steps since the length/k scales were set wrong

def alpha(k):
    return((k+np.sqrt(4+k**2))/2)

dt = 0.01

runnames = ["vdvhalloff","vdvoffhallon","mhd","hmhdp1","hmhdp10","hmhdp01"]

if nlinv == 1:

    lpath = "/pscratch/sd/e/echansen/"+runnames[start]+str(N)+"date072226/"

else : 

    with h5py.File("initconds060426.hdf5","r") as f:

            # Setting number - specific to file with 5 interactions, 5 settings
            # 0 - LAPD, 1 - HSX, 2 - DIII-D, 3 - Coronal Loop, 4 - Solar Wind
            seti = i // 5
            # Interaction number - specific to file with 5 interactions, 5 settings
            intnum = i % 5
            
            triplets = f["waves"][seti,intnum,:]

            kzmin = f["kzmins"][seti]
            kxmin = f["kpmins"][seti]
            kymin = kxmin
            iterations = f["iterations"][seti]
            dt = f["timesteps"][seti]
            nu = f["viscs"][seti]
            eta = f["etas"][seti]
            fname = f["fnames"][seti].astype("T") # Convert from numpy bytes object to string

    lpath = "/pscratch/sd/e/echansen/threewaves060426/"+fname+str(N)+"set"+str(intnum)+"/"

if not os.path.exists(lpath):
    os.makedirs(lpath)

if checkpoint == 0:

    if nlinv == 1:

        triplet = [-0.05,0.0,-0.02,0.05,0.05,0.01,0.0,0.05,-0.01,0,0,0]

        nu = 1.0
        if start == 0:
            vdv = 0.0
            hp = 0.0
            ene = 1
        if start == 1:
            vdv = 0.0
            hp = 1.0
            ene = 1
        if start == 2: # MHD
            vdv = 1.0
            hp = 0.0
            ene = 1
        else:
            vdv = 1.0
            hp = 1.0
            ene = 2

        if start <= 3:
            eta = 1.0
        if start == 4:
            eta = 10.0
        if start == 5:
            eta = 0.1

        forcetype = "threewave"

        solver = DNA2MHD(nkx0,nky0,nkz0,kxmin,kymin,kzmin,nu,eta,
                        dt,iterations,lpath,linear=False,
                        initcond="threewave",energystart=1.0,init_kolm=0,hmhdwave=[1,0,0,0],
                        forcetype=forcetype,hallparam=hp,vdv=vdv,
                         solveprec=16,maxwallclock=170000,triplet=triplet,records=20,bittype=64,exactnueta=ene,conservative=False)

    else: 
       
        triplets = triplets.tolist()
        vdv = 1.0
        hp = 1.0
        ene = 2

        nu = 1.0
        eta = 1.0

        solver = DNA2MHD(nkx0,nky0,nkz0,kxmin,kymin,kzmin,nu,eta,
                        dt,iterations,lpath,linear=False,
                        initcond="threewave",energystart=0.1,init_kolm=0,hmhdwave=[1,0,0,0],
                        forcetype="threewave",hallparam=hp,vdv=vdv,
                        solveprec=16,maxwallclock=170000,triplet=triplet,records=20,bittype=64,exactnueta=ene)

else: 

    with h5py.File(lpath+"output.hdf5","r") as f:

        dt = f["dt"][0]
        nu = f["nu"][0]
        eta = f["eta"][0]
        hyper = f["hyper"][0]
        hp = f["hall"][0]
        vdv = f["vdv"][0]
        triplets = f["threewaves"][:]
        kxmin = f["kx"][1]
        kymin = f["ky"][1]
        kzmin = f["kz"][1]
    
    solver = DNA2MHD(nkx0,nky0,nkz0,kxmin,kymin,kzmin,nu,eta,
                     dt,iterations,lpath,linear=False,
                     initcond="checkpoint",energystart=0.1,init_kolm=0,hmhdwave=[1,0,0,0],
                     forcetype="threewave",hallparam=hp,vdv=vdv,
                     solveprec=16,maxwallclock=170000,triplet=triplet,records=20,bittype=64,exactnueta=0)

print(lpath,eta,kzmin,kxmin)
solver.timeloop(solvetype="imex3")
