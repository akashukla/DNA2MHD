from dna2mhd import DNA2MHD
import dna2mhd_utils as dn
import numpy as np
import os

# Specific to 5 interaction, 5 setting file!

lpath_base = "/pscratch/sd/e/echansen/"
names = ["hmhdp01128","hmhdp10128","hmhdp1128","mhd128","vdvhalloff128","vdvoffhallon128"]

names = ["hmhdp1128","vdvhalloff128"]

#names = ["/pscratch/sd/e/echansen/"+"hmhdp1256"+"date072126/"]
names = ["/pscratch/sd/e/echansen/hmhdp1128"]

for name in names:
    #lpath = lpath_base+name
    lpath = name
    dn.plot_energy(lpath)
    dn.plot_enspec(lpath,zz=-1,version=3,avg=False)
    dn.mode_break(lpath,show=False,avg=False)
    dn.threewaveenergy(lpath)
    dn.nonlinearities(lpath,avg=False)
    #dn.structurefunction(lpath)
