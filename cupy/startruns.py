from subprocess import run

nlinv = True
re = False

if nlinv:
    nlinv_arg = 1
    ii = [3]
else:
    nlinv_arg = 0
    ii = [0,6,11,17]

if re:
    re_arg = 1
else:
    re_arg = 0

for i in ii:
    run(["sbatch","-J",str(1+re_arg)+"nlinv"+str(i),"submitnlinv.cmd",str(i),str(nlinv_arg),str(re_arg)])