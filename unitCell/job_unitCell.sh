### General options 
### -- set the job Name -- 
#BSUB -J ABAQUS_Parallel 
### -- ask for number of cores (default: 1) -- 
#BSUB -n 8 
### -- specify that the cores are on a single host -- 
#BSUB -R "span[hosts=1]" 
### -- set walltime limit: hh:mm -- 
#BSUB -W 48:00 
### -- specify that we need 2GB of memory per core/slot -- 
#BSUB -R "rusage[mem=2GB]"
### -- Specify the output and error file. %J is the job-id -- 
### -- -o and -e mean append, -oo and -eo mean overwrite -- 
#BSUB -o ./run-log/Output_%J.out 
#BSUB -e ./run-log/Error_%J.err 

# -- program invocation here -- 

ABAQ="/appl/ABAQUS/Commands/abq2025" 
$ABAQ cae noGUI=UnitCell.py