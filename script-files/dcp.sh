#!/usr/bin/bash

#SBATCH --cpus-per-task=1
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"   
#SBATCH --qos=short
#SBATCH --mem-per-cpu=10G
#SBATCH -n 10
#SBATCH --ntasks-per-node=1

module load mpifileutils/0.7-foss-2017a

export OMPI_MCA_btl="tcp,self,sm"

dcp $1 $2