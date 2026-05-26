#!/bin/bash
#SBATCH --job-name=RAKER
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=1
#SBATCH --ntasks-per-node=12

#



#cd /gem_home/jinsu/NH

#module load intel20/hdf5-1.10.5 intel20/impi-20
module purge
module load inteloneapi/2025.1.0 gcc/9.5.0
ulimit -s unlimited
export OMP_STACKSIZE=512M

NMPI=12
NOMP=1

mpirun -env I_MPI_DEBUG=4 -env OMP_NUM_THREADS=${NOMP} -np ${NMPI} /home/jinsu/RAKER/build/raker /home/jinsu/RAKER/example/example.cfg >& /home/jinsu/RAKER/example/example.log

#mpirun -env I_MPI_DEBUG=4 -env OMP_NUM_THREADS=${NOMP} -np ${NMPI} -genv I_MPI_PIN 0 valgrind --tool=memcheck --leak-check=full --show-leak-kinds=all --track-origins=yes --num-callers=50 --read-inline-info=yes --error-exitcode=1 --log-file=valgrind.%q{PMI_RANK}.log ./veluga_ctree ../test.cfg > logfile.log

#mpirun -env OMP_NUM_THREADS=2 -np 1 -genv I_MPI_PIN 0 valgrind --tool=memcheck --leak-check=full --track-origins=yes --num-callers=50 --error-exitcode=1 --log-file=valgrind.%q{PMI_RANK}.log ./veluga_ctree ../test.cfg : -env I_MPI_DEBUG=4 -env OMP_NUM_THREADS=2 -np 3 ./veluga_ctree ../test.cfg > logfile.log
