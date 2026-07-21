#!/bin/bash

#PBS -N 75-cp_genes-Entomoneis-91seq
#PBS -l select=1:ncpus=8:mem=474GB
#PBS -l walltime=300:00:00
#PBS -q cpu_30
#PBS -j oe
#PBS -m abe
#PBS -M maja.mucko@biol.pmf.hr

cd $PBS_O_WORKDIR

module load scientific/MrBayes/3.2.7a

mpiexec mb March2026_Entomoneis_cp_genes_91seq_MrBayesblock.nex
