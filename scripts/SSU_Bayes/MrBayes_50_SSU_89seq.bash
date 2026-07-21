#!/bin/bash

#PBS -N 100-SSU-Entomoneis-89seq
#PBS -l select=1:ncpus=8:mem=250GB
#PBS -l walltime=200:00:00
#PBS -q cpu_30
#PBS -j oe
#PBS -m abe
#PBS -M maja.mucko@biol.pmf.hr

cd $PBS_O_WORKDIR

module load scientific/MrBayes/3.2.7a

mpiexec mb March2026_Entomoneis_SSU_89seq_MrBayesblock.nex
