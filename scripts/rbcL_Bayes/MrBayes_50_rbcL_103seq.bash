#!/bin/bash

#PBS -N 50-rbcL-Entomoneis-103seq
#PBS -l select=1:ncpus=8:mem=250GB
#PBS -l walltime=90:00:00
#PBS -q cpu
#PBS -j oe
#PBS -m abe
#PBS -M maja.mucko@biol.pmf.hr

cd $PBS_O_WORKDIR

module load scientific/MrBayes/3.2.7a

mpiexec mb March2026_Entomoneis_rbcL_103seq_MrBayesblock.nex
