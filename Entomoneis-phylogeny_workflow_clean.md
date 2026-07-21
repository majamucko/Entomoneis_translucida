Entomoneis-phylogeny_workflow_clean
================

### This is code for Maximum Likelihood and Bayesian Phyogeny inference for purposes of paper:

Mucko, M., Bosak, S., Ashworth, M. P., Frankovich, T. A., Peharec
Stefanic, P. & Ljubesic, Z. 2026. New insights into the morphology and
phylogeny of diatom genus *Entomoneis*: description of *Entomoneis
translucida* sp. nov. and nomenclatural revision of *Entomoneis sulcata*
(pelagica) comb. nov. , Journal of Phycology, doi:

*Datasets:*

- rbcL: 103 taxa
- psbC: 92 taxa
- SSU: 89 taxa
- Union 3 genes with missing data \<10%: 105 taxa
- Union cp genes: 91 taxa

#### ML phylogenies for single genes and combined datasets

All ML phylogenies were calculated on alignments in program IQ-TREE
version 3.1.2 for Linux x86 64-bit built May 17 2026; Developed by Bui
Quang Minh, Thomas Wong, Nhan Ly-Trong, Huaiyan Ren Contributed by
Lam-Tung Nguyen, Dominik Schrempf, Chris Bielow, Olga Chernomor, Michael
Woodhams, Diep Thi Hoang, Heiko Schmidt

Branch support was assessed using ultrafast bootstrap with 1000
replicates and SH-aLRT test, with additional bootstrap optimization
using nearest-neighbor interchange (-bnni).

**Code for *rbc*L ML tree calculation:**

``` bash
#1. rbcL single-gene phylogeny
$iqtree2 -s March2026_Entomoneis_rbcL_ALIGNED_103seqs.fasta -m MFP -bb 1000 -alrt 1000 -nt AUTO

#Best fit model: GTR+F+R4
$iqtree2 -s March2026_Entomoneis_rbcL_ALIGNED_103seqs.fasta -m GTR+F+R4 -bb 1000 -bnni -nt AUTO --redo
```

**Code for *psb*C ML tree calculation:**

``` bash
#1. psbC single-gene phylogeny
$iqtree2 -s March2026_Entomoneis_psbC_ALIGNED_93seqs.fasta -m MFP -bb 1000 -alrt 1000 -nt AUTO

#Best fit model: GTR+F+I+G4
$iqtree2 -s March2026_Entomoneis_psbC_ALIGNED_93seqs.fasta -m GTR+F+I+G4 -bb 1000 -alrt 1000 -bnni -nt AUTO --redo
```

**Code for SSU ML tree calculation:**

``` bash
#1. SSU single-gene phylogeny
$iqtree2 -s March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta -m MFP -bb 1000 -alrt 1000 -nt AUTO

#Best fi model: TN+F+R4
$iqtree2 -s March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta -m TN+F+R4 -bb 1000 -nt AUTO --redo
```

#### Cp_genes 91 taxa phylogeny

\#Check partitions: \#rbcL - 1-1429 bp \#psbC - 1430-2524 bp

**Code for *rbc*L-*psb*C ML tree calculation:**

``` bash
$iqtree2 -s March2026_Entomoneis_cp_91taxa.fasta -p cp_partitions.txt -m MFP+MERGE -bb 1000 -alrt 1000 -bnni -nt AUTO
#best scheme: 
nexus
begin sets;
  charset rbcL_psbC = 1-1429  1430-2524;
  charpartition mymodels =
    GTR+F+I+G4: rbcL_psbC;
end;
```

#### Three-gene phylogeny 80 taxa

\#partitions: \#DNA, rbcL = 1-1429 \#DNA, psbC = 1430-2524 \#DNA, SSU =
2525-4054

``` bash
$iqtree2 -s March2026_Entomoneis_three_gene_80taxa.fasta -p three_genes_partitions.txt -m MFP+MERGE -bb 1000 -alrt 1000 -bnni -nt AUTO
begin sets;
  charset rbcL_psbC = 1-1429  1430-2524;
  charset SSU = 2525-4054;
  charpartition mymodels =
    GTR+F+I+G4: rbcL_psbC,
    TN+F+R4: SSU;
end;
```

### Re-do with 105 taxa (whole dataset with missing values up to ~10%)

``` text
Partition file is not in NEXUS format, assuming RAxML-style partition file...
Subset  Type    Seqs    Sites   Infor   Invar   Model   Name
1       DNA     103     1429    441     858     GTR+MERGE       rbcL
2       DNA     92      1095    385     617     GTR+MERGE       psbC
3       DNA     89      1518    252     1053    GTR+MERGE       SSU
Degree of missing data: 0.098
Info: multi-threading strategy over partitions
$iqtree2 -s March2026_Entomoneis_105seqs_concatenated.fasta -p three_gene_105seq_partitions.txt -m MFP+MERGE -bb 1000 -bnni -nt AUTO
#cp_genes without -alrt
$iqtree2 -s March2026_Entomoneis_cp_91taxa.fasta -p cp_partitions.txt -m MFP+MERGE -bb 1000 -bnni -nt AUTO --redo
```

#### Bayesian phylogeny inference - scripts for single gene and combined datasets:

Need to have mrbayesblock.nex and .bash script for each dataset, along
with .nex file for import; transfer on the University Computing Centre
“SRCE” server **Padobran** and conduct calculations using
portable-batch-system PBS job submission.

#### CP and three-gene datasets

**Cp-gene dataset script and nexus block for Bayesian inference:**

``` bash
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
#March2026_Entomoneis_cp_genes_91seq_MrBayesblock.nex:

#NEXUS
begin mrbayes;
    set autoclose=yes nowarn=yes;
    execute March2026_Entomoneis_cp_91taxa.nex;

charset rbcL = 1-1429;
charset psbC = 1430-2524;
partition mymodels = 2: rbcL, psbC;
set partition=mymodels;

lset applyto=(1) nst=6 rates=Invgamma;
lset applyto=(2) nst=6 rates=Invgamma;
unlink shape=(all) tratio=(all) revmat=(all) statefreq=(all) pinvar=(all);
prset applyto=(all) ratepr=variable;
showmodel;

mcmc ngen=75000000 printfreq=1000 samplefreq=1000 starttree=random nchains=8 savebrlens=yes nruns=2;
sump relburnin=yes;
sumt relburnin=yes;
end;
```

**Three-gene dataset script and nexus block for Bayesian inference:**

``` bash
#!/bin/bash

#PBS -N 75-3genes-Entomoneis-105seq
#PBS -l select=1:ncpus=8:mem=474GB
#PBS -l walltime=300:00:00
#PBS -q cpu_30
#PBS -j oe
#PBS -m abe
#PBS -M maja.mucko@biol.pmf.hr

cd $PBS_O_WORKDIR

module load scientific/MrBayes/3.2.7a

mpiexec mb March2026_Entomoneis_105seqs_MrBayesblock.nex

#March2026_Entomoneis_105seqs_MrBayesblock.nex:

#NEXUS
#begin mrbayes;
    set autoclose=yes nowarn=yes;
    execute March2026_Entomoneis_105seqs_concatenated.nex;
charset rbcL = 1-1429;
charset psbC = 1430-2524;
charset SSU = 2525-4042;
partition mymodels = 3: rbcL, psbC, SSU;
set partition=mymodels;
lset applyto=(1) nst=6 rates=Invgamma;
lset applyto=(2) nst=6 rates=Invgamma;
lset applyto=(3) nst=2 rates=gamma;
unlink shape=(all) tratio=(all) revmat=(all) statefreq=(all) pinvar=(all);
prset applyto=(all) ratepr=variable;
showmodel;

mcmc ngen=75000000 printfreq=1000 samplefreq=1000 starttree=random nchains=8 savebrlens=yes nruns=2;
sump relburnin=yes;
sumt relburnin=yes;
end;
```

\####cp_gene, 3_gene analyses done: **Tracer v.1.6 check:**

![Tracer_3gene_dataset](C:/Users/MuckoM/Documents/GitHub/Entomoneis_translucida/figures/3gene_tracer.jpg)
![Tracer_cp_gene_dataset](C:/Users/MuckoM/Documents/GitHub/Entomoneis_translucida/figures/cp_gene_tracer.jpg)
\#### Single gene SSU Bayesian phylogeny script and nexus block:

``` bash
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

#SSU bayesblock
#NEXUS
begin mrbayes;
set autoclose=yes nowarn=yes;
execute March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.nex;
lset nst=6 rates=gamma;
mcmc ngen=100000000 printfreq=1000 samplefreq=1000 nchains=8 nruns=2 temp=2.0 savebrlens=yes;
sump relburnin=yes;
sumt relburnin=yes;
end;

#with HKY Bayesian analysis of SSU did not reach convergence, likely due to limited phylogenetic signal and conflicting topologies. #swithched to GTR+G

#NEXUS
begin mrbayes;
set autoclose=yes nowarn=yes;
execute March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.nex;
lset nst=2 rates=gamma;
mcmc ngen=100000000 printfreq=1000 samplefreq=1000 nchains=4 nruns=2 temp=0.5 savebrlens=yes;
sump relburnin=yes;
sumt relburnin=yes;
end;
```

#### Single gene rbcL Bayesian phylogeny script and nexus block:

``` bash
#rbcL script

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

#rbcL bayesblock

#NEXUS
begin mrbayes;
execute March2026_Entomoneis_rbcL_ALIGNED_103seqs.nex;
charset rbcL = 1-1429;
partition mymodels = 1: rbcL;
set partition=mymodels;
lset applyto=(1) nst=6 rates=Invgamma;
unlink shape=(all) tratio=(all) revmat=(all) statefreq=(all) pinvar=(all);
prset applyto=(all) ratepr=variable;
showmodel;
mcmc ngen=50000000 printfreq=1000 samplefreq=1000 starttree=random nchains=8 savebrlens=yes nruns=2;
sump relburnin=yes;
sumt relburnin=yes;
end;
```

#### Single gene psbC Bayesian phylogeny script and nexus block:

``` bash
#psbC script

#!/bin/bash

#PBS -N 50-psbC-Entomoneis-92seq
#PBS -l select=1:ncpus=8:mem=250GB
#PBS -l walltime=80:00:00
#PBS -q cpu
#PBS -j oe
#PBS -m abe
#PBS -M maja.mucko@biol.pmf.hr

cd $PBS_O_WORKDIR
module load scientific/MrBayes/3.2.7a
mpiexec mb March2026_Entomoneis_psbC_92seq_MrBayesblock.nex

#psbC bayesblock

#NEXUS
begin mrbayes;
execute March2026_Entomoneis_psbC_ALIGNED_92seqs.nex;
charset psbC = 1-1095;
partition mymodels = 1: psbC;
set partition=mymodels;
lset applyto=(1) nst=6 rates=Invgamma;
unlink shape=(all) tratio=(all) revmat=(all) statefreq=(all) pinvar=(all);
prset applyto=(all) ratepr=variable;
showmodel;
mcmc ngen=50000000 printfreq=1000 samplefreq=1000 starttree=random nchains=8 savebrlens=yes nruns=2;
sump relburnin=yes;
sumt relburnin=yes;
end;
```

<figure>
<img
src="C:/Users/MuckoM/Documents/GitHub/Entomoneis_translucida/figures/Tracer_rbcL_dataset.jpg"
alt="Tracer_rbcL_dataset" />
<figcaption aria-hidden="true">Tracer_rbcL_dataset</figcaption>
</figure>

![Tracer_psbC_dataset](C:/Users/MuckoM/Documents/GitHub/Entomoneis_translucida/figures/Tracer_psbC_dataset.jpg)
\#### Testing constrained ML phylogeny on SSU and psbC genes

``` text
#prepare constrained file for SSU dataset
library(ape)
tree <- read.tree("D:/Maja/Entomoneis/ML/SSU/single_gene_ML/March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta.treefile")
entomoneis <- grep("^Entomoneis", tree$tip.label, value = TRUE)
# inspect
entomoneis
length(entomoneis)
constraint_string <- paste0("((", paste(entomoneis, collapse=","), "));")
constraint_string
writeLines(constraint_string, "Entomoneis_SSU_constraint.tre")
```

``` bash
#Calculate ML tree with constrained file:
$iqtree2 -s March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta -g Entomoneis_SSU_constraint.tre -m MFP -pre SSU_constrained

$cat March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta.treefile SSU_constrained.treefile > SSU_treeset.tre #join unconstrained and constrained tree to a set

$iqtree2 -s March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta -z SSU_treeset.tre -zb 10000 -au -zw -pre SSU_monophyly_test #perform AU, SH, KH tests; results in .iqtree
```

``` text
#SSU results of testing:
USER TREES
----------

See SSU_monophyly_test.trees for trees with branch lengths.

Tree      logL    deltaL  bp-RELL    p-KH     p-SH    p-WKH    p-WSH       c-ELW       p-AU
-------------------------------------------------------------------------------------------
  1 -8695.581103  2.1694   0.427 +   0.42 +   0.42 +   0.42 +   0.42 +     0.427 +    0.432 +
  2 -8693.411745       0   0.573 +   0.58 +      1 +   0.58 +   0.58 +     0.573 +    0.568 +

deltaL  : logL difference from the maximal logl in the set.
bp-RELL : bootstrap proportion using RELL method (Kishino et al. 1990).
p-KH    : p-value of one sided Kishino-Hasegawa test (1989).
p-SH    : p-value of Shimodaira-Hasegawa test (2000).
p-WKH   : p-value of weighted KH test.
p-WSH   : p-value of weighted SH test.
c-ELW   : Expected Likelihood Weight (Strimmer & Rambaut 2002).
p-AU    : p-value of approximately unbiased (AU) test (Shimodaira, 2002).

Plus signs denote the 95% confidence sets.
Minus signs denote significant exclusion.
All tests performed 10000 resamplings using the RELL method.
```

``` text
#psbC
tree_psbC <- read.tree("D:/Maja/Entomoneis/ML/psbC/single_gene_ML/March2026_Entomoneis_psbC_ALIGNED_92seqs.fasta.treefile")
entomoneis_psbC <- grep("^Entomoneis", tree_psbC$tip.label, value = TRUE)
# inspect
entomoneis_psbC
length(entomoneis_psbC)
constraint_string_psbC <- paste0("((", paste(entomoneis_psbC, collapse=","), "));")
constraint_string_psbC
writeLines(constraint_string_psbC, "Entomoneis_psbC_constraint.tre")
```

``` bash
#constrained tree search
$iqtree2 -s March2026_Entomoneis_psbC_ALIGNED_92seqs.fasta -g Entomoneis_psbC_constraint.tre -m MFP -pre psbC_constrained
#cat of unconstrained and constrained tree
$cat March2026_Entomoneis_psbC_ALIGNED_92seqs.fasta.treefile psbC_constrained.treefile > psbC_treeset.tre
#testing of monophyly
$iqtree2 -s March2026_Entomoneis_psbC_ALIGNED_92seqs.fasta -z psbC_treeset.tre -zb 1000 -au -pre psbC_monophyly_test
```

``` text
#results:
USER TREES
----------

See psbC_monophyly_test.trees for trees with branch lengths.

Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU
-------------------------------------------------------------------------
  1 -14371.43584 0.082698   0.489 +  0.509 +  0.509 +     0.489 +    0.485 +
  2 -14371.35315       0   0.511 +  0.491 +      1 +     0.511 +    0.515 +

deltaL  : logL difference from the maximal logl in the set.
bp-RELL : bootstrap proportion using RELL method (Kishino et al. 1990).
p-KH    : p-value of one sided Kishino-Hasegawa test (1989).
p-SH    : p-value of Shimodaira-Hasegawa test (2000).
c-ELW   : Expected Likelihood Weight (Strimmer & Rambaut 2002).
p-AU    : p-value of approximately unbiased (AU) test (Shimodaira, 2002).

Plus signs denote the 95% confidence sets.
Minus signs denote significant exclusion.
All tests performed 1000 resamplings using the RELL method.
```

\#ML and Bayes trees visualized in FigTree and consensus trees edited
for publication in PDF versions in Corel.
