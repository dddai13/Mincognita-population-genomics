#!/bin/bash
#SBATCH -J Orth
#SBATCH -e outv.err
#SBATCH -p smp
#SBATCH --cpus-per-task=50

orthofinder -f /path_to/ddd/Mi_populations/ortherfinder/ -S diamond -og -t 90
