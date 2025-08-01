# growth_Ne2Vcf.py
# generation of vcf(s) based on growth population model

import msprime
import numpy as np
import pandas as pd
import subprocess


# set number of demographic simulations
num_sim = 1


# define function of output vcf
def save_vcf(sim_seq, filename):
    with open (filename, "w") as vcf_file:
        sim_seq.write_vcf(vcf_file)



# growth model
def make_ts_growth():
    ts_growth = msprime.sim_ancestry(
        samples = sample_sizes,
        demography=demography_growth,
        sequence_length= sequence_length,
        recombination_rate=recombination_rate,
    )
    return ts_growth

# -----------------------------------------
# set parameters for demographic modelling
sample_size = 100
sequence_length = 1e7
mutation_rate = 1e-8
recombination_rate = 1e-8
Ne = 10000
theta = 4 * Ne * mutation_rate

# set growth rate
growth_rate = 1e-3

# -----------------------------------------


# -----------------------------------------
# generate demography object
population_sizes = {'pop_0': Ne}
sample_sizes = {'pop_0': sample_size}
                
demography_growth = msprime.Demography()

demography_growth.add_population(
    name = 'pop_0',
    initial_size = Ne,
    growth_rate = growth_rate
    )
# -----------------------------------------


# -------------------------------------------
# perform [num_sim] times of demographic simulation
for i in range(1,(num_sim + 1)):
    output_vcf = "growth_pop_" + str(i) + ".vcf"
    ts_growth = make_ts_growth()
    mts_growth = msprime.sim_mutations(ts_growth, rate=mutation_rate)

    save_vcf(mts_growth, output_vcf)
    
