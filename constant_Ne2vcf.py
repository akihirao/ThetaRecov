# constant_Ne2Vcf.py
# generation of vcf(s) based on standard neutral model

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


# constant model
def make_ts_constant():
    ts_constant = msprime.sim_ancestry(
        samples = sample_sizes,
        demography=demography_constant,
        sequence_length= sequence_length,
        recombination_rate=recombination_rate,
    )
    return ts_constant



# -----------------------------------------
# set parameters for demographic modelling
sample_size = 100
sequence_length = 1e7
mutation_rate = 1e-8
recombination_rate = 1e-8
Ne = 10000
theta = 4 * Ne * mutation_rate


# -----------------------------------------


# -----------------------------------------
# generate demography object
population_sizes = {'pop_0': Ne}
sample_sizes = {'pop_0': sample_size}
                
demography_constant = msprime.Demography()

demography_constant.add_population(
    name = 'pop_0',
    initial_size = Ne,
    growth_rate= 0
    )
# -----------------------------------------


# -------------------------------------------
# perform [num_sim] times of demographic simulation
for i in range(1,(num_sim + 1)):
    output_vcf = "constant_pop_" + str(i) + ".vcf"
    ts_constant = make_ts_constant()
    mts_constant = msprime.sim_mutations(ts_constant, rate=mutation_rate)

    save_vcf(mts_constant, output_vcf)
