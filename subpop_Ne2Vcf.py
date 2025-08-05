# subpop_Ne2Vcf.py
# generation of vcf(s) based on sub-population structure model

import msprime
from msprime import JC69

import tskit
import numpy as np
import pandas as pd
import subprocess

import random


# set number of simulations
num_sim = 1

# set header of output files
output_header = "subpop_sim"

# -----------------------------------------
# set parameters for demographic modelling
# standard neutral model
sequence_length = int(1e7)
mutation_rate = 1e-8
recombination_rate = 1e-8
Ne = 10000
theta = 4 * Ne * mutation_rate
growth_rate = 0

num_subpop = 4
Ne_sub = int(Ne/num_subpop)
sample_size = 100
sample_size_sub = int(sample_size/num_subpop)
population_sizes = {'pop_0': Ne_sub, 'pop_1': Ne_sub,'pop_2': Ne_sub,'pop_3': Ne_sub}
sample_sizes = {'pop_0': sample_size_sub, 'pop_1': sample_size_sub,'pop_2': sample_size_sub,'pop_3': sample_size_sub}
# -----------------------------------------


# load migration rates between subpopulations
migration_rates = pd.read_csv("migration_rates.txt",
    sep="\t",comment="#")


# -----------------------------------------
# generate demography object
demography = msprime.Demography()

for pop, size in population_sizes.items():
    demography.add_population(
    name = pop,
    initial_size = size,
    growth_rate = growth_rate
    )

# set migration rates between subpopulations
for _, row in migration_rates.iterrows():
    demography.set_migration_rate(
        source=row["source"],
        dest=row["target"],
        rate=row["migration_rate"]
        )
# -----------------------------------------


#set samples
samples = [
    msprime.SampleSet(size, population = pop)
    for pop, size in sample_sizes.items()
]

# -------------------------------------------
# perform [num_sim] times of demographic simulation
seed_set_out = []
for i in range(1,(num_sim + 1)):

    pre_output_vcf = output_header + str(i) + ".raw.vcf"
    output_vcf = output_header + str(i) + ".vcf"
    output_vcfgz = output_header + str(i) + ".vcf.gz"

    ts_seed = random.randint(0,2**32 -1)
    mts_seed = random.randint(0,2**32 -1)

    ts = msprime.sim_ancestry(
        samples = samples,
        demography=demography,
        sequence_length= sequence_length,
        recombination_rate=recombination_rate,
        random_seed=ts_seed
    )

    mts = msprime.sim_mutations(ts, 
        rate=mutation_rate,
        model = JC69(),
        random_seed=mts_seed)


    #サイト情報を一時保存
    site_records = []
    existing_positions = set()

    for site_id, site in enumerate(mts.tables.sites):
        site_records.append((site.position, site.ancestral_state, site_id))
        existing_positions.add(int(site.position))

    for pos in range(sequence_length):
        if pos not in existing_positions:
            random_base = random.choice(["A","T","C","G"]) # randomly choice based on JC69 model
            site_records.append((float(pos), random_base, -1)) # no mutation

    # sort position
    site_records.sort(key=lambda x: x[0])

    # generate new table and add mutation info
    tables = mts.dump_tables()
    tables.sites.clear()
    tables.mutations.clear()

    for position, ancestral, site_id in site_records:
        new_site_id = tables.sites.add_row(position = position, ancestral_state=ancestral)

        if site_id != -1:
            for mut in mts.mutations():
                if mut.site == site_id:
                    tables.mutations.add_row(
                        site=new_site_id,
                        node=mut.node,
                        derived_state=mut.derived_state
                    )


    
    ts_allsites = tables.tree_sequence()

    with open(pre_output_vcf, "w") as f:
      ts_allsites.write_vcf(f, contig_id="chr1",allow_position_zero = True) 

    awk_command = f'''awk 'BEGIN{{OFS="\\t"}} /^#/ {{print $0; next}} {{ $2 = $2 + 1; print }}' {pre_output_vcf} > {output_vcf}'''
    rm_arg = [pre_output_vcf]
    bgzip_command = f'bgzip -f {output_vcf} > {output_vcfgz}'
    tabix_command = f'tabix -p vcf {output_vcfgz}'

    subprocess.run(awk_command,shell=True, check=True)
    subprocess.run(['rm'] + rm_arg)
    subprocess.run(bgzip_command,shell=True, check=True)
    subprocess.run(tabix_command,shell=True, check=True)

    seed_set_out.append([i, ts_seed,mts_seed])
    seed_set_df = pd.DataFrame(seed_set_out, columns=["run_id", "ts_seed", "mts_seed"])

    seed_set_output_file = output_header + ".seet_set.csv"


seed_set_df.to_csv(seed_set_output_file, sep=",",index=False)

