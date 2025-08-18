# generate_miss_vcf.py

import random
import numpy as np

from cyvcf2 import VCF, Writer

 
def introduce_missing_genotypes(input_vcf, output_vcf, missing_rate=0.1, seed=None):

    if seed is not None:
        random.seed(seed)
        np.random.seed(seed)
 
    vcf = VCF(input_vcf, gts012=True)
    writer = Writer(output_vcf, vcf, mode="w")
 

    for variant in vcf:
        num_samples = len(variant.gt_types)
        
        random_values = [random.random() for _ in range(num_samples)]
        indices =[j for j, v in enumerate(random_values) if v <= missing_rate]

        for index in indices:
            variant.genotypes[index] = [-1]*variant.ploidy + [False]
        
        variant.genotypes = variant.genotypes
        
        writer.write_record(variant)
 
    writer.close()
    vcf.close()

 
# 使用例


#seed = 42  #　set seed

introduce_missing_genotypes(
    "constant_sim1.vcf.gz",
    "constant_sim1.miss10.vcf", 
    missing_rate = 0.1, 
    seed= 42)

introduce_missing_genotypes(
    "constant_sim1.vcf.gz",
    "constant_sim1.miss20.vcf", 
    missing_rate = 0.2, 
    seed= 42)

introduce_missing_genotypes(
    "constant_sim1.vcf",
    "constant_sim1.miss60.vcf", 
    missing_rate = 0.6, 
    seed= 42)


introduce_missing_genotypes(
    "growth_sim1.vcf.gz",
    "growth_sim1.miss10.vcf", 
    missing_rate = 0.1, 
    seed= 42)

introduce_missing_genotypes(
    "growth_sim1.vcf.gz",
    "growth_sim1.miss20.vcf", 
    missing_rate = 0.2, 
    seed= 42)

introduce_missing_genotypes(
    "growth_sim1.vcf",
    "growth_sim1.miss60.vcf", 
    missing_rate = 0.6, 
    seed= 42)


introduce_missing_genotypes(
    "shrinkage_sim1.vcf.gz",
    "shrinkage_sim1.miss10.vcf", 
    missing_rate = 0.1, 
    seed= 42)

introduce_missing_genotypes(
    "shrinkage_sim1.vcf.gz",
    "shrinkage_sim1.miss20.vcf", 
    missing_rate = 0.2, 
    seed= 42)

introduce_missing_genotypes(
    "shrinkage_sim1.vcf.gz",
    "shrinkage_sim1.miss60.vcf", 
    missing_rate = 0.6, 
    seed= 42)
