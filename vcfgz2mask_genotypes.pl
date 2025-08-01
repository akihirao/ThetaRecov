#!/usr/bin/perl
#vcfgz_mask_genotypes.pl 
# The code processes arbitary rates of genotype information as missing values
 #how to use 
#$ perl vcfgz_mask_genotypes.pl [input.vcf.gz] [output.vcf.gz] [missing_value]


use IO::Zlib;

my $input_vcf_gz = shift @ARGV;
my $output_vcf_gz = shift @ARGV;
my $missing_rate = shift @ARGV;

my $INFILE = IO::Zlib -> new($input_vcf_gz, "rb") or die "Cannot open $input_vcf_gz: $!";
my $OUTFILE = IO::Zlib -> new($output_vcf_gz, "wb") or die "Cannot open $ouput_vcf_gz: $!";


while ($line = <$INFILE>) {
	chomp $line;
	if($line !~ m/^#/){	    
		($CHROM,$POS,$ID,$REF,$ALT,$QUAL,$FILTER,$INFO,$FORMAT, @genotypes) = split /\s+/, $line;
		$num_samples = @genotypes;
		
		for($i = 0; $i < $num_samples; $i = $i + 1){
			$judge_p = rand();
			if($judge_p < $missing_rate){
				$genotypes[$i] = ".|.";
			}
		}
	    
		print $OUTFILE $CHROM, "\t";
		print $OUTFILE $POS, "\t";
		print $OUTFILE $ID, "\t";
		print $OUTFILE $REF, "\t";
		print $OUTFILE $ALT, "\t";
		print $OUTFILE $QUAL, "\t";
		print $OUTFILE $FILTER, "\t";
		print $OUTFILE $INFO, "\t";
		print $OUTFILE $FORMAT, "\t";
		
		$last_genotype = pop(@genotypes);
		foreach $genotype (@genotypes){
			print $OUTFILE $genotype, "\t";
		}
		print $OUTFILE $last_genotype, "\n";
	}else{
		print $OUTFILE $line, "\n";
	}
}

close $INFILE;
close $OUTFILE;
