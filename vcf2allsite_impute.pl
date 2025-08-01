#!/usr/bin/perl
# vcf2allsite_impute.pl 
# The code processes imputating non-variants in vcf
 #how to use 
#$ perl vcf2allsite_impute.pl [input.vcf.gz] [output.vcf.gz]


use IO::Zlib;

my $input_vcf_gz = shift @ARGV;
my $output_vcf_gz = shift @ARGV;


# 読み込みモードで開く ('rb' はバイナリモード) 
my $INFILE = IO::Zlib -> new($input_vcf_gz, "rb") or die "Cannot open $input_vcf_gz: $!";
my $OUTFILE = IO::Zlib -> new($output_vcf_gz, "wb") or die "Cannot open $output_vcf_gz: $!";

#open(INFILE, $input_vcf) or die "Failed to open $input_vcf.\n";

# ファイル名のまえに > をつけて，書き込み用にファイルを開く．
#open (OUTFILE, ">$output_vcf") or die "Failed to open $new_file.\n";


my @nucleotides = ("A","T","G","C");

$pos_id = 1;

while ($line = <$INFILE>) {
	chomp $line;
	if($line !~ m/^#/){	    
		($CHROM,$POS,$ID,$REF,$ALT,$QUAL,$FILTER,$INFO,$FORMAT, @genotypes) = split /\s+/, $line;
		
		#if($POS == 0){
		#	print "POS0 Hit! in ", $input_vcf_gz, "\n"; 
		#}
		
		$num_samples = @genotypes;
		$non_variant_unit = "0|0"."\t";
		$non_variant_genotypes_minus = $non_variant_unit x ($num_samples -1);
		$non_variant_genotypes = $non_variant_genotypes_minus."0|0";
		while($pos_id < $POS){
			$random_base = $nucleotides[ rand @nucleotides ];
			print $OUTFILE $ID_info, "\t";
			print $OUTFILE $pos_id, "\t";
			print $OUTFILE ".", "\t";#ID
			print $OUTFILE $random_base, "\t";#REF
			print $OUTFILE ".", "\t";#ALT
			print $OUTFILE ".", "\t";#QUAL
			print $OUTFILE "PASS", "\t";#FILTER
			print $OUTFILE ".", "\t";#INFO
			print $OUTFILE "GT", "\t";#FORMAT
			print $OUTFILE $non_variant_genotypes, "\n";
			$pos_id = $pos_id + 1;
		}
		print $OUTFILE $line, "\n";
		$pos_id = $pos_id + 1;
	}elsif($line =~ m/^##contig/){	
		($ID_info, $length_info) = split /,/, $line;
		$ID_info=~s/##contig=<ID=//;
		$length_info=~s/length=//;
		$length_info=~s/>//;
		print $OUTFILE $line, "\n";
	}else{
		print $OUTFILE $line, "\n";
	}
}


while($pos_id <= $length_info){
	$random_base_v2 = $nucleotides[ rand @nucleotides ];
	print $OUTFILE $ID_info, "\t";
	print $OUTFILE $pos_id, "\t";
	print $OUTFILE ".", "\t";#ID
	print $OUTFILE $random_base_v2, "\t";#REF
	print $OUTFILE ".", "\t";#ALT
	print $OUTFILE ".", "\t";#QUAL
	print $OUTFILE "PASS", "\t";#FILTER
	print $OUTFILE ".", "\t";#INFO
	print $OUTFILE "GT", "\t";#FORMAT
	print $OUTFILE $non_variant_genotypes, "\n";
	$pos_id = $pos_id + 1;
}

close $INFILE;
close $OUTFILE;
