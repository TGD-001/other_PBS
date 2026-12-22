#!/usr/bin/perl
use strict;
unless($#ARGV >= 2){
	print "Usage: perl $0 in out [geneid]\n"; die;
}

my $in = shift;
my $out = shift;
my $geneid = shift;
my $tag=0;
my %hash;
open IN, "$in" or die $!;
open OUT, ">$out" or die $!;
open OUT2, ">$out.tsv" or die $!;
while(<IN>){
	chomp;
	next if(/^$/);
	if (/cDNAcoord/) {$tag=1;next;}
	if (/This is the in-place localization of the probe pairs along the full-length sense cDNA./) {$tag=0;next;}
	if ($tag eq 0){next;}
	my @inf = split/\s+/;
	print OUT ">$inf[0]_$inf[1]_$inf[3]\n$inf[2]\n";
	print OUT ">$inf[0]_$inf[4]_$inf[6]\n$inf[5]\n";
	$hash{$inf[0]}{2}="$inf[0]_$inf[1]_$inf[3]";
	$hash{$inf[0]}{1}="$inf[0]_$inf[4]_$inf[6]";
	print OUT2 "$inf[0]_$inf[1]_$inf[3]\t$inf[2]\n";
	print OUT2 "$inf[0]_$inf[4]_$inf[6]\t$inf[5]\n";
}
close IN;
close OUT;
close OUT2;

open IN2, "$in" or die $!;
open OUT3, ">$in.order.tsv" or die $!;
my $N=1;
while(<IN2>){
	chomp;
	next if(/^$/);
	if (/^Pool name/){$tag=1;next;}
	if (/Figure Layout of Probe Sequences:/){$tag=0;}
	if ($tag eq 0){
		next;}
	else{
		my $first=$_;
		my $second=<IN2>;
		chomp($second);
		my ($id1,$seq1)=split(/,/,$first,2);
		my ($id2,$seq2)=split(/,/,$second,2);
		my ($prefix1,$trash)=split(/_/,$id1,2);
		my ($prefix2,$trash)=split(/_/,$id2,2);
		#my $id1out="$prefix1"."_$geneid".$hash{$N}{1};
		#my $id2out="$prefix2"."_$geneid".$hash{$N}{2};

		my $id1out="$prefix1"."_$geneid"."_$N\_1";
		my $id2out="$prefix2"."_$geneid"."_$N\_2";
		print OUT3 "$id1out\t$seq1\n$id2out\t$seq2\n";
		$N++;
	}
}
close IN2;
close OUT3;
