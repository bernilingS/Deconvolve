use strict;
use warnings;
use autodie;
my $mincount=0;
my $maxcount=0;
while(<>){
    if(/track/){
	next;
    }
    my @F=split;
    my $num=$F[-2]+$F[-1];
    if($num<10) {
	$mincount++;
	next;
    }
    elsif($num>150){
	$maxcount++;
	next;
    }
    else{
	my $rel=$F[3]/100;
	print "$F[0]\t$F[1]\t$F[2]\t$rel\n";
    }
}
print STDERR "too few: $mincount; too many:$maxcount\n";
