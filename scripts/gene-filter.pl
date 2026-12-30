die "perl input.ffn input.faa  output.ffn output.faa\n" if(@ARGV!=4);
open IA, "$ARGV[0]" or die "can not open file: $ARGV[0]\n";
open IB, "$ARGV[1]" or die "can not open file: $ARGV[1]\n";
open OA, ">$ARGV[2]" or die "can not open file: $ARGV[2]\n";
open OB, ">$ARGV[3]" or die "can not open file: $ARGV[3]\n";
$/=">";<IA>;<IB>;
while($line=<IA>){
	chomp $line;
	my @ele=split /\n/,$line;
	my $cds="";
	my @inf=split /\s+/,$ele[0];
	for(my $i=1;$i<=$#ele;$i++){
		$cds.=$ele[$i];
	}
	$line=<IB>;
	chomp $line;
	@ele=split /\n/,$line;
	my $aa="";
	for(my $i=1;$i<=$#ele;$i++){
		$aa.=$ele[$i];
	}
	if(length($cds)>100){
		$aa=~s/\*//g;
		print OA ">$inf[0]\n$cds\n";
		print OB ">$inf[0]\n$aa\n";
	}
}
close IA;
close OA;
close IB;
close OB;
